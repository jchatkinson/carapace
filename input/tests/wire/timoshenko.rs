//! Timoshenko shear deformation through the wire (`shear` rows on the elastic beam-column tables, OpenSees
//! `ElasticTimoshenkoBeam2d` / `3d`): a cantilever's tip deflection gains `P L / (G Av)`, and bad rows are refused.

use crate::common::{empty_input, last_sample};
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, IntegratorSpec, RecorderSpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, CarapaceInputV1};

const L: f64 = 2.0;
const P: f64 = -10.0;
const E: f64 = 200e6;
const IZ: f64 = 1e-4;
const G: f64 = 80e6;
const AVY: f64 = 0.005;

fn cantilever(shear: Vec<ShearRow>) -> CarapaceInputV1 {
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, L, 0.0],
        fixed: vec![0b111, 0],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.elastic_beam_columns_2d = ElasticBeamColumn2dTable {
        node_i: vec![0],
        node_j: vec![1],
        e: vec![E],
        a: vec![0.01],
        iz: vec![IZ],
        transform: vec![TransformSpec::Linear],
        density: vec![0.0],
        shear,
        ..Default::default()
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![1],
        dof: vec![1],
        value: vec![P],
        stage: vec![0],
    };
    input.sequence = SequenceSpec {
        stages: vec![StageSpec::Static {
            id: "only".to_string(),
            steps: 1,
            integrator: IntegratorSpec::LoadControl { increment: 1.0 },
            algorithm: AlgorithmSpec::Linear,
            convergence: Some(ConvergenceSpec::NormUnbalance {
                tol: 1e-9,
                max_iter: 10,
            }),
            hold_patterns_after: vec![],
        }],
        recorders: vec![
            RecorderSpec::NodeDisp { node: 1, dof: 1 },
            RecorderSpec::NodeDisp { node: 1, dof: 2 },
        ],
    };
    input
}

#[test]
fn a_timoshenko_cantilever_adds_the_shear_deflection() {
    let row = ShearRow {
        row: 0,
        avy: AVY,
        avz: None,
        g: Some(G),
        geom_nonlinear: false,
    };
    let mut session = decode(cantilever(vec![row])).expect("decodes");
    let outcome = session.advance(10);
    assert!(outcome.done && outcome.error.is_none(), "{outcome:?}");
    let (_, v) = last_sample(&outcome, 0).unwrap();
    let (_, r) = last_sample(&outcome, 1).unwrap();
    let bending = P * L.powi(3) / (3.0 * E * IZ);
    assert!((v - (bending + P * L / (G * AVY))).abs() < 1e-12, "tip {v}");
    assert!(
        (r - P * L * L / (2.0 * E * IZ)).abs() < 1e-12,
        "rotation {r}"
    );
}

#[test]
fn bad_shear_rows_are_decode_errors() {
    let row = |avy: f64, avz: Option<f64>, g: Option<f64>| ShearRow {
        row: 0,
        avy,
        avz,
        g,
        geom_nonlinear: false,
    };
    for bad in [
        row(0.0, None, Some(G)),
        row(AVY, None, None),
        row(AVY, Some(1.0), Some(G)),
        ShearRow {
            row: 3,
            ..row(AVY, None, Some(G))
        },
    ] {
        assert!(decode(cantilever(vec![bad])).is_err(), "{bad:?}");
    }
}
