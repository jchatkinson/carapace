//! End releases and joint offsets through the wire format (`releases` / `jointOffsets` rows on the beam-column
//! tables): a propped cantilever whose released end moment records as zero (closed form `wL²/8` at the fixed end), and
//! rejection of bad codes, wrong-length offsets and offsets on a corotational member. The mechanics are covered in
//! `core/tests/elements/releases_offsets.rs`.

use crate::common::{empty_input, last_sample};
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, IntegratorSpec, RecorderSpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, CarapaceInputV1};

fn propped(
    releases: Vec<ReleaseRow>,
    joint_offsets: Vec<JointOffsetRow>,
    transform: TransformSpec,
) -> CarapaceInputV1 {
    let (l, w) = (6.0, -2.0);
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, l, 0.0],
        fixed: vec![0b111, 0b111],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.elastic_beam_columns_2d = ElasticBeamColumn2dTable {
        node_i: vec![0],
        node_j: vec![1],
        e: vec![200e6],
        a: vec![0.01],
        iz: vec![1e-4],
        transform: vec![transform],
        density: vec![0.0],
        releases,
        joint_offsets,
        shear: vec![],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.element_loads = ElementLoadTable {
        pattern: vec![0],
        element_kind: vec![ElementKind::ElasticBeamColumn2d],
        element_index: vec![0],
        load: vec![ElementLoadSpec::Uniform {
            wx: 0.0,
            wy: w,
            wz: None,
        }],
        stage: vec![0],
    };
    let force = |component| RecorderSpec::ElementForce {
        element_kind: ElementKind::ElasticBeamColumn2d,
        element_index: 0,
        component,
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
        recorders: vec![force(2), force(5)],
    };
    input
}

/// `releases: [{ row: 0, z: 2 }]` pins end j: the fixed end records `wL²/8` and end j nothing.
#[test]
fn a_released_end_records_no_moment() {
    let mut session = decode(propped(
        vec![ReleaseRow { row: 0, z: 2, y: 0 }],
        vec![],
        TransformSpec::Linear,
    ))
    .expect("decodes");
    let outcome = session.advance(10);
    assert!(outcome.done && outcome.error.is_none(), "{outcome:?}");
    let (_, m_i) = last_sample(&outcome, 0).unwrap();
    let (_, m_j) = last_sample(&outcome, 1).unwrap();
    assert!((m_i.abs() - 2.0 * 36.0 / 8.0).abs() < 1e-9, "M_i {m_i}");
    assert!(m_j.abs() < 1e-9, "M_j {m_j}");
}

#[test]
fn rejects_bad_releases_and_offsets() {
    let offset = |i: Vec<f64>| {
        vec![JointOffsetRow {
            row: 0,
            i,
            j: vec![0.0, 0.0],
        }]
    };
    for (input, why) in [
        (
            propped(
                vec![ReleaseRow { row: 0, z: 4, y: 0 }],
                vec![],
                TransformSpec::Linear,
            ),
            "release code 4",
        ),
        (
            propped(
                vec![ReleaseRow { row: 0, z: 1, y: 1 }],
                vec![],
                TransformSpec::Linear,
            ),
            "a y release in 2D",
        ),
        (
            propped(
                vec![ReleaseRow { row: 3, z: 1, y: 0 }],
                vec![],
                TransformSpec::Linear,
            ),
            "a row past the table",
        ),
        (
            propped(vec![], offset(vec![0.1, 0.0, 0.0]), TransformSpec::Linear),
            "a 3-component offset in 2D",
        ),
        (
            propped(vec![], offset(vec![0.1, 0.0]), TransformSpec::Corotational),
            "offsets on a corotational member",
        ),
    ] {
        assert!(decode(input).is_err(), "{why} must be rejected");
    }
}
