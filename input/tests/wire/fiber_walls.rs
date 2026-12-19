//! The `fiberWalls` table decoded and run end to end: a panel under an axial load at its top, and the panel's axial force
//! recorded through its end-force components. The element itself is covered in `core/tests/elements/fiber_wall.rs`.

use crate::common::empty_input;
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, IntegratorSpec, RecorderSpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, DecodeError};

fn panel(z: f64) -> carapace_input::input_v1::CarapaceInputV1 {
    let mut input = empty_input(3);
    input.nodes = NodeTable {
        coords: vec![0., 0., 0., 100., 0., 0., 0., 0., 120., 100., 0., 120.],
        fixed: vec![63, 63, 0, 0],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![MaterialSpec::Elastic { e: 4000. }];
    input.fibers = FiberTable {
        section_offsets: vec![0, 2],
        y: vec![-25., 25.],
        z: vec![z, 0.],
        area: vec![600., 600.],
        material: vec![0, 0],
    };
    input.fiber_walls = FiberWallTable {
        node_ids: vec![0, 1, 2, 3],
        fiber_section: vec![0],
        shear_stiffness: vec![9600.],
        transverse_stiffness: vec![24000.],
        out_of_plane: vec![[12., 1000., 12., 0.2]],
        p_delta: vec![true],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0, 0],
        node: vec![2, 3],
        dof: vec![2, 2],
        value: vec![-500., -500.],
        stage: vec![0, 0],
    };
    input.sequence = SequenceSpec {
        stages: vec![StageSpec::Static {
            id: "axial".to_string(),
            steps: 1,
            integrator: IntegratorSpec::LoadControl { increment: 1.0 },
            algorithm: AlgorithmSpec::Linear,
            convergence: Some(ConvergenceSpec::NormUnbalance {
                tol: 1e-9,
                max_iter: 5,
            }),
            hold_patterns_after: vec![],
        }],
        recorders: vec![
            RecorderSpec::NodeDisp { node: 2, dof: 2 },
            RecorderSpec::ElementForce {
                element_kind: ElementKind::FiberWall,
                element_index: 0,
                component: 24,
            },
        ],
    };
    input
}

#[test]
fn a_fiber_wall_runs_end_to_end() {
    let mut session = decode(panel(0.)).expect("decodes");
    let outcome = session.advance(10);
    assert!(outcome.error.is_none(), "{:?}", outcome.error);
    let last = |r: usize| {
        outcome
            .recorder_samples
            .batches()
            .into_iter()
            .find(|b| b.recorder_index == r)
            .and_then(|b| b.samples.last().map(|&(_, v)| v))
            .unwrap()
    };
    let expected = -1000. * 120. / (4000. * 1200.);
    assert!(
        (last(0) - expected).abs() < 1e-9 * expected.abs(),
        "{} vs {expected}",
        last(0)
    );
    assert!((last(1) + 1000.).abs() < 1e-6, "N = {}", last(1));
}

#[test]
fn a_fiber_off_the_centre_line_is_refused() {
    assert!(matches!(
        decode(panel(1.)),
        Err(DecodeError::InvalidRow {
            table: "fiber_walls",
            ..
        })
    ));
}

#[test]
fn fiber_walls_are_3d_only() {
    let mut input = panel(0.);
    input.header.ndm = 2;
    assert!(decode(input).is_err());
}
