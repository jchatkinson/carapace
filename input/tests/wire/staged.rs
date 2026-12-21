//! The `stagedElements` table and the `installStaged` stage: a bar staged in after a first load stage shares only the second.

use crate::common::{empty_input, last_sample};
use carapace_input::input_v1::decode;
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, IntegratorSpec, RecorderSpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;

fn stat(id: &str, hold: Vec<u32>) -> StageSpec {
    StageSpec::Static {
        id: id.to_string(),
        steps: 1,
        integrator: IntegratorSpec::LoadControl { increment: 1.0 },
        algorithm: AlgorithmSpec::Linear,
        convergence: Some(ConvergenceSpec::NormUnbalance {
            tol: 1e-9,
            max_iter: 5,
        }),
        hold_patterns_after: hold,
    }
}

pub(crate) fn model(ndm: u8) -> carapace_input::input_v1::CarapaceInputV1 {
    let mut input = empty_input(ndm);
    input.nodes = NodeTable {
        coords: vec![0., 0., 0., 5., 0., 0., 10., 0., 0.],
        fixed: vec![63, 62, 63],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![MaterialSpec::Elastic { e: 1000. }];
    input.trusses = TrussTable {
        node_i: vec![0, 1],
        node_j: vec![1, 2],
        area: vec![2., 2.],
        material: vec![0, 0],
        density: vec![0., 0.],
    };
    input.staged_elements = StagedElementTable {
        element_kind: vec![ElementKind::Truss],
        element_index: vec![1],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![
            TimeSeriesSpec::Linear { slope: 1.0 },
            TimeSeriesSpec::Linear { slope: 1.0 },
        ],
        scale_factor: vec![1.0, 1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0, 1],
        node: vec![1, 1],
        dof: vec![0, 0],
        value: vec![10., 6.],
        stage: vec![0, 2],
    };
    input.sequence = SequenceSpec {
        stages: vec![
            stat("first", vec![0]),
            StageSpec::InstallStaged {
                id: "install".into(),
            },
            stat("second", vec![]),
        ],
        recorders: vec![
            RecorderSpec::NodeDisp { node: 1, dof: 0 },
            RecorderSpec::ElementForce {
                element_kind: ElementKind::Truss,
                element_index: 1,
                component: 0,
            },
        ],
    };
    input
}

#[test]
fn a_staged_bar_joins_stress_free() {
    let mut session = decode(model(3)).expect("decodes");
    let (mut u, mut n) = (f64::NAN, f64::NAN);
    loop {
        let outcome = session.advance(10);
        assert!(outcome.error.is_none(), "{:?}", outcome.error);
        if let Some((_, v)) = last_sample(&outcome, 0) {
            u = v;
        }
        if let Some((_, v)) = last_sample(&outcome, 1) {
            n = v;
        }
        if outcome.done {
            break;
        }
    }
    // First: 10 on A–B alone (EA/L = 400): 0.025. Second: 6 on both bars (800): 0.0075 more, 3 in the staged bar.
    assert!((u - 0.0325).abs() < 1e-12, "u {u}");
    assert!((n.abs() - 3.).abs() < 1e-9, "N {n}");
}

#[test]
fn staged_elements_are_3d_only() {
    assert!(decode(model(2)).is_err());
}
