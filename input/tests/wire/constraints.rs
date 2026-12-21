//! `equalDofs` and `rigidDiaphragms` tables through the wire format, in 2D and 3D.

use crate::common::{empty_input, last_sample};
use carapace_input::input_v1::decode;
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, IntegratorSpec, RecorderSpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;

/// `core::Domain::equal_dof` (`EqualDofTable`, `ConstraintHandler::
/// Transformation` picked automatically by `session::start_current_stage`
/// once `Domain::has_mp_constraints()` is true): node 2 carries no element
/// of its own and is free only in `ux`, tied via `equal_dof` to node 1's
/// `ux` — so its recorded displacement must exactly equal node 1's, which
/// itself matches the plain closed-form truss elongation.
#[test]
fn decodes_an_equal_dof_constraint_tying_one_nodes_ux_to_another() {
    let (length, area, e, load) = (100.0, 2.0, 30_000.0, 50.0);
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, length, 0.0, 2.0 * length, 0.0],
        // node 0 fully fixed; node 1 free only in ux; node 2 (no element of
        // its own) also free only in ux, tied to node 1's via equal_dof.
        fixed: vec![0b111, 0b110, 0b110],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![MaterialSpec::Elastic { e }];
    input.trusses = TrussTable {
        node_i: vec![0],
        node_j: vec![1],
        area: vec![area],
        material: vec![0],
        density: vec![0.0],
    };
    input.equal_dofs = EqualDofTable {
        retained: vec![1],
        constrained: vec![2],
        dofs: vec![(0, 0)],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![1],
        dof: vec![0],
        value: vec![load],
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
            RecorderSpec::NodeDisp { node: 1, dof: 0 },
            RecorderSpec::NodeDisp { node: 2, dof: 0 },
        ],
    };

    let mut session = decode(input).expect("well-formed equal_dof input should decode");
    let outcome = session.advance(10);
    assert!(
        outcome.done && outcome.error.is_none(),
        "unexpected outcome: {outcome:?}"
    );

    let expected = load * length / (area * e);
    let (_, retained_disp) = last_sample(&outcome, 0).expect("retained node sample");
    let (_, constrained_disp) = last_sample(&outcome, 1).expect("constrained node sample");
    assert!(
        (retained_disp - expected).abs() < 1e-9,
        "expected {expected}, got {retained_disp}"
    );
    assert!(
        (constrained_disp - retained_disp).abs() < 1e-9,
        "equal_dof-tied node should exactly match the retained node's ux: {constrained_disp} vs {retained_disp}"
    );
}

/// `core::Domain::equal_dof` through the spatial path (`EqualDofTable`) —
/// same shape as `wire/elements.rs`'s own `equal_dof` test, just
/// against `Node3Id`s: node 2 carries no element of its own and is free
/// only in `ux`, tied to node 1's `ux`.
#[test]
fn decodes_an_equal_dof3_constraint_tying_one_nodes_ux_to_another() {
    let (length, area, e, load) = (100.0, 2.0, 30_000.0, 50.0);
    let mut input = empty_input(3);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 0.0, length, 0.0, 0.0, 2.0 * length, 0.0, 0.0],
        // node 0 fully fixed; node 1 free only in ux; node 2 (no element of
        // its own) also free only in ux, tied to node 1's via equal_dof.
        fixed: vec![0b111111, 0b111110, 0b111110],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![MaterialSpec::Elastic { e }];
    input.trusses = TrussTable {
        node_i: vec![0],
        node_j: vec![1],
        area: vec![area],
        material: vec![0],
        density: vec![0.0],
    };
    input.equal_dofs = EqualDofTable {
        retained: vec![1],
        constrained: vec![2],
        dofs: vec![(0, 0)],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![1],
        dof: vec![0],
        value: vec![load],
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
            RecorderSpec::NodeDisp { node: 1, dof: 0 },
            RecorderSpec::NodeDisp { node: 2, dof: 0 },
        ],
    };

    let mut session = decode(input).expect("well-formed spatial equal_dof input should decode");
    let outcome = session.advance(10);
    assert!(
        outcome.done && outcome.error.is_none(),
        "unexpected outcome: {outcome:?}"
    );

    let expected = load * length / (area * e);
    let (_, retained_disp) = last_sample(&outcome, 0).expect("retained node sample");
    let (_, constrained_disp) = last_sample(&outcome, 1).expect("constrained node sample");
    assert!(
        (retained_disp - expected).abs() < 1e-9,
        "expected {expected}, got {retained_disp}"
    );
    assert!(
        (constrained_disp - retained_disp).abs() < 1e-9,
        "equal_dof-tied node should exactly match the retained node's ux: {constrained_disp} vs {retained_disp}"
    );
}

/// `core::Domain::rigid_diaphragm` (`RigidDiaphragmTable`) in 2D, which by
/// design ties `ux` only (an `equal_dof` on `ux` per constrained node, the
/// planar floor-diaphragm simplification; see its doc in
/// `core/src/model/domain.rs`) with **no** rotation coupling or lever arm.
/// Two otherwise-elementless nodes are tied in one row, one of them off the
/// retained node's line (`dy = 40`), and the retained node is given a known
/// nonzero rotation (a moment on a rotational spring to a coincident ground
/// node): both constrained nodes must reproduce the retained `ux` exactly,
/// not `ux - theta * dy` (which differs by `theta * dy = 0.8`, ~10x `ux`).
/// The spatial, lever-arm-aware diaphragm is covered by `modal.rs`'s
/// `modal_shapes_report_a_rigid_diaphragm_slaves_motion_through_the_constraint`.
#[test]
fn decodes_a_rigid_diaphragm_tying_two_nodes_ux_to_the_retained_node() {
    let (length, area, e, load) = (100.0, 2.0, 30_000.0, 50.0);
    let (k_theta, moment, dy) = (10_000.0, 200.0, 40.0);
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        // node 0: truss support; node 1: retained (free ux, rz); nodes 2, 3:
        // constrained (free ux), node 3 off the line; node 4: ground for the
        // rotational spring, coincident with node 1.
        coords: vec![
            0.0,
            0.0,
            length,
            0.0,
            2.0 * length,
            0.0,
            3.0 * length,
            dy,
            length,
            0.0,
        ],
        fixed: vec![0b111, 0b010, 0b110, 0b110, 0b111],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![
        MaterialSpec::Elastic { e },
        MaterialSpec::Elastic { e: k_theta },
    ];
    input.trusses = TrussTable {
        node_i: vec![0],
        node_j: vec![1],
        area: vec![area],
        material: vec![0],
        density: vec![0.0],
    };
    input.zero_lengths = ZeroLengthTable {
        node_i: vec![4],
        node_j: vec![1],
        materials: vec![(0, 2, 1)],
        friction: vec![],
        orient: vec![],
    };
    input.rigid_diaphragms = RigidDiaphragmTable {
        normal: vec![],
        retained: vec![1],
        constrained: vec![(0, 2), (0, 3)],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0, 0],
        node: vec![1, 1],
        dof: vec![0, 2],
        value: vec![load, moment],
        stage: vec![0, 0],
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
            RecorderSpec::NodeDisp { node: 1, dof: 0 },
            RecorderSpec::NodeDisp { node: 1, dof: 2 },
            RecorderSpec::NodeDisp { node: 2, dof: 0 },
            RecorderSpec::NodeDisp { node: 3, dof: 0 },
        ],
    };

    let mut session = decode(input).expect("well-formed rigid_diaphragm input should decode");
    let outcome = session.advance(10);
    assert!(
        outcome.done && outcome.error.is_none(),
        "unexpected outcome: {outcome:?}"
    );

    // Truss elongation P L / (E A) = 1/12; spring rotation M / k = 0.02.
    let expected_ux = load * length / (area * e);
    let expected_theta = moment / k_theta;
    let (_, retained_ux) = last_sample(&outcome, 0).expect("retained ux sample");
    let (_, retained_theta) = last_sample(&outcome, 1).expect("retained rz sample");
    assert!(
        (retained_ux - expected_ux).abs() < 1e-12,
        "expected {expected_ux}, got {retained_ux}"
    );
    assert!(
        (retained_theta - expected_theta).abs() < 1e-12,
        "expected {expected_theta}, got {retained_theta}"
    );
    for recorder_index in [2, 3] {
        let (_, disp) = last_sample(&outcome, recorder_index).expect("diaphragm-tied node sample");
        assert!(
            (disp - retained_ux).abs() < 1e-12,
            "planar diaphragm ties ux with no lever arm: {disp} vs {retained_ux}"
        );
    }
}
