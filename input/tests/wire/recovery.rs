//! A transient stage's `recovery` through the wire format: the spec's shape and validation, and a run
//! that gets through steps its own algorithm cannot, reported in the step diagnostics.

use crate::common::empty_input;
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, DampingSpec, InitialAccelerationSpec, RecorderSpec,
    RecoveryAttemptSpec, RecoverySpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, CarapaceInputV1, DecodeError};

/// The step-response SDOF of `stages.rs` (m = 1, k = 100, a load of 10 from rest) at dt = 0.1, under
/// `normDispIncr` (tol 0.02) with one Newton iteration: a step converges only if the mass moves less than
/// 0.02 in it, which dt = 0.1 does not allow once it is moving (up to 0.1 per step).
pub(crate) fn coarse_step_response(recovery: Option<RecoverySpec>) -> CarapaceInputV1 {
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 1.0, 0.0],
        fixed: vec![0b111, 0b110],
        mass_node_index: vec![1],
        mass: vec![1.0, 0.0, 0.0],
    };
    input.materials = vec![MaterialSpec::Elastic { e: 100.0 }];
    input.zero_lengths = ZeroLengthTable {
        node_i: vec![0],
        node_j: vec![1],
        materials: vec![(0, 0, 0)],
        friction: vec![],
        orient: vec![],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Constant],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![1],
        dof: vec![0],
        value: vec![10.0],
        stage: vec![0],
    };
    input.sequence = SequenceSpec {
        stages: vec![StageSpec::Transient {
            id: "dynamic".to_string(),
            steps: 20,
            dt: 0.1,
            damping: DampingSpec {
                alpha_m: 0.0,
                beta_k: 0.0,
                beta_k_init: None,
                beta_k_comm: None,
                modal_anchors: None,
            },
            ground_motions: vec![],
            algorithm: AlgorithmSpec::transient_default(),
            convergence: Some(ConvergenceSpec::NormDispIncr {
                tol: 0.02,
                max_iter: 1,
            }),
            initial_acceleration: InitialAccelerationSpec::Equilibrium,
            recovery,
        }],
        recorders: vec![RecorderSpec::NodeDisp { node: 1, dof: 0 }],
    };
    input
}

pub(crate) fn halving(max_halvings: u32) -> RecoverySpec {
    RecoverySpec {
        attempts: vec![],
        max_halvings,
        max_failed_attempts: None,
    }
}

#[test]
fn recovery_wire_format() {
    use serde_json::{from_value, json, to_value};
    let spec = RecoverySpec {
        attempts: vec![RecoveryAttemptSpec {
            algorithm: AlgorithmSpec::transient_default(),
            max_iter: 10,
        }],
        max_halvings: 4,
        max_failed_attempts: None,
    };
    let value = json!({
        "attempts": [{ "algorithm": { "kind": "newton", "tangent": "current" }, "maxIter": 10 }],
        "maxHalvings": 4
    });
    assert_eq!(from_value::<RecoverySpec>(value.clone()).unwrap(), spec);
    let capped = json!({ "attempts": [], "maxHalvings": 2, "maxFailedAttempts": 30 });
    assert_eq!(
        from_value::<RecoverySpec>(capped.clone())
            .unwrap()
            .max_failed_attempts,
        Some(30)
    );
    assert_eq!(
        to_value(from_value::<RecoverySpec>(capped.clone()).unwrap()).unwrap(),
        capped
    );
    assert_eq!(
        from_value::<RecoverySpec>(to_value(&spec).unwrap()).unwrap(),
        spec
    );
    assert!(from_value::<RecoverySpec>(json!({ "attempts": [] })).is_err());
    assert!(
        from_value::<RecoverySpec>(json!({ "attempts": [], "maxHalvings": 1, "maxIter": 1 }))
            .is_err()
    );
}

#[test]
fn invalid_recovery_is_rejected() {
    for (recovery, field) in [
        (
            RecoverySpec {
                attempts: vec![RecoveryAttemptSpec {
                    algorithm: AlgorithmSpec::Linear,
                    max_iter: 10,
                }],
                ..halving(1)
            },
            "recovery.attempts.algorithm",
        ),
        (
            RecoverySpec {
                attempts: vec![RecoveryAttemptSpec {
                    algorithm: AlgorithmSpec::transient_default(),
                    max_iter: 0,
                }],
                ..halving(1)
            },
            "recovery.attempts.maxIter",
        ),
        (halving(21), "recovery.maxHalvings"),
        (
            RecoverySpec {
                max_failed_attempts: Some(0),
                ..halving(1)
            },
            "recovery.maxFailedAttempts",
        ),
    ] {
        assert_eq!(
            decode(coarse_step_response(Some(recovery))).err(),
            Some(DecodeError::InvalidAnalysisOption {
                stage: "dynamic".into(),
                field,
            }),
            "{field}"
        );
    }
}

/// Without recovery the run fails at the first step that moves too far; with three halvings it runs
/// through, and each step taken in pieces says how (the pieces add up to the step, all at least dt / 8).
#[test]
fn recovery_gets_a_run_through_and_reports_it_per_step() {
    let mut failing = decode(coarse_step_response(None)).unwrap();
    let outcome = failing.advance(20);
    assert!(outcome.error.is_some(), "{outcome:?}");

    // A recovering step returns between its attempts, saying where it stands; the steps arrive over several calls.
    let mut session = decode(coarse_step_response(Some(halving(3)))).unwrap();
    let (mut steps, mut attempts, mut in_step_seen) = (Vec::new(), Vec::new(), 0);
    loop {
        let outcome = session.advance(20);
        assert!(outcome.error.is_none(), "unexpected outcome: {outcome:?}");
        steps.extend(outcome.step_diagnostics);
        attempts.extend(outcome.attempts);
        if let Some(at) = &outcome.in_step {
            in_step_seen += 1;
            assert!(at.failed_attempts > 0 || at.fraction > 0.0, "{at:?}");
            assert_eq!(at.stage_step as usize, steps.len() + 1);
        }
        if outcome.done {
            break;
        }
    }
    assert!(in_step_seen > 0);
    assert_eq!(steps.len(), 20);
    let failed: Vec<_> = attempts.iter().filter(|a| !a.converged).collect();
    assert!(!failed.is_empty());
    assert!(failed
        .iter()
        .all(|a| a.verdict.is_some() && !a.record.is_empty()));
    let outcome_steps = steps;
    let mut recovered = 0;
    for (i, d) in outcome_steps.iter().enumerate() {
        assert!((d.progress - 0.1 * (i + 1) as f64).abs() < 1e-12, "{d:?}");
        if let Some(r) = d.recovery {
            recovered += 1;
            // A step that went on in the previous step's pieces may have failed nothing.
            assert!(r.pieces >= 2, "{d:?}");
            assert!(r.smallest_dt >= 0.1 / 8.0 - 1e-15, "{d:?}");
            assert_eq!(d.retries(), r.failed_attempts);
        }
    }
    assert!(recovered > 0);
}
