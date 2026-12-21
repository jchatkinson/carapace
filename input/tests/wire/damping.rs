//! Rayleigh damping through the wire format: `betaKComm` (committed-stiffness damping), the `betaKInit`
//! guard, `modalAnchors.stiffness`, and rejection of unknown damping keys. Each check runs on a 2D and a 3D
//! SDOF.

use crate::common::{empty_input, last_sample};
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, DampingSpec, InitialAccelerationSpec, RecorderSpec, SequenceSpec, StageSpec,
    TangentStrategySpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, CarapaceInputV1, DecodeError};

const STEPS: u32 = 100;

/// A unit mass on an elastic spring (`k = 100`, so `omega = 10`), free in one translation and hit by a
/// suddenly applied constant force, run as a Newton transient stage. `ndm = 3` frees `uy` (not `ux`) so the
/// spatial path uses a different DOF index.
fn sdof(ndm: u8, damping: DampingSpec) -> CarapaceInputV1 {
    let mut input = empty_input(ndm);
    let dof = if ndm == 2 { 0 } else { 1 };
    input.nodes = if ndm == 2 {
        NodeTable {
            coords: vec![0.0, 0.0, 1.0, 0.0],
            fixed: vec![0b111, 0b110],
            mass_node_index: vec![1],
            mass: vec![1.0, 0.0, 0.0],
        }
    } else {
        NodeTable {
            coords: vec![0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            fixed: vec![0b111111, 0b111101],
            mass_node_index: vec![1],
            mass: vec![0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        }
    };
    input.materials = vec![MaterialSpec::Elastic { e: 100.0 }];
    input.zero_lengths = ZeroLengthTable {
        node_i: vec![0],
        node_j: vec![1],
        materials: vec![(0, dof, 0)],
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
        dof: vec![dof],
        value: vec![10.0],
        stage: vec![0],
    };
    input.sequence = SequenceSpec {
        stages: vec![StageSpec::Transient {
            initial_acceleration: InitialAccelerationSpec::default(),
            recovery: None,
            id: "dynamic".into(),
            steps: STEPS,
            dt: 0.01,
            damping,
            ground_motions: vec![],
            algorithm: AlgorithmSpec::Newton {
                tangent: TangentStrategySpec::Current,
                line_search: None,
            },
            convergence: None,
        }],
        recorders: vec![RecorderSpec::NodeDisp { node: 1, dof }],
    };
    input
}

fn damping(alpha_m: f64, beta_k: f64) -> DampingSpec {
    DampingSpec {
        alpha_m,
        beta_k,
        beta_k_init: None,
        beta_k_comm: None,
        modal_anchors: None,
    }
}

/// Final displacement after `STEPS` steps.
fn run(input: CarapaceInputV1) -> f64 {
    let outcome = decode(input).expect("decodes").advance(STEPS);
    assert!(outcome.done && outcome.error.is_none(), "{outcome:?}");
    last_sample(&outcome, 0).expect("one recorder").1
}

/// The `damping` object of the stage, as JSON, for tests that edit raw keys.
fn with_damping_json(
    input: &CarapaceInputV1,
    edit: impl FnOnce(&mut serde_json::Value),
) -> serde_json::Result<CarapaceInputV1> {
    let mut value = serde_json::to_value(input).unwrap();
    edit(&mut value["sequence"]["stages"][0]["damping"]);
    serde_json::from_value(value)
}

/// On a linear spring the committed and current tangents are equal, so `betaKComm` gives the same response
/// as the same `betaK`, and differs from leaving the stiffness term out.
#[test]
fn beta_k_comm_matches_beta_k_on_a_linear_sdof() {
    for ndm in [2, 3] {
        let current = run(sdof(ndm, damping(0.1, 0.01)));
        let committed = run(sdof(
            ndm,
            DampingSpec {
                beta_k_comm: Some(0.01),
                ..damping(0.1, 0.0)
            },
        ));
        let mass_only = run(sdof(ndm, damping(0.1, 0.0)));
        assert!(
            (committed - current).abs() < 1e-12,
            "{ndm}D: betaKComm {committed} vs betaK {current}"
        );
        assert!(
            (committed - mass_only).abs() > 1e-4,
            "{ndm}D: betaKComm had no effect ({committed} vs {mass_only})"
        );
    }
}

/// `betaKInit` is accepted only as 0 (or absent): initial-stiffness damping is not implemented, so a nonzero
/// value must fail decoding instead of being dropped.
#[test]
fn nonzero_beta_k_init_is_rejected() {
    for ndm in [2, 3] {
        let zero = DampingSpec {
            beta_k_init: Some(0.0),
            ..damping(0.1, 0.0)
        };
        assert_eq!(run(sdof(ndm, zero)), run(sdof(ndm, damping(0.1, 0.0))));
        for beta in [0.01, f64::NAN] {
            let nonzero = DampingSpec {
                beta_k_init: Some(beta),
                ..damping(0.1, 0.0)
            };
            match decode(sdof(ndm, nonzero)) {
                Err(DecodeError::InvalidAnalysisOption { stage, field }) => {
                    assert_eq!((stage.as_str(), field), ("dynamic", "damping.betaKInit"));
                }
                other => {
                    panic!("{ndm}D betaKInit {beta}: expected InvalidAnalysisOption, got {other:?}")
                }
            }
        }
    }
}

/// A negative or non-finite `betaKComm` is invalid, like `betaK`.
#[test]
fn invalid_beta_k_comm_is_rejected() {
    for ndm in [2, 3] {
        for beta in [-0.01, f64::NAN, f64::INFINITY] {
            let spec = DampingSpec {
                beta_k_comm: Some(beta),
                ..damping(0.0, 0.0)
            };
            assert!(
                matches!(
                    decode(sdof(ndm, spec)),
                    Err(DecodeError::InvalidAnalysisOption { .. })
                ),
                "{ndm}D: betaKComm {beta} should be rejected"
            );
        }
    }
}

/// The JSON keys are `betaKComm` and `betaKInit`, and any other key in `damping` or `modalAnchors` is an
/// error. A misspelled key (OpenSees spells it `betaKcomm`) must not silently leave the damping out.
#[test]
fn damping_keys_are_camel_case_and_unknown_keys_are_rejected() {
    for ndm in [2, 3] {
        let base = sdof(ndm, damping(0.1, 0.0));
        let parsed = with_damping_json(&base, |d| {
            d["betaKComm"] = 0.01.into();
            d["betaKInit"] = 0.0.into();
        })
        .expect("camelCase keys parse");
        let StageSpec::Transient { damping, .. } = &parsed.sequence.stages[0] else {
            panic!("transient stage")
        };
        assert_eq!(
            (damping.beta_k_comm, damping.beta_k_init),
            (Some(0.01), Some(0.0))
        );

        for key in ["betaKcomm", "betaKinit", "betaKComitted"] {
            assert!(
                with_damping_json(&base, |d| d[key] = 0.01.into()).is_err(),
                "{ndm}D: unknown damping key {key} should be rejected"
            );
        }
        let anchors = |extra: Option<(&str, serde_json::Value)>| {
            with_damping_json(&base, |d| {
                let mut a = serde_json::json!({ "mode1": 1, "mode2": 1, "ratio": 0.05 });
                if let Some((k, v)) = extra {
                    a[k] = v;
                }
                d["modalAnchors"] = a;
            })
        };
        assert!(anchors(None).is_ok());
        assert!(anchors(Some(("stiffness", "committed".into()))).is_ok());
        assert!(anchors(Some(("stiffness", "initial".into()))).is_err());
        assert!(anchors(Some(("betaKComm", 0.01.into()))).is_err());
    }
}

/// `modalAnchors.stiffness: "committed"` puts the anchored beta on the committed tangent: same response as
/// writing the anchored coefficients out as `alphaM` and `betaKComm`. With `omega = 10` and both anchors on
/// mode 1 at 5%, those are `alphaM = 0.5`, `betaKComm = 0.005`.
#[test]
fn committed_modal_anchors_match_explicit_coefficients() {
    use carapace_input::input_v1::sequence::{DampingStiffnessSpec, ModalDampingAnchors};
    for ndm in [2, 3] {
        let explicit = run(sdof(
            ndm,
            DampingSpec {
                beta_k_comm: Some(0.005),
                ..damping(0.5, 0.0)
            },
        ));
        let anchored = run(sdof(
            ndm,
            DampingSpec {
                modal_anchors: Some(ModalDampingAnchors {
                    mode1: 1,
                    mode2: 1,
                    ratio: 0.05,
                    stiffness: Some(DampingStiffnessSpec::Committed),
                }),
                ..damping(0.0, 0.0)
            },
        ));
        assert!(
            (anchored - explicit).abs() < 1e-12,
            "{ndm}D: anchored {anchored} vs explicit {explicit}"
        );
    }
}
