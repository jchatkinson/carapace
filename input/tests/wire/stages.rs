//! Analysis stages through the wire format: configurable algorithms, transient and pushover stages,
//! `record_initial`, and `reset_stage`.

use crate::common::{empty_input, last_sample};
use carapace_input::input_v1::decode;
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, ConvergenceSpec, InitialAccelerationSpec, IntegratorSpec, RecorderSpec,
    SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;

/// Algorithms use tagged objects; Newton settings default to the current tangent.
#[test]
fn algorithm_wire_format_uses_tagged_objects() {
    use carapace_input::input_v1::sequence::TangentStrategySpec;
    use serde_json::{from_value, json, to_value};

    assert_eq!(
        to_value(AlgorithmSpec::Linear).unwrap(),
        json!({ "kind": "linear" })
    );
    assert_eq!(
        from_value::<AlgorithmSpec>(json!({ "kind": "newton" })).unwrap(),
        AlgorithmSpec::Newton {
            tangent: TangentStrategySpec::Current,
            line_search: None
        }
    );
    for value in [
        json!("linear"),
        json!("newtonRaphson"),
        json!({ "kind": "unknown" }),
    ] {
        assert!(from_value::<AlgorithmSpec>(value).is_err());
    }
}

/// A transient stage that omits `algorithm` gets Newton (OpenSees' default) and, without
/// `initialAcceleration`, continues from the committed accelerations; both keys round-trip.
#[test]
fn transient_stage_defaults_to_newton_and_committed_initial_acceleration() {
    use carapace_input::input_v1::sequence::TangentStrategySpec;
    use serde_json::{from_value, json, to_value};

    let stage = json!({
        "kind": "transient", "id": "eq", "steps": 1, "dt": 0.01,
        "damping": { "alphaM": 0.0, "betaK": 0.0 }, "groundMotions": []
    });
    let StageSpec::Transient {
        algorithm,
        initial_acceleration,
        ..
    } = from_value::<StageSpec>(stage.clone()).unwrap()
    else {
        panic!("not a transient stage");
    };
    assert_eq!(
        algorithm,
        AlgorithmSpec::Newton {
            tangent: TangentStrategySpec::Current,
            line_search: None
        }
    );
    assert_eq!(initial_acceleration, InitialAccelerationSpec::Committed);

    let mut explicit = stage;
    explicit["initialAcceleration"] = json!("equilibrium");
    let parsed = from_value::<StageSpec>(explicit).unwrap();
    assert_eq!(
        to_value(&parsed).unwrap()["initialAcceleration"],
        json!("equilibrium")
    );
    let mut bad = to_value(&parsed).unwrap();
    bad["initialAcceleration"] = json!("zero");
    assert!(from_value::<StageSpec>(bad).is_err());
}

/// Nonlinear equilibrium must be the same across each configurable solver.
#[test]
fn configurable_algorithms_solve_static_and_transient_yielding() {
    use carapace_input::input_v1::sequence::{DampingSpec, LineSearchSpec, TangentStrategySpec};
    let mut algorithms = Vec::new();
    for tangent in [
        TangentStrategySpec::Current,
        TangentStrategySpec::ReuseAtStepStart,
        TangentStrategySpec::Initial,
    ] {
        for line_search in [
            None,
            Some(LineSearchSpec::Bisection {
                tol: 1e-10,
                max_iter: 30,
                max_eta: 16.0,
            }),
            Some(LineSearchSpec::RegulaFalsi {
                tol: 1e-10,
                max_iter: 30,
                max_eta: 16.0,
            }),
        ] {
            algorithms.push(AlgorithmSpec::Newton {
                tangent,
                line_search,
            });
        }
        algorithms.push(AlgorithmSpec::KrylovNewton {
            tangent,
            max_dimension: 3,
        });
    }
    for algorithm in algorithms {
        for transient in [false, true] {
            let mut input = empty_input(2);
            input.nodes = NodeTable {
                coords: vec![0.0, 0.0, 0.0, 0.0],
                fixed: vec![0b111, 0b110],
                mass_node_index: vec![1],
                mass: vec![1.0, 0.0, 0.0],
            };
            input.materials = vec![
                MaterialSpec::Elastic { e: 50.0 },
                MaterialSpec::ElasticPp {
                    e: 100.0,
                    eyp: 0.01,
                },
            ];
            input.zero_lengths = ZeroLengthTable {
                node_i: vec![0, 0],
                node_j: vec![1, 1],
                materials: vec![(0, 0, 0), (1, 0, 1)],
                friction: vec![],
                orient: vec![],
            };
            input.load_patterns = LoadPatternTable {
                series: vec![if transient {
                    TimeSeriesSpec::Linear { slope: 10.0 }
                } else {
                    TimeSeriesSpec::Constant
                }],
                scale_factor: vec![1.0],
            };
            input.nodal_loads = NodalLoadTable {
                pattern: vec![0],
                node: vec![1],
                dof: vec![0],
                value: vec![if transient { 1000.0 } else { 5.0 }],
                stage: vec![0],
            };
            let convergence = Some(ConvergenceSpec::NormUnbalance {
                tol: if transient { 1e-6 } else { 1e-9 },
                max_iter: 120,
            });
            input.sequence = SequenceSpec {
                stages: vec![if transient {
                    StageSpec::Transient {
                        initial_acceleration: InitialAccelerationSpec::default(),
                        recovery: None,
                        id: "yield".into(),
                        steps: 1,
                        dt: 0.1,
                        damping: DampingSpec {
                            alpha_m: 0.0,
                            beta_k: 0.0,
                            beta_k_init: None,
                            beta_k_comm: None,
                            modal_anchors: None,
                        },
                        ground_motions: vec![],
                        algorithm,
                        convergence,
                    }
                } else {
                    StageSpec::Static {
                        id: "yield".into(),
                        steps: 1,
                        integrator: IntegratorSpec::LoadControl { increment: 1.0 },
                        algorithm,
                        convergence,
                        hold_patterns_after: vec![],
                    }
                }],
                recorders: vec![RecorderSpec::NodeDisp { node: 1, dof: 0 }],
            };
            let outcome = decode(input).unwrap().advance(1);
            assert!(
                outcome.done && outcome.error.is_none(),
                "{algorithm:?}, transient={transient}: {outcome:?}"
            );
            // A ramp starts at zero force; first Newmark effective inertia = 4*m/dt² = 400.
            let expected = if transient {
                (1000.0 - 1.0) / (400.0 + 50.0)
            } else {
                (5.0 - 1.0) / 50.0
            };
            assert!(
                (last_sample(&outcome, 0).unwrap().1 - expected).abs() < 1e-8,
                "{algorithm:?}, transient={transient}: {outcome:?}, expected={expected}"
            );
        }
    }
}

/// Rayleigh-damped step response of an SDOF spring-mass (a constant load suddenly applied from
/// rest), decoded from a `Transient` stage: matches the closed-form damped step-response
/// displacement after a known number of Newmark steps.
#[test]
fn decodes_a_transient_stage_and_matches_the_damped_step_response_closed_form() {
    let (mass, k, dt, steps) = (1.0_f64, 100.0, 0.001, 500);
    let alpha_m = 0.2; // Rayleigh mass-proportional damping coefficient
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 1.0, 0.0],
        fixed: vec![0b111, 0b110],
        mass_node_index: vec![1],
        mass: vec![mass, 0.0, 0.0],
    };
    input.materials = vec![MaterialSpec::Elastic { e: k }];
    input.zero_lengths = ZeroLengthTable {
        node_i: vec![0],
        node_j: vec![1],
        materials: vec![(0, 0, 0)],
        friction: vec![],
        orient: vec![],
    };
    // The wire format has no initial-displacement field yet, so this
    // exercises the Newmark integration a different (still closed-form)
    // way: a `Constant` reference load, already active when the transient
    // stage starts, is a suddenly-applied constant force from rest — the
    // classic damped step response, converging to static equilibrium
    // `u_static = force/k` with decaying oscillation, rather than free
    // vibration decaying to zero from a nonzero initial offset.
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Constant],
        scale_factor: vec![1.0],
    };
    let applied_force = 10.0;
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![1],
        dof: vec![0],
        value: vec![applied_force],
        stage: vec![0],
    };
    input.sequence = SequenceSpec {
        stages: vec![StageSpec::Transient {
            // The load is suddenly applied at t = 0 from rest, so the
            // closed form needs a0 = F/m (equilibrium), not the committed
            // a = 0 that an OpenSees-style continuation would carry over.
            initial_acceleration: InitialAccelerationSpec::Equilibrium,
            recovery: None,
            id: "dynamic".to_string(),
            steps,
            dt,
            damping: carapace_input::input_v1::sequence::DampingSpec {
                alpha_m,
                beta_k: 0.0,
                beta_k_init: None,
                beta_k_comm: None,
                modal_anchors: None,
            },
            ground_motions: vec![],
            algorithm: AlgorithmSpec::Linear,
            convergence: None,
        }],
        recorders: vec![RecorderSpec::NodeDisp { node: 1, dof: 0 }],
    };

    let mut session = decode(input).expect("well-formed transient input should decode");
    let outcome = session.advance(steps);
    assert!(
        outcome.done && outcome.error.is_none(),
        "unexpected outcome: {outcome:?}"
    );

    // Closed-form damped step response from rest (Chopra, "Dynamics of
    // Structures"): u(t) = u_static * (1 - e^{-zeta*omega*t} * (cos(omega_d
    // t) + (zeta*omega/omega_d) * sin(omega_d t))), damping ratio
    // `zeta = alpha_m/(2*omega)` (mass-proportional-only Rayleigh damping).
    let omega = (k / mass).sqrt();
    let zeta = alpha_m / (2.0 * omega);
    let omega_d = omega * (1.0 - zeta * zeta).sqrt();
    let u_static = applied_force / k;
    let t = dt * steps as f64;
    let expected = u_static
        * (1.0
            - (-zeta * omega * t).exp()
                * ((omega_d * t).cos() + (zeta * omega / omega_d) * (omega_d * t).sin()));

    // Newmark discretization error, not exact — same tolerance
    // core/tests/dynamics/free_vibration.rs's own closed-form comparison uses.
    let (_, got) = last_sample(&outcome, 0).expect("one recorded sample");
    assert!(
        (got - expected).abs() < 1e-4,
        "expected {expected}, got {got}"
    );
}

#[test]
fn modal_damping_anchors_resolve_at_transient_entry() {
    use carapace_input::input_v1::sequence::{DampingSpec, ModalDampingAnchors};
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
            initial_acceleration: InitialAccelerationSpec::default(),
            recovery: None,
            id: "dynamic".into(),
            steps: 100,
            dt: 0.01,
            // omega=10; at 5% damping with equal anchors alpha=0.5, beta=0.005.
            damping: DampingSpec {
                alpha_m: 0.5,
                beta_k: 0.005,
                beta_k_init: None,
                beta_k_comm: None,
                modal_anchors: None,
            },
            ground_motions: vec![],
            algorithm: AlgorithmSpec::Linear,
            convergence: None,
        }],
        recorders: vec![RecorderSpec::NodeDisp { node: 1, dof: 0 }],
    };
    let expected = decode(input.clone()).unwrap().advance(100);
    if let StageSpec::Transient { damping, .. } = &mut input.sequence.stages[0] {
        *damping = DampingSpec {
            alpha_m: 0.0,
            beta_k: 0.0,
            beta_k_init: None,
            beta_k_comm: None,
            modal_anchors: Some(ModalDampingAnchors {
                mode1: 1,
                mode2: 1,
                ratio: 0.05,
                stiffness: None,
            }),
        };
    }
    let got = decode(input.clone()).unwrap().advance(100);
    assert!(got.done && got.error.is_none(), "{got:?}");
    assert!((last_sample(&got, 0).unwrap().1 - last_sample(&expected, 0).unwrap().1).abs() < 1e-12);
    if let StageSpec::Transient { damping, .. } = &mut input.sequence.stages[0] {
        damping.modal_anchors.as_mut().unwrap().mode2 = 2;
    }
    assert!(decode(input.clone()).unwrap().advance(100).error.is_some());
    if let StageSpec::Transient { damping, .. } = &mut input.sequence.stages[0] {
        damping.modal_anchors.as_mut().unwrap().mode2 = 0;
    }
    assert!(decode(input).is_err());
}

/// The first required case: a 2D fiber-section
/// cantilever runs gravity (`LoadControl`), freezes it, then a
/// displacement-controlled lateral pushover — built the same way
/// `core/tests/elements/force_beam.rs` builds and checks a
/// `ForceBeamColumn` cantilever, but assembled entirely from decoded wire
/// tables. Elastic-range and post-yield behavior must agree with that
/// native acceptance test, and gravity's frozen axial displacement must
/// survive the pushover stage untouched (`core/tests/analysis/load_patterns.rs`'s
/// same check, here across a decoded multi-stage `AnalysisSequence`).
#[test]
fn gravity_then_pushover_matches_native_force_beam_column_behavior() {
    let (e, length) = (30000.0_f64, 100.0);
    let area = 0.25;
    let ys = [20.0_f64, 15.0, 10.0, 5.0];
    let iz = area * ys.iter().map(|y| y * y * 2.0).sum::<f64>();
    let eyp = 0.001;
    let fy = e * eyp;
    let my = fy * iz / ys[0];
    let p_yield = my / length;

    // Fiber section: 8 fibers (±20, ±15, ±10, ±5), ElasticPP.
    let mut fiber_y = Vec::new();
    let mut fiber_area = Vec::new();
    let mut fiber_material = Vec::new();
    for y in ys.iter().flat_map(|&y| [y, -y]) {
        fiber_y.push(y);
        fiber_area.push(area);
        fiber_material.push(0u32); // single shared ElasticPP material entry
    }

    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, length, 0.0],
        fixed: vec![0b111, 0b000],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![MaterialSpec::ElasticPp { e, eyp }];
    input.fibers = FiberTable {
        section_offsets: vec![0, fiber_y.len() as u32],
        z: vec![],
        y: fiber_y,
        area: fiber_area,
        material: fiber_material,
    };
    input.force_beam_columns_2d = FiberBeamColumn2dTable {
        node_i: vec![0],
        node_j: vec![1],
        fiber_section: vec![0],
        integration: vec![IntegrationSpec::Lobatto { points: 3 }],
        corotational: vec![false],
        density: vec![0.0],
        ..Default::default()
    };
    // Pattern 0: gravity (axial, dof 0), registered on stage 0. Pattern 1:
    // lateral reference load (transverse, dof 1), registered only on stage
    // 1 — *not* upfront, since stage 0's `LoadControl` shares one
    // pseudo-time across every unfrozen pattern, so an already-registered
    // pattern 1 would ramp during gravity too (the same reason
    // core/tests/elements/force_beam.rs's native two-phase test adds its
    // lateral load only between phases). `DisplacementControl` needs this
    // reference load's nonzero sensitivity on the controlled dof, same as
    // core/tests/analysis/newton.rs.
    input.load_patterns = LoadPatternTable {
        series: vec![
            TimeSeriesSpec::Linear { slope: 1.0 },
            TimeSeriesSpec::Linear { slope: 1.0 },
        ],
        scale_factor: vec![1.0, 1.0],
    };
    // Small relative to this section's axial yield capacity (area_total *
    // fy = 2.0 * 30.0 = 60.0) and, more importantly, small enough that the
    // uniform axial strain it adds doesn't push the elastic-range pushover
    // check's outer fiber (already at half its yield curvature by design,
    // mirroring core/tests/elements/force_beam.rs) past `eyp`.
    let gravity_axial = -10.0;
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0, 1],
        node: vec![1, 1],
        dof: vec![0, 1],
        value: vec![gravity_axial, -1.0],
        stage: vec![0, 1],
    };
    input.sequence = SequenceSpec {
        stages: vec![
            StageSpec::Static {
                id: "gravity".to_string(),
                steps: 2,
                integrator: IntegratorSpec::LoadControl { increment: 0.5 },
                algorithm: AlgorithmSpec::Newton {
                    tangent: Default::default(),
                    line_search: None,
                },
                convergence: Some(ConvergenceSpec::NormUnbalance {
                    tol: 1e-10,
                    max_iter: 30,
                }),
                hold_patterns_after: vec![0],
            },
            StageSpec::Static {
                id: "pushover".to_string(),
                steps: 3,
                integrator: IntegratorSpec::DisplacementControl {
                    node: 1,
                    dof: 1,
                    increment: -0.5 * p_yield * length.powi(3) / (3.0 * e * iz),
                },
                algorithm: AlgorithmSpec::Newton {
                    tangent: Default::default(),
                    line_search: None,
                },
                convergence: Some(ConvergenceSpec::NormUnbalance {
                    tol: 1e-10,
                    max_iter: 30,
                }),
                hold_patterns_after: vec![],
            },
        ],
        recorders: vec![
            RecorderSpec::NodeDisp { node: 1, dof: 0 },
            RecorderSpec::NodeDisp { node: 1, dof: 1 },
        ],
    };

    let mut session = decode(input).expect("well-formed planar input should decode");

    // Drain the gravity stage first so we can read its frozen axial value.
    let mut outcome = session.advance(2);
    assert!(
        outcome.stage_complete && outcome.error.is_none(),
        "gravity stage should complete cleanly: {outcome:?}"
    );
    let axial_after_gravity = last_sample(&outcome, 0).unwrap().1;
    assert!(
        axial_after_gravity.abs() > 1e-9,
        "gravity should produce nonzero axial displacement"
    );
    // Gravity took both budgeted steps in this one advance() call, so recorder 0's batch should
    // cover samples [0, 2) of stage 0 — the "exact sample/time/value ordering across multiple
    // advance() calls and stage transitions" this bounded-batch slice needs to prove.
    let gravity_batch = outcome
        .recorder_samples
        .batches()
        .into_iter()
        .find(|batch| batch.recorder_index == 0)
        .expect("recorder 0 batch");
    assert_eq!(gravity_batch.first_sample, 0);
    assert_eq!(gravity_batch.stage_index, 0);
    assert_eq!(gravity_batch.samples.len(), 2);

    // First pushover step stays within the elastic range: must match the
    // closed-form cantilever deflection exactly, same as m8's elastic
    // check. The section's fiber layout is symmetric and still uniformly
    // elastic at this point, so — same reasoning as
    // core/tests/analysis/load_patterns.rs's frozen-pattern check, here for a
    // fiber section rather than `ElasticBeamColumn` — gravity's frozen
    // axial displacement must also still be completely untouched.
    outcome = session.advance(1);
    assert!(
        outcome.error.is_none(),
        "elastic-range pushover step should converge: {outcome:?}"
    );
    let (_, transverse_1) = last_sample(&outcome, 1).unwrap();
    let (_, axial_1) = last_sample(&outcome, 0).unwrap();
    let expected_elastic = -0.5 * p_yield * length.powi(3) / (3.0 * e * iz);
    assert!(
        (transverse_1 - expected_elastic).abs() < 1e-9,
        "expected {expected_elastic}, got {transverse_1}"
    );
    assert!(
        (axial_1 - axial_after_gravity).abs() < 1e-9,
        "frozen gravity pattern's axial contribution must be unchanged while the section is still elastic: {axial_after_gravity} vs {axial_1}"
    );
    // This call crossed into the pushover stage: its one sample continues the running count
    // from gravity's two (first_sample == 2), tagged with the new stage index.
    let pushover_batch = outcome
        .recorder_samples
        .batches()
        .into_iter()
        .find(|batch| batch.recorder_index == 1)
        .expect("recorder 1 batch");
    assert_eq!(pushover_batch.first_sample, 2);
    assert_eq!(pushover_batch.stage_index, 1);
    assert_eq!(pushover_batch.samples.len(), 1);

    // Remaining two steps push well past yield (cumulative target 1.5x the
    // elastic-range increment, past the outer fibers' `eyp`). Checking the
    // controlled dof's own displacement here would be circular —
    // `DisplacementControl` drives it to exactly the requested cumulative
    // increment regardless of material state, converged or not. Instead
    // check the *force* (`load_factor`, since the reference lateral load is
    // a unit load) needed to reach that displacement: a softened section
    // needs measurably less force than pure elastic stiffness would predict
    // for the same displacement, the load-controlled equivalent of m8's
    // "softer than elastic" check.
    //
    // Axial/bending decoupling itself does *not* survive into the
    // post-yield region here (unlike `analysis/load_patterns.rs`'s `ElasticBeamColumn`
    // case): once the fiber layout's yielding is asymmetric, the section's
    // *tangent* couples axial and bending even though its geometry is
    // symmetric — a real property of fiber sections, not a decode bug — so
    // this test doesn't assert axial invariance past this point.
    outcome = session.advance(10);
    assert!(
        outcome.done && outcome.error.is_none(),
        "pushover stage should finish cleanly: {outcome:?}"
    );

    let (_, transverse_final) = last_sample(&outcome, 1).unwrap();
    let elastic_force_for_final_displacement =
        transverse_final.abs() * 3.0 * e * iz / length.powi(3);
    assert!(
        outcome.load_factor.abs() < elastic_force_for_final_displacement * 0.99,
        "softened section should need measurably less force than elastic stiffness predicts: needed {}, elastic would need {elastic_force_for_final_displacement}",
        outcome.load_factor.abs()
    );
}

/// A bar loaded in two static stages that both ramp pattern 0 (load stage `0`), optionally with a
/// `Reset` between them. `hold` freezes the pattern after the first stage.
fn two_stage_bar(
    record_initial: bool,
    between: Option<StageSpec>,
    hold: bool,
) -> carapace_input::input_v1::Session {
    let static_stage = |id: &str, hold: bool| StageSpec::Static {
        id: id.to_string(),
        steps: 2,
        integrator: IntegratorSpec::LoadControl { increment: 0.5 },
        algorithm: AlgorithmSpec::Linear,
        convergence: Some(ConvergenceSpec::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        }),
        hold_patterns_after: if hold { vec![0] } else { vec![] },
    };
    let mut input = empty_input(2);
    input.header.record_initial = record_initial;
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 100.0, 0.0],
        fixed: vec![0b111, 0b110],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.materials = vec![MaterialSpec::Elastic { e: 30000.0 }];
    input.trusses = TrussTable {
        node_i: vec![0],
        node_j: vec![1],
        area: vec![2.0],
        material: vec![0],
        density: vec![0.0],
    };
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![1],
        dof: vec![0],
        value: vec![60.0],
        stage: vec![0],
    };
    let mut stages = vec![static_stage("first", hold)];
    stages.extend(between);
    stages.push(static_stage("second", false));
    input.sequence = SequenceSpec {
        stages,
        recorders: vec![RecorderSpec::NodeDisp { node: 1, dof: 0 }],
    };
    decode(input).expect("well-formed input should decode")
}

/// Every sample of recorder 0, as `(stage_index, pseudo_time, value)`, running a session to the end.
fn all_samples(session: &mut carapace_input::input_v1::Session) -> Vec<(usize, f64, f64)> {
    let mut out = Vec::new();
    loop {
        let outcome = session.advance(8);
        assert!(outcome.error.is_none(), "{outcome:?}");
        for batch in outcome
            .recorder_samples
            .batches()
            .into_iter()
            .filter(|b| b.recorder_index == 0)
        {
            out.extend(
                batch
                    .samples
                    .iter()
                    .map(|&(t, v)| (batch.stage_index, t, v)),
            );
        }
        if outcome.done {
            return out;
        }
    }
}

/// `header.recordInitial` adds each static stage's initial conditions as its first sample: load
/// factor 0 and the state the stage inherits (zero for the first, the first stage's end for the
/// second). Without it a stage's samples are only its steps.
#[test]
fn record_initial_adds_a_step_zero_sample_per_stage() {
    let without = all_samples(&mut two_stage_bar(false, None, true));
    assert_eq!(without.len(), 4);

    let samples = all_samples(&mut two_stage_bar(true, None, true));
    assert_eq!(samples.len(), 6);
    let stage = |i: usize| samples.iter().filter(|s| s.0 == i).collect::<Vec<_>>();
    let (first, second) = (stage(0), stage(1));
    assert_eq!((first.len(), second.len()), (3, 3));
    assert_eq!((first[0].1, first[0].2), (0.0, 0.0));
    let end_of_first = first[2].2;
    assert!((end_of_first - 60.0 * 100.0 / (2.0 * 30000.0)).abs() < 1e-9);
    assert_eq!(second[0].1, 0.0);
    assert!(
        (second[0].2 - end_of_first).abs() < 1e-12,
        "stage 2 starts where stage 1 ended"
    );
}

/// A `Reset` stage reverts displacements to the as-built state (a later stage starts from zero, not
/// from where the previous one ended). Like OpenSees' `reset`, a pattern frozen by `holdPatternsAfter`
/// stays frozen at its final factor: the next stage applies it in full from its first step.
#[test]
fn reset_stage_reverts_the_state_but_keeps_held_patterns_applied() {
    let reset = Some(StageSpec::Reset {
        id: "reset".to_string(),
    });
    let samples = all_samples(&mut two_stage_bar(true, reset, true));
    // Reset records nothing: stage indices are first = 0, second = 2.
    let second: Vec<_> = samples.iter().filter(|s| s.0 == 2).collect();
    assert_eq!(second.len(), 3);
    assert_eq!(
        second[0].2, 0.0,
        "second stage starts from the as-built state"
    );
    let end_of_first = samples.iter().rfind(|s| s.0 == 0).unwrap().2;
    assert!(
        (second[1].2 - end_of_first).abs() < 1e-12,
        "the held load is applied in full at once"
    );
    assert!((second[2].2 - end_of_first).abs() < 1e-12);
}

/// Without a hold, the same pattern ramps again from zero after a `Reset`.
#[test]
fn reset_stage_lets_an_unheld_pattern_ramp_again() {
    let reset = Some(StageSpec::Reset {
        id: "reset".to_string(),
    });
    let samples = all_samples(&mut two_stage_bar(true, reset, false));
    let second: Vec<_> = samples.iter().filter(|s| s.0 == 2).collect();
    let end_of_first = samples.iter().rfind(|s| s.0 == 0).unwrap().2;
    assert_eq!(second[0].2, 0.0);
    assert!(
        (second[1].2 - end_of_first / 2.0).abs() < 1e-12,
        "half the load at the first of two steps"
    );
    assert!((second[2].2 - end_of_first).abs() < 1e-12);
}

/// Without a hold or a reset, a later static stage continues the pseudo-time (load factor) the
/// earlier one reached, as OpenSees' domain time carries over between `analyze` calls until
/// `loadConst -time 0`: the second stage ramps the same pattern from 1.0 to 2.0, doubling the load.
#[test]
fn an_unheld_pattern_continues_its_load_factor_in_the_next_static_stage() {
    let samples = all_samples(&mut two_stage_bar(true, None, false));
    let end_of_first = samples.iter().rfind(|s| s.0 == 0).unwrap().2;
    let second: Vec<_> = samples.iter().filter(|s| s.0 == 1).collect();
    assert_eq!(second.len(), 3);
    assert_eq!(
        (second[0].1, second[0].2),
        (1.0, end_of_first),
        "starts where the first stage ended"
    );
    assert!((second[1].1 - 1.5).abs() < 1e-12 && (second[1].2 - 1.5 * end_of_first).abs() < 1e-12);
    assert!((second[2].1 - 2.0).abs() < 1e-12 && (second[2].2 - 2.0 * end_of_first).abs() < 1e-12);
}

/// Malformed accelerograms are decode errors, never interpolation panics: an empty path, repeated
/// times, mismatched lengths and a non-finite factor are each `InvalidAnalysisOption` on the
/// `timeSeries` path, while a well-formed bounded path on the same input decodes.
#[test]
fn rejects_invalid_bounded_paths_before_constructing_the_domain() {
    use carapace_input::input_v1::DecodeError;
    let with_path = |times: Vec<f64>, factors: Vec<f64>| {
        let mut input = empty_input(2);
        input.load_patterns = LoadPatternTable {
            series: vec![TimeSeriesSpec::BoundedPath {
                times,
                factors,
                use_last: false,
            }],
            scale_factor: vec![1.0],
        };
        input
    };
    assert!(
        decode(with_path(vec![0.0, 1.0], vec![1.0, 2.0])).is_ok(),
        "a valid bounded path decodes"
    );
    for (times, factors) in [
        (vec![], vec![]),
        (vec![0.0, 0.0], vec![1.0, 2.0]),
        (vec![0.0, 1.0], vec![1.0]),
        (vec![0.0, 1.0], vec![1.0, f64::NAN]),
    ] {
        let label = format!("{times:?} / {factors:?}");
        assert_eq!(
            decode(with_path(times, factors)).err(),
            Some(DecodeError::InvalidAnalysisOption {
                stage: "timeSeries".into(),
                field: "path",
            }),
            "{label}"
        );
    }
}

/// `Session::run` drives a model to completion in small slices and merges the batches into the same
/// samples a hand-rolled `advance` loop collects, honors the cancellation flag, and reports a progress
/// callback per slice.
#[test]
fn run_to_completion_matches_a_manual_advance_loop() {
    use carapace_input::input_v1::RunOptions;
    use std::sync::atomic::AtomicBool;

    let manual = all_samples(&mut two_stage_bar(false, None, false));
    let mut session = two_stage_bar(false, None, false);
    let mut slices = 0;
    let report = session.run(
        &RunOptions {
            step_budget: 1,
            cancel: None,
        },
        |_| slices += 1,
    );
    assert!(report.completed && !report.cancelled && report.error.is_none());
    assert_eq!(report.total_steps, 4);
    assert!(slices >= 4);
    let merged: Vec<_> = report
        .recorders
        .iter()
        .filter(|s| s.recorder_index == 0)
        .flat_map(|s| s.samples.iter().map(|&(t, v)| (s.stage_index, t, v)))
        .collect();
    assert_eq!(merged, manual);

    let cancel = AtomicBool::new(true);
    let report = two_stage_bar(false, None, false).run(
        &RunOptions {
            step_budget: 1,
            cancel: Some(&cancel),
        },
        |_| {},
    );
    assert!(report.cancelled && !report.completed && report.total_steps == 0);
}

/// Every model under `examples/models` decodes and runs to completion (the `*.spec.json` building specs and
/// `*.sequence.json` analysis sequences next to them are inputs of `carapace expand`, not models).
#[test]
fn bundled_example_models_run() {
    use carapace_input::input_v1::{CarapaceInputV1, RunOptions};
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../examples/models");
    let mut count = 0;
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if !name.ends_with(".json")
            || name.ends_with(".spec.json")
            || name.ends_with(".sequence.json")
        {
            continue;
        }
        let input: CarapaceInputV1 =
            serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let mut session = decode(input).unwrap_or_else(|e| panic!("{path:?}: {e:?}"));
        let report = session.run(&RunOptions::default(), |_| {});
        assert!(report.completed, "{path:?}: {:?}", report.error);
        count += 1;
    }
    assert!(count > 0);
}

/// `run_many` returns each model's own result, in input order, equal to running them one by one.
#[cfg(feature = "parallel")]
#[test]
fn run_many_matches_sequential_runs_in_order() {
    use carapace_input::input_v1::{run_many, CarapaceInputV1, RunOptions};
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../examples/models/portal_frame_2d.json"
    ))
    .unwrap();
    let base: CarapaceInputV1 = serde_json::from_str(&text).unwrap();
    let inputs: Vec<_> = (1..=8)
        .map(|k| {
            let mut input = base.clone();
            input.nodal_loads.value[0] *= k as f64;
            input
        })
        .collect();
    let sequential: Vec<_> = inputs
        .iter()
        .map(|i| {
            decode(i.clone())
                .unwrap()
                .run(&RunOptions::default(), |_| {})
        })
        .collect();
    let parallel = run_many(inputs, 4, &RunOptions::default());
    for (a, b) in sequential.iter().zip(parallel) {
        assert_eq!(a, &b.unwrap());
    }
}

/// The initial row of the stage after a `Reset` is the reset state: nothing acts yet, so a held
/// element load's fixed-end forces do not show at zero displacement; it applies from the first step,
/// and the stage ends where the first one did. A 2D cantilever under a held uniform load; exact.
#[test]
fn the_initial_row_after_a_reset_has_no_held_element_load_forces() {
    let mut input = empty_input(2);
    input.header.record_initial = true;
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 100.0, 0.0],
        fixed: vec![0b111, 0b000],
        mass_node_index: vec![],
        mass: vec![],
    };
    input.elastic_beam_columns_2d = ElasticBeamColumn2dTable {
        node_i: vec![0],
        node_j: vec![1],
        e: vec![30_000.0],
        a: vec![10.0],
        iz: vec![1000.0],
        transform: vec![TransformSpec::Linear],
        density: vec![0.0],
        ..Default::default()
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
            wy: -1.0,
            wz: None,
        }],
        stage: vec![0],
    };
    let stage = |id: &str| StageSpec::Static {
        id: id.to_string(),
        steps: 2,
        integrator: IntegratorSpec::LoadControl { increment: 0.5 },
        algorithm: AlgorithmSpec::Linear,
        convergence: Some(ConvergenceSpec::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        }),
        hold_patterns_after: vec![0],
    };
    let force = |component| RecorderSpec::ElementForce {
        element_kind: ElementKind::ElasticBeamColumn2d,
        element_index: 0,
        component,
    };
    input.sequence = SequenceSpec {
        stages: vec![
            stage("first"),
            StageSpec::Reset {
                id: "reset".to_string(),
            },
            stage("second"),
        ],
        recorders: (0..6)
            .map(force)
            .chain([RecorderSpec::NodeDisp { node: 1, dof: 1 }])
            .collect(),
    };
    let mut session = decode(input).expect("well-formed input should decode");
    let mut samples: Vec<Vec<(usize, f64)>> = vec![Vec::new(); 7];
    loop {
        let outcome = session.advance(8);
        assert!(outcome.error.is_none(), "{outcome:?}");
        for batch in &outcome.recorder_samples.batches() {
            samples[batch.recorder_index]
                .extend(batch.samples.iter().map(|&(_, v)| (batch.stage_index, v)));
        }
        if outcome.done {
            break;
        }
    }
    for (recorder, rows) in samples.iter().enumerate() {
        let first: Vec<f64> = rows.iter().filter(|r| r.0 == 0).map(|r| r.1).collect();
        let second: Vec<f64> = rows.iter().filter(|r| r.0 == 2).map(|r| r.1).collect();
        assert_eq!((first.len(), second.len()), (3, 3), "recorder {recorder}");
        assert_eq!(
            first[0], 0.0,
            "recorder {recorder}: first stage starts unloaded"
        );
        assert_eq!(
            second[0], 0.0,
            "recorder {recorder}: second stage starts at the reset state"
        );
        assert!(
            (second[1] - first[2]).abs() < 1e-9,
            "recorder {recorder}: held load in full at once"
        );
        assert!((second[2] - first[2]).abs() < 1e-9, "recorder {recorder}");
    }
    // The fixed end's shear is the whole load, wL = 100.
    assert!((samples[1][2].1.abs() - 100.0).abs() < 1e-9);
}
