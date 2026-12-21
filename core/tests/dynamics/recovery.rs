use carapace_core::analysis::{
    Algorithm, AnalysisError, ConvergenceTest, Diagnostics, DiagnosticsLevel, RayleighDamping,
    Recovery, TangentStrategy, TransientAnalysis,
};
use carapace_core::model::{Domain, Element, Material, Node, NodeId, ZeroLength};

const NEWTON: Algorithm = Algorithm::Newton {
    tangent: TangentStrategy::Current,
    line_search: None,
};

fn bits(analysis: &TransientAnalysis, node: NodeId) -> [u64; 3] {
    let n = analysis.domain().node(node);
    [n.displacement[0], n.velocity[0], n.acceleration[0]].map(f64::to_bits)
}

/// An `ElasticPP` SDOF under a growing load, with Newton capped at one iteration: every step that loads
/// the spring plastically needs two (`transient_corrector.rs`'s rollback test), so without recovery the
/// run fails there. With a fallback of the same Newton allowed 50 iterations, those steps are retried
/// whole, and the run is bit for bit the one that used 50 iterations throughout (the one-iteration
/// steps that pass are the same solve).
#[test]
fn a_fallback_algorithm_takes_a_failed_step_whole() {
    let build = |max_iter| {
        let mut domain = Domain::new();
        let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        let node = domain.add_node(Node::new([1.0, 0.0]).fix(1).fix(2).with_mass(0, 1.0));
        domain.add_element(Element::ZeroLength(
            ZeroLength::new(ground, node).with_material(0, Material::elastic_pp(100.0, 0.01)),
        ));
        domain.load_node(node, 0, 20.0);
        let test = ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter,
        };
        let analysis = TransientAnalysis::new(domain, RayleighDamping::new(0.1, 0.0), 0.01)
            .expect("well-posed")
            .with_algorithm(NEWTON, test);
        (analysis, node)
    };
    let recovery = Recovery {
        attempts: vec![(NEWTON, 50)],
        max_halvings: 0,
        max_failed_attempts: None,
    };
    let (mut recovered, node) = build(1);
    recovered = recovered.with_recovery(recovery);
    let (mut reference, _) = build(50);
    let (mut unrecovered, _) = build(1);
    let mut retried = 0;
    let mut failed_without = false;
    for step in 0..40 {
        let result = recovered.step().expect("recovery gets every step through");
        reference.step().expect("converges");
        failed_without |= unrecovered.step().is_err();
        if let Some(info) = result.recovery {
            retried += 1;
            assert_eq!((info.failed_attempts, info.pieces), (1, 1), "step {step}");
            assert_eq!(info.smallest_dt, 0.01);
        }
        assert_eq!(recovered.time().to_bits(), reference.time().to_bits());
        assert_eq!(
            bits(&recovered, node),
            bits(&reference, node),
            "step {step}"
        );
    }
    assert!(
        failed_without,
        "the capped run must fail somewhere without recovery"
    );
    assert!(retried > 0, "some step must have needed the fallback");
}

/// A mass on a very soft spring coasting at 1 per second, under `NormDispIncr` (tol 0.03) with one
/// iteration: a piece converges only if its displacement increment is below 0.03, so dt = 0.1 and its
/// halves (0.1, 0.05 moved) fail and quarters (0.025) pass. Each step is then taken in four committed
/// quarters, which must be bit for bit a run at dt / 4 (on the same time grid at every fourth step).
/// After two quarters the piece size tries a half again (which fails), then finishes in quarters. Later steps
/// go on from the quarters the step before ended with: they try a half at the start and after two quarters,
/// never the whole step.
#[test]
fn halving_takes_a_step_in_pieces_that_match_running_at_the_smaller_dt() {
    let build = |dt| {
        let mut domain = Domain::new();
        let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        let node = domain.add_node(
            Node::new([1.0, 0.0])
                .fix(1)
                .fix(2)
                .with_mass(0, 1.0)
                .with_initial_velocity(0, 1.0),
        );
        domain.add_element(Element::ZeroLength(
            ZeroLength::new(ground, node).with_material(0, Material::Elastic { e: 0.01 }),
        ));
        let test = ConvergenceTest::NormDispIncr {
            tol: 0.03,
            max_iter: 1,
        };
        let analysis = TransientAnalysis::new(domain, RayleighDamping::new(0.0, 0.0), dt)
            .expect("well-posed")
            .with_algorithm(NEWTON, test);
        (analysis, node)
    };
    let (mut recovered, node) = build(0.1);
    recovered = recovered.with_recovery(Recovery {
        attempts: vec![],
        max_halvings: 3,
        max_failed_attempts: None,
    });
    let (mut reference, _) = build(0.025);
    for step in 0..5 {
        let info = recovered
            .step()
            .expect("quarters converge")
            .recovery
            .expect("taken in pieces");
        assert_eq!((info.pieces, info.smallest_dt), (4, 0.025), "step {step}");
        // dt, the first half and the half tried again after two quarters; then the two halves only.
        let failed = if step == 0 { 1 + 1 + 1 } else { 1 + 1 };
        assert_eq!(info.failed_attempts, failed, "step {step}");
        for _ in 0..4 {
            reference.step().expect("quarters converge");
        }
        assert!((recovered.time() - reference.time()).abs() < 1e-12);
        assert_eq!(
            bits(&recovered, node),
            bits(&reference, node),
            "step {step}"
        );
    }
}

/// With too few halvings for any piece to converge, the step fails with `FailedToConverge` and, as no
/// piece was committed, leaves the analysis exactly where it was.
#[test]
fn recovery_that_runs_out_of_halvings_fails_and_leaves_the_state() {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let node = domain.add_node(
        Node::new([1.0, 0.0])
            .fix(1)
            .fix(2)
            .with_mass(0, 1.0)
            .with_initial_velocity(0, 1.0),
    );
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, node).with_material(0, Material::Elastic { e: 0.01 }),
    ));
    let test = ConvergenceTest::NormDispIncr {
        tol: 0.03,
        max_iter: 1,
    };
    let mut analysis = TransientAnalysis::new(domain, RayleighDamping::new(0.0, 0.0), 0.1)
        .expect("well-posed")
        .with_algorithm(NEWTON, test)
        .with_recovery(Recovery {
            attempts: vec![(NEWTON, 1)],
            max_halvings: 1,
            max_failed_attempts: None,
        });
    let before = bits(&analysis, node);
    assert_eq!(
        analysis.step().unwrap_err(),
        AnalysisError::FailedToConverge { step: 1 }
    );
    assert_eq!(analysis.time(), 0.0);
    assert_eq!(bits(&analysis, node), before);
}

/// A coasting mass as above, but where only eighths converge (tol 0.015): the step is taken in eighths,
/// bit for bit a run at dt / 8. Once pieces are converging, every second one tries twice the size again and
/// fails, so the first step spends dt, a half, a quarter and three regrowths: six failed attempts. (Restarting
/// each half at dt / 2, as an OpenSees recovery script does, would spend seven.) The next steps start in
/// eighths and spend only the four regrowths.
fn coasting(dt: f64, tol: f64) -> (TransientAnalysis, NodeId) {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let node = domain.add_node(
        Node::new([1.0, 0.0])
            .fix(1)
            .fix(2)
            .with_mass(0, 1.0)
            .with_initial_velocity(0, 1.0),
    );
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, node).with_material(0, Material::Elastic { e: 0.01 }),
    ));
    let test = ConvergenceTest::NormDispIncr { tol, max_iter: 1 };
    let analysis = TransientAnalysis::new(domain, RayleighDamping::new(0.0, 0.0), dt)
        .expect("well-posed")
        .with_algorithm(NEWTON, test);
    (analysis, node)
}

#[test]
fn pieces_go_on_at_the_size_that_worked() {
    let (recovered, node) = coasting(0.1, 0.015);
    let mut recovered = recovered.with_recovery(Recovery {
        attempts: vec![],
        max_halvings: 4,
        max_failed_attempts: None,
    });
    let (mut reference, _) = coasting(0.0125, 0.015);
    for step in 0..3 {
        let info = recovered
            .step()
            .expect("eighths converge")
            .recovery
            .expect("taken in pieces");
        let failed = if step == 0 { 6 } else { 4 };
        assert_eq!(
            (info.pieces, info.smallest_dt, info.failed_attempts),
            (8, 0.0125, failed),
            "step {step}"
        );
        for _ in 0..8 {
            reference.step().expect("eighths converge");
        }
        assert!((recovered.time() - reference.time()).abs() < 1e-12);
        assert_eq!(
            bits(&recovered, node),
            bits(&reference, node),
            "step {step}"
        );
    }
}

/// `max_failed_attempts` ends a step that would otherwise keep halving: with a cap of 2, the step fails after dt and
/// the first half, before any piece converged, and the analysis is where it was.
#[test]
fn a_step_that_spends_its_failed_attempts_fails() {
    let (analysis, node) = coasting(0.1, 0.03);
    let mut analysis = analysis.with_recovery(Recovery {
        attempts: vec![],
        max_halvings: 8,
        max_failed_attempts: Some(2),
    });
    let before = bits(&analysis, node);
    assert_eq!(
        analysis.step().unwrap_err(),
        AnalysisError::FailedToConverge { step: 1 }
    );
    assert_eq!(analysis.time(), 0.0);
    assert_eq!(bits(&analysis, node), before);
}

/// A step that needed pieces only because of a passing difficulty: once pieces converge, the carried size grows
/// back at each step start and the analysis returns to whole steps (no recovery reported) without failing again.
#[test]
fn carried_pieces_grow_back_to_whole_steps() {
    let (analysis, _) = coasting(0.1, 0.03);
    let mut analysis = analysis.with_recovery(Recovery {
        attempts: vec![],
        max_halvings: 3,
        max_failed_attempts: None,
    });
    let first = analysis
        .step()
        .expect("quarters converge")
        .recovery
        .expect("taken in pieces");
    assert_eq!(first.smallest_dt, 0.025);
    // Loosen the test so whole steps converge from here on.
    analysis = analysis.with_algorithm(
        NEWTON,
        ConvergenceTest::NormDispIncr {
            tol: 1.0,
            max_iter: 1,
        },
    );
    let second = analysis
        .step()
        .expect("halves converge")
        .recovery
        .expect("goes on in pieces");
    assert_eq!(
        (second.pieces, second.failed_attempts, second.smallest_dt),
        (2, 0, 0.05)
    );
    assert!(analysis.step().expect("whole").recovery.is_none());
}

/// Advancing one attempt at a time gives exactly what whole steps give, and between attempts `in_step` says where
/// the step stands; every attempt leaves a report, failed ones with their iteration record and a verdict.
#[test]
fn attempts_one_at_a_time_match_whole_steps_and_report_where_they_are() {
    let recovery = || Recovery {
        attempts: vec![],
        max_halvings: 3,
        max_failed_attempts: None,
    };
    let (whole, node) = coasting(0.1, 0.03);
    let mut whole = whole.with_recovery(recovery());
    let (resumed, _) = coasting(0.1, 0.03);
    let mut resumed = resumed.with_recovery(recovery());
    let mut fractions = Vec::new();
    for step in 0..4 {
        let expected = whole.step().expect("quarters converge");
        let result = loop {
            match resumed.advance_attempt().expect("quarters converge") {
                Some(result) => break result,
                None => {
                    let at = resumed.in_step().expect("a step under way");
                    assert_eq!(at.step, step + 1);
                    fractions.push(at.fraction);
                }
            }
        };
        assert!(resumed.in_step().is_none());
        assert_eq!(result.recovery, expected.recovery, "step {step}");
        assert_eq!(bits(&resumed, node), bits(&whole, node), "step {step}");
        assert_eq!(resumed.time().to_bits(), whole.time().to_bits());
        let reports = resumed.take_reports();
        let info = result.recovery.expect("taken in pieces");
        assert_eq!(reports.len() as u32, info.pieces + info.failed_attempts);
        assert_eq!(
            reports.iter().filter(|r| r.converged).count() as u32,
            info.pieces
        );
        for r in reports.iter().filter(|r| !r.converged) {
            assert_eq!(r.record.len(), 1, "{r:?}");
            assert!(r.verdict.is_some());
        }
        assert_eq!(info.deepest_halving, 2);
        assert_eq!(info.carried, step > 0);
    }
    // Fractions climb within each step: 0, quarter by quarter.
    assert!(fractions.contains(&0.25) && fractions.contains(&0.5) && fractions.contains(&0.75));
}

/// At `High` a failed attempt names the equations that moved most (the coasting node's) and its time split.
#[test]
fn high_diagnostics_name_the_hot_equation() {
    let (analysis, node) = coasting(0.1, 0.03);
    let mut analysis = analysis
        .with_recovery(Recovery {
            attempts: vec![],
            max_halvings: 3,
            max_failed_attempts: None,
        })
        .with_diagnostics(Diagnostics {
            level: DiagnosticsLevel::High,
            clock: Some(|| 0.0),
        });
    analysis.step().expect("quarters converge");
    let reports = analysis.take_reports();
    let failed = reports
        .iter()
        .find(|r| !r.converged)
        .expect("a failed attempt");
    let eq = analysis.domain().equation_of(node, 0).unwrap();
    assert_eq!(
        failed.hot.first().map(|h| h.equation),
        Some(eq),
        "{failed:?}"
    );
    assert!(failed.cost.is_some());
}
