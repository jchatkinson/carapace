use carapace_core::analysis::{
    Algorithm, AnalysisError, ConvergenceTest, RayleighDamping, Recovery, TangentStrategy,
    TransientAnalysis,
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
    });
    let (mut reference, _) = build(0.025);
    for step in 0..5 {
        let info = recovered
            .step()
            .expect("quarters converge")
            .recovery
            .expect("the full step fails");
        // dt, then each half (the first half fails, so it is halved before the second is tried).
        assert_eq!((info.pieces, info.smallest_dt), (4, 0.025), "step {step}");
        assert_eq!(info.failed_attempts, 1 + 1 + 1, "step {step}");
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
        });
    let before = bits(&analysis, node);
    assert_eq!(
        analysis.step().unwrap_err(),
        AnalysisError::FailedToConverge { step: 1 }
    );
    assert_eq!(analysis.time(), 0.0);
    assert_eq!(bits(&analysis, node), before);
}
