use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, LineSearch,
    TangentStrategy,
};
use carapace_core::model::{Domain, Element, Material, Node, Truss, ZeroLength};

/// Same `Truss` (k_t=50, elastic) + `ZeroLength`+`ElasticPP` (k_epp=100,
/// fy=1.0) parallel system `materials/state.rs`/`analysis/newton.rs` already use
/// — a small, well-understood nonlinear (past-yield) case, reused here to
/// isolate `docs/algorithms.md` Part I's *iteration-strategy* behavior from
/// element/material correctness (already covered elsewhere).
fn epp_truss_domain() -> (Domain, carapace_core::model::NodeId) {
    let (k_t, length) = (50.0, 100.0);
    let (e_area, e_modulus) = (1.0, k_t * length);
    let (e_epp, eyp) = (100.0, 0.01);

    let mut domain = Domain::new();
    let node_i = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let node_j = domain.add_node(Node::new([length, 0.0]).fix(1).fix(2));
    domain.load_node(node_j, 0, 1.0);

    domain.add_element(Element::Truss(Truss::new(
        node_i,
        node_j,
        e_area,
        Material::Elastic { e: e_modulus },
    )));
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(node_i, node_j).with_material(0, Material::elastic_pp(e_epp, eyp)),
    ));
    (domain, node_j)
}

const TOL: f64 = 1e-9;
// Closed form (same derivation as `materials/state.rs`): load 0->5 past
// yield (fy=1.0) gives `u1 = (5-1)/50 = 0.08`.
const EXPECTED_U: f64 = 0.08;

/// `TangentStrategy::Current` re-forms and factors the tangent every iteration. On a step that
/// crosses yield (elastic-perfectly-plastic spring parallel to a truss) the answer matches the
/// closed-form displacement, the factorization count equals the iteration count, and more than one
/// iteration is needed.
#[test]
fn tangent_strategy_current_factors_once_per_iteration() {
    let (domain, node_j) = epp_truss_domain();
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 5.0 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: TOL,
            max_iter: 20,
        })
        .build(domain);

    let result = analysis.step().expect("past-yield step should converge");
    assert!((analysis.domain().node(node_j).displacement[0] - EXPECTED_U).abs() < TOL);
    assert_eq!(
        result.factorizations, result.iterations,
        "TangentStrategy::Current must factor exactly once per iteration"
    );
    assert!(
        result.iterations > 1,
        "a regime change within the step should need more than one iteration"
    );
}

/// `TangentStrategy::Initial`: forms the tangent once, from the model's
/// very first (undeformed, elastic) state, and never re-factors again for
/// the rest of the `Analysis`'s lifetime — proven here across *two*
/// separate `step()` calls, not just within one, since `docs/algorithms.md`
/// §3.1 specifically calls out "once ever," not "once per step"
/// (`TangentStrategy::ReuseAtStepStart` is the once-per-step variant).
/// Converges to the *same* answer as `Current` (linear convergence rate,
/// more iterations, but the same equilibrium point), while never paying
/// for a second factorization.
#[test]
fn tangent_strategy_initial_never_refactors_across_multiple_steps() {
    let (domain, node_j) = epp_truss_domain();
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 2.5 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Initial,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: TOL,
            max_iter: 100,
        })
        .build(domain);

    let result1 = analysis.step().expect("step 1 should converge");
    assert_eq!(
        result1.factorizations, 1,
        "the very first iteration must factor once"
    );

    let result2 = analysis.step().expect("step 2 should converge");
    assert_eq!(
        result2.factorizations, 0,
        "a later step must reuse the very first factorization, forming none of its own"
    );

    assert!(
        (analysis.domain().node(node_j).displacement[0] - EXPECTED_U).abs() < TOL,
        "Initial-tangent iteration must still converge to the same equilibrium as Current"
    );
}

/// `TangentStrategy::ReuseAtStepStart`: factors once per `step()` call
/// (unlike `Initial`'s once-ever), so a *second* step gets its own fresh
/// factorization at the state that step started from — distinguishing this
/// from `tangent_strategy_initial_never_refactors_across_multiple_steps`
/// above is the whole point of these being two different enum variants.
#[test]
fn tangent_strategy_reuse_at_step_start_refactors_once_per_step() {
    let (domain, node_j) = epp_truss_domain();
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 2.5 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::ReuseAtStepStart,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: TOL,
            max_iter: 100,
        })
        .build(domain);

    let result1 = analysis.step().expect("step 1 should converge");
    assert_eq!(result1.factorizations, 1);
    let result2 = analysis.step().expect("step 2 should converge");
    assert_eq!(
        result2.factorizations, 1,
        "each step gets its own fresh step-start factorization"
    );

    assert!((analysis.domain().node(node_j).displacement[0] - EXPECTED_U).abs() < TOL);
}

/// `LineSearch` must not change the converged answer versus plain Newton —
/// only how it gets there — and it must actually engage. The first Newton
/// correction uses the elastic tangent (k_t + k_epp = 150), giving
/// u = 5/150 ~ 0.033: past yield, but short of the answer, with residual
/// 5 - (50u + 1) > 0 still in the load's direction. The line search brackets
/// the root of `du . residual(eta)` (expanding to eta = 4) and, since the
/// residual is linear in eta on the plastic branch, lands on u = 0.08
/// (eta = 2.4) inside that first iteration. Plain Newton needs a second
/// iteration with the plastic tangent, so a no-op line search (eta = 1)
/// would also report two iterations.
#[test]
fn line_search_converges_to_the_same_answer_as_plain_newton() {
    let run = |line_search: Option<LineSearch>| {
        let (domain, node_j) = epp_truss_domain();
        let mut analysis = AnalysisBuilder::new()
            .constraint_handler(ConstraintHandler::Plain)
            .integrator(Integrator::LoadControl { increment: 5.0 })
            .algorithm(Algorithm::Newton {
                tangent: TangentStrategy::Current,
                line_search,
            })
            .test(ConvergenceTest::NormUnbalance {
                tol: TOL,
                max_iter: 20,
            })
            .build(domain);
        let result = analysis.step().expect("step should converge");
        (
            analysis.domain().node(node_j).displacement[0],
            result.iterations,
        )
    };

    let (u_plain, plain_iterations) = run(None);
    assert!((u_plain - EXPECTED_U).abs() < TOL);
    assert_eq!(
        plain_iterations, 2,
        "plain Newton: elastic-tangent iteration, then the plastic-tangent one"
    );

    for line_search in [
        LineSearch::Bisection {
            tol: 1e-10,
            max_iter: 30,
            max_eta: 16.0,
        },
        LineSearch::RegulaFalsi {
            tol: 1e-10,
            max_iter: 30,
            max_eta: 16.0,
        },
    ] {
        let (u, iterations) = run(Some(line_search));
        assert!(
            (u - EXPECTED_U).abs() < TOL,
            "{line_search:?} gave u={u}, expected {EXPECTED_U}"
        );
        assert_eq!(
            iterations, 1,
            "{line_search:?} should rescale the first correction onto the answer (plain Newton needs {plain_iterations})"
        );
    }
}

/// `Algorithm::KrylovNewton` (stale `Initial` tangent + acceleration)
/// converges to the same equilibrium as full `Current`-tangent Newton,
/// while factoring far less often than once per iteration — the whole
/// point of accelerating a stale tangent instead of re-forming it.
#[test]
fn krylov_newton_converges_with_far_fewer_factorizations_than_full_newton() {
    let (domain, node_j) = epp_truss_domain();
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 5.0 })
        .algorithm(Algorithm::KrylovNewton {
            tangent: TangentStrategy::Initial,
            max_dimension: 3,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: TOL,
            max_iter: 100,
        })
        .build(domain);

    let result = analysis
        .step()
        .expect("Krylov-accelerated step should converge");
    let u = analysis.domain().node(node_j).displacement[0];
    assert!(
        (u - EXPECTED_U).abs() < TOL,
        "got u={u}, expected {EXPECTED_U}"
    );
    assert!(
        result.factorizations < result.iterations,
        "acceleration should let most iterations skip factoring entirely (factorizations={}, iterations={})",
        result.factorizations,
        result.iterations
    );
}

/// One zero-length spring (`material`) under `load` applied in `steps` load-control steps with `Newton`
/// and `line_search`; returns each step's iteration count and displacement.
fn spring_steps(
    material: Material,
    load: f64,
    steps: usize,
    line_search: Option<LineSearch>,
) -> Vec<(usize, f64)> {
    let mut domain = Domain::new();
    let node_i = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let node_j = domain.add_node(Node::new([0.0, 0.0]).fix(1).fix(2));
    domain.load_node(node_j, 0, load);
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(node_i, node_j).with_material(0, material),
    ));
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl {
            increment: 1.0 / steps as f64,
        })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-8,
            max_iter: 100,
        })
        .build(domain);
    (0..steps)
        .map(|_| {
            let r = analysis.step().expect("step converges");
            (r.iterations, analysis.domain().node(node_j).displacement[0])
        })
        .collect()
}

/// OpenSees' `NewtonLineSearch` with its default `tol 0.8`, `maxIter 10`, `maxEta 10`, `Bisection` and
/// `RegulaFalsi`, on one zero-length spring: a stiffening `Hysteretic` (slope 1, then 100) whose first Newton
/// step overshoots by about 100x, so the search runs and refines, and a `Steel02` loaded to 3x and 6x yield.
/// Reference: OpenSeesPy 3.8.0.0 (`comparison/.venv`) on the same models, `NormUnbalance 1e-8`: iteration counts
/// must match exactly, displacements to a relative 1e-12 (the two codes round the search's increments
/// differently in the last bits).
#[test]
fn line_search_matches_opensees_iterations_and_displacements() {
    let stiffening = || {
        Material::hysteretic(
            1.0, 1.0, 101.0, 2.0, 99901.0, 1000.0, -1.0, -1.0, -101.0, -2.0, -99901.0, -1000.0,
            1.0, 1.0, 0.0, 0.0, 0.0,
        )
    };
    let steel = || Material::steel02(1.0, 100.0, 0.05, 20.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0);
    // (material, load, steps) -> OpenSees' (iterations, displacement) per step, same for both searches.
    type Case = (Material, f64, usize, &'static [(usize, f64)]);
    let cases: [Case; 5] = [
        (stiffening(), 60.0, 1, &[(2, 1.59)]),
        (stiffening(), 150.0, 3, &[(2, 1.49), (1, 1.99), (1, 2.49)]),
        (steel(), 6.0, 1, &[(2, 1.0099999999999991)]),
        (steel(), 6.0, 3, &[(3, 0.21), (1, 0.61), (1, 1.01)]),
        (steel(), 3.0, 1, &[(2, 0.4099999993124993)]),
    ];
    let (tol, max_iter, max_eta) = (0.8, 10, 10.0);
    for line_search in [
        LineSearch::Bisection {
            tol,
            max_iter,
            max_eta,
        },
        LineSearch::RegulaFalsi {
            tol,
            max_iter,
            max_eta,
        },
    ] {
        for (material, load, steps, expected) in &cases {
            let got = spring_steps(material.clone(), *load, *steps, Some(line_search));
            assert_eq!(got.len(), expected.len());
            for (&(iterations, u), &(ref_iterations, ref_u)) in got.iter().zip(expected.iter()) {
                assert_eq!(
                    iterations, ref_iterations,
                    "{line_search:?} {material:?} {load}"
                );
                assert!(
                    (u - ref_u).abs() <= 1e-12 * ref_u.abs(),
                    "{line_search:?} {material:?} {load}: {u} vs OpenSees {ref_u}"
                );
            }
        }
    }
}
