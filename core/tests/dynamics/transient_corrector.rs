use carapace_core::analysis::{
    Algorithm, ConvergenceTest, RayleighDamping, TangentStrategy, TransientAnalysis,
};
use carapace_core::model::{Domain, Element, Material, Node, ZeroLength};

/// `docs/algorithms.md` §6.1's load-bearing correctness check, run as an
/// actual test: for a *linear* system, the Newton-corrector arm
/// (`TangentStrategy::ReuseAtStepStart`) reproduces `Algorithm::Linear`'s
/// answer. `Algorithm::Linear` is one Newton iteration from the Newmark
/// predictor against the true residual (OpenSees-style), and on a linear
/// system that one solve is already exact, so the corrector must converge
/// in exactly *one* iteration (convergence is checked at the accepted,
/// post-update state, so the real solve is also the confirming one) with
/// one factorization, and the two runs must agree to within the 1e-8
/// (displacement, velocity) / 1e-6 (acceleration) tolerances allowed by
/// floating-point cancellation against Newmark's `1/(beta*dt^2)` mass term.
/// Same undamped SDOF free-vibration system `dynamics/free_vibration.rs`'s
/// `newmark_undamped_sdof_matches_closed_form_free_vibration` checks against
/// the closed form; this test checks the two *algorithms* against each other.
#[test]
fn newton_corrector_matches_algorithm_linear_on_a_linear_system() {
    let (k_spring, m): (f64, f64) = (1.0, 1.0);
    let dt = 0.01;
    let steps = 50;

    let build = || {
        let mut domain = Domain::new();
        let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        let mass_node = domain.add_node(
            Node::new([1.0, 0.0])
                .fix(1)
                .fix(2)
                .with_mass(0, m)
                .with_initial_displacement(0, 1.0),
        );
        domain.add_element(Element::ZeroLength(
            ZeroLength::new(ground, mass_node).with_material(0, Material::Elastic { e: k_spring }),
        ));
        (domain, mass_node)
    };

    let (domain_linear, mass_node) = build();
    let mut linear =
        TransientAnalysis::new(domain_linear, RayleighDamping::NONE, dt).expect("well-posed");

    let (domain_newton, _) = build();
    let mut newton = TransientAnalysis::new(domain_newton, RayleighDamping::NONE, dt)
        .expect("well-posed")
        .with_algorithm(
            Algorithm::Newton {
                tangent: TangentStrategy::ReuseAtStepStart,
                line_search: None,
            },
            // Newmark's mass term scales as `1/(beta*dt^2)` (`=40000` at
            // this `dt`), so an *absolute* residual tolerance needs some
            // headroom above plain machine epsilon to be reachable at all
            // once floating-point cancellation at that magnitude is
            // accounted for — `1e-8` is still far tighter than any
            // physical modeling tolerance, just not literally `1e-12`.
            ConvergenceTest::NormUnbalance {
                tol: 1e-8,
                max_iter: 20,
            },
        );

    for step in 1..=steps {
        linear
            .step()
            .expect("Algorithm::Linear should solve every step");
        let result = newton
            .step()
            .expect("Newton corrector should solve every step");

        // Convergence is checked at the accepted (post-update) state, so the
        // one "real" solve is also the confirming one: no second iteration.
        assert_eq!(
            result.iterations, 1,
            "a linear system should converge on its one real solve (step {step})"
        );
        assert_eq!(
            result.factorizations, 1,
            "one iteration needs exactly one factorization (step {step})"
        );

        let (u_lin, u_new) = (
            linear.domain().node(mass_node).displacement[0],
            newton.domain().node(mass_node).displacement[0],
        );
        let (v_lin, v_new) = (
            linear.domain().node(mass_node).velocity[0],
            newton.domain().node(mass_node).velocity[0],
        );
        let (a_lin, a_new) = (
            linear.domain().node(mass_node).acceleration[0],
            newton.domain().node(mass_node).acceleration[0],
        );

        assert!(
            (u_lin - u_new).abs() < 1e-8,
            "step {step}: displacement diverged: linear={u_lin}, newton={u_new}"
        );
        assert!(
            (v_lin - v_new).abs() < 1e-8,
            "step {step}: velocity diverged: linear={v_lin}, newton={v_new}"
        );
        assert!(
            (a_lin - a_new).abs() < 1e-6,
            "step {step}: acceleration diverged: linear={a_lin}, newton={a_new}"
        );
    }
}

/// The actual new capability: `Algorithm::Linear` forms its one effective
/// tangent at the Newmark predictor state (displacement held at `u_n`, where
/// the spring is still fully elastic) and does a single solve against the
/// true residual there, accepting the result without a convergence test —
/// so nothing corrects for the trial state crossing the `ElasticPP` spring's
/// yield breakpoint within that solve. The resisting force `element_local_force`
/// reads back is *always* evaluated through the material's own real law
/// (`Material::trial_stress_tangent`, a pure function of committed history
/// and current displacement, independent of which `Algorithm` chose that
/// displacement) — so both runs report a force clamped to `fy`. What
/// `Algorithm::Linear` actually gets wrong is the *displacement* itself:
/// having taken its one solve with the elastic tangent, its
/// `u` doesn't satisfy the true (regime-updated) dynamic equilibrium the
/// way the Newton corrector's converged `u` does — so the two algorithms
/// must land on visibly different displacements once yielding is engaged
/// mid-step, even though both "solve" without error.
#[test]
fn newton_corrector_gives_a_different_displacement_than_algorithm_linear_once_yielding_is_engaged_mid_step(
) {
    let (k0, fy): (f64, f64) = (100.0, 1.0);
    let eyp = fy / k0;
    let m = 1.0;
    let dt = 0.01;

    let build = || {
        let mut domain = Domain::new();
        let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        let mass_node = domain.add_node(Node::new([1.0, 0.0]).fix(1).fix(2).with_mass(0, m));
        let spring = domain.add_element(Element::ZeroLength(
            ZeroLength::new(ground, mass_node).with_material(0, Material::elastic_pp(k0, eyp)),
        ));
        // Default reference-load series is `Linear { slope: 1.0 }` (grows
        // with pseudo-time), so at `time = dt` the applied force is
        // `1e7 * dt` = 1e5 — with the mass term (`~1/(beta*dt^2)`)
        // dominating the effective stiffness at this small `dt`, this
        // magnitude is chosen (empirically, not from a hand closed form)
        // to guarantee the trial displacement crosses `eyp` within step 1
        // regardless of the exact dynamics.
        domain.load_node(mass_node, 0, 1.0e7);
        (domain, mass_node, spring)
    };

    let (domain_linear, mass_node, spring) = build();
    let mut linear =
        TransientAnalysis::new(domain_linear, RayleighDamping::NONE, dt).expect("well-posed");
    let linear_result = linear
        .step()
        .expect("Algorithm::Linear step should still numerically solve");
    let (u_lin, f_lin) = (
        linear.domain().node(mass_node).displacement[0],
        linear.domain().element_local_force(spring)[0],
    );

    let (domain_newton, _, spring2) = build();
    let mut newton = TransientAnalysis::new(domain_newton, RayleighDamping::NONE, dt)
        .expect("well-posed")
        .with_algorithm(
            Algorithm::Newton {
                tangent: TangentStrategy::Current,
                line_search: None,
            },
            ConvergenceTest::NormUnbalance {
                tol: 1e-6,
                max_iter: 100,
            },
        );
    let newton_result = newton
        .step()
        .expect("Newton-corrected step should converge");
    let (u_new, f_new) = (
        newton.domain().node(mass_node).displacement[0],
        newton.domain().element_local_force(spring2)[0],
    );

    assert!(
        u_lin.abs() > eyp,
        "test setup should have crossed yield (eyp={eyp}), got u_linear={u_lin}"
    );
    assert!(
        f_lin.abs() <= fy * (1.0 + 1e-6),
        "material must clamp to fy regardless of algorithm, got f_linear={f_lin}"
    );
    assert!(
        f_new.abs() <= fy * (1.0 + 1e-6),
        "material must clamp to fy regardless of algorithm, got f_newton={f_new}"
    );

    assert_eq!(
        linear_result.iterations, 1,
        "Algorithm::Linear never iterates by definition"
    );
    assert!(
        newton_result.iterations > 1,
        "the corrector should need real iteration once yielding engages mid-step"
    );

    // A small but real difference: at this `dt`, Newmark's mass term
    // dominates the effective operator (`~1/(beta*dt^2)` vs. the spring's
    // `k0`/post-yield `0`), so yielding mid-step only perturbs the answer
    // slightly — the point of this test is that it's nonzero and
    // attributable to the regime change (`newton_result.iterations > 1`
    // above already confirms the corrector actually engaged), not that
    // it's dramatic.
    let relative_diff = (u_lin - u_new).abs() / u_lin.abs();
    assert!(
        relative_diff > 1e-4,
        "expected Algorithm::Linear's stale-tangent displacement to differ from the corrector's, \
         got u_linear={u_lin}, u_newton={u_new} ({}% relative difference)",
        relative_diff * 100.0
    );
}

/// A failed `TransientAnalysis::step` must leave no trace. The step rolls back by restoring the node
/// displacements, velocities and accelerations rather than cloning the domain, because element and
/// material state only change on commit. An `ElasticPP` SDOF is driven past yield, then one step is
/// forced to fail mid-run by capping Newton at one iteration. That step genuinely needs two: the
/// spring starts it exactly on the yield surface, where `ElasticPP` reports the *elastic* tangent,
/// but the growing load keeps it on the plastic branch (tangent 0), so the first correction leaves
/// an unbalance that only a second iteration with the plastic tangent removes. From then on it must
/// match a run that never attempted that step, bit for bit: time, displacement, velocity,
/// acceleration and spring force.
#[test]
fn failed_transient_step_after_yielding_rolls_back_exactly() {
    let newton = Algorithm::Newton {
        tangent: TangentStrategy::Current,
        line_search: None,
    };
    let converging = ConvergenceTest::NormUnbalance {
        tol: 1e-9,
        max_iter: 50,
    };
    let build = || {
        let mut domain = Domain::new();
        let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        let mass_node = domain.add_node(Node::new([1.0, 0.0]).fix(1).fix(2).with_mass(0, 1.0));
        let spring = domain.add_element(Element::ZeroLength(
            ZeroLength::new(ground, mass_node).with_material(0, Material::elastic_pp(100.0, 0.01)),
        ));
        domain.load_node(mass_node, 0, 20.0); // grows with time; yields within a few steps
        let analysis = TransientAnalysis::new(domain, RayleighDamping::new(0.1, 0.0), 0.01)
            .expect("well-posed")
            .with_algorithm(newton, converging);
        (analysis, mass_node, spring)
    };
    let (mut interrupted, node, spring) = build();
    let (mut reference, _, _) = build();
    for _ in 0..20 {
        interrupted.step().expect("converges");
        reference.step().expect("converges");
    }
    assert!(
        interrupted.domain().element_local_force(spring)[0].abs() >= 1.0 - 1e-12,
        "setup should have yielded the spring"
    );
    let failing = ConvergenceTest::NormUnbalance {
        tol: 1e-9,
        max_iter: 1,
    };
    interrupted = interrupted.with_algorithm(newton, failing);
    assert!(
        interrupted.step().is_err(),
        "one Newton iteration cannot converge while the spring is plastic-loading"
    );
    interrupted = interrupted.with_algorithm(newton, converging);
    for step in 0..20 {
        interrupted.step().expect("converges");
        reference.step().expect("converges");
        let state = |a: &TransientAnalysis| {
            let n = a.domain().node(node);
            [
                a.time(),
                n.displacement[0],
                n.velocity[0],
                n.acceleration[0],
                a.domain().element_local_force(spring)[0],
            ]
            .map(f64::to_bits)
        };
        assert_eq!(
            state(&interrupted),
            state(&reference),
            "step {step} after the failed one"
        );
    }
}
