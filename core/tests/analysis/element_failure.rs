//! Element-level non-convergence (`ElementFailure`) propagating to the analysis layer: a force-based
//! beam whose internal state determination fails makes the step fail with
//! `AnalysisError::ElementFailed`, the domain is restored with nothing committed, and
//! `Integrator::LoadControlCutbacks` retries it with a smaller increment.
//!
//! Fixture: an elastic cantilever (`L = 100`, `E = 30000`, two-fiber section with `A = 2`, `I = 1000`,
//! 3-point Lobatto) under a tip load `P = -10`, built with `ForceBeamColumn::with_iterations(1, TOL)`.
//! Force-based elements are exact for a prismatic elastic member, and with a single iteration per
//! sub-step the state-determination energy check `dv·dq` is exactly the sub-step's strain energy
//! `Δvᵀ K_b Δv`. From the committed (unloaded) state, a load-factor increment `Δλ` split into the
//! element's maximum 256 sub-steps therefore gives `Δλ² · P·δ / 256²` per sub-step, with
//! `δ = P L³ / (3 E I)` the closed-form tip deflection. `P·δ = 1.111`, so `TOL = 1e-5` makes the full
//! increment fail (`1.70e-5 > TOL`) and half of it succeed (`4.24e-6 < TOL`): a failure that depends
//! on the increment size in closed form, with no near-singular physics. The 3D cases use the same
//! construction on `ForceBeamColumn3` bending about local z (`I_z = 2000`, `P·δ = 0.556`,
//! `TOL = 5e-6`).
//!
//! Every displacement check is against the closed form `P L³ / (3 E I)` at relative tolerance
//! `1e-9` (the element is exact; the tolerance is solver round-off).

use carapace_core::analysis::{
    Algorithm, Analysis, Analysis3, AnalysisBuilder, AnalysisError, ConstraintHandler,
    ConvergenceTest, Integrator, RayleighDamping, Recovery, TangentStrategy, TransientAnalysis,
    Verdict,
};
use carapace_core::model::{
    BeamIntegration, Domain, Domain3, Element, Element3, Element3Id, ElementFailure, ElementId,
    Fiber, Fiber3, ForceBeamColumn, ForceBeamColumn3, Material, Node, Node3, Node3Id, NodeId,
    SpatialDof,
};

const E: f64 = 30_000.0;
const AREA: f64 = 2.0;
const I: f64 = 1000.0;
const LENGTH: f64 = 100.0;
const P: f64 = -10.0;
const TOL: f64 = 1e-5;

/// What a failed force-beam state determination reports for element `element`.
fn element_failed(element: usize) -> AnalysisError {
    AnalysisError::ElementFailed {
        element,
        failure: ElementFailure::StateDetermination { subdivisions: 256 },
    }
}

fn tip_closed_form(load_factor: f64, inertia: f64) -> f64 {
    load_factor * P * LENGTH.powi(3) / (3.0 * E * inertia)
}

fn assert_close(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-9 * expected.abs(),
        "{what}: got {actual}, expected {expected}"
    );
}

fn beam(node_i: NodeId, node_j: NodeId, max_iters: Option<usize>) -> Element {
    let h = (I / AREA).sqrt();
    let fibers = vec![
        Fiber::new(h, AREA / 2.0, Material::Elastic { e: E }),
        Fiber::new(-h, AREA / 2.0, Material::Elastic { e: E }),
    ];
    let beam = ForceBeamColumn::new(
        node_i,
        node_j,
        fibers,
        BeamIntegration::Lobatto { points: 3 },
    );
    Element::ForceBeamColumn(match max_iters {
        Some(iters) => beam.with_iterations(iters, TOL),
        None => beam,
    })
}

/// `count` independent cantilevers, each with its own tip load; the ones listed in `fragile` use
/// the one-iteration state determination, the rest the default.
pub(crate) fn cantilevers(
    count: usize,
    fragile: &[usize],
) -> (Domain, Vec<NodeId>, Vec<ElementId>) {
    let mut domain = Domain::new();
    let (mut tips, mut elements) = (Vec::new(), Vec::new());
    for index in 0..count {
        let y = 10.0 * index as f64;
        let node_i = domain.add_node(Node::new([0.0, y]).fix(0).fix(1).fix(2));
        let node_j = domain.add_node(Node::new([LENGTH, y]));
        domain.load_node(node_j, 1, P);
        let iters = fragile.contains(&index).then_some(1);
        elements.push(domain.add_element(beam(node_i, node_j, iters)));
        tips.push(node_j);
    }
    (domain, tips, elements)
}

pub(crate) fn newton_analysis(domain: Domain, integrator: Integrator<NodeId>) -> Analysis {
    AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(integrator)
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain)
}

/// A step whose element state determination fails returns `ElementFailed` (element index 0, all 256
/// sub-steps tried) instead of accepting the unconverged iterate, and leaves nothing behind: tip
/// displacement and the element's committed end force stay exactly zero. A following half-size
/// step then lands on the closed form, which it would not if the failed attempt had touched the
/// committed state.
#[test]
fn element_failure_fails_the_step_and_leaves_the_committed_state_untouched() {
    let (domain, tips, elements) = cantilevers(1, &[0]);
    let mut analysis = newton_analysis(domain, Integrator::LoadControl { increment: 1.0 });

    assert_eq!(analysis.step().unwrap_err(), element_failed(0));
    assert_eq!(analysis.domain().node(tips[0]).displacement, [0.0; 3]);
    let force = analysis.domain().element_local_force(elements[0]);
    assert!(force.iter().all(|&f| f == 0.0), "committed force {force:?}");

    analysis.set_integrator(Integrator::LoadControl { increment: 0.5 });
    let result = analysis.step().expect("half the increment converges");
    assert_eq!(result.load_factor, 0.5);
    let tip = analysis.domain().node(tips[0]).displacement[1];
    assert_close(tip, tip_closed_form(0.5, I), "tip after the retry");
}

/// `LoadControlCutbacks` treats `ElementFailed` like `FailedToConverge`: the unit increment fails,
/// is halved once and accepted at 0.5, and the carried remainder (0.5, which converges) completes
/// the load. The final tip deflection matches the closed form and a default-iteration beam's run
/// to `1e-9` relative.
#[test]
fn load_control_cutbacks_retry_an_element_failure_with_a_smaller_increment() {
    let integrator = Integrator::LoadControlCutbacks {
        increment: 1.0,
        min_increment: 0.25,
    };
    let (domain, tips, _) = cantilevers(1, &[0]);
    let mut analysis = newton_analysis(domain, integrator.clone());

    let first = analysis.step().expect("the halved increment converges");
    let cutbacks = first
        .cutbacks
        .expect("LoadControlCutbacks reports cutbacks");
    assert_eq!((cutbacks.accepted_increment, cutbacks.retries), (0.5, 1));
    let second = analysis.step().expect("the remainder converges");
    assert_eq!(second.cutbacks.expect("reported").retries, 0);
    assert_eq!(second.load_factor, 1.0);

    let tip = analysis.domain().node(tips[0]).displacement[1];
    assert_close(tip, tip_closed_form(1.0, I), "tip after cutbacks");

    let (reference, reference_tips, _) = cantilevers(1, &[]);
    let mut reference = newton_analysis(reference, integrator);
    reference
        .step()
        .expect("default iterations converge in one step");
    let reference_tip = reference.domain().node(reference_tips[0]).displacement[1];
    assert_close(tip, reference_tip, "tip vs default-iteration beam");
}

/// With `min_increment` equal to the increment there is nothing to retry: the element failure
/// exhausts the cutbacks at once and reports the last committed load factor (0).
#[test]
fn an_element_failure_at_the_minimum_increment_exhausts_the_cutbacks() {
    let (domain, _, _) = cantilevers(1, &[0]);
    let mut analysis = newton_analysis(
        domain,
        Integrator::LoadControlCutbacks {
            increment: 1.0,
            min_increment: 1.0,
        },
    );
    assert_eq!(
        analysis.step().unwrap_err(),
        AnalysisError::LoadControlExhausted {
            step: 1,
            accepted_load_factor: 0.0,
        }
    );
}

/// `Algorithm::Linear` never reassembles after its solve, so the failure surfaces in
/// `Domain::commit`. Commit is two-phase: element 0 (default iterations, converges) must not be
/// committed when element 1 (one iteration) fails to stage. The step fails with element index 1 and
/// element 0's committed end force stays exactly zero; with `Newton` at half the increment both
/// then match the closed form.
#[test]
fn a_failure_while_committing_commits_no_element() {
    let (domain, tips, elements) = cantilevers(2, &[1]);
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);

    assert_eq!(analysis.step().unwrap_err(), element_failed(1));
    for &element in &elements {
        let force = analysis.domain().element_local_force(element);
        assert!(force.iter().all(|&f| f == 0.0), "committed force {force:?}");
    }
    for &tip in &tips {
        assert_eq!(analysis.domain().node(tip).displacement, [0.0; 3]);
    }

    let mut analysis = newton_analysis(
        analysis.into_domain(),
        Integrator::LoadControl { increment: 0.5 },
    );
    analysis.step().expect("half the increment converges");
    for &tip in &tips {
        let tip = analysis.domain().node(tip).displacement[1];
        assert_close(tip, tip_closed_form(0.5, I), "tip after the retry");
    }
}

const I_Z: f64 = 2000.0;
const I_Y: f64 = 500.0;
const TOL3: f64 = 5e-6;

fn cantilever3(fragile: bool) -> (Domain3, Node3Id) {
    let (domain, tip, _) = cantilever3_with(fragile, false);
    (domain, tip)
}

fn cantilever3_with(fragile: bool, staged: bool) -> (Domain3, Node3Id, Element3Id) {
    let (hy, hz, a4) = ((I_Z / 4.0).sqrt(), (I_Y / 4.0).sqrt(), 1.0);
    let fibers = [(hy, hz), (hy, -hz), (-hy, hz), (-hy, -hz)]
        .map(|(y, z)| Fiber3::new(y, z, a4, Material::Elastic { e: E }))
        .to_vec();
    let mut domain = Domain3::new();
    let mut fixed = Node3::new([0.0, 0.0, 0.0]);
    for dof in 0..6 {
        fixed = fixed.fix(dof);
    }
    let node_i = domain.add_node(fixed);
    let node_j = domain.add_node(Node3::new([LENGTH, 0.0, 0.0]));
    domain.load_node(node_j, SpatialDof::Uy as usize, P);
    let beam = ForceBeamColumn3::new(
        node_i,
        node_j,
        12_000.0,
        50.0,
        [0.0, 0.0, 1.0],
        fibers,
        BeamIntegration::Lobatto { points: 3 },
    );
    let beam = if fragile {
        beam.with_iterations(1, TOL3)
    } else {
        beam
    };
    let beam = Element3::ForceBeamColumn3(beam);
    let element = domain.add_element(if staged { beam.staged() } else { beam });
    (domain, node_j, element)
}

fn newton_analysis3(domain: Domain3, integrator: Integrator<Node3Id>) -> Analysis3 {
    AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(integrator)
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain)
}

/// 3D counterpart of the 2D failure test: `ForceBeamColumn3` reports `ElementFailed` for the unit
/// increment (sub-step energy `0.556 / 256² = 8.5e-6 > TOL3`) and restores the tip exactly.
#[test]
fn element_failure_3d_fails_the_step_and_restores_the_domain() {
    let (domain, tip) = cantilever3(true);
    let mut analysis = newton_analysis3(domain, Integrator::LoadControl { increment: 1.0 });
    assert_eq!(analysis.step().unwrap_err(), element_failed(0));
    assert_eq!(analysis.domain().node(tip).displacement, [0.0; 6]);
}

/// 3D counterpart of the cutback test: halved once to 0.5 (`2.1e-6 < TOL3`), the remainder completes
/// the load, and the tip matches `P L³ / (3 E I_z)` to `1e-9` relative.
#[test]
fn load_control_cutbacks_retry_a_3d_element_failure() {
    let (domain, tip) = cantilever3(true);
    let mut analysis = newton_analysis3(
        domain,
        Integrator::LoadControlCutbacks {
            increment: 1.0,
            min_increment: 0.25,
        },
    );
    let first = analysis.step().expect("the halved increment converges");
    let cutbacks = first.cutbacks.expect("reported");
    assert_eq!((cutbacks.accepted_increment, cutbacks.retries), (0.5, 1));
    assert_eq!(analysis.step().expect("remainder").load_factor, 1.0);
    let uy = analysis.domain().node(tip).displacement[SpatialDof::Uy as usize];
    assert_close(uy, tip_closed_form(1.0, I_Z), "3D tip after cutbacks");

    let (reference, reference_tip) = cantilever3(false);
    let mut reference = newton_analysis3(reference, Integrator::LoadControl { increment: 1.0 });
    reference.step().expect("default iterations converge");
    let reference_uy = reference.domain().node(reference_tip).displacement[SpatialDof::Uy as usize];
    assert_close(uy, reference_uy, "3D tip vs default-iteration beam");
}

/// A staged force beam forwards its failure and its staged commit through the wrapper: installed at rest, the
/// unit increment fails as the bare beam's does, and half of it lands on `P L³ / (3 E I_z)` at `1e-9` relative
/// with the committed end force `P / 2`.
#[test]
fn a_staged_force_beam_reports_its_failure_and_commits_its_state() {
    let (mut domain, tip, element) = cantilever3_with(true, true);
    assert_eq!(domain.install_staged_elements(), 1);
    let mut analysis = newton_analysis3(domain, Integrator::LoadControl { increment: 1.0 });
    assert_eq!(analysis.step().unwrap_err(), element_failed(0));
    assert_eq!(analysis.domain().node(tip).displacement, [0.0; 6]);

    analysis.set_integrator(Integrator::LoadControl { increment: 0.5 });
    analysis.step().expect("half the increment converges");
    let domain = analysis.domain();
    let uy = domain.node(tip).displacement[SpatialDof::Uy as usize];
    assert_close(uy, tip_closed_form(0.5, I_Z), "staged tip");
    let force = domain.element_local_force(element);
    assert_close(force.as_slice()[7].abs(), 0.5 * P.abs(), "staged end shear");
}

/// The fixture as a transient step: tip mass 0.01 (inertia `4 m / dt² = 0.04` against the stiffness
/// `3 E I / L³ = 90`, so nearly the static response) under the load `P t`.
fn transient(fragile: bool, dt: f64, test: ConvergenceTest) -> (TransientAnalysis, NodeId) {
    let mut domain = Domain::new();
    let node_i = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let node_j = domain.add_node(Node::new([LENGTH, 0.0]).with_mass(1, 0.01));
    domain.load_node(node_j, 1, P);
    domain.add_element(beam(node_i, node_j, fragile.then_some(1)));
    let analysis = TransientAnalysis::new(domain, RayleighDamping::NONE, dt)
        .expect("well-posed")
        .with_algorithm(
            Algorithm::Newton {
                tangent: TangentStrategy::Current,
                line_search: None,
            },
            test,
        );
    (analysis, node_j)
}

const FORCE_TEST: ConvergenceTest = ConvergenceTest::NormUnbalance {
    tol: 1e-9,
    max_iter: 10,
};
/// Passes on the first increment (0.11), before the system is assembled at the new state: the element's failure
/// then first shows when the step is committed.
const INCREMENT_TEST: ConvergenceTest = ConvergenceTest::NormDispIncr {
    tol: 1.0,
    max_iter: 10,
};

/// Without recovery a transient step whose element fails, in the iteration or only at commit, returns
/// `ElementFailed` and restores displacement, velocity, acceleration and time exactly.
#[test]
fn a_transient_step_fails_with_the_element_and_is_rolled_back() {
    for test in [FORCE_TEST, INCREMENT_TEST] {
        let (mut analysis, tip) = transient(true, 1.0, test);
        assert_eq!(analysis.step().unwrap_err(), element_failed(0), "{test:?}");
        let node = analysis.domain().node(tip);
        for state in [node.displacement, node.velocity, node.acceleration] {
            assert_eq!(state, [0.0; 3], "{test:?}");
        }
        assert_eq!(analysis.time(), 0.0);
    }
}

/// Transient recovery retries an element failure as it does a failed iteration: the step is taken in two halves
/// (each half's increment is within the element's reach), which agree with a default-iteration beam run at
/// `dt / 2` to `1e-9` relative. The failed attempt's verdict asks for a smaller step (`Diverging`).
#[test]
fn transient_recovery_halves_a_step_whose_element_fails() {
    for test in [FORCE_TEST, INCREMENT_TEST] {
        let (analysis, tip) = transient(true, 1.0, test);
        let mut analysis = analysis.with_recovery(Recovery {
            attempts: Vec::new(),
            max_halvings: 2,
            max_failed_attempts: None,
        });
        let info = analysis
            .step()
            .expect("the halves converge")
            .recovery
            .expect("recovered");
        assert_eq!((info.failed_attempts, info.pieces), (1, 2), "{test:?}");
        assert_eq!(info.verdict, Some(Verdict::Diverging));

        let (mut reference, reference_tip) = transient(false, 0.5, test);
        reference.step().unwrap();
        reference.step().unwrap();
        assert_close(
            analysis.domain().node(tip).displacement[1],
            reference.domain().node(reference_tip).displacement[1],
            "tip after recovery",
        );
    }
}

/// The static driver's commit-only failure: under a test on the increment alone, `Newton` accepts the point
/// without assembling there, so `Domain::commit` is what reports the element, and nothing is committed.
#[test]
fn a_static_step_accepted_on_its_increment_still_fails_at_commit() {
    let (domain, tips, elements) = cantilevers(2, &[1]);
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(INCREMENT_TEST)
        .build(domain);
    assert_eq!(analysis.step().unwrap_err(), element_failed(1));
    let domain = analysis.domain();
    assert!(tips
        .iter()
        .all(|&t| domain.node(t).displacement == [0.0; 3]));
    let force = domain.element_local_force(elements[0]);
    assert!(force.iter().all(|&f| f == 0.0), "committed force {force:?}");
}

/// Elastic-perfectly plastic cantilevers (2D, and 3D with a biaxial section) loaded past their plastic moment
/// `M_p = f_y A h` (all fibers at `±h`), where no equilibrium exists. Every fiber of the root section yields at some
/// trial state, so its tangent is exactly singular: that is a failed element, not a panic. At 0.9 of the plastic
/// load the same members solve and stay on the elastic closed form (`1e-9` relative; two-fiber-row sections yield
/// all at once).
#[test]
fn a_fully_yielded_section_is_an_element_failure_in_2d_and_3d() {
    let yield_strain = 0.001;
    let pp = Material::elastic_pp(E, yield_strain);
    let (h, hz) = ((I / AREA).sqrt(), 5.0);
    let plastic_load = E * yield_strain * AREA * h / LENGTH;
    let integration = BeamIntegration::Lobatto { points: 3 };
    for factor in [0.9, 1.5, 5.0] {
        let load = -factor * plastic_load;

        let mut domain = Domain::new();
        let i = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        let tip = domain.add_node(Node::new([LENGTH, 0.0]));
        domain.load_node(tip, 1, load);
        let fibers = [h, -h].map(|y| Fiber::new(y, AREA / 2.0, pp.clone()));
        domain.add_element(Element::ForceBeamColumn(ForceBeamColumn::new(
            i,
            tip,
            fibers.to_vec(),
            integration,
        )));
        let mut analysis = newton_analysis(domain, Integrator::LoadControl { increment: 1.0 });
        let result = analysis.step().map(|_| ());
        let uy = analysis.domain().node(tip).displacement[1];

        let mut domain = Domain3::new();
        let i = domain.add_node((0..6).fold(Node3::new([0.0; 3]), |n, dof| n.fix(dof)));
        let tip3 = domain.add_node(Node3::new([LENGTH, 0.0, 0.0]));
        domain.load_node(tip3, SpatialDof::Uy as usize, load);
        let fibers = [(h, hz), (h, -hz), (-h, hz), (-h, -hz)]
            .map(|(y, z)| Fiber3::new(y, z, AREA / 4.0, pp.clone()));
        domain.add_element(Element3::ForceBeamColumn3(ForceBeamColumn3::new(
            i,
            tip3,
            12_000.0,
            50.0,
            [0.0, 0.0, 1.0],
            fibers.to_vec(),
            integration,
        )));
        let mut analysis3 = newton_analysis3(domain, Integrator::LoadControl { increment: 1.0 });
        let result3 = analysis3.step().map(|_| ());
        let uy3 = analysis3.domain().node(tip3).displacement[SpatialDof::Uy as usize];

        if factor < 1.0 {
            assert_eq!((result, result3), (Ok(()), Ok(())));
            let exact = load * LENGTH.powi(3) / (3.0 * E * I);
            assert_close(uy, exact, "2D elastic tip");
            assert_close(uy3, exact, "3D elastic tip");
        } else {
            assert_eq!(result, Err(element_failed(0)), "2D at {factor}");
            assert_eq!(result3, Err(element_failed(0)), "3D at {factor}");
            assert_eq!((uy, uy3), (0.0, 0.0), "restored at {factor}");
        }
    }
}
