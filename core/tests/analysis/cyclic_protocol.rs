use carapace_core::analysis::{
    Algorithm, Analysis, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
    TangentStrategy,
};
use carapace_core::model::{Domain, Element, Material, Node, NodeId, Truss, ZeroLength};
use carapace_core::testkit;

/// Same `Truss` (k_t=50, elastic) + `ZeroLength`+`ElasticPP` (k_epp=100,
/// eyp=0.01, fy=1.0) parallel system as `analysis/newton.rs`/`materials/state.rs`
/// — a reference unit nodal load (`load_node(node_j, 0, 1.0)`) makes
/// `StepResult::load_factor` read directly as the total force at `node_j`,
/// the same trick those tests use.
fn build_system() -> (Domain, NodeId) {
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

/// Ramps the controlled DOF to `target` and returns the last load factor
/// (the total force at `node_j`, given the unit reference load).
fn ramp_to(analysis: &mut Analysis, node_j: NodeId, target: f64, step: f64) -> f64 {
    let mut load_factor = 0.0;
    testkit::ramp_to(analysis, node_j, 0, target, step, |_, lf| load_factor = lf);
    load_factor
}

/// Exercises `Analysis::set_integrator` driving a cyclic `DisplacementControl`
/// protocol — many small legs on *one* `Analysis` (no rebuild) — the
/// mechanism a real quasi-static cyclic-loading protocol (e.g. FEMA 461/
/// ATC-24-style excursions) is meant to use: ramp past yield, back through
/// zero to a negative excursion, then back to zero — and check the closed-form
/// peak/trough forces (`k_t*0.03 + fy`) and that the material remembers it
/// yielded: the residual force at zero net displacement equals `+fy`, the
/// hysteresis/permanent-set signature a path-independent material could
/// never produce.
#[test]
fn set_integrator_drives_a_cyclic_protocol_with_permanent_set_at_zero_displacement() {
    let (domain, node_j) = build_system();

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::DisplacementControl {
            node: node_j,
            dof: 0,
            increment: 0.0, // placeholder — `ramp_to` calls `set_integrator` before every step
        })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 20,
        })
        .build(domain);

    let step = 0.001; // a tenth of eyp — small enough to keep per-leg regime-crossing error negligible
    let tol = 1e-6;

    // 0 -> +0.03 (past yield: peak force is the truss's share plus the EPP
    // spring's clamped yield force, F = k_t*0.03 + fy = 50*0.03 + 1.0 = 2.5).
    let peak = ramp_to(&mut analysis, node_j, 0.03, step);
    let u_peak = analysis.domain().node(node_j).displacement[0];
    assert!(
        (u_peak - 0.03).abs() < tol,
        "expected u=0.03 at peak, got {u_peak}"
    );
    // Newton re-forms the tangent every iteration, so each leg converges
    // onto the plastic branch exactly and the peak matches the closed form to
    // rounding.
    let (k_t, fy) = (50.0, 1.0);
    let peak_expected = k_t * 0.03 + fy;
    assert!(
        (peak - peak_expected).abs() < 1e-9,
        "expected peak force {peak_expected}, got {peak}"
    );

    // +0.03 -> -0.03 (through zero, well past yield in the other direction).
    let trough = ramp_to(&mut analysis, node_j, -0.03, step);
    let u_trough = analysis.domain().node(node_j).displacement[0];
    assert!(
        (u_trough - (-0.03)).abs() < tol,
        "expected u=-0.03 at trough, got {u_trough}"
    );
    assert!(
        (trough + peak_expected).abs() < 1e-9,
        "expected trough force {}, got {trough}",
        -peak_expected
    );

    // -0.03 -> 0.0 (unloading from the most recent, negative-going yield).
    let residual_force = ramp_to(&mut analysis, node_j, 0.0, step);
    let u_final = analysis.domain().node(node_j).displacement[0];
    assert!(
        u_final.abs() < tol,
        "expected u=0.0 after returning, got {u_final}"
    );

    // A stateless (path-independent) material would give zero force at
    // zero displacement (the truss alone is zero at u=0). Here the EPP spring
    // was last yielded negative (strain -0.03, plastic strain -0.02); its
    // elastic range on unloading is 2*eyp = 0.02, so it re-yields in
    // tension at u = -0.01 and is pinned at +fy all the way back to u = 0.
    // The residual force at zero displacement is therefore exactly +fy.
    assert!(
        (residual_force - fy).abs() < 1e-9,
        "expected the permanent-set residual force at u=0 to equal +fy={fy}, got {residual_force}"
    );
}
