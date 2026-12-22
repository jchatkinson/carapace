use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
};
use carapace_core::model::{
    Domain, ElasticBeamColumn, Element, ElementLoad, GeomTransf, Material, Node, Truss,
};

/// `Domain::reaction`'s simplest closed-form check: a fixed-free truss
/// pulled at its free end (same case `elements/truss.rs` uses for displacement)
/// must show a reaction at the fixed support exactly opposite the applied
/// load — global equilibrium (`sum(reactions) + sum(applied loads) == 0`)
/// for a single-DOF system with only one load and one support.
#[test]
fn fixed_free_truss_reaction_exactly_opposes_the_applied_load() {
    let mut domain = Domain::new();
    let node_i = domain.add_node(Node::new([0.0, 100.0]).fix(0).fix(1).fix(2));
    let node_j = domain.add_node(Node::new([100.0, 100.0]).fix(1).fix(2));
    let load = 50.0;
    domain.load_node(node_j, 0, load);
    domain.add_element(Element::Truss(Truss::new(
        node_i,
        node_j,
        2.0,
        Material::Elastic { e: 30_000.0 },
    )));

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);
    analysis.step().expect("linear elastic truss should solve");

    let reaction = analysis.domain().reaction(node_i, 0, 1.0).unwrap();
    assert!(
        (reaction + load).abs() < 1e-9,
        "expected reaction={}, got {reaction}",
        -load
    );
}

/// A fixed node genuinely shared by *two* elements: two cantilevers of
/// different lengths meeting at one fixed node in the middle, each carrying
/// its own tip load. `reaction` must sum both elements' contributions at that
/// node. Statics (each cantilever is statically determinate, so the closed
/// form needs no stiffness):
///
/// - left tip at x = -L1 with load (P1x, P1y), right tip at x = +L2 with load
///   (P2x, P2y);
/// - Rx = -(P1x + P2x), Ry = -(P1y + P2y);
/// - Mz = -(sum of x * Fy about the fixed node) = -(-L1 * P1y + L2 * P2y).
///
/// With L1 = 60, L2 = 100, P1 = (3, -10), P2 = (5, -4): Rx = -8, Ry = 14,
/// Mz = -(600 - 400) = -200. Summing only the left element would give
/// (-3, 10, -600) and only the right one (-5, 4, 400), so every component
/// fails unless both are summed.
#[test]
fn a_shared_fixed_node_sums_every_touching_elements_contribution() {
    let (e, a, iz) = (30_000.0_f64, 10.0, 1000.0);
    let (l1, l2) = (60.0, 100.0);
    let (p1x, p1y, p2x, p2y) = (3.0, -10.0, 5.0, -4.0);
    let mut domain = Domain::new();
    let left = domain.add_node(Node::new([-l1, 0.0]));
    let fixed = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let right = domain.add_node(Node::new([l2, 0.0]));
    domain.load_node(left, 0, p1x);
    domain.load_node(left, 1, p1y);
    domain.load_node(right, 0, p2x);
    domain.load_node(right, 1, p2y);
    for (i, j) in [(left, fixed), (fixed, right)] {
        domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
            i,
            j,
            e,
            a,
            iz,
            GeomTransf::Linear,
        )));
    }

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);
    analysis
        .step()
        .expect("linear elastic double cantilever should solve");

    let expected = [-(p1x + p2x), -(p1y + p2y), -(-l1 * p1y + l2 * p2y)];
    assert_eq!(expected, [-8.0, 14.0, -200.0]);
    for (dof, &want) in expected.iter().enumerate() {
        let got = analysis.domain().reaction(fixed, dof, 1.0).unwrap();
        assert!(
            (got - want).abs() < 1e-9,
            "dof {dof}: expected reaction {want}, got {got}"
        );
    }
}

/// `Domain::reactions_all` is the one-pass form of `reaction`: on a two-span cantilever carrying a
/// tip load and a uniform load on each span, every node's every DOF (supported, free and the
/// shared mid node) must equal the per-DOF sweep to rounding.
#[test]
fn reactions_all_matches_the_per_dof_reaction_with_nodal_and_element_loads() {
    let (e, a, iz, length) = (30_000.0_f64, 10.0, 1000.0, 100.0);
    let mut domain = Domain::new();
    let fixed = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let mid = domain.add_node(Node::new([length / 2.0, 0.0]));
    let tip = domain.add_node(Node::new([length, 0.0]));
    domain.load_node(tip, 1, -10.0);
    let beams = [(fixed, mid), (mid, tip)].map(|(i, j)| {
        domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
            i,
            j,
            e,
            a,
            iz,
            GeomTransf::Linear,
        )))
    });
    let pattern = domain.default_pattern();
    domain.add_element_load(pattern, beams[0], ElementLoad::uniform(0.2, -0.5));
    domain.add_element_load(pattern, beams[1], ElementLoad::uniform(0.0, -0.3));

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);
    analysis
        .step()
        .expect("linear elastic cantilever should solve");

    let all = analysis.domain().reactions_all(1.0).unwrap();
    for node in [fixed, mid, tip] {
        for dof in 0..3 {
            let single = analysis.domain().reaction(node, dof, 1.0).unwrap();
            assert!(
                (all[node][dof] - single).abs() < 1e-9,
                "node {node:?} dof {dof}: {} vs {single}",
                all[node][dof]
            );
        }
    }
    assert!(
        all[fixed][1].abs() > 1.0,
        "the fixed end must carry the loads"
    );
}
