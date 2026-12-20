//! `Element3::Staged`: an element left out until `install_staged_elements`, then stress-free at the state it joins.

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{Domain3, Element3, LoadSeries, Material, Node3, Truss3};

const E: f64 = 1000.;
const A: f64 = 2.;
const L: f64 = 5.;

fn solve(d: Domain3) -> Domain3 {
    let mut a = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1. })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 20,
        })
        .build(d);
    a.step().unwrap();
    a.into_domain()
}

/// A bar A–B carries the first load alone; a bar B–C staged in after it shares only the second load.
#[test]
fn a_staged_bar_carries_only_what_comes_after_it() {
    let mut d = Domain3::new();
    let fixed = |x: f64| (0..6).fold(Node3::new([x, 0., 0.]), |n, k| n.fix(k));
    let a = d.add_node(fixed(0.));
    let b = d.add_node((1..6).fold(Node3::new([L, 0., 0.]), |n, k| n.fix(k)));
    // C's only element is staged: until it is installed, C has no equations at all.
    let c = d.add_node(
        Node3::new([2. * L, 0., 0.])
            .fix(1)
            .fix(2)
            .fix(3)
            .fix(4)
            .fix(5),
    );
    let ground = d.add_node(fixed(3. * L));
    d.add_element(Element3::Truss3(Truss3::new(
        a,
        b,
        A,
        Material::Elastic { e: E },
    )));
    let staged =
        d.add_element(Element3::Truss3(Truss3::new(b, c, A, Material::Elastic { e: E })).staged());
    let tie = d.add_element(
        Element3::Truss3(Truss3::new(c, ground, A, Material::Elastic { e: E })).staged(),
    );

    let (p1, p2) = (10., 6.);
    let first = d.add_load_pattern(LoadSeries::Linear { slope: 1. });
    d.add_nodal_load(first, b, 0, p1);
    let mut d = solve(d);
    let u1 = p1 * L / (E * A);
    assert!((d.node(b).displacement[0] - u1).abs() < 1e-12);
    assert_eq!(
        d.element_local_force(staged)
            .as_slice()
            .iter()
            .fold(0f64, |m, x| m.max(x.abs())),
        0.
    );

    d.hold_pattern_constant(first, 1.);
    assert_eq!(d.install_staged_elements(), 2);
    assert_eq!(d.install_staged_elements(), 0);
    let second = d.add_load_pattern(LoadSeries::Linear { slope: 1. });
    d.add_nodal_load(second, b, 0, p2);
    let d = solve(d);
    // B on A–B in parallel with B–C–ground (two bars in series): k = EA/L + EA/(2L).
    let k = E * A / L * 1.5;
    let du = p2 / k;
    assert!(
        (d.node(b).displacement[0] - u1 - du).abs() < 1e-12,
        "{}",
        d.node(b).displacement[0]
    );
    let force = d.element_local_force(staged);
    let axial = force.as_slice()[0].abs();
    let expected = E * A / (2. * L) * du;
    assert!((axial - expected).abs() < 1e-9, "{axial} vs {expected}");
    let _ = tie;
}
