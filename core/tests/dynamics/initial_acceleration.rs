use carapace_core::analysis::{InitialAcceleration, RayleighDamping, TransientAnalysis};
use carapace_core::model::{Domain, Element, Material, Node, NodeId, ZeroLength};

/// SDOF (k = 4, m = 2) released from u0 = 0.5: equilibrium gives a0 = -k u0 / m = -1.
fn released_sdof() -> (Domain, NodeId) {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let mass_node = domain.add_node(
        Node::new([1.0, 0.0])
            .fix(1)
            .fix(2)
            .with_mass(0, 2.0)
            .with_initial_displacement(0, 0.5),
    );
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, mass_node).with_material(0, Material::Elastic { e: 4.0 }),
    ));
    (domain, mass_node)
}

#[test]
fn equilibrium_solves_a0_and_committed_keeps_the_arriving_acceleration() {
    let (domain, node) = released_sdof();
    let equilibrium =
        TransientAnalysis::new(domain, RayleighDamping::NONE, 0.01).expect("well-posed");
    let a0 = equilibrium.domain().node(node).acceleration[0];
    assert!((a0 + 1.0).abs() < 1e-12, "equilibrium a0 = {a0}");

    // The domain arrived at rest with zero acceleration (as after a static stage); OpenSees' Newmark
    // starts from that, not from a solved a0.
    let (domain, node) = released_sdof();
    let committed = TransientAnalysis::new(domain, RayleighDamping::NONE, 0.01)
        .expect("well-posed")
        .with_initial_acceleration(InitialAcceleration::Committed)
        .unwrap();
    assert_eq!(committed.domain().node(node).acceleration[0], 0.0);
    // Switching back recomputes.
    let back = committed
        .with_initial_acceleration(InitialAcceleration::Equilibrium)
        .unwrap();
    assert!((back.domain().node(node).acceleration[0] + 1.0).abs() < 1e-12);
}

#[test]
fn committed_start_differs_by_the_velocity_kick_of_the_inconsistent_a0() {
    let run = |initial| {
        let (domain, node) = released_sdof();
        let mut analysis = TransientAnalysis::new(domain, RayleighDamping::NONE, 0.01)
            .expect("well-posed")
            .with_initial_acceleration(initial)
            .unwrap();
        let mut u = Vec::new();
        for _ in 0..200 {
            analysis.step().expect("linear SDOF step");
            u.push(analysis.domain().node(node).displacement[0]);
        }
        u
    };
    let (eq, co) = (
        run(InitialAcceleration::Equilibrium),
        run(InitialAcceleration::Committed),
    );
    // The a0 error (1 here) enters the average-acceleration velocity update as a kick of dt/2 * 1, which
    // rides along as a free vibration of amplitude (dt/2) / omega, omega = sqrt(k/m) = sqrt(2).
    assert_ne!(eq[0], co[0]);
    let bound = 0.5 * 0.01 / 2.0_f64.sqrt();
    let max_gap = eq
        .iter()
        .zip(&co)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    assert!(
        max_gap <= bound * 1.01 && max_gap > bound * 0.9,
        "gap {max_gap}, bound {bound}"
    );
}
