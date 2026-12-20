use carapace_core::analysis::modal_analysis;
use carapace_core::model::{
    Domain, ElasticBeamColumn, Element, GeomTransf, Material, Node, ZeroLength,
};

/// Eigenvalues of a small known
/// model match closed form. This is the classic 2-DOF "1-1-1-1" mass-spring
/// chain (unit masses, unit spring stiffnesses in series): ground -k1- m1
/// -k2- m2, giving `K = [[2,-1],[-1,1]]`, `M = I`. Its natural frequencies
/// have an exact closed form in the golden ratio: `omega = 1/phi` and
/// `omega = phi`, where `phi = (1+sqrt(5))/2` — from the characteristic
/// polynomial `lambda^2 - 3*lambda + 1 = 0`.
#[test]
fn mass_spring_chain_matches_golden_ratio_closed_form() {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let m1 = domain.add_node(Node::new([1.0, 0.0]).fix(1).fix(2).with_mass(0, 1.0));
    let m2 = domain.add_node(Node::new([2.0, 0.0]).fix(1).fix(2).with_mass(0, 1.0));

    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, m1).with_material(0, Material::Elastic { e: 1.0 }),
    ));
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(m1, m2).with_material(0, Material::Elastic { e: 1.0 }),
    ));

    let modes =
        modal_analysis(&mut domain, 2).expect("2-DOF chain should have a well-posed eigenproblem");
    assert_eq!(modes.len(), 2);

    let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
    let expected = [1.0 / phi, phi];

    for (mode, &expected_omega) in modes.iter().zip(expected.iter()) {
        assert!(
            (mode.frequency - expected_omega).abs() < 1e-9,
            "expected omega={expected_omega}, got {}",
            mode.frequency
        );
    }
}

/// Asking for fewer modes than the model has free DOFs is the whole point
/// of the Lanczos solver — a dense full-spectrum eigensolve
/// can't do partial-spectrum extraction at all. A 5-mass chain (5 free
/// DOFs) asking for just the lowest 2 modes should return exactly those 2,
/// still matching this chain's true lowest frequencies (checked against a
/// `num_modes = 5` full solve of the same system).
#[test]
fn requesting_fewer_modes_than_free_dofs_returns_the_lowest_ones() {
    let build = || {
        let mut domain = Domain::new();
        let mut prev = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
        for i in 1..=5 {
            let node = domain.add_node(Node::new([i as f64, 0.0]).fix(1).fix(2).with_mass(0, 1.0));
            domain.add_element(Element::ZeroLength(
                ZeroLength::new(prev, node).with_material(0, Material::Elastic { e: 1.0 }),
            ));
            prev = node;
        }
        domain
    };

    let mut full_domain = build();
    let full = modal_analysis(&mut full_domain, 5).expect("5-DOF chain should solve");

    let mut partial_domain = build();
    let partial = modal_analysis(&mut partial_domain, 2).expect("partial request should solve");

    assert_eq!(partial.len(), 2);
    for (p, f) in partial.iter().zip(full.iter()) {
        assert!(
            (p.frequency - f.frequency).abs() < 1e-7,
            "partial-spectrum frequency {} should match full-spectrum {}",
            p.frequency,
            f.frequency
        );
    }
}

/// A node with a free DOF but no assigned mass makes the generalized
/// eigenproblem singular (physically: a massless DOF has infinite natural
/// frequency) — `modal_analysis` should report that, not silently divide
/// by zero.
#[test]
fn massless_free_dof_is_reported_as_a_singular_system() {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let m1 = domain.add_node(Node::new([1.0, 0.0]).fix(1).fix(2)); // no mass assigned

    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, m1).with_material(0, Material::Elastic { e: 1.0 }),
    ));

    let result = modal_analysis(&mut domain, 1);
    assert!(
        result.is_err(),
        "a massless free DOF should be reported as an error"
    );
}

/// Rotations and axial DOFs with no assigned mass are statically condensed,
/// not an error: a cantilever column with a lumped tip mass in the transverse
/// direction only has `omega = sqrt(3 E I / (m L^3))` exactly (the elastic
/// beam-column's stiffness is the Euler-Bernoulli one).
#[test]
fn cantilever_with_massless_rotation_matches_closed_form() {
    let (e, a, iz, length, m) = (200000.0, 8000.0, 2.0e8, 3000.0, 1.5);
    let mut domain = Domain::new();
    let base = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let tip = domain.add_node(Node::new([0.0, length]).with_mass(0, m));
    domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
        base,
        tip,
        e,
        a,
        iz,
        GeomTransf::Linear,
    )));

    let modes = modal_analysis(&mut domain, 1).expect("massless rotation should be condensed");
    let expected = (3.0 * e * iz / (m * length.powi(3))).sqrt();
    assert_eq!(modes.len(), 1);
    assert!(
        (modes[0].frequency - expected).abs() / expected < 1e-9,
        "expected omega={expected}, got {}",
        modes[0].frequency
    );
}

/// The square 3-storey, 2×2-bay 3D frame of the PySees rigid-diaphragm
/// report (5 m bays, 3 m storeys, Z up): each floor is a rigid diaphragm
/// (`rigid_diaphragm_about` Z, plus `equal_dof` on rz as OpenSees'
/// `rigidDiaphragm` imposes) retained at its centre node, which alone
/// carries the floor's mass (x, y and the polar inertia about z). Only 9 DOFs
/// carry mass, and the double symmetry makes the X and Y translational modes
/// pairwise repeated. Columns 0.4 × 0.4 m, beams 0.3 × 0.5 m, `E` = 25e6,
/// `G` = 10e6, kN-m-t units.
fn square_diaphragm_frame() -> carapace_core::model::Domain3 {
    use carapace_core::model::{
        Axis3, Domain3, ElasticBeamColumn3, Element3, GeomTransf3, Node3, SpatialDof,
    };
    let (e, g) = (25e6, 10e6);
    let col = (0.16, 2.133e-3, 2.133e-3, 3.6e-3); // A, Iy, Iz, J
    let beam = (0.15, 1.125e-3, 3.125e-3, 2.8e-3);
    let (m, mr) = (60.0, 60.0 * (10.0f64.powi(2) * 2.0) / 12.0);
    let mut domain = Domain3::new();
    let mut ids = Vec::new();
    for k in 0..4 {
        for j in 0..3 {
            for i in 0..3 {
                let mut node = Node3::new([5.0 * i as f64, 5.0 * j as f64, 3.0 * k as f64]);
                if k == 0 {
                    node = (0..6).fold(node, |n, d| n.fix(d));
                } else if (i, j) == (1, 1) {
                    node = node
                        .with_mass(SpatialDof::Ux as usize, m)
                        .with_mass(SpatialDof::Uy as usize, m)
                        .with_mass(SpatialDof::Rz as usize, mr);
                }
                ids.push(domain.add_node(node));
            }
        }
    }
    let at = |i: usize, j: usize, k: usize| ids[i + 3 * j + 9 * k];
    let member = |domain: &mut Domain3, a, b, (area, iy, iz, jt): (f64, f64, f64, f64), v| {
        domain.add_element(Element3::ElasticBeamColumn3(ElasticBeamColumn3::new(
            a,
            b,
            e,
            g,
            area,
            jt,
            iy,
            iz,
            GeomTransf3::linear(v),
        )));
    };
    for k in 1..4 {
        for j in 0..3 {
            for i in 0..3 {
                member(
                    &mut domain,
                    at(i, j, k - 1),
                    at(i, j, k),
                    col,
                    [1.0, 0.0, 0.0],
                );
            }
        }
        for j in 0..3 {
            for i in 0..2 {
                member(
                    &mut domain,
                    at(i, j, k),
                    at(i + 1, j, k),
                    beam,
                    [0.0, 0.0, 1.0],
                );
                member(
                    &mut domain,
                    at(j, i, k),
                    at(j, i + 1, k),
                    beam,
                    [0.0, 0.0, 1.0],
                );
            }
        }
        let slaves: Vec<_> = (0..9)
            .filter(|&n| n != 4)
            .map(|n| at(n % 3, n / 3, k))
            .collect();
        domain.rigid_diaphragm_about(at(1, 1, k), &slaves, Axis3::Z);
        // OpenSees' `rigidDiaphragm 3` also ties each constrained node's rz to the retained
        // node's; `rigid_diaphragm_about` ties only the in-plane translations.
        for &s in &slaves {
            domain.equal_dof(at(1, 1, k), s, &[SpatialDof::Rz as usize]);
        }
    }
    domain
}

/// Repeated eigenvalues with few massive DOFs: `square_diaphragm_frame`'s
/// periods match OpenSeesPy (`rigidDiaphragm 3`, `constraints
/// Transformation`, `eigen -fullGenLapack 9`): 0.45305, 0.45305, 0.299861,
/// 0.128293, 0.128293, 0.087076, 0.065767, 0.065767, 0.045807 s. Asking for
/// 6 modes must return both members of each X/Y pair (a symmetric Lanczos
/// seed, or no restart after breakdown, finds only one of each), and asking
/// for all 9 must return the full spectrum. Relative tolerance 1e-5 (the
/// reference is printed to 6 decimals).
#[test]
fn rigid_diaphragm_frame_finds_repeated_modes_like_opensees() {
    let expected = [
        0.45305, 0.45305, 0.299861, 0.128293, 0.128293, 0.087076, 0.065767, 0.065767, 0.045807,
    ];
    for count in [6, 9] {
        let mut domain = square_diaphragm_frame();
        let modes = modal_analysis(&mut domain, count).expect("diaphragm frame should solve");
        assert_eq!(modes.len(), count);
        for (mode, &t) in modes.iter().zip(&expected) {
            let period = 2.0 * std::f64::consts::PI / mode.frequency;
            assert!(
                (period - t).abs() / t < 1e-5,
                "{count} modes: expected T={t}, got {period}"
            );
        }
    }
}

/// More modes than DOFs that carry mass (9 in `square_diaphragm_frame`) is
/// an `InvalidModeCount` error naming the massive-DOF count, not a shorter
/// list.
#[test]
fn more_modes_than_massive_dofs_is_an_invalid_mode_count() {
    let mut domain = square_diaphragm_frame();
    assert_eq!(
        modal_analysis(&mut domain, 10).unwrap_err(),
        carapace_core::analysis::AnalysisError::InvalidModeCount {
            requested: 10,
            free_dofs: 9
        }
    );
}
