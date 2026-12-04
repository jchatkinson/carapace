//! Rayleigh damping on the committed tangent (`RayleighDamping::with_committed_stiffness`, OpenSees'
//! `betaKcomm`). `C = beta_k_comm*K_c`, where `K_c` is the tangent at the start of the step and stays fixed
//! while Newton iterates. Checks, each in 2D and 3D:
//!
//! - on a linear system `K_c = K_t`, so it must match current-tangent damping `beta_k`;
//! - on a gap spring that opens during a step, it must use the closed (step-start) stiffness, matching a
//!   hand-solved Newmark step, where current-tangent damping drops to zero.

use carapace_core::analysis::{
    Algorithm, ConvergenceTest, RayleighDamping, TangentStrategy, TransientAnalysis,
    TransientAnalysis3,
};
use carapace_core::model::{
    Domain, Domain3, Element, Element3, Material, Node, Node3, Node3Id, NodeId, SpatialDof,
    ZeroLength, ZeroLength3,
};

const DT: f64 = 0.01;

fn newton(tangent: TangentStrategy) -> Algorithm {
    Algorithm::Newton {
        tangent,
        line_search: None,
    }
}

fn converging() -> ConvergenceTest {
    ConvergenceTest::NormUnbalance {
        tol: 1e-10,
        max_iter: 50,
    }
}

/// Planar SDOF along `ux`: a spring of `material` from a fixed node to a free mass node, with an initial
/// displacement and velocity.
fn planar_sdof(material: Material, u0: f64, v0: f64) -> (Domain, NodeId) {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let mass_node = domain.add_node(
        Node::new([1.0, 0.0])
            .fix(1)
            .fix(2)
            .with_mass(0, 1.0)
            .with_initial_displacement(0, u0)
            .with_initial_velocity(0, v0),
    );
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, mass_node).with_material(0, material),
    ));
    (domain, mass_node)
}

/// Spatial SDOF along `uy` (not `ux`, so the 3D path exercises a different DOF index).
fn spatial_sdof(material: Material, u0: f64, v0: f64) -> (Domain3, Node3Id) {
    let uy = SpatialDof::Uy as usize;
    let mut domain = Domain3::new();
    let mut ground = Node3::new([0.0, 0.0, 0.0]);
    for dof in 0..6 {
        ground = ground.fix(dof);
    }
    let mut free = Node3::new([0.0, 1.0, 0.0])
        .with_mass(uy, 1.0)
        .with_initial_displacement(uy, u0)
        .with_initial_velocity(uy, v0);
    for dof in (0..6).filter(|&d| d != uy) {
        free = free.fix(dof);
    }
    let ground = domain.add_node(ground);
    let mass_node = domain.add_node(free);
    domain.add_element(Element3::ZeroLength3(
        ZeroLength3::new(ground, mass_node).with_material(uy, material),
    ));
    (domain, mass_node)
}

/// `(u, v, a)` of the SDOF's free DOF after each of `steps` steps.
fn history_planar(
    damping: RayleighDamping,
    algorithm: Option<Algorithm>,
    steps: usize,
) -> Vec<[f64; 3]> {
    let (domain, node) = planar_sdof(Material::Elastic { e: 4.0 }, 1.0, 0.5);
    let mut analysis = TransientAnalysis::new(domain, damping, DT).expect("well-posed");
    if let Some(algorithm) = algorithm {
        analysis = analysis.with_algorithm(algorithm, converging());
    }
    (0..steps)
        .map(|_| {
            analysis.step().expect("converges");
            let n = &analysis.domain().node(node);
            [n.displacement[0], n.velocity[0], n.acceleration[0]]
        })
        .collect()
}

fn history_spatial(
    damping: RayleighDamping,
    algorithm: Option<Algorithm>,
    steps: usize,
) -> Vec<[f64; 3]> {
    let uy = SpatialDof::Uy as usize;
    let (domain, node) = spatial_sdof(Material::Elastic { e: 4.0 }, 1.0, 0.5);
    let mut analysis: TransientAnalysis3 =
        TransientAnalysis::new(domain, damping, DT).expect("well-posed");
    if let Some(algorithm) = algorithm {
        analysis = analysis.with_algorithm(algorithm, converging());
    }
    (0..steps)
        .map(|_| {
            analysis.step().expect("converges");
            let n = &analysis.domain().node(node);
            [n.displacement[uy], n.velocity[uy], n.acceleration[uy]]
        })
        .collect()
}

fn assert_histories_match(label: &str, committed: &[[f64; 3]], current: &[[f64; 3]]) {
    for (step, (c, t)) in committed.iter().zip(current).enumerate() {
        for (k, name) in ["u", "v", "a"].iter().enumerate() {
            assert!(
                (c[k] - t[k]).abs() <= 1e-9 * (1.0 + t[k].abs()),
                "{label} step {step}: {name} committed={} current={}",
                c[k],
                t[k]
            );
        }
    }
}

/// On a linear spring the committed and trial tangents are the same matrix, so `betaKcomm` must reproduce
/// `betaK` for the Linear algorithm and for Newton with each tangent strategy. The run is long enough
/// (200 steps, ~2.5 damped periods at 5% damping) for any drift to show.
#[test]
fn committed_stiffness_damping_matches_current_stiffness_damping_on_a_linear_system() {
    let (alpha_m, beta) = (0.02, 0.05);
    let committed = RayleighDamping::new(alpha_m, 0.0).with_committed_stiffness(beta);
    let current = RayleighDamping::new(alpha_m, beta);
    let algorithms = [
        ("linear", None),
        ("newton-current", Some(newton(TangentStrategy::Current))),
        (
            "newton-reuse",
            Some(newton(TangentStrategy::ReuseAtStepStart)),
        ),
    ];
    for (label, algorithm) in algorithms {
        assert_histories_match(
            &format!("2D {label}"),
            &history_planar(committed, algorithm, 200),
            &history_planar(current, algorithm, 200),
        );
        assert_histories_match(
            &format!("3D {label}"),
            &history_spatial(committed, algorithm, 200),
            &history_spatial(current, algorithm, 200),
        );
    }
}

/// Splitting the stiffness coefficient between `betaK` and `betaKcomm` is still the same damping on a
/// linear system. This guards the effective matrix: the committed term enters as `a4*beta_k_comm*K_c`
/// next to `(1 + a4*beta_k)*K_t`, and the initial acceleration uses the sum of both.
#[test]
fn split_stiffness_damping_matches_the_combined_coefficient_on_a_linear_system() {
    let split = RayleighDamping::new(0.0, 0.03).with_committed_stiffness(0.02);
    let combined = RayleighDamping::new(0.0, 0.05);
    let algorithm = Some(newton(TangentStrategy::Current));
    assert_histories_match(
        "2D",
        &history_planar(split, algorithm, 100),
        &history_planar(combined, algorithm, 100),
    );
    assert_histories_match(
        "3D",
        &history_spatial(split, algorithm, 100),
        &history_spatial(combined, algorithm, 100),
    );
}

/// The committed tangent is the step-start tangent, held for the whole step. A `Gap` spring with zero gap
/// (stiff in compression, zero stiffness in tension) starts compressed and moving apart fast enough to open
/// within the first step. With the spring open at the end of the step, its force and trial tangent are
/// both 0, so the only stiffness in the step is the closed `K_c = e`:
///
/// `m*a1 + beta_k_comm*e*v1 = 0`, `v1 = v0 + dt/2*(a0 + a1)`, `u1 = u0 + dt*v0 + dt^2/4*(a0 + a1)`,
/// with `a0 = -(beta_k_comm*e*v0 + e*u0)/m` (the spring is closed at `t = 0`).
///
/// Current-tangent damping (`betaK`) would see `K_t = 0` instead and give `a1 = 0`.
#[test]
fn committed_stiffness_damping_uses_the_step_start_tangent_for_the_whole_step() {
    let (e, m, beta, u0, v0) = (100.0, 1.0, 0.02, -0.01, 10.0);
    let a0 = -(beta * e * v0 + e * u0) / m;
    let c = beta * e;
    let a1 = -c * (v0 + DT / 2.0 * a0) / (m + c * DT / 2.0);
    let v1 = v0 + DT / 2.0 * (a0 + a1);
    let u1 = u0 + DT * v0 + DT * DT / 4.0 * (a0 + a1);
    assert!(u1 > 0.0, "the gap must open within the step (u1 = {u1})");
    let expected = [u1, v1, a1];
    let gap = Material::Gap { e, gap: 0.0 };
    let damping = RayleighDamping::NONE.with_committed_stiffness(beta);

    let check = |dim: &str, got: [f64; 3]| {
        for (k, name) in ["u", "v", "a"].iter().enumerate() {
            assert!(
                (got[k] - expected[k]).abs() <= 1e-9 * (1.0 + expected[k].abs()),
                "{dim}: {name} = {}, hand-solved Newmark step gives {}",
                got[k],
                expected[k]
            );
        }
        assert!(
            (got[2] - a1).abs() < 1e-9 && a1.abs() > 1.0,
            "{dim}: the committed damping force must act through the step (a1 = {})",
            got[2]
        );
    };

    let (domain, node) = planar_sdof(gap.clone(), u0, v0);
    let mut planar = TransientAnalysis::new(domain, damping, DT)
        .expect("well-posed")
        .with_algorithm(newton(TangentStrategy::Current), converging());
    planar.step().expect("converges");
    let n = &planar.domain().node(node);
    check("2D", [n.displacement[0], n.velocity[0], n.acceleration[0]]);

    let uy = SpatialDof::Uy as usize;
    let (domain, node) = spatial_sdof(gap, u0, v0);
    let mut spatial: TransientAnalysis3 = TransientAnalysis::new(domain, damping, DT)
        .expect("well-posed")
        .with_algorithm(newton(TangentStrategy::Current), converging());
    spatial.step().expect("converges");
    let n = &spatial.domain().node(node);
    check(
        "3D",
        [n.displacement[uy], n.velocity[uy], n.acceleration[uy]],
    );
}
