//! Newmark average acceleration on Chopra's SDOF examples (Chopra, "Dynamics of Structures", 4th ed., Examples 5.3 to
//! 5.6), as tabulated in OpenSees' verification script `EXAMPLES/verification/NewmarkIntegrator.tcl`: `m = 0.2533`,
//! `k = 10`, 5% mass-proportional damping, a half-sine pulse `p(t) = 10 sin(pi t / 0.6)` for `t <= 0.6`, `dt = 0.1`.
//! The nonlinear examples make the spring elastic-perfectly plastic, yielding at `u = 0.75`, and iterate within each
//! step. The tabulated values are hand results to four decimals; as in the OpenSees script, displacements must
//! agree to 1e-3, and velocities and accelerations here are also checked, to 2e-3 and 1e-2. The examples' Newmark
//! linear-acceleration variant is not tested: Carapace's Newmark is average acceleration only.
//!
//! Three values in the OpenSees script are misprinted and are corrected here: the velocities 4.4260 at `t = 0.4`
//! (linear) and -2.960 at `t = 0.8` (nonlinear), and the nonlinear displacement 1.415 at `t = 1.0` (the script checks
//! only the first nine nonlinear steps). The script's own neighbouring values give 4.7260, -2.9690 and 1.1415 through
//! the average-acceleration updates `v1 = v0 + dt (a0 + a1) / 2` and `u1 = u0 + dt v0 + dt^2 (a0 + a1) / 4`, and the
//! next step's tabulated velocity follows only from the corrected value. Every other tabulated entry satisfies those
//! updates to 1e-3.

use std::f64::consts::PI;

use carapace_core::analysis::{
    Algorithm, ConvergenceTest, RayleighDamping, TangentStrategy, TransientAnalysis,
};
use carapace_core::model::{Domain, Element, LoadSeries, Material, Node, ZeroLength};

const M: f64 = 0.2533;
const K: f64 = 10.0;
const DT: f64 = 0.1;

/// Runs ten steps and returns `(u, v, a)` after each.
fn run(material: Material, algorithm: Option<Algorithm>) -> Vec<[f64; 3]> {
    let mut domain = Domain::new();
    let ground = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let mass = domain.add_node(Node::new([0.0, 0.0]).fix(1).fix(2).with_mass(0, M));
    domain.add_element(Element::ZeroLength(
        ZeroLength::new(ground, mass).with_material(0, material),
    ));
    // The pulse sampled at the step times (exact there, which is all Newmark uses); zero from t = 0.6 on.
    let times: Vec<f64> = (0..=6).map(|i| i as f64 * DT).collect();
    let factors = times.iter().map(|t| 10.0 * (PI * t / 0.6).sin()).collect();
    let pattern = domain.add_load_pattern(LoadSeries::Path { times, factors });
    domain.add_nodal_load(pattern, mass, 0, 1.0);

    let damping = RayleighDamping::new(2.0 * 0.05 * (K / M).sqrt(), 0.0);
    let mut analysis = TransientAnalysis::new(domain, damping, DT).expect("well-posed SDOF");
    if let Some(algorithm) = algorithm {
        let test = ConvergenceTest::NormUnbalance {
            tol: 1e-10,
            max_iter: 50,
        };
        analysis = analysis.with_algorithm(algorithm, test);
    }
    (0..10)
        .map(|step| {
            analysis
                .step()
                .unwrap_or_else(|e| panic!("step {step}: {e:?}"));
            let node = analysis.domain().node(mass);
            [node.displacement[0], node.velocity[0], node.acceleration[0]]
        })
        .collect()
}

fn check(name: &str, got: &[[f64; 3]], u: [f64; 10], v: [f64; 10], a: [f64; 10]) {
    for (i, g) in got.iter().enumerate() {
        let t = (i + 1) as f64 * DT;
        for (label, value, want, tol) in [
            ("u", g[0], u[i], 1e-3),
            ("v", g[1], v[i], 2e-3),
            ("a", g[2], a[i], 1e-2),
        ] {
            assert!(
                (value - want).abs() <= tol,
                "{name} t={t:.1}: {label} = {value}, Chopra {want}"
            );
        }
    }
}

/// Linear system (average acceleration, one solve per step).
#[test]
fn linear_sdof_matches_chopra() {
    check(
        "linear",
        &run(Material::Elastic { e: K }, None),
        [
            0.0437, 0.2326, 0.6121, 1.0825, 1.4309, 1.4231, 0.9622, 0.1908, -0.6044, -1.1442,
        ],
        [
            0.8733, 2.9057, 4.6833, 4.7260, 2.2421, -2.3996, -6.8192, -8.6092, -7.2932, -3.5026,
        ],
        [
            17.4666, 23.1801, 12.3719, -11.5175, -38.1611, -54.6722, -33.6997, -2.1211, 28.4423,
            47.3701,
        ],
    );
}

const NONLINEAR_U: [f64; 10] = [
    0.0437, 0.2326, 0.6121, 1.1143, 1.6214, 1.9891, 2.0951, 1.9240, 1.5602, 1.1415,
];
const NONLINEAR_V: [f64; 10] = [
    0.8733, 2.9057, 4.6833, 5.3624, 4.7792, 2.5742, -0.4534, -2.9690, -4.3075, -4.0668,
];
const NONLINEAR_A: [f64; 10] = [
    17.4666, 23.1801, 12.3719, 1.2103, -12.8735, -31.2270, -29.3242, -20.9876, -5.7830, 10.5962,
];

/// Elastic-perfectly plastic spring (yield at `u = 0.75`), Newton iteration with the current tangent.
#[test]
fn elastoplastic_sdof_newton_matches_chopra() {
    let newton = Algorithm::Newton {
        tangent: TangentStrategy::Current,
        line_search: None,
    };
    check(
        "Newton",
        &run(Material::elastic_pp(K, 0.75), Some(newton)),
        NONLINEAR_U,
        NONLINEAR_V,
        NONLINEAR_A,
    );
}

/// The same with modified Newton (the tangent formed once at the start of each step), which converges to the same
/// response.
#[test]
fn elastoplastic_sdof_modified_newton_matches_chopra() {
    let modified = Algorithm::Newton {
        tangent: TangentStrategy::ReuseAtStepStart,
        line_search: None,
    };
    check(
        "modified Newton",
        &run(Material::elastic_pp(K, 0.75), Some(modified)),
        NONLINEAR_U,
        NONLINEAR_V,
        NONLINEAR_A,
    );
}
