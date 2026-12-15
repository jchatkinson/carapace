//! The pinched cylinder (`R = 300`, `L = 600`, `t = 3`, `E = 3e6`, `nu = 0.3`, rigid end diaphragms, two opposite
//! unit loads at mid-length) on `Shell4`, `Shell3` and `ShellT3`, as an octant model. The reference deflection under
//! the load, `164.24 P / (E t)`, is the value OpenSees' verification script `EXAMPLES/verification/PinchedCylinder.tcl`
//! uses, which it attributes to Lindberg, Olson and Cowper (1969). The meshes are also compared with OpenSeesPy 3.8.0
//! (`ShellMITC4`, `ShellDKGT`, `ASDShellT3` with `ElasticMembranePlateSection`) at 1e-8 relative; the references
//! come from `comparison/pinched_cylinder.py`, which builds the same meshes.

use std::f64::consts::FRAC_PI_2;

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
};
use carapace_core::model::{Domain3, Element3, Node3, Shell3, Shell4, ShellSection, ShellT3};

const R: f64 = 300.0;
const HALF: f64 = 300.0;
const T: f64 = 3.0;
const E: f64 = 3.0e6;

#[derive(Clone, Copy, Debug)]
enum Kind {
    Shell4,
    Shell3,
    ShellT3,
}

/// Octant: `theta` from 0 (on +x) to pi/2 (on +z), `y` from the diaphragm (`y = 0`) to mid-length (`y = L/2`), an
/// `n x n` mesh (quads, or each quad split along its first diagonal), `P/4` downward at `(0, L/2, R)`. Returns the
/// deflection under the load.
fn deflection(kind: Kind, n: usize) -> f64 {
    let mut domain = Domain3::new();
    let mut ids = Vec::new();
    for i in 0..=n {
        let a = FRAC_PI_2 * i as f64 / n as f64;
        for j in 0..=n {
            let node = Node3::new([R * a.cos(), HALF * j as f64 / n as f64, R * a.sin()]);
            let fixed = [
                (i == 0, &[2, 3, 4][..]), // symmetry plane z = 0
                (i == n, &[0, 4, 5]),     // symmetry plane x = 0
                (j == 0, &[0, 2]),        // rigid diaphragm
                (j == n, &[1, 3, 5]),     // symmetry plane y = L/2
            ];
            let node = fixed
                .iter()
                .filter(|(on, _)| *on)
                .flat_map(|(_, dofs)| dofs.iter())
                .fold(node, |node, &d| node.fix(d));
            ids.push(domain.add_node(node));
        }
    }
    let section = ShellSection::elastic_membrane_plate(E, 0.3, T, 0.0).unwrap();
    let at = |i: usize, j: usize| ids[i * (n + 1) + j];
    for i in 0..n {
        for j in 0..n {
            let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            let tris = [[q[0], q[1], q[2]], [q[0], q[2], q[3]]];
            match kind {
                Kind::Shell4 => {
                    domain.add_element(Element3::Shell4(Shell4::new(q, section.clone())));
                }
                Kind::Shell3 => tris.into_iter().for_each(|t| {
                    domain.add_element(Element3::Shell3(Shell3::new(t, section.clone())));
                }),
                Kind::ShellT3 => tris.into_iter().for_each(|t| {
                    domain.add_element(Element3::ShellT3(ShellT3::new(t, section.clone())));
                }),
            }
        }
    }
    let load = at(n, n);
    domain.load_node(load, 2, -0.25);
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 5,
        })
        .build(domain);
    analysis.step().expect("linear solve");
    analysis.domain().node(load).displacement[2]
}

/// Matches OpenSees on the 8x8 and 16x16 meshes (1e-8 relative) and converges to `164.24 P / (E t)` from below,
/// reaching `ratio_16` of it at 16x16 (checked to within 1.5%).
fn check(kind: Kind, opensees_8: f64, opensees_16: f64, ratio_16: f64) {
    let exact = -164.24 / (E * T);
    let ratios: Vec<f64> = [(4, None), (8, Some(opensees_8)), (16, Some(opensees_16))]
        .into_iter()
        .map(|(n, reference)| {
            let w = deflection(kind, n);
            if let Some(want) = reference {
                assert!(
                    (w - want).abs() <= 1e-8 * want.abs(),
                    "{kind:?} {n}x{n}: {w} vs OpenSees {want}"
                );
            }
            w / exact
        })
        .collect();
    assert!(
        ratios.windows(2).all(|p| p[0] < p[1]) && (ratios[2] - ratio_16).abs() < 0.015,
        "{kind:?}: w / reference = {ratios:?}"
    );
}

/// `Shell4` against `ShellMITC4`: 92.5% of the reference at 16x16 (OpenSees reaches 98.8% at 32x32, left out to
/// keep the test fast).
#[test]
fn shell4_pinched_cylinder() {
    check(
        Kind::Shell4,
        -1.3290273048065393e-05,
        -1.6881573966628816e-05,
        0.925,
    );
}

/// `Shell3` against `ShellDKGT`: 98.1% of the reference at 16x16 (99.8% at 32x32 in OpenSees).
#[test]
fn shell3_pinched_cylinder() {
    check(
        Kind::Shell3,
        -1.6184360979018855e-05,
        -1.7906138312321067e-05,
        0.981,
    );
}

/// `ShellT3` against `ASDShellT3`: 93.0% of the reference at 16x16 (98.4% at 32x32 in OpenSees). The
/// shear-deformable triangle converges more slowly than the Kirchhoff `Shell3` in this bending-dominated problem.
#[test]
fn shell_t3_pinched_cylinder() {
    check(
        Kind::ShellT3,
        -1.4405173819226077e-05,
        -1.69738647690367e-05,
        0.930,
    );
}
