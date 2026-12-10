//! `ShellT3` (the shear-deformable ANDeS/MITC3 triangle) against OpenSees `ASDShellT3` (default 3-point rule) and
//! closed-form checks. OpenSees references are from OpenSeesPy 3.8.0 (`ASDShellT3` + `ElasticMembranePlateSection`)
//! on the exact models built here; the tolerance is 1e-8 relative to the largest value. `ASDShellT3` takes no
//! element loads (no self-weight, no surface load), so the loads are checked against closed forms.

use carapace_core::analysis::{
    Algorithm, Analysis, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
};
use carapace_core::model::{
    Domain3, Element3, Element3Id, ElementLoad3, Node3, Node3Id, Shell3, ShellModifiers,
    ShellSection, ShellT3,
};

type A = Analysis<3, 6, Node3Id, Element3>;

fn solve(domain: Domain3) -> A {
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
    analysis
}

fn check(name: &str, got: &[f64], want: &[f64], scale: f64) {
    assert_eq!(got.len(), want.len(), "{name}: length");
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        assert!(
            (g - w).abs() <= 1e-8 * scale,
            "{name}[{i}]: got {g}, want {w}"
        );
    }
}

/// Three distorted triangles on the tilted plane `z = 0.3 x + 0.1 y`, nodes 1 and 4 clamped, point loads on
/// nodes 3 and 5 (the `Shell3` patch of `shell3.rs`).
fn patch() -> (A, Vec<Node3Id>, Vec<Element3Id>) {
    let mut domain = Domain3::new();
    let xy = [(0.0, 0.0), (2.0, 0.2), (2.3, 1.7), (-0.1, 1.4), (4.2, 0.1)];
    let ids: Vec<Node3Id> = xy
        .iter()
        .enumerate()
        .map(|(i, &(x, y))| {
            let node = Node3::new([x, y, 0.3 * x + 0.1 * y]);
            domain.add_node(if i == 0 || i == 3 {
                (0..6).fold(node, |n, d| n.fix(d))
            } else {
                node
            })
        })
        .collect();
    let section = ShellSection::elastic_membrane_plate(3e4, 0.25, 0.4, 2e-3).unwrap();
    let elements: Vec<Element3Id> = [[0, 1, 2], [0, 2, 3], [1, 4, 2]]
        .iter()
        .map(|t| {
            domain.add_element(Element3::ShellT3(ShellT3::new(
                [ids[t[0]], ids[t[1]], ids[t[2]]],
                section.clone(),
            )))
        })
        .collect();
    for (dof, v) in [1.0, -2.0, 3.0, 0.5, -0.7, 0.2].into_iter().enumerate() {
        domain.load_node(ids[4], dof, v);
    }
    for (dof, v) in [-0.5, 1.5, -4.0, 0.1, 0.3, -0.9].into_iter().enumerate() {
        domain.load_node(ids[2], dof, v);
    }
    (solve(domain), ids, elements)
}

/// Displacements, clamp reactions, and the first triangle's three Gauss-point strains and resultants (membrane,
/// bending and the stabilized MITC3 shear) for two distorted, tilted triangles under point loads.
#[test]
fn triangle_patch_matches_opensees() {
    let (analysis, ids, elements) = patch();
    let domain = analysis.domain();
    let u: Vec<f64> = [2, 3, 5]
        .iter()
        .flat_map(|&n| domain.node(ids[n - 1]).displacement)
        .collect();
    #[rustfmt::skip]
    let want_u = [
        -0.014866667659308613, -0.006497609240595434, 0.045993095360450764, -0.019251263855188022, -0.043400395083203855, -0.012037279573817639,
        -0.004745603699896815, -0.004539152460390692, 0.021087277545797683, -0.03110033132107992, -0.03693394059324752, -0.014987060301322793,
        -0.0691970979752536, -0.03346605783328138, 0.22106066333183774, -0.03140836518421958, -0.10729246296831074, -0.026657165233709628,
    ];
    check("u", &u, &want_u, 0.23);
    let r: Vec<f64> = [1, 4]
        .iter()
        .flat_map(|&n| (0..6).map(move |d| (n, d)))
        .map(|(n, d)| domain.reaction(ids[n - 1], d, 1.0))
        .collect();
    #[rustfmt::skip]
    let want_r = [
        3.5703149512251406, -0.2886871531770583, -5.188671978130127, -3.6390002871796128, 4.950501965894212, -1.3580100254997398,
        -4.07031495122517, 0.7886871531770981, 6.188671978130191, -0.28838489535321954, -2.161634519072676, 0.6384378091023608,
    ];
    check("reaction", &r, &want_r, 6.2);
    #[rustfmt::skip]
    let stresses = [
        [-2.7455833681745476, 0.32433922387768677, -0.7673718281424577, -3.2097200297360953, -0.21712125768981771, 1.5527762029957144, 3.5284957470172222, -0.22321445035311738],
        [-0.0302859735441256, 1.7026884559708477, -1.2182540660724808, -3.2097200297360953, -0.21712125768981771, 1.5527762029957144, 3.7799640315262324, -0.6695699234863249],
        [-6.053204626843804, -1.3931111802883087, 0.4042281989061921, -3.2097200297360953, -0.21712125768981771, 1.5527762029957144, 3.5284957470172196, -0.5840372149753668],
    ];
    #[rustfmt::skip]
    let strains = [
        [-0.0002355556811786641, 8.42279221601103e-05, -0.00015986913086301203, 0.019721498220710253, -0.003658179685901288, -0.024262128171808037, 0.0008821239367543056, -5.5803612588279346e-05],
        [-3.799650729473646e-05, 0.0001425216624464066, -0.0002538029304317668, 0.019721498220710253, -0.003658179685901288, -0.024262128171808037, 0.0009449910078815581, -0.00016739248087158123],
        [-0.00047541056931431054, 1.0015831368553527e-05, 8.421420810545669e-05, 0.019721498220710253, -0.003658179685901288, -0.024262128171808037, 0.0008821239367543049, -0.0001460093037438417],
    ];
    let responses = domain.element_shell_responses(elements[0]).unwrap();
    assert_eq!(responses.len(), 3);
    for (g, response) in responses.iter().enumerate() {
        check(
            &format!("resultant {g}"),
            &response.resultant,
            &stresses[g],
            6.1,
        );
        check(&format!("strain {g}"), &response.strain, &strains[g], 0.025);
    }
}

/// A simply supported `n x n` square plate (`a = 1`, `E = 1e4`, `nu = 0.3`) of triangles, `w` fixed on the edges and
/// the rotations free, under a unit pressure lumped to the nodes. Returns the centre deflection.
fn plate(h: f64, n: usize, element: fn([Node3Id; 3], ShellSection) -> Element3) -> f64 {
    let mut domain = Domain3::new();
    let section = ShellSection::elastic_membrane_plate(1e4, 0.3, h, 0.0).unwrap();
    let step = 1.0 / n as f64;
    let mut ids = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let mut node = Node3::new([i as f64 * step, j as f64 * step, 0.0]);
            if i == 0 || i == n || j == 0 || j == n {
                node = node.fix(2);
            }
            if (i, j) == (0, 0) {
                node = node.fix(0).fix(1).fix(5);
            }
            if (i, j) == (n, 0) {
                node = node.fix(1);
            }
            ids.push(domain.add_node(node));
        }
    }
    let at = |i: usize, j: usize| ids[i * (n + 1) + j];
    for i in 0..n {
        for j in 0..n {
            let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            domain.add_element(element([q[0], q[1], q[2]], section.clone()));
            domain.add_element(element([q[0], q[2], q[3]], section.clone()));
        }
    }
    for i in 0..=n {
        for j in 0..=n {
            let edge = |k: usize| if k == 0 || k == n { 0.5 } else { 1.0 };
            domain.load_node(at(i, j), 2, -step * step * edge(i) * edge(j));
        }
    }
    let analysis = solve(domain);
    -analysis.domain().node(at(n / 2, n / 2)).displacement[2]
}

fn shell_t3(nodes: [Node3Id; 3], section: ShellSection) -> Element3 {
    Element3::ShellT3(ShellT3::new(nodes, section))
}

fn shell3(nodes: [Node3Id; 3], section: ShellSection) -> Element3 {
    Element3::Shell3(Shell3::new(nodes, section))
}

/// A thick (`a / h = 5`) simply supported plate, 8x8 cells of two triangles: the centre deflection matches OpenSees,
/// and transverse shear makes it about 30 % larger than the Kirchhoff `Shell3`.
#[test]
fn thick_plate_matches_opensees_and_includes_shear() {
    let w = plate(0.2, 8, shell_t3);
    check("w", &[w], &[0.0007137443883370707], 7.2e-4);
    let kirchhoff = plate(0.2, 8, shell3);
    assert!(w / kirchhoff > 1.25, "{w} vs {kirchhoff}");
}

/// A thin (`a / h = 1000`) simply supported plate, 16x16 cells: no shear locking. The centre deflection matches
/// OpenSees and is within 0.3 % of the thin-plate Navier value `0.004062 p a^4 / D`.
#[test]
fn thin_plate_does_not_lock() {
    let h = 1e-3;
    let w = plate(h, 16, shell_t3);
    check("w", &[w], &[4426.606950969928], 4427.0);
    let d = 1e4 * h.powi(3) / 12.0 / (1.0 - 0.3 * 0.3);
    let navier = 0.004062 / d;
    assert!((w / navier - 1.0).abs() < 3e-3, "{w} vs {navier}");
}

/// Constant-strain and constant-curvature patch test: an irregular flat mesh whose boundary nodes are held at an
/// exact field (linear membrane displacements with the matching rigid drilling rotation, quadratic `w` with
/// `theta_x = w,y` and `theta_y = -w,x`) reproduces the field at the interior nodes, with the field's membrane strain
/// and curvature (rotated into each triangle's local axes, `e1` along its first edge) and zero transverse shear at
/// every Gauss point (tolerance 1e-10).
#[test]
fn patch_test_is_exact_on_an_irregular_mesh() {
    let (ex, ey, gxy, rot) = (1e-3, -4e-4, 6e-4, 2e-4);
    let (kx, ky, kxy) = (2e-3, -1e-3, 5e-4);
    let field = |x: f64, y: f64| {
        let w = 0.5 * kx * x * x + 0.5 * ky * y * y + kxy * x * y;
        let (wx, wy) = (kx * x + kxy * y, ky * y + kxy * x);
        [
            ex * x + (0.5 * gxy - rot) * y,
            ey * y + (0.5 * gxy + rot) * x,
            w,
            wy,
            -wx,
            rot,
        ]
    };
    let n = 3;
    let mut domain = Domain3::new();
    let mut ids = Vec::new();
    let mut coords = Vec::new();
    let mut interior = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let boundary = i == 0 || i == n || j == 0 || j == n;
            let (mut x, mut y) = (i as f64, j as f64 * 0.8);
            if !boundary {
                x += 0.13 * (i as f64 - 1.4) + 0.07 * j as f64;
                y += 0.11 * (j as f64 - 1.6) - 0.05 * i as f64;
            }
            let mut node = Node3::new([x, y, 0.0]);
            if boundary {
                node.displacement = field(x, y);
                node = (0..6).fold(node, |n, d| n.fix(d));
            }
            let id = domain.add_node(node);
            coords.push([x, y]);
            if !boundary {
                interior.push((id, [x, y]));
            }
            ids.push(id);
        }
    }
    let section = ShellSection::elastic_membrane_plate(3e4, 0.2, 0.3, 0.0).unwrap();
    let at = |i: usize, j: usize| i * (n + 1) + j;
    let mut elements = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            let pairs = if (i + j) % 2 == 0 {
                [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
            } else {
                [[q[0], q[1], q[3]], [q[1], q[2], q[3]]]
            };
            for t in pairs {
                let e = domain.add_element(shell_t3(t.map(|k| ids[k]), section.clone()));
                let (a, b) = (coords[t[0]], coords[t[1]]);
                elements.push((e, (b[1] - a[1]).atan2(b[0] - a[0])));
            }
        }
    }
    let analysis = solve(domain);
    let domain = analysis.domain();
    for (id, [x, y]) in interior {
        check(
            "interior",
            &domain.node(id).displacement,
            &field(x, y),
            1e-2,
        );
    }
    // A strain `(xx, yy, engineering xy)` in axes rotated by `angle`.
    let rotate = |[xx, yy, xy]: [f64; 3], angle: f64| {
        let (s, c) = angle.sin_cos();
        [
            xx * c * c + yy * s * s + xy * c * s,
            xx * s * s + yy * c * c - xy * c * s,
            2.0 * (yy - xx) * c * s + xy * (c * c - s * s),
        ]
    };
    for (e, angle) in elements {
        let [m0, m1, m2] = rotate([ex, ey, gxy], angle);
        let [k0, k1, k2] = rotate([kx, ky, 2.0 * kxy], angle);
        let want = [m0, m1, m2, k0, k1, k2, 0.0, 0.0];
        for response in domain.element_shell_responses(e).unwrap() {
            check("strain", &response.strain, &want, 1e-2);
        }
    }
}

/// A pressure is a consistent load: the clamp reactions sum to `-p A e3`; a body acceleration loads `rho h A b`.
#[test]
fn pressure_and_body_resultants() {
    let corners = [[0.0, 0.0, 0.0], [2.0, 0.3, 0.6], [0.4, 1.5, 0.5]];
    let (rho, h, p, b) = (2.5, 0.3, 1.7, [0.4, -0.2, -9.81]);
    let mut domain = Domain3::new();
    let ids = corners.map(|c| domain.add_node((0..6).fold(Node3::new(c), |n, d| n.fix(d))));
    let section = ShellSection::elastic_membrane_plate(3e4, 0.2, h, rho).unwrap();
    let e = domain.add_element(shell_t3(ids, section));
    let pattern = domain.default_pattern();
    domain.add_element_load(pattern, e, ElementLoad3::pressure(p));
    domain.add_element_load(pattern, e, ElementLoad3::body(b[0], b[1], b[2]));
    let analysis = solve(domain);
    let v = |i: usize, j: usize| {
        let c = |k: usize| corners[j][k] - corners[0][k];
        [c(0), c(1), c(2)][i]
    };
    let (a1, a2) = ([v(0, 1), v(1, 1), v(2, 1)], [v(0, 2), v(1, 2), v(2, 2)]);
    let cross = [
        a1[1] * a2[2] - a1[2] * a2[1],
        a1[2] * a2[0] - a1[0] * a2[2],
        a1[0] * a2[1] - a1[1] * a2[0],
    ];
    let norm = (cross[0].powi(2) + cross[1].powi(2) + cross[2].powi(2)).sqrt();
    let area = 0.5 * norm;
    for d in 0..3 {
        let total: f64 = ids
            .iter()
            .map(|&id| analysis.domain().reaction(id, d, 1.0))
            .sum();
        let want = -(p * area * cross[d] / norm + rho * h * area * b[d]);
        check(&format!("reaction {d}"), &[total], &[want], 10.0);
    }
}

/// Stiffness modifiers: equal factors `c` on all eight terms equal scaling `E` by `c` (the shear stabilization
/// depends only on the thickness), and `v13`/`v23` act on the transverse shear.
#[test]
fn modifiers_scale_the_response() {
    let run = |e: f64, k: ShellModifiers| {
        let mut domain = Domain3::new();
        let xy = [(0.0, 0.0), (2.0, 0.2), (2.3, 1.7), (-0.1, 1.4)];
        let ids: Vec<Node3Id> = xy
            .iter()
            .enumerate()
            .map(|(i, &(x, y))| {
                let node = Node3::new([x, y, 0.3 * x]);
                domain.add_node(if i % 3 == 0 {
                    (0..6).fold(node, |n, d| n.fix(d))
                } else {
                    node
                })
            })
            .collect();
        let section = ShellSection::elastic_membrane_plate_modified(e, 0.25, 0.8, 0.0, k).unwrap();
        for t in [[0, 1, 2], [0, 2, 3]] {
            domain.add_element(shell_t3([ids[t[0]], ids[t[1]], ids[t[2]]], section.clone()));
        }
        for (dof, v) in [0.3, -0.2, 1.0, 0.1, -0.2, 0.05].into_iter().enumerate() {
            domain.load_node(ids[2], dof, v);
        }
        let analysis = solve(domain);
        analysis.domain().node(ids[2]).displacement
    };
    let c = 0.35;
    let uniform = ShellModifiers {
        f11: c,
        f22: c,
        f12: c,
        m11: c,
        m22: c,
        m12: c,
        v13: c,
        v23: c,
    };
    check(
        "uniform",
        &run(3e4, uniform),
        &run(3e4 * c, ShellModifiers::default()),
        1e-2,
    );
    let soft_shear = ShellModifiers {
        v13: 0.2,
        v23: 0.2,
        ..ShellModifiers::default()
    };
    let (stiff, soft) = (run(3e4, ShellModifiers::default()), run(3e4, soft_shear));
    assert!(
        soft[2].abs() > 1.01 * stiff[2].abs(),
        "{soft:?} vs {stiff:?}"
    );
}
