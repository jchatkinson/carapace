//! `FiberWall` (Perform-3D style shear-wall panel) against closed-form panel responses.

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{
    Domain3, Element3, Fiber, FiberSection, FiberWall, Material, Node3, Node3Id, WallOutOfPlane,
};

const E: f64 = 4000.;
const T: f64 = 12.;
const B: f64 = 100.;
const H: f64 = 120.;
const GT: f64 = 800. * T;
const ET: f64 = 2000. * T;
const OOP: WallOutOfPlane = WallOutOfPlane {
    bending_thickness: T,
    e: 1000.,
    torsion_thickness: T,
    nu: 0.,
};

/// Ten elastic concrete strips across the length.
fn elastic_section() -> FiberSection {
    let n = 10;
    let w = B / n as f64;
    FiberSection::new(
        (0..n)
            .map(|k| {
                Fiber::new(
                    -B / 2. + w * (k as f64 + 0.5),
                    w * T,
                    Material::Elastic { e: E },
                )
            })
            .collect(),
    )
}

/// `I J K L` of a panel in the X–Z plane at `z0`: bottom nodes fully fixed when `fix_bottom`, top nodes with the `top` DOFs fixed.
fn panel_nodes(d: &mut Domain3, z0: f64, fix_bottom: bool, top: &[usize]) -> [Node3Id; 4] {
    let node = |x: f64, z: f64, fixed: &[usize]| {
        fixed.iter().fold(Node3::new([x, 0., z]), |n, &k| n.fix(k))
    };
    let all = [0, 1, 2, 3, 4, 5];
    let bottom: &[usize] = if fix_bottom { &all } else { &[] };
    [
        d.add_node(node(0., z0, bottom)),
        d.add_node(node(B, z0, bottom)),
        d.add_node(node(0., z0 + H, top)),
        d.add_node(node(B, z0 + H, top)),
    ]
}

fn wall(nodes: [Node3Id; 4], section: FiberSection) -> Element3 {
    Element3::FiberWall(FiberWall::new(nodes, section, GT, ET, OOP))
}

fn solve(d: Domain3, steps: usize) -> Domain3 {
    let mut a = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl {
            increment: 1. / steps as f64,
        })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 50,
        })
        .build(d);
    for _ in 0..steps {
        a.step().unwrap();
    }
    a.into_domain()
}

fn disp(d: &Domain3, n: Node3Id, k: usize) -> f64 {
    d.node(n).displacement[k]
}

/// Equal downward loads on the top: `delta = P h / (E A)`.
#[test]
fn axial() {
    let mut d = Domain3::new();
    let nodes = panel_nodes(&mut d, 0., true, &[]);
    d.add_element(wall(nodes, elastic_section()));
    let p = 1000.;
    for n in [nodes[2], nodes[3]] {
        d.add_nodal_load(d.default_pattern(), n, 2, -p / 2.);
    }
    let d = solve(d, 1);
    let expected = -p * H / (E * B * T);
    for n in [nodes[2], nodes[3]] {
        assert!(
            (disp(&d, n, 2) - expected).abs() < 1e-9 * expected.abs(),
            "{} vs {expected}",
            disp(&d, n, 2)
        );
    }
}

/// Top edge held against vertical movement, horizontal load: pure shear, `delta = V h / (G t b)`.
#[test]
fn shear() {
    let mut d = Domain3::new();
    let nodes = panel_nodes(&mut d, 0., true, &[2]);
    d.add_element(wall(nodes, elastic_section()));
    for n in [nodes[2], nodes[3]] {
        d.add_nodal_load(d.default_pattern(), n, 0, 50.);
    }
    let d = solve(d, 1);
    let expected = 100. * H / (GT * B);
    for n in [nodes[2], nodes[3]] {
        // 1e-5: the token drilling spring (1e-6 of the shear stiffness) carries a sliver of the load.
        assert!(
            (disp(&d, n, 0) - expected).abs() < 1e-5 * expected,
            "{} vs {expected}",
            disp(&d, n, 0)
        );
    }
}

/// A couple on the top edge, top free to sway (so no shear): pure bending, rotation `M h / (E I)`, and the top sways by half
/// the rotation times the height (the rotation is taken at mid-height).
#[test]
fn bending() {
    let mut d = Domain3::new();
    let nodes = panel_nodes(&mut d, 0., true, &[]);
    d.add_element(wall(nodes, elastic_section()));
    let f = 10.;
    for (n, s) in [(nodes[2], -1.), (nodes[3], 1.)] {
        d.add_nodal_load(d.default_pattern(), n, 2, s * f);
    }
    let d = solve(d, 1);
    let ei: f64 = (0..10)
        .map(|k| {
            let y = -B / 2. + 10. * (k as f64 + 0.5);
            E * 10. * T * y * y
        })
        .sum();
    let theta = f * B * H / ei;
    let rot = (disp(&d, nodes[3], 2) - disp(&d, nodes[2], 2)) / B;
    // 1e-5: the token drilling spring.
    assert!((rot - theta).abs() < 1e-5 * theta, "{rot} vs {theta}");
    let sway = disp(&d, nodes[2], 0);
    assert!((sway + theta * H / 2.).abs() < 1e-5 * theta * H, "{sway}");
}

/// A stack of panels as a cantilever loaded out of plane: beam theory with `D b = E b t^3 / 12` (Poisson ratio 0).
#[test]
fn out_of_plane_cantilever() {
    let mut d = Domain3::new();
    let stories = 8;
    let mut bottom = panel_nodes(&mut d, 0., true, &[]);
    d.add_element(wall(bottom, elastic_section()));
    for s in 1..stories {
        let k = d.add_node(Node3::new([0., 0., H * (s + 1) as f64]));
        let l = d.add_node(Node3::new([B, 0., H * (s + 1) as f64]));
        let next = [bottom[2], bottom[3], k, l];
        d.add_element(wall(next, elastic_section()));
        bottom = next;
    }
    let p = 1.;
    for n in [bottom[2], bottom[3]] {
        d.add_nodal_load(d.default_pattern(), n, 1, p / 2.);
    }
    let d = solve(d, 1);
    let height = H * stories as f64;
    let ei = OOP.e * B * T.powi(3) / 12.;
    let expected = p * height.powi(3) / (3. * ei);
    let got = disp(&d, bottom[2], 1);
    assert!(
        (got - expected).abs() < 0.03 * expected,
        "{got} vs {expected}"
    );
}

/// Rigid-body motions strain nothing.
#[test]
fn rigid_motions_are_free() {
    let mut d = Domain3::new();
    let nodes = panel_nodes(&mut d, 0., true, &[0, 1, 2, 3, 4, 5]);
    let id = d.add_element(wall(nodes, elastic_section()));
    d.validate().unwrap();
    let theta = 1e-3;
    for n in nodes {
        let c = d.node(n).coords;
        // In-plane rotation about Y through the origin, plus a translation.
        for (k, v) in [
            (0, 0.3 + theta * c[2]),
            (1, -0.2),
            (2, 0.1 - theta * c[0]),
            (4, theta),
        ] {
            assert!(d.prescribe_displacement(n, k, v));
        }
    }
    let f = d.element_local_force(id);
    let max = f.as_slice()[..24].iter().fold(0f64, |m, x| m.max(x.abs()));
    assert!(max < 1e-6, "rigid motion force {max}");
}

/// Elastic-plastic fibers: the axial capacity is the fibers' yield force.
#[test]
fn fibers_yield() {
    let mut d = Domain3::new();
    let nodes = panel_nodes(&mut d, 0., true, &[2]);
    let fy = 5.;
    let n = 10;
    let w = B / n as f64;
    let section = FiberSection::new(
        (0..n)
            .map(|k| {
                Fiber::new(
                    -B / 2. + w * (k as f64 + 0.5),
                    w * T,
                    Material::elastic_pp(E, fy / E),
                )
            })
            .collect(),
    );
    let id = d.add_element(wall(nodes, section));
    // Push the top down by twice the yield displacement.
    let target = -2. * fy / E * H;
    for n in [nodes[2], nodes[3]] {
        assert!(d.prescribe_displacement(n, 2, target));
    }
    let d = solve(d, 1);
    let f = d.element_local_force(id);
    let axial = f.as_slice()[24];
    assert!(
        (axial + fy * B * T).abs() < 1e-6 * fy * B * T,
        "N = {axial}"
    );
}

/// Nonlinear fibers (`Steel01` and `Concrete01`) with P-delta: the tangent matches a central difference of the resisting force
/// at a state on the elastic branches. Reference: central difference, relative tolerance 1e-6.
#[test]
fn tangent_matches_central_difference() {
    use carapace_core::testkit::{assert_element_tangent_matches_fd, FdConfig};
    use slotmap::SlotMap;
    let mut nodes = SlotMap::with_key();
    let ids =
        [[0., 0., 0.], [B, 0., 0.], [0., 0., H], [B, 0., H]].map(|c| nodes.insert(Node3::new(c)));
    for (n, id) in ids.iter().enumerate() {
        nodes[*id].displacement = [
            1e-3 * n as f64,
            -2e-4 * n as f64,
            -1e-4 * (n / 2) as f64,
            1e-5,
            -2e-5 * n as f64,
            3e-5,
        ];
    }
    let concrete = Material::concrete01(-6., -0.002, -1., -0.005);
    let steel = Material::steel01(60., 29000., 0.01, 0., 1., 0., 1.);
    let section = FiberSection::new(vec![
        Fiber::new(-40., 600., concrete.clone()),
        Fiber::new(-40., 6., steel.clone()),
        Fiber::new(40., 600., concrete),
        Fiber::new(40., 6., steel),
    ]);
    let mut element =
        Element3::FiberWall(FiberWall::new(ids, section, GT, ET, OOP).with_p_delta(true));
    assert_element_tangent_matches_fd(
        &mut element,
        &mut nodes,
        None,
        &FdConfig {
            h_rel: 1e-4,
            h_min: 1e-8,
            tol_abs: 1e-6,
            tol_rel: 1e-6,
        },
    );
}

/// A ramp-wall panel: the bottom edge slopes, the sides stay vertical (heights `H` at `I` and `H + RISE` at `J`).
const RISE: f64 = 30.;

/// Every DOF fixed, so tests prescribe the motion.
fn ramp_nodes(d: &mut Domain3) -> [Node3Id; 4] {
    let node = |x: f64, z: f64| (0..6).fold(Node3::new([x, 0., z]), |n, k| n.fix(k));
    [
        d.add_node(node(0., 0.)),
        d.add_node(node(B, -RISE)),
        d.add_node(node(0., H)),
        d.add_node(node(B, H)),
    ]
}

/// A ramp panel moved rigidly strains nothing, its sloped edge included.
#[test]
fn ramp_panel_rigid_motions_are_free() {
    let mut d = Domain3::new();
    let nodes = ramp_nodes(&mut d);
    let id = d.add_element(wall(nodes, elastic_section()));
    d.validate().unwrap();
    let theta = 1e-3;
    for n in nodes {
        let c = d.node(n).coords;
        for (k, v) in [
            (0, 0.3 + theta * c[2]),
            (1, -0.2),
            (2, 0.1 - theta * c[0]),
            (4, theta),
        ] {
            assert!(d.prescribe_displacement(n, k, v));
        }
    }
    let f = d.element_local_force(id);
    let max = f.as_slice()[..24].iter().fold(0f64, |m, x| m.max(x.abs()));
    assert!(max < 1e-6, "rigid motion force {max}");
}

/// The same vertical strain on both sides of a ramp panel is the section's uniform strain: N = E A eps, no moment.
#[test]
fn ramp_panel_uniform_strain() {
    let mut d = Domain3::new();
    let nodes = ramp_nodes(&mut d);
    let id = d.add_element(wall(nodes, elastic_section()));
    d.validate().unwrap();
    let eps = -1e-4;
    assert!(d.prescribe_displacement(nodes[2], 2, eps * H));
    assert!(d.prescribe_displacement(nodes[3], 2, eps * (H + RISE)));
    let f = d.element_local_force(id);
    let (axial, moment) = (f.as_slice()[24], f.as_slice()[25]);
    let want = E * B * T * eps;
    assert!(
        (axial - want).abs() < 1e-9 * want.abs(),
        "N {axial} vs {want}"
    );
    assert!(moment.abs() < 1e-9 * want.abs() * B, "M {moment}");
}

/// A panel whose sides are not parallel is refused.
#[test]
fn skewed_sides_are_refused() {
    let mut d = Domain3::new();
    let nodes = [
        d.add_node(Node3::new([0., 0., 0.])),
        d.add_node(Node3::new([B, 0., 0.])),
        d.add_node(Node3::new([0., 0., H])),
        d.add_node(Node3::new([B + 0.2 * H, 0., H])),
    ];
    d.add_element(wall(nodes, elastic_section()));
    assert!(d.validate().is_err());
}
