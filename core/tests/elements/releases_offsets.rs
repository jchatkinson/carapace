//! End moment releases (OpenSees `elasticBeamColumn -release` / `-releasez` / `-releasey`) and rigid joint offsets
//! (`geomTransf -jntOffset`) on `ElasticBeamColumn` / `ElasticBeamColumn3` / `DispBeamColumn` / `DispBeamColumn3`.
//! Releases are checked against the closed-form propped-cantilever and pinned-beam end forces and a pinned-beam portal;
//! offsets against the closed-form cantilever with a rigid zone, and against the same member hung from explicit rigid
//! links (`Domain::rigid_link`), which must give the same node displacements and end forces to round-off (1e-9 relative).

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
};
use carapace_core::model::{
    BeamIntegration, DispBeamColumn, DispBeamColumn3, Domain, Domain3, ElasticBeamColumn,
    ElasticBeamColumn3, Element, Element3, Element3Id, ElementId, ElementLoad, ElementLoad3, Fiber,
    Fiber3, GeomTransf, GeomTransf3, JointOffsets, Material, Node, Node3, Node3Id, NodeId,
};

const E: f64 = 200_000.0;
const A: f64 = 5_000.0;
const I: f64 = 8.0e7;

macro_rules! builder {
    ($handler:expr) => {
        AnalysisBuilder::new()
            .constraint_handler($handler)
            .integrator(Integrator::LoadControl { increment: 1.0 })
            .algorithm(Algorithm::Linear)
            .test(ConvergenceTest::NormUnbalance {
                tol: 1e-9,
                max_iter: 10,
            })
    };
}

fn fixed2(x: f64, y: f64) -> Node {
    Node::new([x, y]).fix(0).fix(1).fix(2)
}

fn fixed3(x: [f64; 3]) -> Node3 {
    (0..6).fold(Node3::new(x), |n, d| n.fix(d))
}

fn close(a: f64, b: f64, scale: f64, what: &str) {
    assert!(
        (a - b).abs() <= 1e-9 * scale.abs().max(1e-30),
        "{what}: {a} vs {b}"
    );
}

/// Fixed at i, moment released at j (support j holds translation and rotation, but the member end turns freely): a
/// propped cantilever under a uniform load `w`, so `M_i = wL²/8`, `M_j = 0`, `V_i = 5wL/8`, `V_j = 3wL/8`.
#[test]
fn release_at_j_gives_the_propped_cantilever_2d() {
    let (l, w) = (6_000.0, -2.0);
    let mut domain = Domain::new();
    let i = domain.add_node(fixed2(0.0, 0.0));
    let j = domain.add_node(fixed2(l, 0.0));
    let beam = domain.add_element(Element::ElasticBeamColumn(
        ElasticBeamColumn::new(i, j, E, A, I, GeomTransf::Linear).with_release(2),
    ));
    let pattern = domain.default_pattern();
    domain.add_element_load(pattern, beam, ElementLoad::uniform(0.0, w));
    let mut analysis = builder!(ConstraintHandler::Plain).build(domain);
    analysis.step().unwrap();
    let f = analysis.domain().element_end_force(beam, 1.0);
    let (wl, scale) = (w.abs() * l, w.abs() * l * l);
    close(f[1], 5.0 * wl / 8.0, wl, "V_i");
    close(f[4], 3.0 * wl / 8.0, wl, "V_j");
    close(f[2].abs(), w.abs() * l * l / 8.0, scale, "M_i");
    close(f[5], 0.0, scale, "M_j");
}

/// Released at both ends between two fixed supports: a simply supported beam, end shears `wL/2` and no end moments.
#[test]
fn release_at_both_ends_gives_a_simple_span_2d() {
    let (l, w) = (5_000.0, -3.0);
    let mut domain = Domain::new();
    let i = domain.add_node(fixed2(0.0, 0.0));
    let j = domain.add_node(fixed2(l, 0.0));
    let beam = domain.add_element(Element::ElasticBeamColumn(
        ElasticBeamColumn::new(i, j, E, A, I, GeomTransf::Linear).with_release(3),
    ));
    let pattern = domain.default_pattern();
    domain.add_element_load(pattern, beam, ElementLoad::uniform(0.0, w));
    let mut analysis = builder!(ConstraintHandler::Plain).build(domain);
    analysis.step().unwrap();
    let f = analysis.domain().element_end_force(beam, 1.0);
    let wl = w.abs() * l;
    close(f[1], wl / 2.0, wl, "V_i");
    close(f[4], wl / 2.0, wl, "V_j");
    close(f[2], 0.0, wl * l, "M_i");
    close(f[5], 0.0, wl * l, "M_j");
}

/// A portal whose beam is pinned at both ends (axially stiff): the two fixed-base columns are independent cantilevers
/// sharing a lateral load `P`, so the top sways `(P/2)h³/(3EI)` and the beam carries no moment.
#[test]
fn pinned_beam_portal_sways_as_two_cantilevers_2d() {
    let (h, b, p) = (3_000.0, 6_000.0, 10_000.0);
    let mut domain = Domain::new();
    let base_l = domain.add_node(fixed2(0.0, 0.0));
    let base_r = domain.add_node(fixed2(b, 0.0));
    let top_l = domain.add_node(Node::new([0.0, h]));
    let top_r = domain.add_node(Node::new([b, h]));
    let column = |n0, n1| {
        Element::ElasticBeamColumn(ElasticBeamColumn::new(n0, n1, E, A, I, GeomTransf::Linear))
    };
    domain.add_element(column(base_l, top_l));
    domain.add_element(column(base_r, top_r));
    let beam = domain.add_element(Element::ElasticBeamColumn(
        ElasticBeamColumn::new(top_l, top_r, E, A * 1e6, I, GeomTransf::Linear).with_release(3),
    ));
    domain.load_node(top_l, 0, p);
    let mut analysis = builder!(ConstraintHandler::Plain).build(domain);
    analysis.step().unwrap();
    let expected = (p / 2.0) * h.powi(3) / (3.0 * E * I);
    let d = analysis.domain().node(top_l).displacement[0];
    assert!(
        (d - expected).abs() < 1e-6 * expected,
        "sway {d} vs {expected}"
    );
    let f = analysis.domain().element_local_force(beam);
    assert!(
        f[2].abs() < 1e-6 * p * h && f[5].abs() < 1e-6 * p * h,
        "beam end moments {} {}",
        f[2],
        f[5]
    );
}

/// The 3D propped cantilever on a skew member, released about both local axes at j (`-releasez 2 -releasey 2`), under
/// `wy` and `wz`: each bending plane is a propped cantilever, so `M_i = wL²/8` in both and nothing at j.
#[test]
fn releases_about_both_axes_give_propped_cantilevers_3d() {
    let (wy, wz) = (-2.0, 1.5);
    let xj = [3_000.0, 4_000.0, 12_000.0];
    let l = 13_000.0;
    let mut domain = Domain3::new();
    let i = domain.add_node(fixed3([0.0; 3]));
    let j = domain.add_node(fixed3(xj));
    let beam = ElasticBeamColumn3::new(
        i,
        j,
        E,
        80_000.0,
        A,
        2.0e7,
        4.0e7,
        I,
        GeomTransf3::linear([1.0, 0.0, 0.0]),
    )
    .with_releases(2, 2);
    let beam = domain.add_element(Element3::ElasticBeamColumn3(beam));
    let pattern = domain.default_pattern();
    domain.add_element_load(pattern, beam, ElementLoad3::uniform(0.0, wy, wz));
    let mut analysis = builder!(ConstraintHandler::Plain).build(domain);
    analysis.step().unwrap();
    let f = analysis.domain().element_end_force(beam, 1.0);
    // Local order per end [N, Vy, Vz, T, My, Mz].
    close(f[5].abs(), wy.abs() * l * l / 8.0, wy * l * l, "Mz_i");
    close(f[4].abs(), wz.abs() * l * l / 8.0, wz * l * l, "My_i");
    close(f[11], 0.0, wy * l * l, "Mz_j");
    close(f[10], 0.0, wz * l * l, "My_j");
    close(f[1], 5.0 * wy.abs() * l / 8.0, wy * l, "Vy_i");
}

/// A cantilever of span `L` with a rigid zone `a` at its fixed end and `b` at its tip (the tip load acts at the node, at
/// the end of the arm): the deformable length `l = L - a - b` bends as a cantilever with tip shear `P` and moment `Pb`,
/// and the node moves with the arm, `δ = δ_f + θ_f b`.
#[test]
fn offsets_shorten_a_cantilever_2d() {
    let (len, a, b, p) = (4_000.0, 400.0, 300.0, -5_000.0);
    let mut domain = Domain::new();
    let i = domain.add_node(fixed2(0.0, 0.0));
    let j = domain.add_node(Node::new([len, 0.0]));
    let offsets = JointOffsets::new([a, 0.0], [-b, 0.0]);
    let beam = domain.add_element(Element::ElasticBeamColumn(
        ElasticBeamColumn::new(i, j, E, A, I, GeomTransf::Linear).with_joint_offsets(offsets),
    ));
    domain.load_node(j, 1, p);
    let mut analysis = builder!(ConstraintHandler::Plain).build(domain);
    analysis.step().unwrap();
    let l = len - a - b;
    let ei = E * I;
    let df = p * l.powi(3) / (3.0 * ei) + p * b * l * l / (2.0 * ei);
    let tf = p * l * l / (2.0 * ei) + p * b * l / ei;
    let u = analysis.domain().node(j).displacement;
    close(u[1], df + tf * b, df, "tip deflection");
    close(u[2], tf, tf, "tip rotation");
    // End forces of the deformable part: moment P·b at its tip end, P·(b + l) at its fixed end.
    let f = analysis.domain().element_local_force(beam);
    close(f[5].abs(), (p * b).abs(), p * len, "M at the j face");
    close(f[2].abs(), (p * (b + l)).abs(), p * len, "M at the i face");
}

fn compare_with_links_2d(
    make: impl Fn(&mut Domain, NodeId, NodeId, Option<JointOffsets<2>>) -> ElementId,
) {
    let (di, dj) = ([250.0, 120.0], [-300.0, -80.0]);
    let xi = [0.0, 0.0];
    let xj = [3_000.0, 2_000.0];
    let solve = |explicit: bool| {
        let mut domain = Domain::new();
        let i = domain.add_node(fixed2(xi[0], xi[1]));
        let j = domain.add_node(Node::new(xj));
        let ele = if explicit {
            let fi = domain.add_node(Node::new([xi[0] + di[0], xi[1] + di[1]]));
            let fj = domain.add_node(Node::new([xj[0] + dj[0], xj[1] + dj[1]]));
            domain.rigid_link(i, fi);
            domain.rigid_link(j, fj);
            make(&mut domain, fi, fj, None)
        } else {
            make(&mut domain, i, j, JointOffsets::new(di, dj))
        };
        let pattern = domain.default_pattern();
        domain.add_element_load(pattern, ele, ElementLoad::uniform(0.4, -1.5));
        domain.load_node(j, 0, 2_000.0);
        domain.load_node(j, 1, -3_000.0);
        domain.load_node(j, 2, 1.0e6);
        let mut analysis = builder!(ConstraintHandler::Transformation).build(domain);
        analysis.step().unwrap();
        (
            analysis.domain().node(j).displacement,
            analysis.domain().element_end_force(ele, 1.0),
        )
    };
    let (u_off, f_off) = solve(false);
    let (u_link, f_link) = solve(true);
    let scale = u_link.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for k in 0..3 {
        close(u_off[k], u_link[k], scale, "displacement");
    }
    let fs = f_link
        .as_slice()
        .iter()
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    for k in 0..6 {
        close(f_off[k], f_link[k], fs, "end force");
    }
}

/// An offset elastic (and elastic-fiber `DispBeamColumn`) member in 2D equals the member between the offset points,
/// tied to its nodes by rigid links, with nodal and member loads.
#[test]
fn offset_member_equals_rigid_links_2d() {
    compare_with_links_2d(|d, i, j, o| {
        d.add_element(Element::ElasticBeamColumn(
            ElasticBeamColumn::new(i, j, E, A, I, GeomTransf::Linear).with_joint_offsets(o),
        ))
    });
    let h = 200.0;
    compare_with_links_2d(|d, i, j, o| {
        let fibers = vec![
            Fiber::new(h, A / 2.0, Material::Elastic { e: E }),
            Fiber::new(-h, A / 2.0, Material::Elastic { e: E }),
        ];
        d.add_element(Element::DispBeamColumn(
            DispBeamColumn::new(i, j, fibers, BeamIntegration::Legendre { points: 3 })
                .with_joint_offsets(o),
        ))
    });
}

fn compare_with_links_3d(
    make: impl Fn(&mut Domain3, Node3Id, Node3Id, Option<JointOffsets<3>>) -> Element3Id,
) {
    let (di, dj) = ([0.0, 150.0, -400.0], [120.0, -90.0, 350.0]);
    let xi = [0.0, 0.0, 0.0];
    let xj = [4_000.0, 1_500.0, 800.0];
    let solve = |explicit: bool| {
        let mut domain = Domain3::new();
        let i = domain.add_node(fixed3(xi));
        let j = domain.add_node(Node3::new(xj));
        let ele = if explicit {
            let fi = domain.add_node(Node3::new([xi[0] + di[0], xi[1] + di[1], xi[2] + di[2]]));
            let fj = domain.add_node(Node3::new([xj[0] + dj[0], xj[1] + dj[1], xj[2] + dj[2]]));
            domain.rigid_link(i, fi);
            domain.rigid_link(j, fj);
            make(&mut domain, fi, fj, None)
        } else {
            make(&mut domain, i, j, JointOffsets::new(di, dj))
        };
        let pattern = domain.default_pattern();
        domain.add_element_load(pattern, ele, ElementLoad3::uniform(0.3, -1.2, 0.8));
        for (dof, v) in [2_000.0, -3_000.0, 1_000.0, 2.0e5, -4.0e5, 1.0e6]
            .into_iter()
            .enumerate()
        {
            domain.load_node(j, dof, v);
        }
        let mut analysis = builder!(ConstraintHandler::Transformation).build(domain);
        analysis.step().unwrap();
        (
            analysis.domain().node(j).displacement,
            analysis.domain().element_end_force(ele, 1.0),
        )
    };
    let (u_off, f_off) = solve(false);
    let (u_link, f_link) = solve(true);
    let scale = u_link.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for k in 0..6 {
        close(u_off[k], u_link[k], scale, "displacement");
    }
    let fs = f_link
        .as_slice()
        .iter()
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    for k in 0..12 {
        close(f_off[k], f_link[k], fs, "end force");
    }
}

/// The 3D counterpart, with offsets off the member axis in every direction, for the elastic and fiber members.
#[test]
fn offset_member_equals_rigid_links_3d() {
    let vec_xz = [0.0, 0.0, 1.0];
    compare_with_links_3d(|d, i, j, o| {
        let e = ElasticBeamColumn3::new(
            i,
            j,
            E,
            80_000.0,
            A,
            2.0e7,
            4.0e7,
            I,
            GeomTransf3::linear(vec_xz),
        )
        .with_joint_offsets(o);
        d.add_element(Element3::ElasticBeamColumn3(e))
    });
    let (hy, hz) = (150.0, 100.0);
    compare_with_links_3d(|d, i, j, o| {
        let fibers = [(hy, hz), (hy, -hz), (-hy, hz), (-hy, -hz)]
            .map(|(y, z)| Fiber3::new(y, z, A / 4.0, Material::Elastic { e: E }))
            .to_vec();
        let e = DispBeamColumn3::new(
            i,
            j,
            80_000.0,
            2.0e7,
            vec_xz,
            fibers,
            BeamIntegration::Legendre { points: 3 },
        )
        .with_joint_offsets(o);
        d.add_element(Element3::DispBeamColumn3(e))
    });
}
