//! `JoistFloor` (one-way joist floor, 3D, Z up) against closed-form beam statics (simple and continuous spans, cantilevers,
//! skewed supports), against an explicit `ElasticBeamColumn3` model (a joist on a spring support), and its input errors.
//! Reactions and displacements to 1e-9 relative.

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
};
use carapace_core::model::{
    joist_lines, Domain3, ElasticBeamColumn3, Element3, ElementLoad3, FloorJoists, FloorNode,
    GeomTransf3, JoistContinuity, JoistFloor, JoistFloorLayout, Material, Node3, Node3Id,
    ZeroLength3,
};

fn layout(
    outline: &[[f64; 2]],
    spacing: f64,
    continuity: JoistContinuity,
    joists: FloorJoists,
) -> JoistFloorLayout {
    JoistFloorLayout {
        up: 2,
        outline: outline.to_vec(),
        level: 0.,
        angle: 0.,
        spacing,
        ei: 1000.,
        continuity,
        joists,
    }
}

fn rect(x: f64, y: f64) -> Vec<[f64; 2]> {
    vec![[0., 0.], [x, 0.], [x, y], [0., y]]
}

/// A node held in plan (and in rotation); `fixed` also holds it vertically.
fn node(d: &mut Domain3, p: [f64; 3], fixed: bool) -> FloorNode<Node3Id> {
    let n = Node3::new(p).fix(0).fix(1).fix(3).fix(4).fix(5);
    let id = d.add_node(if fixed { n.fix(2) } else { n });
    FloorNode {
        node: id,
        coords: p,
    }
}

/// A support line along Y at `x`, its nodes at `ys`.
fn line(d: &mut Domain3, x: f64, ys: &[f64], fixed: bool) -> Vec<FloorNode<Node3Id>> {
    ys.iter().map(|y| node(d, [x, *y, 0.], fixed)).collect()
}

fn solve(d: Domain3) -> carapace_core::analysis::Analysis<3, 6, Node3Id, Element3> {
    let mut a = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1. })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-12,
            max_iter: 4,
        })
        .build(d);
    a.step().unwrap();
    a
}

fn close(a: f64, b: f64, scale: f64, what: &str) {
    assert!(
        (a - b).abs() <= 1e-9 * scale.abs().max(1.),
        "{what}: {a} vs {b}"
    );
}

/// Floor of `xs` supports (lines along Y over width `y`), pressure `p`; returns each line's total downward reaction from the
/// element's end force (Static: `−pF`, the supports carry the floor) and the response.
fn line_totals(
    xs: &[f64],
    len: f64,
    y: f64,
    spacing: f64,
    c: JoistContinuity,
    joists: FloorJoists,
    p: f64,
) -> (Vec<f64>, carapace_core::model::JoistFloorResponse) {
    let mut d = Domain3::new();
    let ys = [0., y / 2., y];
    let lines: Vec<_> = xs.iter().map(|x| line(&mut d, *x, &ys, true)).collect();
    let ids: Vec<Vec<Node3Id>> = lines
        .iter()
        .map(|l| l.iter().map(|n| n.node).collect())
        .collect();
    let floor = JoistFloor::new(layout(&rect(len, y), spacing, c, joists), lines, vec![]).unwrap();
    let order: Vec<Node3Id> = floor.nodes().to_vec();
    let e = d.add_element(Element3::JoistFloor(floor));
    let pattern = d.default_pattern();
    d.add_element_load(pattern, e, ElementLoad3::pressure(p));
    let a = solve(d);
    let f = a.domain().element_end_force(e, 1.);
    let totals = ids
        .iter()
        .map(|l| {
            l.iter()
                .map(|id| f[order.iter().position(|o| o == id).unwrap()])
                .sum()
        })
        .collect();
    (
        totals,
        a.domain().element_joist_floor_response(e, 1.).unwrap(),
    )
}

/// A 3.6 × 2.4 floor on two walls, w = 2: each wall `wL/2` = 3.6 per length (8.64 total); with nodes at 0, 1.2, 2.4 the
/// line-averaged bearing lumps 2.16, 4.32, 2.16. Joist moment `p s² / 8` per joist width.
#[test]
fn simple_span_rectangle_static() {
    let mut d = Domain3::new();
    let ys = [0., 1.2, 2.4];
    let lines = vec![line(&mut d, 0., &ys, true), line(&mut d, 3.6, &ys, true)];
    let floor = JoistFloor::new(
        layout(
            &rect(3.6, 2.4),
            0.4,
            JoistContinuity::Simple,
            FloorJoists::Static,
        ),
        lines,
        vec![],
    )
    .unwrap();
    let e = d.add_element(Element3::JoistFloor(floor));
    let pattern = d.default_pattern();
    d.add_element_load(pattern, e, ElementLoad3::pressure(2.));
    let a = solve(d);
    let f = a.domain().element_end_force(e, 1.);
    for (k, want) in [2.16, 4.32, 2.16, 2.16, 4.32, 2.16].into_iter().enumerate() {
        close(f[k], want, 8.64, "nodal reaction");
    }
    let r = a.domain().element_joist_floor_response(e, 1.).unwrap();
    assert_eq!(r.joists.len(), 7);
    let mid = &r.joists[3]; // an interior joist, width 0.4
    close(
        mid.max_moment,
        2. * 0.4 * 3.6 * 3.6 / 8.,
        1.,
        "midspan moment",
    );
    close(mid.reactions[0].1, 2. * 0.4 * 1.8, 1., "joist reaction");
    // 5 w L⁴ / 384 EI
    close(
        mid.max_deflection,
        5. * 0.8 * 3.6f64.powi(4) / (384. * 1000.),
        1.,
        "deflection",
    );
}

/// Two unequal continuous spans (4 + 2, w = 1 per joist length): three-moment reactions 1.625, 4.125, 0.25; simple spans
/// 2, 3, 1. The floor is 1 wide, so line totals equal the per-length values.
#[test]
fn two_unequal_spans_continuous_and_simple() {
    let (t, _) = line_totals(
        &[0., 4., 6.],
        6.,
        1.,
        0.5,
        JoistContinuity::Continuous,
        FloorJoists::Static,
        1.,
    );
    for (got, want) in t.iter().zip([1.625, 4.125, 0.25]) {
        close(*got, want, 6., "continuous");
    }
    let (t, _) = line_totals(
        &[0., 4., 6.],
        6.,
        1.,
        0.5,
        JoistContinuity::Simple,
        FloorJoists::Static,
        1.,
    );
    for (got, want) in t.iter().zip([2., 3., 1.]) {
        close(*got, want, 6., "simple");
    }
}

/// A short second span lifts its end: 4 + 1 continuous gives `R = 0.5 + M/1` with `M = −(64 + 1)/40`, negative, unclamped.
#[test]
fn short_span_uplift_is_reported() {
    let (t, _) = line_totals(
        &[0., 4., 5.],
        5.,
        1.,
        0.5,
        JoistContinuity::Continuous,
        FloorJoists::Static,
        1.,
    );
    let m = -(64. + 1.) / 40.;
    close(t[2], 0.5 + m, 5., "uplift");
    close(t.iter().sum(), 5., 5., "total");
}

/// A 1 m overhang past the second support (5 m floor, supports at 0 and 4): `R₄ = p·5·2.5/4`, `R₀ = 5p − R₄`; the overhang
/// moment `p a²/2` per joist width is the minimum.
#[test]
fn cantilever_overhang() {
    let (t, r) = line_totals(
        &[0., 4.],
        5.,
        1.,
        0.5,
        JoistContinuity::Simple,
        FloorJoists::Static,
        2.,
    );
    close(t[1], 2. * 5. * 2.5 / 4., 10., "R4");
    close(t[0], 10. - 2. * 5. * 2.5 / 4., 10., "R0");
    let j = &r.joists[0]; // band 0.25
    close(j.min_moment, -2. * 0.25 * 0.5, 1., "overhang moment");
}

/// Elements mode on rigid (fixed) supports reproduces Static: the supports don't move, so the condensed load is the same.
#[test]
fn elements_on_rigid_supports_equal_static() {
    let (s, _) = line_totals(
        &[0., 4., 6.],
        6.,
        1.,
        0.5,
        JoistContinuity::Continuous,
        FloorJoists::Static,
        1.,
    );
    let mut d = Domain3::new();
    let ys = [0., 0.5, 1.];
    let lines: Vec<_> = [0., 4., 6.]
        .iter()
        .map(|x| line(&mut d, *x, &ys, true))
        .collect();
    let ids: Vec<Vec<Node3Id>> = lines
        .iter()
        .map(|l| l.iter().map(|n| n.node).collect())
        .collect();
    let floor = JoistFloor::new(
        layout(
            &rect(6., 1.),
            0.5,
            JoistContinuity::Continuous,
            FloorJoists::Elements,
        ),
        lines,
        vec![],
    )
    .unwrap();
    let e = d.add_element(Element3::JoistFloor(floor));
    let pattern = d.default_pattern();
    d.add_element_load(pattern, e, ElementLoad3::pressure(1.));
    let a = solve(d);
    for (l, want) in ids.iter().zip(s) {
        let got: f64 = l
            .iter()
            .map(|n| a.domain().reaction(*n, 2, 1.).unwrap())
            .sum();
        close(got, want, 6., "reaction");
    }
}

/// A skewed support (from (4, 0) to (3, 2), 26.6° off square) with a square one at x = 0: each joist is a simple span with an
/// overhang, so the totals balance the load and the skewed line carries what moment equilibrium about x = 0 gives.
#[test]
fn skewed_support_balances() {
    let mut d = Domain3::new();
    let square = line(&mut d, 0., &[0., 1., 2.], true);
    let skew: Vec<_> = [[4., 0.], [3.5, 1.], [3., 2.]]
        .iter()
        .map(|p| node(&mut d, [p[0], p[1], 0.], true))
        .collect();
    let (a_ids, b_ids): (Vec<_>, Vec<_>) = (
        square.iter().map(|n| n.node).collect(),
        skew.iter().map(|n| n.node).collect(),
    );
    let floor = JoistFloor::new(
        layout(
            &rect(4., 2.),
            0.25,
            JoistContinuity::Simple,
            FloorJoists::Static,
        ),
        vec![square, skew],
        vec![],
    )
    .unwrap();
    let order = floor.nodes().to_vec();
    let e = d.add_element(Element3::JoistFloor(floor));
    let pattern = d.default_pattern();
    d.add_element_load(pattern, e, ElementLoad3::pressure(1.));
    let a = solve(d);
    let f = a.domain().element_end_force(e, 1.);
    let sum = |ids: &[Node3Id]| {
        ids.iter()
            .map(|id| f[order.iter().position(|o| o == id).unwrap()])
            .sum::<f64>()
    };
    close(sum(&a_ids) + sum(&b_ids), 8., 8., "total");
    // Each joist band [t0, t1] at line t: span L = 4 − t/2 from x = 0, the floor to x = 4: R = (band width)·4·2 / L.
    let r = a.domain().element_joist_floor_response(e, 1.).unwrap();
    let mut want = 0.;
    for (k, j) in r.joists.iter().enumerate() {
        let n = r.joists.len();
        let width = if k == 0 || k == n - 1 { 0.125 } else { 0.25 };
        want += width * 4. * 2. / (4. - j.t / 2.);
    }
    close(sum(&b_ids), want, 8., "skewed line");
}

/// A single joist (band 0.2) over three supports, the middle one on a spring: the same beam built from `ElasticBeamColumn3`
/// with the middle node on a `ZeroLength3` of the same stiffness gives the same spring force and moments.
#[test]
fn spring_support_matches_explicit_beam() {
    let (k, p, width, ei) = (50., 3., 0.2, 1000.);
    let mut d = Domain3::new();
    let ys = [0., width];
    let mut lines = vec![
        line(&mut d, 0., &ys, true),
        line(&mut d, 3., &ys, false),
        line(&mut d, 5., &ys, true),
    ];
    for n in &lines[1] {
        let g = d.add_node(
            Node3::new(n.coords)
                .fix(0)
                .fix(1)
                .fix(2)
                .fix(3)
                .fix(4)
                .fix(5),
        );
        d.add_element(Element3::ZeroLength3(
            ZeroLength3::new(g, n.node).with_material(2, Material::Elastic { e: k / 2. }),
        ));
    }
    let mid: Vec<Node3Id> = lines[1].iter().map(|n| n.node).collect();
    let mut l = layout(
        &rect(5., width),
        1.,
        JoistContinuity::Continuous,
        FloorJoists::Elements,
    );
    l.ei = ei;
    let floor = JoistFloor::new(l, std::mem::take(&mut lines), vec![]).unwrap();
    let e = d.add_element(Element3::JoistFloor(floor));
    let pattern = d.default_pattern();
    d.add_element_load(pattern, e, ElementLoad3::pressure(p));
    let a = solve(d);
    let w_floor = a.domain().node(mid[0]).displacement[2];
    let r_floor = a.domain().element_joist_floor_response(e, 1.).unwrap();

    // Explicit: nodes at x = 0, 3, 5 (y = width / 2), E·Iy = ei, uniform wz = −p·width.
    let mut d = Domain3::new();
    let y = width / 2.;
    let mk = |d: &mut Domain3, x: f64, fixed: bool| {
        let n = Node3::new([x, y, 0.]).fix(0).fix(1).fix(3).fix(5);
        d.add_node(if fixed { n.fix(2) } else { n })
    };
    let (n0, n1, n2) = (
        mk(&mut d, 0., true),
        mk(&mut d, 3., false),
        mk(&mut d, 5., true),
    );
    let g = d.add_node(
        Node3::new([3., y, 0.])
            .fix(0)
            .fix(1)
            .fix(2)
            .fix(3)
            .fix(4)
            .fix(5),
    );
    d.add_element(Element3::ZeroLength3(
        ZeroLength3::new(g, n1).with_material(2, Material::Elastic { e: k }),
    ));
    let pattern = d.default_pattern();
    let mut beams = Vec::new();
    for (i, j) in [(n0, n1), (n1, n2)] {
        let b = d.add_element(Element3::ElasticBeamColumn3(ElasticBeamColumn3::new(
            i,
            j,
            1.,
            1.,
            1.,
            1.,
            ei,
            1.,
            GeomTransf3::linear([0., 0., 1.]),
        )));
        d.add_element_load(pattern, b, ElementLoad3::uniform(0., 0., -p * width));
        beams.push(b);
    }
    let a = solve(d);
    let w_beam = a.domain().node(n1).displacement[2];
    close(w_floor, w_beam, w_beam, "spring displacement");
    // Over the spring: the joist's sagging moment is the second beam's My at its i end (local z up).
    let m_mid = r_floor.joists[0]
        .stations
        .iter()
        .find(|s| (s.s - 3.).abs() < 1e-9)
        .unwrap()
        .moment;
    let f = a.domain().element_end_force(beams[1], 1.);
    close(m_mid, f[4], f[4], "moment over the spring");
}

/// A wall standing on a 1 m overhang (Elements): a point load P at the tip deflects it `P a² (L + a) / 3EI` beyond the
/// joist's own load, and the back span support takes `P a / L` uplift.
#[test]
fn standing_node_on_cantilever() {
    let (pt, ei) = (10., 1000.);
    let mut d = Domain3::new();
    let ys = [0., 0.2];
    let lines = vec![line(&mut d, 0., &ys, true), line(&mut d, 4., &ys, true)];
    let back: Vec<Node3Id> = lines[0].iter().map(|n| n.node).collect();
    let mut l = layout(
        &rect(5., 0.2),
        1.,
        JoistContinuity::Simple,
        FloorJoists::Elements,
    );
    l.ei = ei;
    let lines_t = joist_lines(&l).unwrap();
    assert_eq!(lines_t.len(), 1);
    let tip = node(&mut d, [5., lines_t[0].t, 0.], false);
    let tip_id = tip.node;
    let floor = JoistFloor::new(l, lines, vec![tip]).unwrap();
    d.add_element(Element3::JoistFloor(floor));
    let pattern = d.default_pattern();
    d.add_nodal_load(pattern, tip_id, 2, -pt);
    let a = solve(d);
    let w = a.domain().node(tip_id).displacement[2];
    close(-w, pt * 1. * (4. + 1.) / (3. * ei), 1., "tip deflection");
    let r: f64 = back
        .iter()
        .map(|n| a.domain().reaction(*n, 2, 1.).unwrap())
        .sum();
    close(r, -pt * 1. / 4., 1., "back-span uplift");
}

#[test]
fn errors() {
    let mut d = Domain3::new();
    let one = line(&mut d, 0., &[0., 1.], true);
    let msg = |r: Result<JoistFloor, _>| {
        r.err()
            .map(|e: carapace_core::model::JoistFloorError| e.0)
            .unwrap_or_default()
    };
    let base = || {
        layout(
            &rect(4., 1.),
            0.5,
            JoistContinuity::Simple,
            FloorJoists::Static,
        )
    };
    assert!(msg(JoistFloor::new(base(), vec![one.clone()], vec![])).contains("fewer than two"));
    let two = line(&mut d, 4., &[0., 1.], true);
    let stand = node(&mut d, [2., 0., 0.], false);
    assert!(msg(JoistFloor::new(
        base(),
        vec![one.clone(), two.clone()],
        vec![stand]
    ))
    .contains("Elements"));
    let mut el = base();
    el.joists = FloorJoists::Elements;
    let off = node(&mut d, [2., 0.3, 0.], false);
    assert!(msg(JoistFloor::new(
        el,
        vec![one.clone(), two.clone()],
        vec![off]
    ))
    .contains("not on a joist line"));
    let crooked = vec![
        node(&mut d, [4., 0., 0.], true),
        node(&mut d, [4.2, 0.5, 0.], true),
        node(&mut d, [4., 1., 0.], true),
    ];
    assert!(msg(JoistFloor::new(base(), vec![one, crooked], vec![])).contains("straight"));
}

/// The takedown before a run: per support line and node on rigid supports, the reactions of the two unequal continuous spans; a
/// support split into two lines meeting at a shared node gives each line its own half, the shared node counted on both.
#[test]
fn takedown_by_line() {
    let coords = [
        [0., 0., 0.],
        [0., 1., 0.],
        [4., 0., 0.],
        [4., 0.5, 0.],
        [4., 1., 0.],
        [6., 0., 0.],
        [6., 1., 0.],
    ];
    let l = layout(
        &rect(6., 1.),
        0.5,
        JoistContinuity::Continuous,
        FloorJoists::Elements,
    );
    let t =
        JoistFloor::takedown(l.clone(), &coords, &[vec![0, 1], vec![2, 3, 4], vec![5, 6]]).unwrap();
    for (line, want) in t.iter().zip([1.625, 4.125, 0.25]) {
        close(line.iter().sum(), want, 6., "line total");
    }
    let t = JoistFloor::takedown(
        l,
        &coords,
        &[vec![0, 1], vec![2, 3], vec![3, 4], vec![5, 6]],
    )
    .unwrap();
    close(t[1].iter().sum(), 4.125 / 2., 6., "lower half");
    close(t[2].iter().sum(), 4.125 / 2., 6., "upper half");
    close(t.iter().flatten().sum(), 6., 6., "total");
}

#[test]
fn framing_for_export() {
    // Three supports across a 6 × 1 floor (x = 0, 4, 6), simple joists at 0.5: each piece hinges at the middle support.
    let coords = [
        [0., 0., 0.],
        [0., 1., 0.],
        [4., 0., 0.],
        [4., 1., 0.],
        [6., 0., 0.],
        [6., 1., 0.],
        [2., 0.5, 0.],
    ];
    let supports = [vec![0, 1], vec![2, 3], vec![4, 5]];
    let simple = layout(
        &rect(6., 1.),
        0.5,
        JoistContinuity::Simple,
        FloorJoists::Static,
    );
    let f = JoistFloor::framing_of(simple, &coords, &supports, &[]).unwrap();
    assert_eq!(f.len(), 3);
    let mut load = 0.;
    for p in &f {
        assert_eq!(p.chains.len(), 2, "hinged at the middle support");
        let (a, b) = (&p.chains[0], &p.chains[1]);
        assert_eq!(
            (a.s[0], *a.s.last().unwrap(), b.s[0], *b.s.last().unwrap()),
            (0., 4., 4., 6.)
        );
        assert_eq!(
            (
                a.bears[0].clone(),
                a.bears.last().unwrap().clone(),
                b.bears.last().unwrap().clone()
            ),
            (vec![0], vec![1], vec![2])
        );
        assert_eq!(a.xy[0], [0., p.t]);
        for c in &p.chains {
            assert!(c.standing.iter().all(Option::is_none));
            load +=
                c.q.iter()
                    .zip(c.s.windows(2))
                    .map(|(q, s)| q * (s[1] - s[0]))
                    .sum::<f64>();
        }
    }
    close(load, 6., 9., "the floor's whole load per unit pressure");
    close(f[1].chains[0].q[0], 0.5, 9., "an interior joist's width");
    close(f[0].chains[0].q[0], 0.25, 9., "an edge joist's width");
    // A wall standing on the middle joist (Elements): a station there, naming the standing node.
    let elements = layout(
        &rect(6., 1.),
        0.5,
        JoistContinuity::Continuous,
        FloorJoists::Elements,
    );
    let f = JoistFloor::framing_of(elements, &coords, &supports, &[6]).unwrap();
    let c = &f[1].chains[0];
    assert_eq!(f[1].chains.len(), 1, "continuous");
    let k = c.s.iter().position(|s| (s - 2.).abs() < 1e-12).unwrap();
    assert_eq!((c.standing[k], c.bears[k].len()), (Some(0), 0));
}
