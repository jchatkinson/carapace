//! areamesh `free` and `auto`: meshes checked for what any valid area mesh must satisfy, as there is no external
//! reference for an unstructured mesh. Every mesh here is conforming (no mesh node lies inside another shell's edge,
//! so shared lines between planes, and between `free` and `grid` planes, have the same nodes on both sides), covers
//! each area exactly (shell areas sum to the outline less its openings, to 1e-9 relative), winds every shell with
//! its area's normal, and keeps `free` triangles' smallest angle above 20° (mesh2d refines to 28°; fixed shared
//! lines and sharp input corners may force less).

use carapace_areamesh::{
    mesh_areas, Area, AreaMeshInput, AreaMeshOutput, Member, MemberSplit, Method, Problem, Shape,
};

type V3 = [f64; 3];

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn len(a: V3) -> f64 {
    dot(a, a).sqrt()
}
/// Newell's normal: twice the area, along the right-hand normal of the winding.
fn newell(p: &[V3]) -> V3 {
    let mut n = [0.0; 3];
    for i in 0..p.len() {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        n[0] += (a[1] - b[1]) * (a[2] + b[2]);
        n[1] += (a[2] - b[2]) * (a[0] + b[0]);
        n[2] += (a[0] - b[0]) * (a[1] + b[1]);
    }
    n
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64, z: f64) -> Vec<V3> {
    vec![[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]]
}

fn area(outline: std::ops::Range<u32>, size: f64, method: Method) -> Area {
    Area {
        outline: outline.collect(),
        size,
        method,
        ..Default::default()
    }
}

fn input(points: Vec<V3>, areas: Vec<Area>, members: Vec<Member>) -> AreaMeshInput {
    let extent = points.iter().flatten().fold(1.0f64, |m, v| m.max(v.abs()));
    AreaMeshInput {
        points,
        members,
        areas,
        shells: vec![],
        tolerance: 1e-5 * extent,
    }
}

/// Meshes `inp` and checks it (see the file header); returns the output and every node's coordinates.
fn check(inp: &AreaMeshInput) -> (AreaMeshOutput, Vec<V3>) {
    let out = mesh_areas(inp).unwrap();
    let errors: Vec<_> = out
        .problems
        .iter()
        .filter(|p| {
            !matches!(
                p,
                Problem::MethodOverridden { .. } | Problem::AngleOverridden { .. }
            )
        })
        .collect();
    assert!(errors.is_empty(), "{errors:?}");
    let x: Vec<V3> = inp.points.iter().chain(&out.nodes).copied().collect();
    let tol = inp.tolerance;
    let used: Vec<usize> = {
        let mut u: Vec<usize> = out
            .shells
            .iter()
            .flat_map(|s| s.corners.iter().map(|&c| c as usize))
            .collect();
        u.sort();
        u.dedup();
        u
    };
    for s in &out.shells {
        let c: Vec<usize> = s.corners.iter().map(|&c| c as usize).collect();
        for k in 0..c.len() {
            let (a, b) = (x[c[k]], x[c[(k + 1) % c.len()]]);
            let d = sub(b, a);
            let l2 = dot(d, d);
            for &n in &used {
                if n == c[k] || n == c[(k + 1) % c.len()] {
                    continue;
                }
                let t = dot(sub(x[n], a), d) / l2;
                let off = len(sub(sub(x[n], a), [d[0] * t, d[1] * t, d[2] * t]));
                assert!(
                    !(t > 1e-9 && t < 1.0 - 1e-9 && off <= tol),
                    "node {n} {:?} hangs on edge {:?}-{:?} of a shell of area {}",
                    x[n],
                    a,
                    b,
                    s.area
                );
            }
        }
    }
    for (k, a) in inp.areas.iter().enumerate() {
        let poly = |l: &[u32]| {
            l.iter()
                .map(|&i| inp.points[i as usize])
                .collect::<Vec<_>>()
        };
        let n = newell(&poly(&a.outline));
        let mut want = len(n) / 2.0;
        for h in &a.openings {
            want -= len(newell(&poly(h))) / 2.0;
        }
        let mut got = 0.0;
        for s in out.shells.iter().filter(|s| s.area == k as u32) {
            let p: Vec<V3> = s.corners.iter().map(|&c| x[c as usize]).collect();
            let sn = newell(&p);
            assert!(dot(sn, n) > 0.0, "a shell of area {k} is wound against it");
            got += len(sn) / 2.0;
            if p.len() == 3
                && out
                    .planes
                    .iter()
                    .any(|pl| pl.areas.contains(&(k as u32)) && pl.method == Method::Free)
            {
                for i in 0..3 {
                    let (u, w) = (sub(p[(i + 1) % 3], p[i]), sub(p[(i + 2) % 3], p[i]));
                    let ang = (dot(u, w) / (len(u) * len(w)))
                        .clamp(-1.0, 1.0)
                        .acos()
                        .to_degrees();
                    assert!(ang > 20.0, "area {k}: a {ang:.1}° corner");
                }
            }
        }
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "area {k}: shells cover {got}, the area is {want}"
        );
    }
    (out, x)
}

fn method_of(out: &AreaMeshOutput, area: u32) -> Method {
    out.planes
        .iter()
        .find(|p| p.areas.contains(&area))
        .unwrap()
        .method
}

/// The slab (area 0, z = 3) and the skew wall (area 1) through it have the same nodes on their shared line, at
/// least `min` of them.
fn shared_line(out: &AreaMeshOutput, x: &[V3], min: usize) {
    let on_line = |area: u32| {
        let mut n: Vec<u32> = out
            .shells
            .iter()
            .filter(|s| s.area == area)
            .flat_map(|s| s.corners.clone())
            .filter(|&c| {
                let q = x[c as usize];
                (q[2] - 3.0).abs() < 1e-9 && ((q[0] - 1.0) * 4.7 - (q[1] - 1.2) * 7.0).abs() < 1e-6
            })
            .collect();
        n.sort();
        n.dedup();
        n
    };
    assert_eq!(on_line(0), on_line(1));
    assert!(
        on_line(0).len() >= min,
        "{} nodes on the shared line",
        on_line(0).len()
    );
}

/// A slab with a skew wall standing through it (`auto`): the slab, crossed by a skew line, is `free`; the wall,
/// whose edges and the line it shares with the slab run along its axes, is `grid`. The shared line conforms.
#[test]
fn skew_wall_through_slab_auto_mixes_free_and_grid() {
    let mut pts = rect(0.0, 0.0, 9.0, 7.0, 3.0);
    pts.extend([
        [1.0, 1.2, 0.0],
        [8.0, 5.9, 0.0],
        [8.0, 5.9, 6.0],
        [1.0, 1.2, 6.0],
    ]);
    let inp = input(
        pts,
        vec![area(0..4, 1.1, Method::Auto), area(4..8, 0.8, Method::Auto)],
        vec![],
    );
    let (out, x) = check(&inp);
    assert_eq!(
        (method_of(&out, 0), method_of(&out, 1)),
        (Method::Free, Method::Grid)
    );
    // The wall's nodes at the slab level are the slab's: at least the size division of the 8.4 m line.
    shared_line(&out, &x, 12);
}

/// The same slab and wall, both `free`: the shared line is divided once at the smaller size and fixed on both sides.
#[test]
fn skew_wall_through_slab_free() {
    let mut pts = rect(0.0, 0.0, 9.0, 7.0, 3.0);
    pts.extend([
        [1.0, 1.2, 0.0],
        [8.0, 5.9, 0.0],
        [8.0, 5.9, 6.0],
        [1.0, 1.2, 6.0],
    ]);
    let inp = input(
        pts,
        vec![area(0..4, 1.1, Method::Free), area(4..8, 0.8, Method::Free)],
        vec![],
    );
    let (out, x) = check(&inp);
    assert!(out.shells.iter().all(|s| s.corners.len() == 3));
    // Divided once at the smaller size: 8.4 m / 0.8 m gives 11 pieces.
    shared_line(&out, &x, 12);
}

/// A box of four `free` walls and a roof: every corner line is shared by two planes.
#[test]
fn box_of_free_walls() {
    let pts = vec![
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [5.0, 4.0, 0.0],
        [0.0, 4.0, 0.0],
        [0.0, 0.0, 3.0],
        [5.0, 0.0, 3.0],
        [5.0, 4.0, 3.0],
        [0.0, 4.0, 3.0],
    ];
    let a = |o: [u32; 4], size| Area {
        outline: o.to_vec(),
        size,
        method: Method::Free,
        ..Default::default()
    };
    let inp = input(
        pts,
        vec![
            a([0, 1, 5, 4], 0.6),
            a([1, 2, 6, 5], 0.7),
            a([2, 3, 7, 6], 0.5),
            a([3, 0, 4, 7], 0.45),
            a([4, 5, 6, 7], 0.65),
        ],
        vec![],
    );
    check(&inp);
}

/// A slab with an opening turned 30° (`auto` gives `free`), and one with a 24-sided opening.
#[test]
fn skew_and_round_openings() {
    let c = [4.0, 3.0];
    let turned: Vec<V3> = [[-1.0, -0.6], [1.0, -0.6], [1.0, 0.6], [-1.0, 0.6]]
        .iter()
        .map(|q| {
            let (s, co) = (30f64.to_radians().sin(), 30f64.to_radians().cos());
            [
                c[0] + co * q[0] - s * q[1],
                c[1] + s * q[0] + co * q[1],
                0.0,
            ]
        })
        .collect();
    let round: Vec<V3> = (0..24)
        .map(|k| {
            let t = k as f64 * std::f64::consts::TAU / 24.0;
            [c[0] + 1.2 * t.cos(), c[1] + 1.2 * t.sin(), 0.0]
        })
        .collect();
    for hole in [turned, round] {
        let mut pts = rect(0.0, 0.0, 8.0, 6.0, 0.0);
        let h = hole.len() as u32;
        pts.extend(hole);
        let inp = input(
            pts,
            vec![Area {
                openings: vec![(4..4 + h).collect()],
                ..area(0..4, 0.5, Method::Auto)
            }],
            vec![],
        );
        let (out, _) = check(&inp);
        assert_eq!(method_of(&out, 0), Method::Free);
    }
}

/// Members and column nodes: a skew beam in the slab is a line of the mesh and is split at its nodes, a column
/// through the slab is split where it crosses, and a node inside the slab is a mesh node.
#[test]
fn members_and_nodes_in_a_free_slab() {
    let mut pts = rect(0.0, 0.0, 8.0, 6.0, 3.0);
    pts.extend([
        [0.0, 0.5, 3.0],
        [8.0, 5.2, 3.0],
        [3.3, 2.7, 0.0],
        [3.3, 2.7, 6.0],
        [6.1, 1.4, 3.0],
    ]);
    let m = |i, j| Member { i, j, split: None };
    let inp = input(
        pts,
        vec![area(0..4, 0.9, Method::Free)],
        vec![m(4, 5), m(6, 7)],
    );
    let (out, x) = check(&inp);
    assert!(
        out.shells.iter().any(|s| s.corners.contains(&8)),
        "the node inside is not a mesh node"
    );
    let beam = out
        .splits
        .iter()
        .find(|s| s.member == 0)
        .expect("the beam is not split");
    assert!(beam.chain.len() >= 10);
    for w in beam.chain.windows(2) {
        assert!(
            out.shells.iter().any(|s| {
                let c = &s.corners;
                (0..3).any(|k| {
                    (c[k], c[(k + 1) % 3]) == (w[0], w[1]) || (c[k], c[(k + 1) % 3]) == (w[1], w[0])
                })
            }),
            "beam piece {w:?} is not a shell edge"
        );
    }
    let col = out
        .splits
        .iter()
        .find(|s| s.member == 1)
        .expect("the column is not split");
    assert_eq!(col.chain.len(), 3);
    assert_eq!(x[col.chain[1] as usize], [3.3, 2.7, 3.0]);
}

/// `auto` on an aligned rectangle is `grid`, identical to asking for `grid`; coplanar areas take the first area's
/// method with a warning; a member divided by `split` still works with a `free` plane.
#[test]
fn auto_and_overridden_methods() {
    let inp = input(
        rect(0.0, 0.0, 4.0, 3.0, 0.0),
        vec![area(0..4, 0.7, Method::Auto)],
        vec![],
    );
    let grid = input(
        rect(0.0, 0.0, 4.0, 3.0, 0.0),
        vec![area(0..4, 0.7, Method::Grid)],
        vec![],
    );
    let (a, _) = check(&inp);
    let (g, _) = check(&grid);
    assert_eq!((a.nodes, a.shells), (g.nodes, g.shells));

    let mut pts = rect(0.0, 0.0, 4.0, 3.0, 0.0);
    pts.extend([
        [4.0, 0.0, 0.0],
        [7.0, 0.0, 0.0],
        [7.0, 3.0, 0.0],
        [4.0, 3.0, 0.0],
        [0.0, 1.5, 0.0],
        [7.0, 1.7, 0.0],
    ]);
    let mut two = input(
        pts,
        vec![
            area(0..4, 0.6, Method::Free),
            Area {
                shape: Shape::Quad,
                ..area(4..8, 0.9, Method::Grid)
            },
        ],
        vec![Member {
            i: 8,
            j: 9,
            split: Some(MemberSplit {
                at_intersections: false,
                max_length: 2.0,
            }),
        }],
    );
    let (out, _) = check(&two);
    assert!(out.problems.iter().any(|p| matches!(
        p,
        Problem::MethodOverridden {
            area: 1,
            plane: 0,
            method: Method::Free,
            ..
        }
    )));
    assert_eq!(method_of(&out, 1), Method::Free);
    assert!(out.shells.iter().filter(|s| s.area == 1).count() > 10);
    // Deterministic.
    two.areas.swap(0, 0);
    assert_eq!(mesh_areas(&two).unwrap().shells, out.shells);
}
