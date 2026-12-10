//! Shared builders and the mesh validity check used by every mesh2d test.
#![allow(dead_code)]

use carapace_mesh2d::{Mesh, MeshOptions, Pslg, Region};

pub fn polygon(pslg: &mut Pslg, pts: &[[f64; 2]]) {
    let base = pslg.points.len() as u32;
    let n = pts.len() as u32;
    pslg.points.extend_from_slice(pts);
    for i in 0..n {
        pslg.segments.push([base + i, base + (i + 1) % n]);
    }
}

pub fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<[f64; 2]> {
    vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
}

pub fn circle(cx: f64, cy: f64, r: f64, n: usize) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| {
            let a = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
            [cx + r * a.cos(), cy + r * a.sin()]
        })
        .collect()
}

pub fn region(x: f64, y: f64, attribute: i32) -> Region {
    Region {
        seed: [x, y],
        attribute,
        size: None,
        max_area: None,
    }
}

fn orient(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Signed area of a closed polygon.
pub fn poly_area(p: &[[f64; 2]]) -> f64 {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        / 2.0
}

/// Checks every structural invariant and returns the total area.
pub fn check(mesh: &Mesh, pslg: &Pslg, opts: &MeshOptions) -> f64 {
    let npt = mesh.nodes_per_triangle as usize;
    let nt = mesh.triangles.len() / npt;
    assert_eq!(mesh.triangle_attributes.len(), nt);
    assert_eq!(mesh.neighbors.len(), 3 * nt);
    let p = &mesh.points;
    let corners = |t: usize| {
        [
            mesh.triangles[npt * t],
            mesh.triangles[npt * t + 1],
            mesh.triangles[npt * t + 2],
        ]
    };
    let mut area = 0.0;
    let mut edges = std::collections::HashMap::new();
    for t in 0..nt {
        let c = corners(t);
        let a = orient(p[c[0] as usize], p[c[1] as usize], p[c[2] as usize]);
        assert!(a > 0.0, "triangle {t} is not counter-clockwise (2A = {a})");
        area += a / 2.0;
        for i in 0..3 {
            let (u, w) = (c[(i + 1) % 3], c[(i + 2) % 3]);
            assert!(
                edges.insert((u, w), (t, i)).is_none(),
                "edge {u}-{w} used twice in the same direction"
            );
        }
        if npt == 6 {
            for k in 0..3 {
                let (u, w, m) = (
                    p[c[k] as usize],
                    p[c[(k + 1) % 3] as usize],
                    p[mesh.triangles[6 * t + 3 + k] as usize],
                );
                assert!(
                    (m[0] - (u[0] + w[0]) / 2.0).abs() < 1e-12
                        && (m[1] - (u[1] + w[1]) / 2.0).abs() < 1e-12
                );
            }
        }
    }
    // Neighbours are symmetric and match shared edges.
    for t in 0..nt {
        let c = corners(t);
        for i in 0..3 {
            let (u, w) = (c[(i + 1) % 3], c[(i + 2) % 3]);
            let nb = mesh.neighbors[3 * t + i];
            match edges.get(&(w, u)) {
                Some(&(t2, _)) => assert_eq!(nb, t2 as i32, "neighbour of {t} across {i}"),
                None => assert_eq!(nb, -1, "triangle {t} edge {i} has no twin but a neighbour"),
            }
        }
    }
    let mids: std::collections::HashSet<u32> = if npt == 6 {
        (0..nt)
            .flat_map(|t| mesh.triangles[6 * t + 3..6 * t + 6].to_vec())
            .collect()
    } else {
        Default::default()
    };
    // Every input segment is a chain of edges from its first to its second point.
    let is_edge = |a: u32, b: u32| edges.contains_key(&(a, b)) || edges.contains_key(&(b, a));
    for (s, nodes) in mesh.segment_nodes.iter().enumerate() {
        let [a, b] = pslg.segments[s];
        assert_eq!(nodes[0], mesh.point_nodes[a as usize]);
        assert_eq!(
            *nodes.last().unwrap(),
            mesh.point_nodes[b as usize],
            "segment {s} chain ends early: {nodes:?}"
        );
        // Six-node triangles: midside nodes sit between the corners of pieces that are element edges.
        let corners_only: Vec<&u32> = nodes.iter().filter(|n| !mids.contains(n)).collect();
        for w in corners_only.windows(2) {
            let in_domain = is_edge(*w[0], *w[1]);
            // A segment fully outside the domain (in a hole) has no triangles; skip those.
            if !in_domain {
                let pa = p[*w[0] as usize];
                let pb = p[*w[1] as usize];
                let mid = [(pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0];
                assert!(
                    !inside_any(mesh, mid),
                    "segment {s} piece {:?} is not a mesh edge",
                    w
                );
            }
        }
    }
    // Delaunay across non-segment edges (constrained Delaunay).
    let seg_set: std::collections::HashSet<(u32, u32)> = mesh
        .segments
        .iter()
        .flat_map(|&[a, b]| [(a, b), (b, a)])
        .collect();
    for t in 0..nt {
        let c = corners(t);
        for i in 0..3 {
            let nb = mesh.neighbors[3 * t + i];
            let (u, w) = (c[(i + 1) % 3], c[(i + 2) % 3]);
            if nb < 0 || seg_set.contains(&(u, w)) {
                continue;
            }
            let c2 = corners(nb as usize);
            let d = *c2.iter().find(|&&x| x != u && x != w).unwrap();
            let r = robust::incircle(
                co(p[c[0] as usize]),
                co(p[c[1] as usize]),
                co(p[c[2] as usize]),
                co(p[d as usize]),
            );
            assert!(
                r <= 0.0,
                "edge {u}-{w} of triangle {t} is not locally Delaunay"
            );
        }
    }
    if opts.min_angle > 0.0 {
        assert!(
            mesh.quality.min_angle >= opts.min_angle - 1e-6 || mesh.quality.below_min_angle > 0
        );
    }
    area
}

fn co(p: [f64; 2]) -> robust::Coord<f64> {
    robust::Coord { x: p[0], y: p[1] }
}

pub fn inside_any(mesh: &Mesh, q: [f64; 2]) -> bool {
    let npt = mesh.nodes_per_triangle as usize;
    let p = &mesh.points;
    (0..mesh.triangles.len() / npt).any(|t| {
        let c = [
            mesh.triangles[npt * t],
            mesh.triangles[npt * t + 1],
            mesh.triangles[npt * t + 2],
        ];
        (0..3).all(|i| orient(p[c[i] as usize], p[c[(i + 1) % 3] as usize], q) > 0.0)
    })
}

/// Writes an SVG of the mesh (for looking at by eye) when `MESH2D_SVG_DIR` is set.
pub fn svg(name: &str, mesh: &Mesh) {
    let Ok(dir) = std::env::var("MESH2D_SVG_DIR") else {
        return;
    };
    let p = &mesh.points;
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for q in p {
        for k in 0..2 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    let s = 800.0 / (hi[0] - lo[0]).max(hi[1] - lo[1]);
    let w = (hi[0] - lo[0]) * s + 20.0;
    let h = (hi[1] - lo[1]) * s + 20.0;
    let xy = |q: [f64; 2]| ((q[0] - lo[0]) * s + 10.0, (hi[1] - q[1]) * s + 10.0);
    let npt = mesh.nodes_per_triangle as usize;
    let mut out = format!("<svg xmlns='http://www.w3.org/2000/svg' width='{w:.0}' height='{h:.0}'><rect width='100%' height='100%' fill='white'/>");
    let colors = ["#dde8f5", "#f5e3d0", "#dcefdc", "#efdcef", "#f0f0c8"];
    for t in 0..mesh.triangles.len() / npt {
        let c = &mesh.triangles[npt * t..npt * t + 3];
        let pts: Vec<String> = c
            .iter()
            .map(|&i| {
                let (x, y) = xy(p[i as usize]);
                format!("{x:.2},{y:.2}")
            })
            .collect();
        let col = colors[mesh.triangle_attributes[t].rem_euclid(5) as usize];
        out += &format!(
            "<polygon points='{}' fill='{col}' stroke='#345' stroke-width='0.5'/>",
            pts.join(" ")
        );
    }
    for &[a, b] in &mesh.segments {
        let ((x1, y1), (x2, y2)) = (xy(p[a as usize]), xy(p[b as usize]));
        out += &format!("<line x1='{x1:.2}' y1='{y1:.2}' x2='{x2:.2}' y2='{y2:.2}' stroke='#c22' stroke-width='1.2'/>");
    }
    out += "</svg>";
    std::fs::write(format!("{dir}/{name}.svg"), out).unwrap();
}

pub fn run(name: &str, pslg: &Pslg, opts: &MeshOptions) -> Mesh {
    let mesh = carapace_mesh2d::triangulate(pslg, opts).unwrap_or_else(|e| panic!("{name}: {e}"));
    check(&mesh, pslg, opts);
    svg(name, &mesh);
    mesh
}
