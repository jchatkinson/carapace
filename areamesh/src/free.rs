//! The `free` method: a plane's areas triangulated by `carapace-mesh2d` at each area's size.
//!
//! The planar straight-line graph is the outlines and openings, the members lying in the plane (clipped to the
//! areas) as segments, the nodes lying in an area and where members cross the plane as points, and the lines where
//! other planes' areas meet this plane as fixed segments (kept whole), divided at the points both planes share.
//! In the first pass a shared line is divided equally at the smaller of the two planes' sizes, which both planes
//! compute alike; in the second it takes the union of this plane's nodes on it and the other planes' (as `grid`
//! planes do), so the two sides of every shared line have the same nodes.
//!
//! Areas are told apart by region seeds: a first triangulation without refinement gives a seed per triangle, with
//! the area its centroid lies in (and its size), or a hole seed. Triangles only, counter-clockwise in (u, v).

use carapace_mesh2d::{triangulate, MeshError, MeshOptions, Pslg, Region};

use crate::geom::*;
use crate::grid::{crossing, sort_by_key_f64, Geo, Piece, Pl};

pub(crate) struct Plane<'a> {
    pub p: &'a Pl,
    pub pi: usize,
    pub geos: &'a [Geo],
    pub base: &'a [V3],
    pub members: &'a [Piece],
    /// Lines where other planes' areas meet this one, with the other plane.
    pub meets: &'a [([V3; 2], usize)],
    /// The smallest area size of each plane.
    pub sizes: &'a [f64],
    /// Other planes' nodes on this plane's areas (second pass).
    pub extra: &'a [P2],
    /// This plane's nodes from the first pass (second pass).
    pub prev: Option<&'a [V3]>,
    pub tol: f64,
}

pub(crate) struct Meshed {
    /// Triangles: the area (index into the plane's areas) and the corners.
    pub tris: Result<Vec<(usize, [P2; 3])>, MeshError>,
    /// Members lying in the plane over an area, and members crossing it inside one (where).
    pub in_plane: Vec<usize>,
    pub crossing: Vec<(usize, P2)>,
}

struct Graph {
    points: Vec<P2>,
    segments: Vec<[u32; 2]>,
    fixed: Vec<u32>,
}

impl Graph {
    fn point(&mut self, q: P2) -> u32 {
        self.points.push(q);
        (self.points.len() - 1) as u32
    }
    fn polyline(&mut self, pts: &[P2], fixed: bool) {
        for w in pts.windows(2) {
            let (a, b) = (self.point(w[0]), self.point(w[1]));
            if fixed {
                self.fixed.push(self.segments.len() as u32);
            }
            self.segments.push([a, b]);
        }
    }
}

pub(crate) fn mesh_plane(c: &Plane) -> Meshed {
    let (p, tol) = (c.p, c.tol);
    let polys: Vec<(Vec<P2>, Vec<Vec<P2>>)> = p
        .areas
        .iter()
        .map(|&gi| {
            let g = &c.geos[gi];
            let h = g
                .holes
                .iter()
                .map(|h| h.iter().map(|&x| p.to2(x)).collect());
            (g.outline.iter().map(|&x| p.to2(x)).collect(), h.collect())
        })
        .collect();
    let in_any = |q: P2| polys.iter().any(|(o, _)| in_polygon(q, o, tol));
    let loops = || polys.iter().flat_map(|(o, h)| std::iter::once(o).chain(h));
    let edges: Vec<[P2; 2]> = loops()
        .flat_map(|l| (0..l.len()).map(move |i| [l[i], l[(i + 1) % l.len()]]))
        .collect();
    // The pieces of a–b over the areas (between where it crosses their edges).
    let clip = |a: P2, b: P2| -> Vec<[P2; 2]> {
        let l2 = (b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2);
        if l2.sqrt() <= tol {
            return Vec::new();
        }
        let at = |t: f64| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
        let mut ts = vec![0.0, 1.0];
        ts.extend(edges.iter().filter_map(|&[e, f]| {
            crossing(a, b, e, f)
                .map(|q| ((q[0] - a[0]) * (b[0] - a[0]) + (q[1] - a[1]) * (b[1] - a[1])) / l2)
        }));
        sort_by_key_f64(&mut ts, |&t| t);
        ts.windows(2)
            .filter(|w| (w[1] - w[0]) * l2.sqrt() > tol && in_any(at((w[0] + w[1]) / 2.0)))
            .map(|w| [at(w[0]), at(w[1])])
            .collect()
    };
    let on_piece = |q: P2, [a, b]: [P2; 2]| -> Option<f64> {
        let d = [b[0] - a[0], b[1] - a[1]];
        let l2 = d[0] * d[0] + d[1] * d[1];
        let t = ((q[0] - a[0]) * d[0] + (q[1] - a[1]) * d[1]) / l2;
        let off = hypot2(a[0] + t * d[0] - q[0], a[1] + t * d[1] - q[1]);
        (off <= tol && t * l2.sqrt() >= -tol && (t - 1.0) * l2.sqrt() <= tol).then_some(t)
    };

    let mut g = Graph {
        points: Vec::new(),
        segments: Vec::new(),
        fixed: Vec::new(),
    };
    // Shared lines first, so where they overlap an outline edge the fixed piece is the one kept.
    let prev: Vec<P2> = c.prev.unwrap_or(&[]).iter().map(|&x| p.to2(x)).collect();
    for &([a, b], j) in c.meets {
        for piece in clip(p.to2(a), p.to2(b)) {
            let [s, e] = piece;
            let len = hypot2(e[0] - s[0], e[1] - s[1]);
            let mut ts: Vec<f64> = if c.prev.is_none() {
                let h = c.sizes[c.pi].min(c.sizes[j]);
                let n = ((len / h - 1e-9).ceil() as usize).max(1);
                (0..=n).map(|k| k as f64 / n as f64).collect()
            } else {
                let mut ts = vec![0.0, 1.0];
                ts.extend(
                    prev.iter()
                        .chain(c.extra)
                        .filter_map(|&q| on_piece(q, piece)),
                );
                ts
            };
            sort_by_key_f64(&mut ts, |&t| t);
            ts.dedup_by(|x, y| (*x - *y) * len <= tol);
            let pts: Vec<P2> = ts
                .iter()
                .map(|&t| [s[0] + t * (e[0] - s[0]), s[1] + t * (e[1] - s[1])])
                .collect();
            g.polyline(&pts, true);
        }
    }
    for l in loops() {
        let mut closed = l.clone();
        closed.push(l[0]);
        g.polyline(&closed, false);
    }
    let (mut in_plane, mut crossing_members) = (Vec::new(), Vec::new());
    for (k, e) in c.members.iter().enumerate() {
        let (a, b) = (c.base[e.a], c.base[e.b]);
        let (sa, sb) = (dot(p.n, a) - p.d, dot(p.n, b) - p.d);
        if sa.abs() <= tol && sb.abs() <= tol {
            let pieces = clip(p.to2(a), p.to2(b));
            if !pieces.is_empty() {
                in_plane.push(k);
            }
            for piece in pieces {
                g.polyline(&piece, false);
            }
        } else if (sa > tol && sb < -tol) || (sa < -tol && sb > tol) {
            let q = p.to2(add(a, scale(sub(b, a), sa / (sa - sb))));
            if in_any(q) {
                g.point(q);
                crossing_members.push((k, q));
            }
        }
    }
    for &x in c.base {
        if (dot(p.n, x) - p.d).abs() <= tol {
            let q = p.to2(x);
            if in_any(q) {
                g.point(q);
            }
        }
    }
    Meshed {
        tris: triangulate_areas(&g, &polys, c, tol),
        in_plane,
        crossing: crossing_members,
    }
}

fn triangulate_areas(
    g: &Graph,
    polys: &[(Vec<P2>, Vec<Vec<P2>>)],
    c: &Plane,
    tol: f64,
) -> Result<Vec<(usize, [P2; 3])>, MeshError> {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for q in &g.points {
        for k in 0..2 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    let diag = hypot2(hi[0] - lo[0], hi[1] - lo[1]);
    let merge_tolerance = if diag > 0.0 {
        (tol / diag).clamp(1e-10, 5e-4)
    } else {
        1e-10
    };
    let mut pslg = Pslg {
        points: g.points.clone(),
        segments: g.segments.clone(),
        fixed_segments: g.fixed.clone(),
        ..Pslg::default()
    };
    let cdt = MeshOptions {
        min_angle: 0.0,
        smoothing: 0,
        merge_tolerance,
        ..MeshOptions::default()
    };
    let coarse = triangulate(&pslg, &cdt)?;
    let area_of = |q: P2| {
        polys
            .iter()
            .position(|(o, h)| in_polygon(q, o, 0.0) && !h.iter().any(|h| in_polygon(q, h, 0.0)))
    };
    // One seed per region of the first triangulation (triangles joined across edges that are not segments).
    let fixed: std::collections::HashSet<[u32; 2]> = coarse
        .segments
        .iter()
        .map(|&[a, b]| [a.min(b), a.max(b)])
        .collect();
    let nt = coarse.triangles.len() / 3;
    let mut seen = vec![false; nt];
    for t0 in 0..nt {
        if seen[t0] {
            continue;
        }
        seen[t0] = true;
        let mut stack = vec![t0];
        while let Some(t) = stack.pop() {
            for k in 0..3 {
                let n = coarse.neighbors[3 * t + k];
                let (a, b) = (
                    coarse.triangles[3 * t + (k + 1) % 3],
                    coarse.triangles[3 * t + (k + 2) % 3],
                );
                if n >= 0 && !seen[n as usize] && !fixed.contains(&[a.min(b), a.max(b)]) {
                    seen[n as usize] = true;
                    stack.push(n as usize);
                }
            }
        }
        let v = coarse.triangles[3 * t0..3 * t0 + 3]
            .iter()
            .map(|&i| coarse.points[i as usize]);
        let q = v.fold([0.0, 0.0], |s, x| [s[0] + x[0] / 3.0, s[1] + x[1] / 3.0]);
        match area_of(q) {
            Some(a) => pslg.regions.push(Region {
                seed: q,
                attribute: a as i32 + 1,
                size: Some(c.geos[c.p.areas[a]].size),
                max_area: None,
            }),
            None => pslg.holes.push(q),
        }
    }
    let mesh = triangulate(
        &pslg,
        &MeshOptions {
            merge_tolerance,
            ..MeshOptions::default()
        },
    )?;
    Ok(mesh
        .triangles
        .chunks(3)
        .zip(&mesh.triangle_attributes)
        .filter(|(_, &a)| a > 0)
        .map(|(t, &a)| {
            let q = |k: usize| mesh.points[t[k] as usize];
            (a as usize - 1, [q(0), q(1), q(2)])
        })
        .collect())
}
