//! `subdivide_shells`: a line-by-line port of PySees' `meshShells` (Edit › Mesh shells), kept identical to it (the
//! fixtures in `tests/shell_fixtures/` were exported from it).
//!
//! Each quad is a bilinear patch; a triangle is first split into three quads (corner, edge midpoints, centroid).
//! Breakpoints (the uniform divisions, or with `connect` the parameters of every point where another element meets
//! the shell) run as full lines across a patch and carry over to patches sharing all or part of an edge, so
//! neighbouring shells share their nodes. With `size` each interval is divided so no side exceeds the size, with
//! the larger count across shared edges. Nodes merge as PySees' `DrawBatch.node` does: the first node, in index
//! order, within the merge tolerance on every coordinate.

use std::collections::HashMap;

use crate::geom::{cross, dot, hypot, js_round, round12, V3};
use crate::{MemberChain, Shape, ShellMeshInput, ShellMeshMode, ShellMeshOutput, ShellPart};

const EPS: f64 = 1e-9;
/// Edge k of a patch: its endpoints at parameter 0 and 1, and the direction (0 = u, 1 = v) it runs in.
const EDGES: [(usize, usize, usize); 4] = [(0, 1, 0), (1, 2, 1), (3, 2, 0), (0, 3, 1)];

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
/// `a + k b`.
fn add(a: V3, b: V3, k: f64) -> V3 {
    [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]]
}
fn len(a: V3) -> f64 {
    hypot(&a)
}
fn lerp(a: V3, b: V3, t: f64) -> V3 {
    add(a, sub(b, a), t)
}
/// JavaScript's `Math.min(1, Math.max(0, x))` (NaN stays NaN).
fn clamp01(x: f64) -> f64 {
    if x.is_nan() {
        x
    } else {
        x.clamp(0.0, 1.0)
    }
}
fn js_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}
fn js_min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

/// `x > 0` (false for NaN, as JavaScript's `!(x > 0)` tests).
fn positive(x: f64) -> bool {
    x > 0.0
}

fn bilinear(c: &[V3; 4], u: f64, v: f64) -> V3 {
    let k = |k: usize| {
        (1.0 - u) * (1.0 - v) * c[0][k]
            + u * (1.0 - v) * c[1][k]
            + u * v * c[2][k]
            + (1.0 - u) * v * c[3][k]
    };
    [k(0), k(1), k(2)]
}

/// (u, v) of `q` on a patch, by Gauss–Newton on the bilinear map; None when it is off the surface or outside.
fn inverse(c: &[V3; 4], q: V3, tol: f64) -> Option<(f64, f64)> {
    let (mut u, mut v) = (0.5, 0.5);
    let twist = sub(add(c[2], c[0], 1.0), add(c[1], c[3], 1.0));
    for _ in 0..30 {
        let r = sub(bilinear(c, u, v), q);
        let pu = add(sub(c[1], c[0]), twist, v);
        let pv = add(sub(c[3], c[0]), twist, u);
        let (a, b, d) = (dot(pu, pu), dot(pu, pv), dot(pv, pv));
        let det = a * d - b * b;
        if !positive(det.abs()) {
            return None;
        }
        let (gu, gv) = (dot(pu, r), dot(pv, r));
        let du = (d * gu - b * gv) / det;
        let dv = (a * gv - b * gu) / det;
        u -= du;
        v -= dv;
        if du.abs() + dv.abs() < 1e-14 {
            break;
        }
    }
    if len(sub(bilinear(c, u, v), q)) > tol
        || u < -EPS
        || u > 1.0 + EPS
        || v < -EPS
        || v > 1.0 + EPS
    {
        return None;
    }
    Some((js_min(1.0, js_max(0.0, u)), js_min(1.0, js_max(0.0, v))))
}

/// Closest points of segments p0–p1 and q0–q1 (parameters clamped): (s, t, distance).
fn seg_seg(p0: V3, p1: V3, q0: V3, q1: V3) -> (f64, f64, f64) {
    let (d1, d2, r) = (sub(p1, p0), sub(q1, q0), sub(p0, q0));
    let (a, e, f, c, b) = (
        dot(d1, d1),
        dot(d2, d2),
        dot(d2, r),
        dot(d1, r),
        dot(d1, d2),
    );
    let den = a * e - b * b;
    let mut s = if den > EPS * a * e {
        clamp01((b * f - c * e) / den)
    } else {
        0.0
    };
    let mut t = (b * s + f) / e;
    if t < 0.0 {
        t = 0.0;
        s = clamp01(-c / a);
    } else if t > 1.0 {
        t = 1.0;
        s = clamp01((b - c) / a);
    }
    (s, t, len(sub(add(p0, d1, s), add(q0, d2, t))))
}

fn insert(xs: &mut Vec<f64>, x: f64) -> bool {
    if x <= EPS || x >= 1.0 - EPS || xs.iter().any(|&y| (y - x).abs() <= EPS) {
        return false;
    }
    xs.push(x);
    xs.sort_by(|p, q| p.partial_cmp(q).unwrap_or(std::cmp::Ordering::Equal));
    true
}

struct Patch {
    c: [V3; 4],
    source: usize,
    st: [Vec<f64>; 2],
    counts: [Vec<u32>; 2],
}

/// Nodes by position: the first, in index order, within `tol` on each of the first `ndm` coordinates.
struct Nodes {
    coords: Vec<V3>,
    cells: HashMap<[i64; 3], Vec<usize>>,
    tol: f64,
    ndm: usize,
}

impl Nodes {
    fn key(&self, x: V3) -> [i64; 3] {
        let h = 2.0 * self.tol;
        [0, 1, 2].map(|k| {
            if k < self.ndm {
                (x[k] / h).floor() as i64
            } else {
                0
            }
        })
    }
    fn add(&mut self, x: V3) -> usize {
        let id = self.coords.len();
        self.coords.push(x);
        self.cells.entry(self.key(x)).or_default().push(id);
        id
    }
    fn node(&mut self, p: V3) -> usize {
        let (lo, hi) = (
            self.key(p.map(|v| v - self.tol)),
            self.key(p.map(|v| v + self.tol)),
        );
        let mut best: Option<usize> = None;
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    for &id in self.cells.get(&[i, j, k]).into_iter().flatten() {
                        let x = self.coords[id];
                        if (0..self.ndm).all(|d| (p[d] - x[d]).abs() <= self.tol)
                            && best.is_none_or(|b| id < b)
                        {
                            best = Some(id);
                        }
                    }
                }
            }
        }
        if let Some(id) = best {
            return id;
        }
        let ndm = self.ndm;
        let tol = self.tol;
        let c: V3 = [0, 1, 2].map(|k| {
            if k >= ndm || p[k].abs() < tol {
                0.0
            } else {
                p[k]
            }
        });
        self.add(c)
    }
}

pub fn subdivide(input: &ShellMeshInput) -> ShellMeshOutput {
    let tol = input.tolerance;
    let at = |i: u32| input.points[i as usize];
    let n = js_round(input.n).max(1.0);
    let divide = input.mode == ShellMeshMode::Divide;

    let mut patches: Vec<Patch> = Vec::new();
    for (si, s) in input.shells.iter().enumerate() {
        let p: Vec<V3> = s.iter().map(|&i| at(i)).collect();
        let quads: Vec<[V3; 4]> = if p.len() == 4 {
            vec![[p[0], p[1], p[2], p[3]]]
        } else {
            let g0 = add(add(p[0], p[1], 1.0), p[2], 1.0);
            let g = g0.map(|x| x / 3.0);
            let (m01, m12, m20) = (
                lerp(p[0], p[1], 0.5),
                lerp(p[1], p[2], 0.5),
                lerp(p[2], p[0], 0.5),
            );
            vec![
                [p[0], m01, g, m20],
                [p[1], m12, g, m01],
                [p[2], m20, g, m12],
            ]
        };
        // A triangle's sub-quads cover half an edge: n/2 each keeps n per edge when n is even.
        let k = if p.len() == 4 || n % 2.0 != 0.0 {
            n
        } else {
            n / 2.0
        };
        for c in quads {
            let uni: Vec<f64> = if divide {
                (0..=k as usize).map(|i| i as f64 / k).collect()
            } else {
                vec![0.0, 1.0]
            };
            patches.push(Patch {
                c,
                source: si,
                st: [uni.clone(), uni],
                counts: [Vec::new(), Vec::new()],
            });
        }
    }

    // Points where other elements meet a patch become breakpoints.
    let members: Vec<usize> = (0..input.members.len())
        .filter(|&k| {
            let [i, j] = input.members[k];
            len(sub(at(j), at(i))) > tol
        })
        .collect();
    if input.connect {
        for pa in patches.iter_mut() {
            let lo: Vec<f64> = (0..3)
                .map(|k| pa.c.iter().map(|q| q[k]).fold(f64::INFINITY, f64::min) - tol)
                .collect();
            let hi: Vec<f64> = (0..3)
                .map(|k| pa.c.iter().map(|q| q[k]).fold(f64::NEG_INFINITY, f64::max) + tol)
                .collect();
            let in_box = |q: V3| (0..3).all(|k| q[k] >= lo[k] && q[k] <= hi[k]);
            let force = |pa: &mut Patch, q: V3| {
                if let Some((u, v)) = in_box(q).then(|| inverse(&pa.c, q, tol)).flatten() {
                    insert(&mut pa.st[0], u);
                    insert(&mut pa.st[1], v);
                }
            };
            for &x in &input.points {
                force(pa, x);
            }
            let g = pa.c.iter().fold([0.0; 3], |s, &q| add(s, q, 0.25));
            let nrm = cross(sub(pa.c[2], pa.c[0]), sub(pa.c[3], pa.c[1]));
            let nl = len(nrm);
            if !positive(nl) {
                continue;
            }
            let nn = nrm.map(|x| x / nl);
            for &k in &members {
                let (a, b) = (at(input.members[k][0]), at(input.members[k][1]));
                if !(0..3).all(|k| js_min(b[k], a[k]) <= hi[k] && js_max(b[k], a[k]) >= lo[k]) {
                    continue;
                }
                let (da, db) = (dot(sub(a, g), nn), dot(sub(b, g), nn));
                if da.abs() <= tol && db.abs() <= tol {
                    // In the shell's plane: where it crosses the patch's edges (its ends inside were forced as nodes).
                    for (i, j, _) in EDGES {
                        let (s, _, d) = seg_seg(a, b, pa.c[i], pa.c[j]);
                        if d <= tol {
                            force(pa, lerp(a, b, s));
                        }
                    }
                } else if (da > tol && db < -tol) || (da < -tol && db > tol) {
                    force(pa, lerp(a, b, da / (da - db)));
                }
            }
        }
    }

    // Edges shared (wholly or partly) between patches: B's parameter = (A's − t0) / (t1 − t0) over A's [lo, hi].
    struct Link {
        a: usize,
        ea: usize,
        b: usize,
        eb: usize,
        t0: f64,
        t1: f64,
        lo: f64,
        hi: f64,
    }
    let mut links: Vec<Link> = Vec::new();
    for a in 0..patches.len() {
        for b in 0..patches.len() {
            if a == b {
                continue;
            }
            for (ea, &(a0, a1, _)) in EDGES.iter().enumerate() {
                for (eb, &(b0, b1, _)) in EDGES.iter().enumerate() {
                    let (p0, p1) = (patches[a].c[a0], patches[a].c[a1]);
                    let (q0, q1) = (patches[b].c[b0], patches[b].c[b1]);
                    let d = sub(p1, p0);
                    let l2 = dot(d, d);
                    if !positive(l2) {
                        continue;
                    }
                    let t = |q: V3| dot(sub(q, p0), d) / l2;
                    let (t0, t1) = (t(q0), t(q1));
                    if len(sub(lerp(p0, p1, t0), q0)) > tol || len(sub(lerp(p0, p1, t1), q1)) > tol
                    {
                        continue;
                    }
                    let lo = js_max(0.0, js_min(t0, t1));
                    let hi = js_min(1.0, js_max(t0, t1));
                    if hi - lo > 1e-6 {
                        links.push(Link {
                            a,
                            ea,
                            b,
                            eb,
                            t0,
                            t1,
                            lo,
                            hi,
                        });
                    }
                }
            }
        }
    }
    let map_t = |l: &Link, s: f64| (s - l.t0) / (l.t1 - l.t0);
    let inside = |l: &Link, s: f64| s >= l.lo - EPS && s <= l.hi + EPS;
    let mut changed = true;
    let mut it = 0;
    while changed && it < 200 {
        changed = false;
        for l in &links {
            let src = patches[l.a].st[EDGES[l.ea].2].clone();
            for s in src {
                if inside(l, s) && insert(&mut patches[l.b].st[EDGES[l.eb].2], map_t(l, s)) {
                    changed = true;
                }
            }
        }
        it += 1;
    }

    // Divisions per interval, then the larger count across every shared interval.
    for pa in patches.iter_mut() {
        for d in 0..2 {
            let el = EDGES
                .iter()
                .filter(|e| e.2 == d)
                .map(|&(i, j, _)| len(sub(pa.c[j], pa.c[i])))
                .fold(f64::NEG_INFINITY, js_max);
            let st = &pa.st[d];
            pa.counts[d] = (1..st.len())
                .map(|i| {
                    if !divide && input.size > 0.0 {
                        js_max(1.0, (((st[i] - st[i - 1]) * el) / input.size - 1e-6).ceil()) as u32
                    } else {
                        1
                    }
                })
                .collect();
        }
    }
    let mut changed = true;
    let mut it = 0;
    while changed && it < 200 {
        changed = false;
        for l in &links {
            let (da, db) = (EDGES[l.ea].2, EDGES[l.eb].2);
            for i in 0..patches[l.a].st[da].len() - 1 {
                let (x0, x1) = (patches[l.a].st[da][i], patches[l.a].st[da][i + 1]);
                if !inside(l, x0) || !inside(l, x1) {
                    continue;
                }
                let (y0, y1) = (map_t(l, x0), map_t(l, x1));
                let (ylo, yhi) = (js_min(y0, y1), js_max(y0, y1));
                let bs = &patches[l.b].st[db];
                let Some(j) = (0..bs.len()).find(|&k| {
                    k + 1 < bs.len()
                        && (bs[k] - ylo).abs() <= 1e-7
                        && (bs[k + 1] - yhi).abs() <= 1e-7
                }) else {
                    continue;
                };
                let (ca, cb) = (patches[l.a].counts[da][i], patches[l.b].counts[db][j]);
                let c = ca.max(cb);
                if ca != c || cb != c {
                    patches[l.a].counts[da][i] = c;
                    patches[l.b].counts[db][j] = c;
                    changed = true;
                }
            }
        }
        it += 1;
    }

    // Build the elements.
    let ndm = if input.ndm == 2 { 2 } else { 3 };
    let mut nodes = Nodes {
        coords: Vec::new(),
        cells: HashMap::new(),
        tol: input.merge_tolerance,
        ndm,
    };
    for &x in &input.points {
        nodes.add(x);
    }
    let base = input.points.len();
    let mut elements: Vec<ShellPart> = Vec::new();
    let mut used: Vec<usize> = Vec::new();
    let mut used_set = std::collections::HashSet::new();
    let mut made = vec![false; input.shells.len()];
    let mut put = |source: usize, pts: &[V3], nodes: &mut Nodes| {
        let ids: Vec<usize> = pts.iter().map(|q| nodes.node(q.map(round12))).collect();
        for &id in &ids {
            if used_set.insert(id) {
                used.push(id);
            }
        }
        let mut distinct = ids.clone();
        distinct.sort();
        distinct.dedup();
        if distinct.len() != ids.len() {
            return;
        }
        made[source] = true;
        elements.push(ShellPart {
            shell: source as u32,
            corners: ids.iter().map(|&i| i as u32).collect(),
        });
    };
    for pa in &patches {
        let fine: Vec<Vec<f64>> = (0..2)
            .map(|d| {
                let st = &pa.st[d];
                let mut f = vec![0.0];
                for i in 1..st.len() {
                    let c = pa.counts[d][i - 1];
                    for k in 0..c {
                        f.push(st[i - 1] + ((st[i] - st[i - 1]) * (k + 1) as f64) / c as f64);
                    }
                }
                f
            })
            .collect();
        for i in 0..fine[0].len() - 1 {
            for j in 0..fine[1].len() - 1 {
                let (u0, u1, v0, v1) = (fine[0][i], fine[0][i + 1], fine[1][j], fine[1][j + 1]);
                let q = [
                    bilinear(&pa.c, u0, v0),
                    bilinear(&pa.c, u1, v0),
                    bilinear(&pa.c, u1, v1),
                    bilinear(&pa.c, u0, v1),
                ];
                if input.shape == Shape::Quad {
                    put(pa.source, &q, &mut nodes);
                } else if len(sub(q[2], q[0])) <= len(sub(q[3], q[1])) {
                    put(pa.source, &[q[0], q[1], q[2]], &mut nodes);
                    put(pa.source, &[q[0], q[2], q[3]], &mut nodes);
                } else {
                    put(pa.source, &[q[0], q[1], q[3]], &mut nodes);
                    put(pa.source, &[q[1], q[2], q[3]], &mut nodes);
                }
            }
        }
    }
    let x = nodes.coords;

    // Split members at the mesh nodes on them.
    let mut splits: Vec<MemberChain> = Vec::new();
    if input.connect {
        for &k in &members {
            let [i, j] = input.members[k].map(|v| v as usize);
            let (a, z) = (x[i], x[j]);
            let d = sub(z, a);
            let l2 = dot(d, d);
            let mut on: Vec<(usize, f64)> = used
                .iter()
                .filter(|&&id| id != i && id != j)
                .map(|&id| (id, dot(sub(x[id], a), d) / l2))
                .filter(|&(id, t)| {
                    t > EPS && t < 1.0 - EPS && len(sub(lerp(a, z, t), x[id])) <= tol
                })
                .collect();
            if on.is_empty() {
                continue;
            }
            on.sort_by(|p, q| p.1.partial_cmp(&q.1).unwrap_or(std::cmp::Ordering::Equal));
            let mut chain = vec![i as u32];
            chain.extend(on.iter().map(|&(id, _)| id as u32));
            chain.push(j as u32);
            splits.push(MemberChain {
                member: k as u32,
                chain,
            });
        }
    }

    // Mesh nodes inside an edge of a shell that doesn't use them.
    let mut hanging = std::collections::HashSet::new();
    let unmeshed = input
        .shells
        .iter()
        .zip(&made)
        .filter(|(_, &m)| !m)
        .map(|(s, _)| s);
    for s in input.others.iter().chain(unmeshed) {
        let s: Vec<usize> = s.iter().map(|&i| i as usize).collect();
        if !s.iter().any(|id| used_set.contains(id)) {
            continue;
        }
        for k in 0..s.len() {
            let (p0, p1) = (x[s[k]], x[s[(k + 1) % s.len()]]);
            let d = sub(p1, p0);
            let l2 = dot(d, d);
            for &id in &used {
                if s.contains(&id) {
                    continue;
                }
                let t = dot(sub(x[id], p0), d) / l2;
                if t > 1e-6 && t < 1.0 - 1e-6 && len(sub(lerp(p0, p1, t), x[id])) <= tol {
                    hanging.insert(id);
                }
            }
        }
    }
    ShellMeshOutput {
        nodes: x[base..].to_vec(),
        elements,
        splits,
        hanging: hanging.len() as u32,
    }
}
