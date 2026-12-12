//! The `grid` method: a line-by-line port of PySees' `autoMesh.ts` (`divideFrames`, `meshAreas`, `meshPlanes`).
//!
//! 1. Members with a split are divided at nodes on them, where two of them cross, and to their maximum length.
//! 2. Areas are checked and grouped by plane; each plane gets a (u, v) frame.
//! 3. Per plane, mesh lines run along u and v through every outline and opening corner, every node in an area,
//!    every member in the plane along u or v, and where other planes meet it; skew lines become cuts. Each gap is
//!    divided under the area's size.
//! 4. Strips between u lines are clipped into convex pieces of 3 to 6 corners, made quads (corner quality ≥ 0.25)
//!    or triangles, or split by the best corner angles. Points merge with existing nodes within the tolerance.
//! 5. Planes meeting along a line exchange the nodes they put on it and are meshed once more.
//! 6. Members lying in a plane or crossing it are split at the mesh nodes on them.

use std::collections::{HashMap, HashSet};

use crate::free;
use crate::geom::*;
use crate::{
    AreaMeshInput, AreaMeshOutput, FramePieces, MemberSplitChain, Method, Plane, Problem, Severity,
    Shape, Shell,
};

const QUAD_MIN: f64 = 0.25;

/// Nodes by position, within `tol`: cells of side 2 tol keyed by a 32-bit hash, as PySees' `NodeGrid` (collisions
/// only cost a distance check, but they set the order candidates are tried in, so the hash is the same).
struct NodeGrid {
    cells: HashMap<i32, Vec<usize>>,
    h: f64,
    tol: f64,
}

impl NodeGrid {
    fn new(tol: f64) -> Self {
        Self {
            cells: HashMap::new(),
            h: 2.0 * tol,
            tol,
        }
    }
    fn hash(i: f64, j: f64, k: f64) -> i32 {
        let f = |x: f64, m: i64| (x as i64).wrapping_mul(m) as i32;
        f(i, 73856093) ^ f(j, 19349663) ^ f(k, 83492791)
    }
    fn add(&mut self, id: usize, x: V3) {
        let key = Self::hash(
            (x[0] / self.h).floor(),
            (x[1] / self.h).floor(),
            (x[2] / self.h).floor(),
        );
        self.cells.entry(key).or_default().push(id);
    }
    fn find(&self, x: V3, coords: &[V3]) -> Option<usize> {
        let b = x.map(|v| js_round(v / self.h) - 1.0);
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let Some(c) = self.cells.get(&Self::hash(
                        b[0] + i as f64,
                        b[1] + j as f64,
                        b[2] + k as f64,
                    )) else {
                        continue;
                    };
                    for &id in c {
                        let p = coords[id];
                        if (0..3).all(|m| (p[m] - x[m]).abs() <= self.tol)
                            && len(sub(p, x)) <= self.tol
                        {
                            return Some(id);
                        }
                    }
                }
            }
        }
        None
    }
}

/// Node coordinates with a position lookup. New nodes are rounded to 12 digits (0 within the tolerance).
struct Store {
    coords: Vec<V3>,
    grid: NodeGrid,
    tol: f64,
}

impl Store {
    fn new(coords: &[V3], tol: f64) -> Self {
        let mut grid = NodeGrid::new(tol);
        for (id, &x) in coords.iter().enumerate() {
            grid.add(id, x);
        }
        Self {
            coords: coords.to_vec(),
            grid,
            tol,
        }
    }
    fn find(&self, x: V3) -> Option<usize> {
        self.grid.find(x, &self.coords)
    }
    fn node_at(&mut self, x: V3) -> usize {
        if let Some(id) = self.find(x) {
            return id;
        }
        let id = self.coords.len();
        let c = x.map(|v| if v.abs() < self.tol { 0.0 } else { round12(v) });
        self.coords.push(c);
        self.grid.add(id, c);
        id
    }
}

/// A member after frame division: input member `member`, its piece `piece`, from node `a` to `b`.
pub(crate) struct Piece {
    pub member: usize,
    pub piece: usize,
    pub a: usize,
    pub b: usize,
}

pub(crate) struct Geo {
    pub area: usize,
    pub outline: Vec<V3>,
    pub holes: Vec<Vec<V3>>,
    pub n: V3,
    pub size: f64,
    pub quads: bool,
    pub angle: f64,
    pub method: Method,
}

pub(crate) struct Pl {
    pub n: V3,
    pub d: f64,
    pub o: V3,
    pub u: V3,
    pub v: V3,
    pub areas: Vec<usize>,
}

impl Pl {
    pub fn to2(&self, x: V3) -> P2 {
        let r = sub(x, self.o);
        [dot(r, self.u), dot(r, self.v)]
    }
    pub fn to3(&self, q: P2) -> V3 {
        add(
            add(self.o, scale(self.u, q[0])),
            add(
                scale(self.v, q[1]),
                scale(self.n, self.d - dot(self.n, self.o)),
            ),
        )
    }
}

pub fn mesh(input: &AreaMeshInput) -> AreaMeshOutput {
    let tol = input.tolerance;
    let mut store = Store::new(&input.points, tol);
    let (frames, pieces) = divide_frames(input, &mut store);
    let base = store.coords;
    let mut out = mesh_areas(input, &base, &pieces, tol);
    out.frames = frames;
    out
}

pub(crate) fn sort_by_key_f64<T>(v: &mut [T], key: impl Fn(&T) -> f64) {
    v.sort_by(|a, b| {
        key(a)
            .partial_cmp(&key(b))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
}

fn push_unique(v: &mut Vec<usize>, id: usize) {
    if !v.contains(&id) {
        v.push(id);
    }
}

/// Members with a split, divided (PySees' `divideFrames`). Returns the divided members' chains and every member
/// as pieces, in PySees' element order (whole members and first pieces in input order, then later pieces).
fn divide_frames(input: &AreaMeshInput, store: &mut Store) -> (Vec<FramePieces>, Vec<Piece>) {
    let tol = store.tol;
    let pts = &input.points;
    let ends = |m: usize| {
        (
            pts[input.members[m].i as usize],
            pts[input.members[m].j as usize],
        )
    };
    let auto: Vec<usize> = (0..input.members.len())
        .filter(|&m| input.members[m].split.is_some())
        .collect();
    let mut at: HashMap<usize, Vec<usize>> = auto.iter().map(|&m| (m, Vec::new())).collect();
    let joints: Vec<usize> = auto
        .iter()
        .copied()
        .filter(|&m| {
            input.members[m]
                .split
                .as_ref()
                .is_some_and(|s| s.at_intersections)
        })
        .collect();
    for &e in &joints {
        let (a, b) = ends(e);
        let (d, mem) = (sub(b, a), &input.members[e]);
        let l2 = dot(d, d);
        let lo: Vec<f64> = (0..3).map(|k| a[k].min(b[k]) - tol).collect();
        let hi: Vec<f64> = (0..3).map(|k| a[k].max(b[k]) + tol).collect();
        for (n, &x) in pts.iter().enumerate() {
            if n == mem.i as usize
                || n == mem.j as usize
                || (0..3).any(|k| x[k] < lo[k] || x[k] > hi[k])
            {
                continue;
            }
            let t = dot(sub(x, a), d) / l2;
            if t > 1e-9 && t < 1.0 - 1e-9 && len(sub(add(a, scale(d, t)), x)) <= tol {
                push_unique(at.get_mut(&e).unwrap(), n);
            }
        }
    }
    // Crossings: the closest points of two segments, when they meet inside both (not at a shared end).
    for (ii, &e) in joints.iter().enumerate() {
        for &f in &joints[ii + 1..] {
            let ((a, b), (c, d)) = (ends(e), ends(f));
            let (r, q, w) = (sub(b, a), sub(d, c), sub(a, c));
            let (aa, bb, cc, dd, ee) = (dot(r, r), dot(r, q), dot(q, q), dot(r, w), dot(q, w));
            let den = aa * cc - bb * bb;
            if den <= 1e-12 * aa * cc {
                continue;
            }
            let (s, t) = ((bb * ee - cc * dd) / den, (aa * ee - bb * dd) / den);
            if s <= 1e-9 || s >= 1.0 - 1e-9 || t <= 1e-9 || t >= 1.0 - 1e-9 {
                continue;
            }
            let x = add(a, scale(r, s));
            if len(sub(x, add(c, scale(q, t)))) > tol {
                continue;
            }
            let id = store.node_at(x);
            push_unique(at.get_mut(&e).unwrap(), id);
            push_unique(at.get_mut(&f).unwrap(), id);
        }
    }
    let mut frames = Vec::new();
    let mut later = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    for (m, mem) in input.members.iter().enumerate() {
        let (i, j) = (mem.i as usize, mem.j as usize);
        let Some(split) = &mem.split else {
            pieces.push(Piece {
                member: m,
                piece: 0,
                a: i,
                b: j,
            });
            continue;
        };
        let (a, b) = ends(m);
        let d = sub(b, a);
        let l2 = dot(d, d);
        let proj = |id: usize, coords: &[V3]| dot(sub(coords[id], a), d);
        let inner = &at[&m];
        let mut ts: Vec<f64> = inner
            .iter()
            .map(|&id| proj(id, &store.coords) / l2)
            .collect();
        sort_by_key_f64(&mut ts, |&t| t);
        ts.insert(0, 0.0);
        ts.push(1.0);
        let mut sorted = inner.clone();
        sort_by_key_f64(&mut sorted, |&id| proj(id, &store.coords));
        let mut chain = vec![i];
        chain.extend(sorted);
        chain.push(j);
        if split.max_length > 0.0 {
            let l = l2.sqrt();
            let mut out = vec![chain[0]];
            for k in 0..chain.len() - 1 {
                let n = ((((ts[k + 1] - ts[k]) * l) / split.max_length - 1e-9).ceil()).max(1.0)
                    as usize;
                for s in 1..n {
                    out.push(store.node_at(add(
                        a,
                        scale(d, ts[k] + ((ts[k + 1] - ts[k]) * s as f64) / n as f64),
                    )));
                }
                out.push(chain[k + 1]);
            }
            chain = out;
        }
        if chain.len() < 3 {
            pieces.push(Piece {
                member: m,
                piece: 0,
                a: i,
                b: j,
            });
            continue;
        }
        for k in 0..chain.len() - 1 {
            let p = Piece {
                member: m,
                piece: k,
                a: chain[k],
                b: chain[k + 1],
            };
            if k == 0 {
                pieces.push(p)
            } else {
                later.push(p)
            }
        }
        frames.push(FramePieces {
            member: m as u32,
            chain: chain.iter().map(|&n| n as u32).collect(),
        });
    }
    pieces.extend(later);
    (frames, pieces)
}

fn mesh_areas(input: &AreaMeshInput, base: &[V3], members: &[Piece], tol: f64) -> AreaMeshOutput {
    let mut problems = Vec::new();
    let mut geos: Vec<Geo> = Vec::new();
    for (k, a) in input.areas.iter().enumerate() {
        let area = k as u32;
        if a.outline.len() < 3 {
            problems.push(Problem::TooFewCorners {
                severity: Severity::Error,
                area,
            });
            continue;
        }
        if a.size <= 0.0 {
            problems.push(Problem::NoSize {
                severity: Severity::Error,
                area,
            });
            continue;
        }
        let outline: Vec<V3> = a.outline.iter().map(|&i| base[i as usize]).collect();
        let holes: Vec<Vec<V3>> = a
            .openings
            .iter()
            .map(|h| h.iter().map(|&i| base[i as usize]).collect())
            .collect();
        let nn = newell(&outline);
        if len(nn) <= tol * tol {
            problems.push(Problem::NoArea {
                severity: Severity::Error,
                area,
            });
            continue;
        }
        let n = unit(nn);
        let size = outline
            .iter()
            .map(|&p| len(sub(p, outline[0])))
            .fold(f64::NEG_INFINITY, f64::max);
        let off = outline
            .iter()
            .chain(holes.iter().flatten())
            .map(|&p| dot(n, sub(p, outline[0])).abs())
            .fold(f64::NEG_INFINITY, f64::max);
        if off > tol.max(1e-6 * size) {
            problems.push(Problem::NotPlanar {
                severity: Severity::Error,
                area,
                offset: off,
            });
            continue;
        }
        geos.push(Geo {
            area: k,
            outline,
            holes,
            n,
            size: a.size,
            quads: a.shape == Shape::Quad,
            angle: a.angle,
            method: a.method,
        });
    }

    // Planes: coplanar areas mesh together.
    let mut planes: Vec<Pl> = Vec::new();
    for (gi, g) in geos.iter().enumerate() {
        let n = canonical_normal(g.n);
        let d = dot(n, g.outline[0]);
        if let Some(p) = planes
            .iter_mut()
            .find(|q| dot(q.n, n).abs() > 1.0 - 1e-9 && (q.d - d).abs() <= tol)
        {
            let first = &geos[p.areas[0]];
            if g.angle != first.angle {
                problems.push(Problem::AngleOverridden {
                    severity: Severity::Warning,
                    area: g.area as u32,
                    plane: first.area as u32,
                    angle: first.angle,
                });
            }
            if g.method != first.method {
                problems.push(Problem::MethodOverridden {
                    severity: Severity::Warning,
                    area: g.area as u32,
                    plane: first.area as u32,
                    method: first.method,
                });
            }
            p.areas.push(gi);
        } else {
            let (u, v) = plane_axes(n, g.angle);
            planes.push(Pl {
                n,
                d,
                o: g.outline[0],
                u,
                v,
                areas: vec![gi],
            });
        }
    }

    // Points other planes put on a shared line, per plane (2D). Two passes settle it: the second only adds the
    // first's points.
    let meets: Vec<Vec<([V3; 2], usize)>> = (0..planes.len())
        .map(|i| meeting_lines(&planes, &geos, i, tol))
        .collect();
    let methods: Vec<Method> = (0..planes.len())
        .map(|i| match geos[planes[i].areas[0]].method {
            Method::Auto if aligned(&planes[i], &geos, base, members, &meets[i], tol) => {
                Method::Grid
            }
            Method::Auto => Method::Free,
            m => m,
        })
        .collect();
    let ctx = Ctx {
        input,
        base,
        members,
        planes: &planes,
        geos: &geos,
        meets: &meets,
        methods: &methods,
        tol,
    };
    let mut extra: Vec<Vec<P2>> = vec![Vec::new(); planes.len()];
    let mut pass = mesh_planes(&ctx, &extra, None);
    if planes.len() > 1 {
        let before: Vec<usize> = extra.iter().map(Vec::len).collect();
        extra = shared_line_points(&planes, &geos, &pass.plane_nodes, tol);
        if extra.iter().zip(&before).any(|(e, &b)| e.len() != b) {
            let first = std::mem::take(&mut pass.plane_nodes);
            pass = mesh_planes(&ctx, &extra, Some(&first));
        }
    }
    problems.extend(pass.problems);
    let new_from = input.points.len();
    AreaMeshOutput {
        nodes: pass.coords[new_from..].to_vec(),
        frames: Vec::new(),
        shells: pass.shells,
        splits: pass.splits,
        planes: planes
            .iter()
            .zip(&methods)
            .map(|(p, &method)| Plane {
                normal: p.n,
                offset: p.d,
                origin: p.o,
                u: p.u,
                v: p.v,
                areas: p.areas.iter().map(|&g| geos[g].area as u32).collect(),
                method,
            })
            .collect(),
        problems,
    }
}

/// Where other planes' areas meet plane `i`: their outline edges lying in it, and the chords where an area passes
/// through it. The mesh of plane `i` follows them, so the shared line has nodes on both sides.
fn meeting_lines(planes: &[Pl], geos: &[Geo], i: usize, tol: f64) -> Vec<([V3; 2], usize)> {
    let p = &planes[i];
    let mut out = Vec::new();
    for (j, q) in planes.iter().enumerate() {
        if j == i || dot(p.n, q.n).abs() > 1.0 - 1e-9 {
            continue;
        }
        let dir = unit(cross(p.n, q.n));
        for &gi in &q.areas {
            let pts = &geos[gi].outline;
            let n = pts.len();
            let s: Vec<f64> = pts.iter().map(|&x| dot(p.n, x) - p.d).collect();
            let on: Vec<bool> = s.iter().map(|v| v.abs() <= tol).collect();
            let mut chord: Vec<V3> = Vec::new();
            for k in 0..n {
                let m = (k + 1) % n;
                let (a, b) = (pts[k], pts[m]);
                if on[k] && on[m] {
                    out.push(([a, b], j));
                }
                // A corner on the plane between corners on either side, or an edge crossing it.
                if on[k] {
                    let prev = (k + n - 1) % n;
                    if !on[prev] && !on[m] && s[prev] * s[m] < 0.0 {
                        chord.push(a);
                    }
                } else if !on[m] && s[k] * s[m] < 0.0 {
                    chord.push(add(a, scale(sub(b, a), s[k] / (s[k] - s[m]))));
                }
            }
            sort_by_key_f64(&mut chord, |&x| dot(x, dir));
            for k in (0..chord.len().saturating_sub(1)).step_by(2) {
                out.push(([chord[k], chord[k + 1]], j));
            }
        }
    }
    out
}

/// Points where another plane's mesh nodes lie on this plane's areas (the line two planes share), per plane.
fn shared_line_points(
    planes: &[Pl],
    geos: &[Geo],
    plane_nodes: &[Vec<V3>],
    tol: f64,
) -> Vec<Vec<P2>> {
    planes
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let polys: Vec<Vec<P2>> = p
                .areas
                .iter()
                .map(|&g| geos[g].outline.iter().map(|&x| p.to2(x)).collect())
                .collect();
            let mut pts = Vec::new();
            for (j, nodes) in plane_nodes.iter().enumerate() {
                if j == i {
                    continue;
                }
                for &x in nodes {
                    if (dot(p.n, x) - p.d).abs() > tol {
                        continue;
                    }
                    let q = p.to2(x);
                    if polys.iter().any(|poly| in_polygon(q, poly, tol)) {
                        pts.push(q);
                    }
                }
            }
            pts
        })
        .collect()
}

/// Sorted values, those within `tol` of the previous one dropped.
fn distinct(values: &[f64], tol: f64) -> Vec<f64> {
    let mut s = values.to_vec();
    sort_by_key_f64(&mut s, |&x| x);
    let mut out: Vec<f64> = Vec::new();
    for x in s {
        if out.last().is_none_or(|&l| x - l > tol) {
            out.push(x);
        }
    }
    out
}

/// Each gap divided so no part exceeds the size `size_at(a, b)` gives for it.
fn subdivide(lines: &[f64], size_at: impl Fn(f64, f64) -> f64) -> Vec<f64> {
    let mut out = vec![lines[0]];
    for w in lines.windows(2) {
        let (a, b) = (w[0], w[1]);
        let h = size_at(a, b);
        let n = if h > 0.0 && h.is_finite() {
            ((b - a) / h - 1e-9).ceil().max(1.0) as usize
        } else {
            1
        };
        for k in 1..n {
            out.push(a + ((b - a) * k as f64) / n as f64);
        }
        out.push(b);
    }
    out
}

/// Where segments a–b and c–d cross (parameters strictly inside a–b), or None.
pub(crate) fn crossing(a: P2, b: P2, c: P2, d: P2) -> Option<P2> {
    let r = [b[0] - a[0], b[1] - a[1]];
    let s = [d[0] - c[0], d[1] - c[1]];
    let den = r[0] * s[1] - r[1] * s[0];
    if den.abs() < 1e-15 {
        return None;
    }
    let t = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / den;
    let w = ((c[0] - a[0]) * r[1] - (c[1] - a[1]) * r[0]) / den;
    (t > 1e-9 && t < 1.0 - 1e-9 && w > -1e-9 && w < 1.0 + 1e-9)
        .then(|| [a[0] + t * r[0], a[1] + t * r[1]])
}

/// A convex polygon clipped to `lo ≤ v ≤ hi`.
fn clip_v(poly: &[P2], lo: f64, hi: f64) -> Vec<P2> {
    let half = |pts: &[P2], keep: &dyn Fn(P2) -> f64| {
        let mut res = Vec::new();
        for i in 0..pts.len() {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            let (fa, fb) = (keep(a), keep(b));
            if fa >= 0.0 {
                res.push(a);
            }
            if (fa >= 0.0) != (fb >= 0.0) {
                let t = fa / (fa - fb);
                res.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            }
        }
        res
    };
    half(&half(poly, &|q| q[1] - lo), &|q| hi - q[1])
}

/// Corner quality of a convex polygon: the smallest sine of its corner angles (0 for a straight or reflex corner).
fn quality(pts: &[P2]) -> f64 {
    let mut q = 1.0f64;
    let n = pts.len();
    for i in 0..n {
        let (p, a, b) = (pts[i], pts[(i + n - 1) % n], pts[(i + 1) % n]);
        let e1 = [b[0] - p[0], b[1] - p[1]];
        let e0 = [a[0] - p[0], a[1] - p[1]];
        let c = e1[0] * e0[1] - e1[1] * e0[0];
        let l = hypot2(e1[0], e1[1]) * hypot2(e0[0], e0[1]);
        q = q.min(if l > 0.0 { c / l } else { 0.0 });
    }
    q.max(0.0)
}

struct Split {
    parts: Vec<Vec<usize>>,
    q: f64,
    tris: usize,
}

/// A convex polygon (indices into `pts`, counter-clockwise) as quads and triangles: acceptable corners first, then
/// fewest triangles (quad mode), then best corners.
fn decompose(idx: &[usize], pts: &[P2], quads: bool) -> Split {
    let q = |ix: &[usize]| quality(&ix.iter().map(|&i| pts[i]).collect::<Vec<_>>());
    let better = |a: &Split, b: &Split| {
        let (oa, ob) = (a.q >= QUAD_MIN * 0.5, b.q >= QUAD_MIN * 0.5);
        if oa != ob {
            return oa;
        }
        if quads && a.tris != b.tris {
            return a.tris < b.tris;
        }
        a.q > b.q
    };
    if idx.len() == 3 {
        return Split {
            parts: vec![idx.to_vec()],
            q: q(idx),
            tris: 1,
        };
    }
    let mut best: Option<Split> = None;
    if idx.len() == 4 && quads {
        let qq = q(idx);
        if qq >= QUAD_MIN {
            return Split {
                parts: vec![idx.to_vec()],
                q: qq,
                tris: 0,
            };
        }
        best = Some(Split {
            parts: vec![idx.to_vec()],
            q: qq,
            tris: 0,
        });
    }
    let k = idx.len();
    for i in 0..k {
        for j in i + 2..k {
            if i == 0 && j == k - 1 {
                continue;
            }
            let left = decompose(&idx[i..=j], pts, quads);
            let right_idx: Vec<usize> = idx[j..].iter().chain(&idx[..=i]).copied().collect();
            let right = decompose(&right_idx, pts, quads);
            let mut parts = left.parts;
            parts.extend(right.parts);
            let cand = Split {
                parts,
                q: left.q.min(right.q),
                tris: left.tris + right.tris,
            };
            if best.as_ref().is_none_or(|b| better(&cand, b)) {
                best = Some(cand);
            }
        }
    }
    best.expect("a polygon of four or more corners has a split")
}

#[derive(Clone, Copy)]
struct Span {
    l: f64,
    r: f64,
    m: f64,
}

struct Pass {
    coords: Vec<V3>,
    shells: Vec<Shell>,
    splits: Vec<MemberSplitChain>,
    plane_nodes: Vec<Vec<V3>>,
    problems: Vec<Problem>,
}

/// What both passes over the planes share.
struct Ctx<'a> {
    input: &'a AreaMeshInput,
    base: &'a [V3],
    members: &'a [Piece],
    planes: &'a [Pl],
    geos: &'a [Geo],
    meets: &'a [Vec<([V3; 2], usize)>],
    /// Per plane, `grid` or `free`.
    methods: &'a [Method],
    tol: f64,
}

/// `auto`: whether every outline and opening edge, member in the plane over an area and line where another plane
/// meets it runs along u or v.
fn aligned(
    p: &Pl,
    geos: &[Geo],
    base: &[V3],
    members: &[Piece],
    meets: &[([V3; 2], usize)],
    tol: f64,
) -> bool {
    let along = |a: V3, b: V3| {
        let (a, b) = (p.to2(a), p.to2(b));
        (b[0] - a[0]).abs() <= tol || (b[1] - a[1]).abs() <= tol
    };
    let loops = p
        .areas
        .iter()
        .flat_map(|&g| std::iter::once(&geos[g].outline).chain(&geos[g].holes));
    let outlines: Vec<Vec<P2>> = p
        .areas
        .iter()
        .map(|&g| geos[g].outline.iter().map(|&x| p.to2(x)).collect())
        .collect();
    let near = |x: V3| outlines.iter().any(|o| in_polygon(p.to2(x), o, tol));
    loops
        .into_iter()
        .all(|l| (0..l.len()).all(|i| along(l[i], l[(i + 1) % l.len()])))
        && meets.iter().all(|&([a, b], _)| along(a, b))
        && members.iter().all(|e| {
            let (a, b) = (base[e.a], base[e.b]);
            let in_plane = (dot(p.n, a) - p.d).abs() <= tol && (dot(p.n, b) - p.d).abs() <= tol;
            !in_plane || along(a, b) || !(near(a) || near(b) || near(scale(add(a, b), 0.5)))
        })
}

fn mesh_planes(c: &Ctx, extra: &[Vec<P2>], prev: Option<&[Vec<V3>]>) -> Pass {
    let (input, base, members, planes, geos, meets, tol) =
        (c.input, c.base, c.members, c.planes, c.geos, c.meets, c.tol);
    let sizes: Vec<f64> = planes
        .iter()
        .map(|p| {
            p.areas
                .iter()
                .map(|&g| geos[g].size)
                .fold(f64::INFINITY, f64::min)
        })
        .collect();
    let mut problems = Vec::new();
    let mut store = Store::new(base, tol);
    let mut shells: Vec<Shell> = Vec::new();
    let mut plane_nodes: Vec<Vec<V3>> = Vec::new();
    let mut plane_node_ids: Vec<Vec<usize>> = Vec::new();
    // Member piece → nodes to split it at.
    let mut splits: Vec<Vec<usize>> = vec![Vec::new(); members.len()];

    for (pi, p) in planes.iter().enumerate() {
        struct Poly<'a> {
            g: &'a Geo,
            outline: Vec<P2>,
            holes: Vec<Vec<P2>>,
        }
        let polys: Vec<Poly> = p
            .areas
            .iter()
            .map(|&gi| {
                let g = &geos[gi];
                Poly {
                    g,
                    outline: g.outline.iter().map(|&x| p.to2(x)).collect(),
                    holes: g
                        .holes
                        .iter()
                        .map(|h| h.iter().map(|&x| p.to2(x)).collect())
                        .collect(),
                }
            })
            .collect();
        let mut used: Vec<usize> = Vec::new();
        let mut used_set: HashSet<usize> = HashSet::new();
        let mut in_plane: Vec<usize> = Vec::new();
        let mut crossing_members: Vec<(usize, P2)> = Vec::new();
        if c.methods[pi] == Method::Free {
            let m = free::mesh_plane(&free::Plane {
                p,
                pi,
                geos,
                base,
                members,
                meets: &meets[pi],
                sizes: &sizes,
                extra: &extra[pi],
                prev: prev.map(|v| v[pi].as_slice()),
                tol,
            });
            (in_plane, crossing_members) = (m.in_plane, m.crossing);
            match m.tris {
                Err(e) => problems.extend(p.areas.iter().map(|&g| Problem::MeshFailed {
                    severity: Severity::Error,
                    area: geos[g].area as u32,
                    reason: e.to_string(),
                })),
                Ok(tris) => {
                    let mut made = vec![0usize; polys.len()];
                    for (a, corners) in tris {
                        let g = polys[a].g;
                        let mut ids: Vec<usize> =
                            corners.iter().map(|&q| store.node_at(p.to3(q))).collect();
                        if ids[0] == ids[1] || ids[1] == ids[2] || ids[0] == ids[2] {
                            continue;
                        }
                        if dot(g.n, p.n) < 0.0 {
                            ids.reverse();
                        }
                        for &n in &ids {
                            if used_set.insert(n) {
                                used.push(n);
                            }
                        }
                        shells.push(Shell {
                            area: g.area as u32,
                            corners: ids.iter().map(|&n| n as u32).collect(),
                        });
                        made[a] += 1;
                    }
                    for (a, poly) in polys.iter().enumerate() {
                        if made[a] == 0 {
                            problems.push(Problem::NoShells {
                                severity: Severity::Error,
                                area: poly.g.area as u32,
                            });
                        }
                    }
                }
            }
        } else {
            let in_any = |q: P2| polys.iter().any(|poly| in_polygon(q, &poly.outline, tol));
            let (mut us, mut vs, mut cuts): (Vec<f64>, Vec<f64>, Vec<[P2; 2]>) =
                (Vec::new(), Vec::new(), Vec::new());
            let hard = |q: P2, us: &mut Vec<f64>, vs: &mut Vec<f64>| {
                us.push(q[0]);
                vs.push(q[1]);
            };
            for poly in &polys {
                for &q in poly.outline.iter().chain(poly.holes.iter().flatten()) {
                    hard(q, &mut us, &mut vs);
                }
            }
            for &x in base {
                if (dot(p.n, x) - p.d).abs() <= tol {
                    let q = p.to2(x);
                    if in_any(q) {
                        hard(q, &mut us, &mut vs);
                    }
                }
            }
            let loop_edges = |l: &[P2]| {
                (0..l.len())
                    .map(|i| [l[i], l[(i + 1) % l.len()]])
                    .collect::<Vec<_>>()
            };
            let edges: Vec<[P2; 2]> = polys
                .iter()
                .flat_map(|poly| {
                    std::iter::once(&poly.outline)
                        .chain(&poly.holes)
                        .flat_map(|l| loop_edges(l))
                })
                .collect();
            // A line the mesh must follow (a member in the plane, where another plane's area meets this one): a u or v
            // line when aligned, else a cut, with where it crosses an outline and its ends inside an area as points.
            // False when it misses every area.
            let follow = |a: P2,
                          b: P2,
                          us: &mut Vec<f64>,
                          vs: &mut Vec<f64>,
                          cuts: &mut Vec<[P2; 2]>|
             -> bool {
                let xs: Vec<P2> = edges
                    .iter()
                    .filter_map(|&[c, d]| crossing(a, b, c, d))
                    .collect();
                let lab = hypot2(b[0] - a[0], b[1] - a[1]);
                let lab = if lab == 0.0 { 1.0 } else { lab };
                let mut ts: Vec<f64> = vec![0.0];
                ts.extend(xs.iter().map(|q| hypot2(q[0] - a[0], q[1] - a[1]) / lab));
                ts.push(1.0);
                sort_by_key_f64(&mut ts, |&t| t);
                let overlaps = ts.windows(2).any(|w| {
                    let m = (w[1] + w[0]) / 2.0;
                    in_any([a[0] + m * (b[0] - a[0]), a[1] + m * (b[1] - a[1])])
                });
                if !overlaps {
                    return false;
                }
                for q in [a, b] {
                    if in_any(q) {
                        hard(q, us, vs);
                    }
                }
                if (b[1] - a[1]).abs() <= tol {
                    vs.push(a[1]);
                } else if (b[0] - a[0]).abs() <= tol {
                    us.push(a[0]);
                } else {
                    cuts.push([a, b]);
                    for &q in &xs {
                        hard(q, us, vs);
                    }
                }
                true
            };
            for &([a, b], _) in &meets[pi] {
                follow(p.to2(a), p.to2(b), &mut us, &mut vs, &mut cuts);
            }
            for (k, e) in members.iter().enumerate() {
                let (a, b) = (base[e.a], base[e.b]);
                let (sa, sb) = (dot(p.n, a) - p.d, dot(p.n, b) - p.d);
                if sa.abs() <= tol && sb.abs() <= tol {
                    if follow(p.to2(a), p.to2(b), &mut us, &mut vs, &mut cuts) {
                        in_plane.push(k);
                    }
                } else if (sa > tol && sb < -tol) || (sa < -tol && sb > tol) {
                    let q = p.to2(add(a, scale(sub(b, a), sa / (sa - sb))));
                    if in_any(q) {
                        hard(q, &mut us, &mut vs);
                        crossing_members.push((k, q));
                    }
                }
            }
            let size_along = |k: usize| {
                let polys = &polys;
                move |lo: f64, hi: f64| {
                    polys
                        .iter()
                        .filter(|poly| {
                            let mn = poly
                                .outline
                                .iter()
                                .map(|q| q[k])
                                .fold(f64::INFINITY, f64::min);
                            let mx = poly
                                .outline
                                .iter()
                                .map(|q| q[k])
                                .fold(f64::NEG_INFINITY, f64::max);
                            mn < hi - tol && mx > lo + tol
                        })
                        .map(|poly| poly.g.size)
                        .fold(f64::INFINITY, f64::min)
                }
            };
            // Another plane's points on a shared line add lines after the division, so the division (and this plane's
            // other points on that line) stay as in the first pass: both planes then have the union of their points.
            let mut uu = subdivide(&distinct(&us, tol), size_along(0));
            uu.extend(extra[pi].iter().map(|q| q[0]));
            let uu = distinct(&uu, tol);
            let mut vv = subdivide(&distinct(&vs, tol), size_along(1));
            vv.extend(extra[pi].iter().map(|q| q[1]));
            let vv = distinct(&vv, tol);

            for poly in &polys {
                let g = poly.g;
                let flip = dot(g.n, p.n) < 0.0;
                let pe: Vec<[P2; 2]> = std::iter::once(&poly.outline)
                    .chain(&poly.holes)
                    .flat_map(|l| loop_edges(l))
                    .collect();
                let umin = poly
                    .outline
                    .iter()
                    .map(|q| q[0])
                    .fold(f64::INFINITY, f64::min);
                let umax = poly
                    .outline
                    .iter()
                    .map(|q| q[0])
                    .fold(f64::NEG_INFINITY, f64::max);
                let mut made = 0usize;
                let mut put = |corners: Vec<P2>, store: &mut Store| {
                    let mut ids: Vec<usize> =
                        corners.iter().map(|&q| store.node_at(p.to3(q))).collect();
                    let distinct_ids: HashSet<usize> = ids.iter().copied().collect();
                    if distinct_ids.len() != ids.len() {
                        return;
                    }
                    if flip {
                        ids.reverse();
                    }
                    for &n in &ids {
                        if used_set.insert(n) {
                            used.push(n);
                        }
                    }
                    shells.push(Shell {
                        area: g.area as u32,
                        corners: ids.iter().map(|&n| n as u32).collect(),
                    });
                    made += 1;
                };
                'strips: for w in uu.windows(2) {
                    let (u0, u1) = (w[0], w[1]);
                    if u1 <= umin + tol || u0 >= umax - tol {
                        continue;
                    }
                    let span = |seg: &[P2; 2]| -> Option<Span> {
                        let [a, b] = if seg[0][0] <= seg[1][0] {
                            *seg
                        } else {
                            [seg[1], seg[0]]
                        };
                        if b[0] - a[0] <= tol || a[0] > u0 + tol || b[0] < u1 - tol {
                            return None;
                        }
                        let f = |u: f64| a[1] + ((u - a[0]) / (b[0] - a[0])) * (b[1] - a[1]);
                        let (l, r) = (f(u0), f(u1));
                        Some(Span {
                            l,
                            r,
                            m: (l + r) / 2.0,
                        })
                    };
                    let mut sides: Vec<Span> = pe.iter().filter_map(span).collect();
                    sort_by_key_f64(&mut sides, |s| s.m);
                    if sides.len() % 2 == 1 {
                        problems.push(Problem::SelfIntersecting {
                            severity: Severity::Error,
                            area: g.area as u32,
                            u: (u0 + u1) / 2.0,
                        });
                        break 'strips;
                    }
                    let splitters: Vec<Span> = cuts.iter().filter_map(span).collect();
                    for k in (0..sides.len()).step_by(2) {
                        let (lo, hi) = (sides[k], sides[k + 1]);
                        let mut inner: Vec<Span> = splitters
                            .iter()
                            .copied()
                            .filter(|s| s.m > lo.m + tol && s.m < hi.m - tol)
                            .collect();
                        sort_by_key_f64(&mut inner, |s| s.m);
                        let mut bounds = vec![lo];
                        bounds.extend(inner);
                        bounds.push(hi);
                        for bw in bounds.windows(2) {
                            let (l, h) = (bw[0], bw[1]);
                            let band = [[u0, l.l], [u1, l.r], [u1, h.r], [u0, h.l]];
                            let (vlo, vhi) = (l.l.min(l.r), h.l.max(h.r));
                            for vw in vv.windows(2) {
                                if vw[1] <= vlo + tol || vw[0] >= vhi - tol {
                                    continue;
                                }
                                let clipped = clip_v(&band, vw[0], vw[1]);
                                let piece: Vec<P2> = (0..clipped.len())
                                    .filter(|&m| {
                                        let (q, r) = (clipped[m], clipped[(m + 1) % clipped.len()]);
                                        hypot2(q[0] - r[0], q[1] - r[1]) > tol
                                    })
                                    .map(|m| clipped[m])
                                    .collect();
                                if piece.len() < 3 {
                                    continue;
                                }
                                let mut area2 = 0.0;
                                for m in 0..piece.len() {
                                    let (a, c) = (piece[m], piece[(m + 1) % piece.len()]);
                                    area2 += a[0] * c[1] - c[0] * a[1];
                                }
                                if area2 <= tol * (u1 - u0) {
                                    continue;
                                }
                                let all: Vec<usize> = (0..piece.len()).collect();
                                let parts = if piece.len() == 3
                                    || (piece.len() == 4 && g.quads && quality(&piece) >= QUAD_MIN)
                                {
                                    vec![all]
                                } else {
                                    decompose(&all, &piece, g.quads).parts
                                };
                                for part in parts {
                                    if !g.quads && part.len() == 4 {
                                        for t in decompose(&part, &piece, false).parts {
                                            put(t.iter().map(|&m| piece[m]).collect(), &mut store);
                                        }
                                    } else {
                                        put(part.iter().map(|&m| piece[m]).collect(), &mut store);
                                    }
                                }
                            }
                        }
                    }
                }
                if made == 0 {
                    problems.push(Problem::NoShells {
                        severity: Severity::Error,
                        area: g.area as u32,
                    });
                }
            }
        }
        plane_nodes.push(used.iter().map(|&id| store.coords[id]).collect());

        // Members in the plane split at the mesh nodes on them; members crossing it at the crossing.
        let mesh_pts: Vec<(usize, P2)> = used
            .iter()
            .map(|&id| (id, p.to2(store.coords[id])))
            .collect();
        // Mesh nodes bucketed by u and by v, so a member along a mesh line only looks at the nodes on that line.
        let bucket = |k: usize| {
            let mut m: HashMap<i64, Vec<usize>> = HashMap::new();
            for (i, x) in mesh_pts.iter().enumerate() {
                m.entry(js_round(x.1[k] / tol) as i64).or_default().push(i);
            }
            m
        };
        let (by_u, by_v) = (bucket(0), bucket(1));
        let near = |m: &HashMap<i64, Vec<usize>>, v: f64| {
            let key = js_round(v / tol) as i64;
            [key - 1, key, key + 1]
                .iter()
                .flat_map(|k| m.get(k).cloned().unwrap_or_default())
                .collect::<Vec<_>>()
        };
        for &k in &in_plane {
            let e = &members[k];
            let (a, b) = (p.to2(base[e.a]), p.to2(base[e.b]));
            let d = [b[0] - a[0], b[1] - a[1]];
            let l2 = d[0] * d[0] + d[1] * d[1];
            let candidates: Vec<usize> = if d[1].abs() <= tol {
                near(&by_v, a[1])
            } else if d[0].abs() <= tol {
                near(&by_u, a[0])
            } else {
                (0..mesh_pts.len()).collect()
            };
            for c in candidates {
                let (id, q) = mesh_pts[c];
                if id == e.a || id == e.b {
                    continue;
                }
                let t = ((q[0] - a[0]) * d[0] + (q[1] - a[1]) * d[1]) / l2;
                if t > 1e-9
                    && t < 1.0 - 1e-9
                    && hypot2(a[0] + t * d[0] - q[0], a[1] + t * d[1] - q[1]) <= tol
                {
                    push_unique(&mut splits[k], id);
                }
            }
        }
        for &(k, q) in &crossing_members {
            let e = &members[k];
            if let Some(id) = store.find(p.to3(q)) {
                if used_set.contains(&id) && id != e.a && id != e.b {
                    push_unique(&mut splits[k], id);
                }
            }
        }
        plane_node_ids.push(used);
    }

    // A hand-meshed shell beside an area: mesh nodes inside one of its edges are hanging (the shell doesn't use them).
    let mut mesh_nodes: Vec<usize> = Vec::new();
    let mut mesh_set: HashSet<usize> = HashSet::new();
    for &id in plane_node_ids.iter().flatten() {
        if mesh_set.insert(id) {
            mesh_nodes.push(id);
        }
    }
    for (si, sh) in input.shells.iter().enumerate() {
        let sh: Vec<usize> = sh.iter().map(|&n| n as usize).collect();
        if !sh.iter().any(|n| mesh_set.contains(n)) {
            continue;
        }
        let c: Vec<V3> = sh.iter().map(|&n| base[n]).collect();
        let lo: Vec<f64> = (0..3)
            .map(|k| c.iter().map(|x| x[k]).fold(f64::INFINITY, f64::min) - tol)
            .collect();
        let hi: Vec<f64> = (0..3)
            .map(|k| c.iter().map(|x| x[k]).fold(f64::NEG_INFINITY, f64::max) + tol)
            .collect();
        let mut hanging = 0u32;
        for &id in &mesh_nodes {
            if sh.contains(&id) {
                continue;
            }
            let x = store.coords[id];
            if (0..3).any(|k| x[k] < lo[k] || x[k] > hi[k]) {
                continue;
            }
            let on_edge = (0..c.len()).any(|k| {
                let (a, b) = (c[k], c[(k + 1) % c.len()]);
                let d = sub(b, a);
                let t = dot(sub(x, a), d) / dot(d, d);
                t > 1e-9 && t < 1.0 - 1e-9 && len(sub(add(a, scale(d, t)), x)) <= tol
            });
            if on_edge {
                hanging += 1;
            }
        }
        if hanging > 0 {
            problems.push(Problem::HangingNodes {
                severity: Severity::Warning,
                shell: si as u32,
                count: hanging,
            });
        }
    }

    let coords = store.coords;
    let splits = members
        .iter()
        .zip(splits)
        .filter(|(_, at)| !at.is_empty())
        .map(|(e, at)| {
            let (a, b) = (coords[e.a], coords[e.b]);
            let d = sub(b, a);
            let l2 = dot(d, d);
            let mut inner: Vec<(usize, f64)> = at
                .iter()
                .map(|&id| (id, dot(sub(coords[id], a), d) / l2))
                .collect();
            sort_by_key_f64(&mut inner, |x| x.1);
            let mut chain = vec![e.a as u32];
            chain.extend(inner.iter().map(|x| x.0 as u32));
            chain.push(e.b as u32);
            MemberSplitChain {
                member: e.member as u32,
                piece: e.piece as u32,
                chain,
            }
        })
        .collect();
    Pass {
        coords,
        shells,
        splits,
        plane_nodes,
        problems,
    }
}
