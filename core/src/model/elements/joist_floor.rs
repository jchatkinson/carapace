//! One-way joist floor (3D): a plan polygon framed by joists at an angle and spacing, bearing on support lines given as nodes
//! (a wall's top nodes, a beam's nodes) and, in `Elements` mode, carrying walls that stand on it. Each joist piece is an
//! Euler–Bernoulli beam condensed onto the vertical slots of the element's nodes. Design: `docs/plans/joist-floor-element.md`.

use std::collections::HashMap;

use nalgebra::{DMatrix, DVector};

use super::{DofMask, NodeView, TangentSink, VectorSink};
use crate::model::{ElementForce, ElementLoad3, Node3Id, NodeKey};

/// How the joists act over interior supports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JoistContinuity {
    /// Hinged at every interior support: each span is simply supported (overhangs stay continuous with their span).
    Simple,
    /// Continuous over the supports (constant EI).
    Continuous,
}

/// How the floor works in the model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FloorJoists {
    /// Supports treated as rigid: the element adds the joists' support reactions as loads and no stiffness (the hand calculation).
    Static,
    /// The joists' condensed stiffness joins the model: supports settle and walls can stand on the joists.
    Elements,
}

/// The floor's geometry and framing.
#[derive(Debug, Clone)]
pub struct JoistFloorLayout {
    /// The vertical axis (0, 1, 2); the plan axes are `(up + 1) % 3` and `(up + 2) % 3`.
    pub up: usize,
    /// Plan outline (at least three points) in the plan axes.
    pub outline: Vec<[f64; 2]>,
    /// Coordinate of the floor along `up`.
    pub level: f64,
    /// Joist direction in plan, degrees from the first plan axis.
    pub angle: f64,
    /// Joist spacing.
    pub spacing: f64,
    /// Joist bending stiffness (per joist). Required (> 0) for `Elements`; with `Static` it only scales the reported
    /// deflections (reactions do not depend on it) and may be zero, which reports none.
    pub ei: f64,
    pub continuity: JoistContinuity,
    pub joists: FloorJoists,
}

/// A node and the coordinates it is declared at (checked against the domain by `validate`).
#[derive(Debug, Clone, Copy)]
pub struct FloorNode<K> {
    pub node: K,
    pub coords: [f64; 3],
}

#[derive(Debug, Clone, PartialEq)]
pub struct JoistFloorError(pub String);
impl std::fmt::Display for JoistFloorError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for JoistFloorError {}

fn err<T>(m: impl Into<String>) -> Result<T, JoistFloorError> {
    Err(JoistFloorError(m.into()))
}

/// A joist line across the floor: its offset `t` and its pieces' end points in plan.
#[derive(Debug, Clone, PartialEq)]
pub struct JoistLine {
    pub t: f64,
    pub pieces: Vec<[[f64; 2]; 2]>,
}

/// One joist piece's response. `s` runs along the joists, `t` across; moments sagging positive, deflection downward positive.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JoistResponse {
    pub t: f64,
    pub s0: f64,
    pub s1: f64,
    /// Station values in order.
    pub stations: Vec<JoistStation>,
    /// Each segment between stations (chains in order, a hinge's two sides apart): its moment and shear at its start and its load,
    /// from which the moment along it is `M(x) = moment + shear·x − q x²/2` and the shear `shear − q x`.
    pub segments: Vec<JoistSegment>,
    /// Each support crossing `(s, force)`: the downward force the joist puts on its support(s) there.
    pub reactions: Vec<(f64, f64)>,
    pub max_moment: f64,
    pub min_moment: f64,
    /// Largest shear magnitude.
    pub max_shear: f64,
    /// Largest downward deflection relative to the supports (between two supports: their chord; an overhang: its support).
    pub max_deflection: f64,
}

/// A joist segment: its extent `[s0, s1]`, moment (sagging positive) and shear just right of `s0`, downward load per length `q`, and
/// its largest downward deflection relative to the supports.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct JoistSegment {
    pub s0: f64,
    pub s1: f64,
    pub moment: f64,
    pub shear: f64,
    pub q: f64,
    pub max_deflection: f64,
}

/// A joist station: position, vertical displacement (up positive), moment and shear just right of it (left at the last).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct JoistStation {
    pub s: f64,
    pub w: f64,
    pub moment: f64,
    pub shear: f64,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct JoistFloorResponse {
    pub joists: Vec<JoistResponse>,
}

/// A joist piece as the element frames it ([`JoistFloor::framing`]), for a client writing the joists out as beams: its line `t` and
/// extent, and its chains (split at hinges, each sharing its end station with the next).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JoistPieceFraming {
    pub t: f64,
    pub s0: f64,
    pub s1: f64,
    pub chains: Vec<JoistChainFraming>,
}

/// One chain's stations: position along the joist `s`, plan point `xy`, the support lines it bears on there (indices into the
/// floor's `supports`; empty between supports) or the standing node there (index into `standing`); and each segment's downward load
/// per unit pressure `q` (force per length: the joist's tributary width).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JoistChainFraming {
    pub s: Vec<f64>,
    pub xy: Vec<[f64; 2]>,
    pub bears: Vec<Vec<usize>>,
    pub standing: Vec<Option<usize>>,
    pub q: Vec<f64>,
}

type P2 = [f64; 2];

/// The floor's frame: joist direction `d` (s) and `n` across (t); exact axes at multiples of 90°.
fn frame(angle: f64) -> (P2, P2) {
    let r = angle.to_radians();
    let clean = |v: f64| if v.abs() < 1e-12 { 0. } else { v };
    let d = [clean(r.cos()), clean(r.sin())];
    (d, [-d[1], d[0]])
}

fn chords_at(st: &[P2], t: f64) -> Vec<P2> {
    let mut xs = Vec::new();
    for i in 0..st.len() {
        let ([s0, t0], [s1, t1]) = (st[i], st[(i + 1) % st.len()]);
        if (t0 <= t && t1 > t) || (t1 <= t && t0 > t) {
            xs.push(s0 + (t - t0) / (t1 - t0) * (s1 - s0));
        }
    }
    xs.sort_by(f64::total_cmp);
    xs.as_chunks::<2>()
        .0
        .iter()
        .filter(|p| p[1] - p[0] > 0.)
        .copied()
        .collect()
}

fn merge(mut list: Vec<P2>) -> Vec<P2> {
    list.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<P2> = Vec::new();
    for [a, b] in list {
        match out.last_mut() {
            Some(last) if a <= last[1] => last[1] = last[1].max(b),
            _ => out.push([a, b]),
        }
    }
    out
}

/// Joist line offsets from `lo` at the spacing, plus `hi` when the last falls short of it by a quarter spacing or more.
fn offsets(lo: f64, hi: f64, spacing: f64) -> Vec<f64> {
    let mut out = Vec::new();
    let mut t = lo;
    while t < hi - 1e-9 * (hi - lo) {
        out.push(t);
        t += spacing;
    }
    if out.last().is_some_and(|l| hi - l >= 0.25 * spacing) {
        out.push(hi);
    }
    out
}

/// The outline in the floor frame, with its tolerances.
struct Plan {
    d: P2,
    n: P2,
    st: Vec<P2>,
    lo: f64,
    hi: f64,
    extent: f64,
    tol: f64,
}

impl Plan {
    fn new(l: &JoistFloorLayout) -> Result<Self, JoistFloorError> {
        if l.up > 2 {
            return err("up must be 0, 1 or 2");
        }
        if l.outline.len() < 3 || l.outline.iter().flatten().any(|v| !v.is_finite()) {
            return err("the outline needs at least three finite points");
        }
        if !(l.spacing > 0. && l.spacing.is_finite())
            || !l.angle.is_finite()
            || !l.level.is_finite()
        {
            return err("spacing must be positive and angle and level finite");
        }
        if !(l.ei >= 0. && l.ei.is_finite()) || (l.joists == FloorJoists::Elements && l.ei <= 0.) {
            return err("joist EI must be positive (Elements) or zero or positive (Static)");
        }
        let (d, n) = frame(l.angle);
        let st: Vec<P2> = l
            .outline
            .iter()
            .map(|p| [p[0] * d[0] + p[1] * d[1], p[0] * n[0] + p[1] * n[1]])
            .collect();
        let (mut slo, mut shi, mut lo, mut hi) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
        for [s, t] in &st {
            (slo, shi, lo, hi) = (slo.min(*s), shi.max(*s), lo.min(*t), hi.max(*t));
        }
        if !(hi > lo && shi > slo) {
            return err("the outline has no area");
        }
        let extent = (shi - slo).max(hi - lo).max(1.);
        Ok(Plan {
            d,
            n,
            st,
            lo,
            hi,
            extent,
            tol: 1e-6 * extent,
        })
    }
    fn st(&self, p: P2) -> P2 {
        [
            p[0] * self.d[0] + p[1] * self.d[1],
            p[0] * self.n[0] + p[1] * self.n[1],
        ]
    }
    fn xy(&self, s: f64, t: f64) -> P2 {
        [s * self.d[0] + t * self.n[0], s * self.d[1] + t * self.n[1]]
    }
    /// The joist pieces along line `t` (the outline just either side of it, so a line on a step spans the wider side).
    fn pieces_at(&self, t: f64, spacing: f64) -> Vec<P2> {
        let dt = 1e-7 * self.extent;
        let mut list = Vec::new();
        if t - dt > self.lo {
            list.extend(chords_at(&self.st, t - dt));
        }
        if t + dt < self.hi {
            list.extend(chords_at(&self.st, t + dt));
        }
        merge(list)
            .into_iter()
            .filter(|p| p[1] - p[0] > 1e-3 * spacing)
            .collect()
    }
    fn lines(&self, spacing: f64) -> Vec<f64> {
        offsets(self.lo, self.hi, spacing)
            .into_iter()
            .filter(|t| !self.pieces_at(*t, spacing).is_empty())
            .collect()
    }
}

/// The joist lines of a floor (for a client placing the nodes of walls that stand on it).
pub fn joist_lines(layout: &JoistFloorLayout) -> Result<Vec<JoistLine>, JoistFloorError> {
    let p = Plan::new(layout)?;
    Ok(p.lines(layout.spacing)
        .into_iter()
        .map(|t| JoistLine {
            t,
            pieces: p
                .pieces_at(t, layout.spacing)
                .iter()
                .map(|[a, b]| [p.xy(*a, t), p.xy(*b, t)])
                .collect(),
        })
        .collect())
}

/// A support line in the floor frame: its nodes (exterior indices) at `xs` along it from `a`.
struct Line {
    /// Its index in the floor's `supports`.
    index: usize,
    a: P2,
    len: f64,
    /// t gained per unit length; ds/dt.
    across: f64,
    k: f64,
    ta: f64,
    tb: f64,
    nodes: Vec<(f64, usize)>,
}

impl Line {
    fn s_at(&self, t: f64) -> f64 {
        self.a[0] + (t - self.ta) * self.k
    }
    /// The averaged interpolation weights over the line for a joist band `[tl, tr]` bearing on it (see the plan doc).
    fn weights(&self, tl: f64, tr: f64) -> Vec<(usize, f64)> {
        let (x0, x1) = ((tl - self.ta) / self.across, (tr - self.ta) / self.across);
        let (lo, w) = (x0.min(x1), (x1 - x0).abs().min(self.len));
        let lo = lo.clamp(0., self.len - w);
        let hi = lo + w;
        let mut out: Vec<(usize, f64)> = Vec::new();
        let mut put = |i: usize, v: f64| match out.iter_mut().find(|(j, _)| *j == i) {
            Some(e) => e.1 += v,
            None => out.push((i, v)),
        };
        for pair in self.nodes.windows(2) {
            let ((xa, ia), (xb, ib)) = (pair[0], pair[1]);
            let h = xb - xa;
            if h <= 0. {
                continue;
            }
            if w <= 1e-12 * self.len {
                if lo >= xa && lo <= xb {
                    put(ia, (xb - lo) / h);
                    put(ib, (lo - xa) / h);
                    return out;
                }
                continue;
            }
            let (p, q) = (lo.max(xa), hi.min(xb));
            if q <= p {
                continue;
            }
            put(ia, ((xb - p).powi(2) - (xb - q).powi(2)) / (2. * h * w));
            put(ib, ((q - xa).powi(2) - (p - xa).powi(2)) / (2. * h * w));
        }
        out
    }
}

/// One condensed joist chain (between hinges).
#[derive(Debug, Clone)]
struct Chain {
    /// Exterior node indices this chain couples.
    ext: Vec<usize>,
    /// Condensed stiffness over `ext` (empty in Static) and load per unit pressure.
    k: DMatrix<f64>,
    f: DVector<f64>,
    s: Vec<f64>,
    /// Per station: whether it is a support, and its `w` as a combination of `ext` (support or standing), else free.
    support: Vec<bool>,
    /// Per chain DOF (`[w0, θ0, w1, θ1, ...]`): `Ok(row of t)` constrained, `Err(index of z)` free.
    dofs: Vec<Result<usize, usize>>,
    t: DMatrix<f64>,
    /// Free DOFs: `z = p z0 − zu u`.
    z0: DVector<f64>,
    zu: DMatrix<f64>,
    /// Downward load per unit pressure per segment (force / length).
    q: Vec<f64>,
    /// Per station: its plan point, the support lines (`supports` indices) it bears on, its standing node (`standing` index).
    xy: Vec<P2>,
    bears: Vec<Vec<usize>>,
    standing: Vec<Option<usize>>,
}

#[derive(Debug, Clone)]
struct Piece {
    t: f64,
    s0: f64,
    s1: f64,
    chains: std::ops::Range<usize>,
}

/// The joist floor element: build with [`JoistFloor::new`], add as `Element3::JoistFloor`, read results with
/// `Domain::element_joist_floor_response`. It stiffens and loads only the `up` slot of its nodes.
#[derive(Debug, Clone)]
pub struct JoistFloor<K: NodeKey = Node3Id> {
    layout: JoistFloorLayout,
    nodes: Vec<K>,
    coords: Vec<[f64; 3]>,
    chains: Vec<Chain>,
    pieces: Vec<Piece>,
}

impl JoistFloor<Node3Id> {
    /// The element from coordinates alone: `supports` and `standing` index `coords`, each index its own node.
    fn from_indices(
        layout: JoistFloorLayout,
        coords: &[[f64; 3]],
        supports: &[Vec<u32>],
        standing: &[u32],
    ) -> Result<Self, JoistFloorError> {
        let node = |i: u32| -> Result<FloorNode<Node3Id>, JoistFloorError> {
            let c = coords
                .get(i as usize)
                .ok_or_else(|| JoistFloorError(format!("node {i} is past the coordinates")))?;
            Ok(FloorNode {
                node: Node3Id::from(slotmap::KeyData::from_ffi(
                    (1u64 << 32) | (2 * i as u64 + 1),
                )),
                coords: *c,
            })
        };
        let lines = supports
            .iter()
            .map(|l| l.iter().map(|&i| node(i)).collect())
            .collect::<Result<Vec<Vec<_>>, _>>()?;
        let standing = standing
            .iter()
            .map(|&i| node(i))
            .collect::<Result<Vec<_>, _>>()?;
        Self::new(layout, lines, standing)
    }

    /// Checks a floor from coordinates alone, as [`JoistFloor::new`] would build it: `supports` and `standing` index `coords`.
    pub fn check(
        layout: JoistFloorLayout,
        coords: &[[f64; 3]],
        supports: &[Vec<u32>],
        standing: &[u32],
    ) -> Result<(), JoistFloorError> {
        Self::from_indices(layout, coords, supports, standing).map(|_| ())
    }

    /// The floor's joists as it frames them (see [`JoistPieceFraming`]), from coordinates as [`JoistFloor::check`] takes them: for a
    /// client that writes the joists out as beams (an export to a program without this element).
    pub fn framing_of(
        layout: JoistFloorLayout,
        coords: &[[f64; 3]],
        supports: &[Vec<u32>],
        standing: &[u32],
    ) -> Result<Vec<JoistPieceFraming>, JoistFloorError> {
        Ok(Self::from_indices(layout, coords, supports, standing)?.framing())
    }

    /// The floor's load on rigid supports per unit pressure, by support line: for each line of `supports` (indices into `coords`), the
    /// downward force at each of its nodes. A node on several lines counts on each as its own, so every line's share is its own; the
    /// joists are solved as in Static (standing nodes and stiffness don't matter on rigid supports). A takedown before a run.
    pub fn takedown(
        layout: JoistFloorLayout,
        coords: &[[f64; 3]],
        supports: &[Vec<u32>],
    ) -> Result<Vec<Vec<f64>>, JoistFloorError> {
        let mut keys = std::collections::HashMap::new();
        let lines = supports
            .iter()
            .enumerate()
            .map(|(li, l)| {
                l.iter()
                    .enumerate()
                    .map(|(k, &i)| {
                        let c = coords.get(i as usize).ok_or_else(|| {
                            JoistFloorError(format!("node {i} is past the coordinates"))
                        })?;
                        let node = Node3Id::from(slotmap::KeyData::from_ffi(
                            (1u64 << 32) | (2 * keys.len() as u64 + 1),
                        ));
                        keys.insert(node, (li, k));
                        Ok(FloorNode { node, coords: *c })
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .collect::<Result<Vec<Vec<_>>, _>>()?;
        let floor = Self::new(
            JoistFloorLayout {
                joists: FloorJoists::Static,
                ..layout
            },
            lines,
            Vec::new(),
        )?;
        let mut out: Vec<Vec<f64>> = supports.iter().map(|l| vec![0.; l.len()]).collect();
        for c in &floor.chains {
            for (a, v) in c.f.iter().enumerate() {
                let (li, k) = keys[&floor.nodes[c.ext[a]]];
                out[li][k] -= v;
            }
        }
        Ok(out)
    }
}

/// Beam stiffness and downward-load equivalent (per unit `q`) in `[w, θ]` per end, `w` up.
fn beam(ei: f64, h: f64) -> ([[f64; 4]; 4], [f64; 4]) {
    let c = ei / h.powi(3);
    let k = [
        [12. * c, 6. * h * c, -12. * c, 6. * h * c],
        [6. * h * c, 4. * h * h * c, -6. * h * c, 2. * h * h * c],
        [-12. * c, -6. * h * c, 12. * c, -6. * h * c],
        [6. * h * c, 2. * h * h * c, -6. * h * c, 4. * h * h * c],
    ];
    (k, [-h / 2., -h * h / 12., -h / 2., h * h / 12.])
}

impl<K: NodeKey> JoistFloor<K> {
    /// Builds and condenses the floor. `supports` are the support lines, each its nodes in order along a straight line at the
    /// floor's level; `standing` the nodes standing on the joists (`Elements` only, each on a joist line, see [`joist_lines`]).
    pub fn new(
        layout: JoistFloorLayout,
        supports: Vec<Vec<FloorNode<K>>>,
        standing: Vec<FloorNode<K>>,
    ) -> Result<Self, JoistFloorError> {
        let plan = Plan::new(&layout)?;
        let (tol, up) = (plan.tol, layout.up);
        let (ax, bx) = ((up + 1) % 3, (up + 2) % 3);
        let z_tol = tol.max(1e-6 * layout.level.abs());
        let mut nodes: Vec<K> = Vec::new();
        let mut coords: Vec<[f64; 3]> = Vec::new();
        let mut index: HashMap<K, usize> = HashMap::new();
        let mut add = |n: &FloorNode<K>| -> Result<usize, JoistFloorError> {
            if n.coords.iter().any(|v| !v.is_finite()) {
                return err("node coordinates must be finite");
            }
            if let Some(&i) = index.get(&n.node) {
                if (0..3).any(|k| (coords[i][k] - n.coords[k]).abs() > tol) {
                    return err("a node is given twice with different coordinates");
                }
                return Ok(i);
            }
            index.insert(n.node, nodes.len());
            nodes.push(n.node);
            coords.push(n.coords);
            Ok(nodes.len() - 1)
        };
        let mut lines: Vec<Line> = Vec::new();
        for (li, line) in supports.iter().enumerate() {
            if line.len() < 2 {
                return err(format!("support line {li} needs at least two nodes"));
            }
            let ids = line.iter().map(&mut add).collect::<Result<Vec<_>, _>>()?;
            if line
                .iter()
                .any(|n| (n.coords[up] - layout.level).abs() > z_tol)
            {
                return err(format!("support line {li} is not at the floor's level"));
            }
            let pts: Vec<P2> = line
                .iter()
                .map(|n| plan.st([n.coords[ax], n.coords[bx]]))
                .collect();
            let (a, b) = (pts[0], pts[pts.len() - 1]);
            let len = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
            if len <= tol {
                return err(format!("support line {li} has no length"));
            }
            let dir = [(b[0] - a[0]) / len, (b[1] - a[1]) / len];
            let mut xs = Vec::new();
            for (p, i) in pts.iter().zip(&ids) {
                let (x, off) = (
                    (p[0] - a[0]) * dir[0] + (p[1] - a[1]) * dir[1],
                    (p[1] - a[1]) * dir[0] - (p[0] - a[0]) * dir[1],
                );
                if off.abs() > tol || x < -tol || x > len + tol {
                    return err(format!(
                        "support line {li} is not straight, or its nodes are not in order"
                    ));
                }
                xs.push((x.clamp(0., len), *i));
            }
            if xs.windows(2).any(|w| w[1].0 < w[0].0 - tol) {
                return err(format!(
                    "support line {li}'s nodes are not in order along it"
                ));
            }
            let across = dir[1];
            if across.abs() < (5f64).to_radians().sin() {
                continue; // along the joists: carries none of them
            }
            let along = dir[0];
            lines.push(Line {
                index: li,
                a,
                len,
                across,
                k: if along.abs() <= 1e-3 {
                    0.
                } else {
                    along / across
                },
                ta: a[1],
                tb: b[1],
                nodes: xs,
            });
        }
        let mut stand: Vec<(usize, P2, bool)> = Vec::new(); // exterior index, (s, t), used; in `standing` order
        for n in &standing {
            if layout.joists == FloorJoists::Static {
                return err("standing nodes need Elements joists (Static joists have no stiffness to stand on)");
            }
            if (n.coords[up] - layout.level).abs() > z_tol {
                return err("a standing node is not at the floor's level");
            }
            let i = add(n)?;
            stand.push((i, plan.st([n.coords[ax], n.coords[bx]]), false));
        }

        let spacing = layout.spacing;
        let lines_t = plan.lines(spacing);
        if lines_t.is_empty() {
            return err("the outline holds no joist line");
        }
        let eps = 1e-9 * plan.extent;
        let mut corners: Vec<f64> = plan.st.iter().map(|p| p[1]).collect();
        corners.sort_by(f64::total_cmp);
        corners.dedup();
        let ei = if layout.ei > 0. { layout.ei } else { 1. };
        let (mut chains, mut pieces) = (Vec::new(), Vec::new());
        let (mut unsupported, mut lost) = (0usize, 0.);
        for (k, &t) in lines_t.iter().enumerate() {
            let tl = if k > 0 {
                (lines_t[k - 1] + t) / 2.
            } else {
                plan.lo
            };
            let tr = if k + 1 < lines_t.len() {
                (t + lines_t[k + 1]) / 2.
            } else {
                plan.hi
            };
            let mut cuts = vec![tl];
            cuts.extend(corners.iter().filter(|c| **c > tl + eps && **c < tr - eps));
            cuts.push(tr);
            let line_pieces = plan.pieces_at(t, spacing);
            // Band chords: width, [c0, c1], scale onto the joist (chord / overlap).
            let mut bands: Vec<(f64, f64, f64, f64)> = Vec::new();
            for c in cuts.windows(2) {
                for [c0, c1] in chords_at(&plan.st, (c[0] + c[1]) / 2.) {
                    let ov: f64 = line_pieces
                        .iter()
                        .map(|[s0, s1]| (c1.min(*s1) - c0.max(*s0)).max(0.))
                        .sum();
                    if ov > 0. {
                        bands.push((c[1] - c[0], c0, c1, (c1 - c0) / ov));
                    } else {
                        lost += (c[1] - c[0]) * (c1 - c0);
                    }
                }
            }
            for &[s0, s1] in &line_pieces {
                let bear: Vec<(f64, usize)> = lines
                    .iter()
                    .enumerate()
                    .filter(|(_, b)| t >= b.ta.min(b.tb) - tol && t <= b.ta.max(b.tb) + tol)
                    .map(|(i, b)| (b.s_at(t), i))
                    .filter(|(s, _)| *s >= s0 - tol && *s <= s1 + tol)
                    .map(|(s, i)| (s.clamp(s0, s1), i))
                    .collect();
                let mut levels: Vec<f64> = bear.iter().map(|b| b.0).collect();
                levels.sort_by(f64::total_cmp);
                levels.dedup_by(|b, a| *b - *a <= tol);
                if levels.len() < 2 {
                    unsupported += 1;
                    continue;
                }
                let mut stations = vec![s0, s1];
                stations.extend(levels.iter().copied());
                stations.extend(
                    bands
                        .iter()
                        .flat_map(|b| [b.1, b.2])
                        .filter(|s| *s > s0 + tol && *s < s1 - tol),
                );
                let mut standing_at: Vec<(f64, usize, usize)> = Vec::new();
                for (j, (i, p, used)) in stand.iter_mut().enumerate() {
                    if (p[1] - t).abs() <= tol && p[0] >= s0 - tol && p[0] <= s1 + tol && !*used {
                        if levels.iter().any(|l| (l - p[0]).abs() <= tol) {
                            return err("a standing node is over a support crossing; connect it to the support instead");
                        }
                        *used = true;
                        standing_at.push((p[0].clamp(s0, s1), *i, j));
                        stations.push(p[0].clamp(s0, s1));
                    }
                }
                stations.sort_by(f64::total_cmp);
                stations.dedup_by(|b, a| *b - *a <= tol);
                let is_level = |s: f64| levels.iter().any(|l| (l - s).abs() <= tol);
                let hinge = |s: f64| {
                    layout.continuity == JoistContinuity::Simple
                        && s > levels[0] + tol
                        && s < levels[levels.len() - 1] - tol
                        && is_level(s)
                };
                // A station's w as weights over exterior nodes: the supports there (shared equally), or its standing node.
                let weights = |s: f64| -> Option<Vec<(usize, f64)>> {
                    if is_level(s) {
                        let at: Vec<usize> = bear
                            .iter()
                            .filter(|b| (b.0 - s).abs() <= tol)
                            .map(|b| b.1)
                            .collect();
                        let mut out: Vec<(usize, f64)> = Vec::new();
                        for li in &at {
                            for (i, v) in lines[*li].weights(tl, tr) {
                                match out.iter_mut().find(|e| e.0 == i) {
                                    Some(e) => e.1 += v / at.len() as f64,
                                    None => out.push((i, v / at.len() as f64)),
                                }
                            }
                        }
                        return Some(out);
                    }
                    standing_at
                        .iter()
                        .find(|x| (x.0 - s).abs() <= tol)
                        .map(|x| vec![(x.1, 1.)])
                };
                // What each station stands for, for `framing`.
                let bears_at = |s: f64| -> Vec<usize> {
                    let mut v: Vec<usize> = bear
                        .iter()
                        .filter(|b| (b.0 - s).abs() <= tol)
                        .map(|b| lines[b.1].index)
                        .collect();
                    v.sort_unstable();
                    v.dedup();
                    v
                };
                let standing_of = |s: f64| {
                    standing_at
                        .iter()
                        .find(|x| (x.0 - s).abs() <= tol)
                        .map(|x| x.2)
                };
                let width = |m: f64| {
                    bands
                        .iter()
                        .filter(|b| m >= b.1 && m <= b.2)
                        .map(|b| b.0 * b.3)
                        .sum::<f64>()
                };
                let first = chains.len();
                let mut start = 0;
                for i in 1..stations.len() {
                    if i == stations.len() - 1 || hinge(stations[i]) {
                        let st = &stations[start..=i];
                        let mut c =
                            Self::chain(st, &weights, &width, &is_level, ei, layout.joists)?;
                        c.xy = st.iter().map(|s| plan.xy(*s, t)).collect();
                        c.bears = st.iter().map(|s| bears_at(*s)).collect();
                        c.standing = st.iter().map(|s| standing_of(*s)).collect();
                        chains.push(c);
                        start = i;
                    }
                }
                pieces.push(Piece {
                    t,
                    s0,
                    s1,
                    chains: first..chains.len(),
                });
            }
        }
        if unsupported > 0 {
            return err(format!("{unsupported} joist piece(s) bear on fewer than two support lines, so their load would be lost"));
        }
        if lost > 1e-9 * plan.extent * plan.extent {
            return err(format!("{lost:.6} of floor area lies beyond the ends of the joists beside it, so its load would be lost"));
        }
        if stand.iter().any(|s| !s.2) {
            return err("a standing node is not on a joist line (see joist_lines)");
        }
        Ok(Self {
            layout,
            nodes,
            coords,
            chains,
            pieces,
        })
    }

    fn chain(
        st: &[f64],
        weights: &dyn Fn(f64) -> Option<Vec<(usize, f64)>>,
        width: &dyn Fn(f64) -> f64,
        is_level: &dyn Fn(f64) -> bool,
        ei: f64,
        joists: FloorJoists,
    ) -> Result<Chain, JoistFloorError> {
        let n = st.len();
        let mut ext: Vec<usize> = Vec::new();
        let mut rows: Vec<Vec<(usize, f64)>> = Vec::new();
        let mut dofs = Vec::with_capacity(2 * n);
        let mut free = 0;
        for &s in st {
            match weights(s) {
                Some(w) => {
                    let row = w
                        .into_iter()
                        .map(|(i, v)| {
                            let j = ext.iter().position(|e| *e == i).unwrap_or_else(|| {
                                ext.push(i);
                                ext.len() - 1
                            });
                            (j, v)
                        })
                        .collect();
                    dofs.push(Ok(rows.len()));
                    rows.push(row);
                }
                None => {
                    dofs.push(Err(free));
                    free += 1;
                }
            }
            dofs.push(Err(free));
            free += 1;
        }
        let m = ext.len();
        let mut t = DMatrix::zeros(rows.len(), m);
        for (r, row) in rows.iter().enumerate() {
            for (j, v) in row {
                t[(r, *j)] += v;
            }
        }
        let (mut kf, mut ff) = (
            DMatrix::<f64>::zeros(2 * n, 2 * n),
            DVector::<f64>::zeros(2 * n),
        );
        let mut q = Vec::with_capacity(n - 1);
        for e in 0..n - 1 {
            let h = st[e + 1] - st[e];
            let qe = width((st[e] + st[e + 1]) / 2.);
            let (ke, fe) = beam(ei, h);
            for a in 0..4 {
                ff[2 * e + a] += qe * fe[a];
                for b in 0..4 {
                    kf[(2 * e + a, 2 * e + b)] += ke[a][b];
                }
            }
            q.push(qe);
        }
        let c: Vec<usize> = (0..2 * n).filter(|&i| dofs[i].is_ok()).collect();
        let z: Vec<usize> = (0..2 * n).filter(|&i| dofs[i].is_err()).collect();
        let sub = |r: &[usize], cs: &[usize]| {
            DMatrix::from_fn(r.len(), cs.len(), |i, j| kf[(r[i], cs[j])])
        };
        let (kcc, kcz, kzz) = (sub(&c, &c), sub(&c, &z), sub(&z, &z));
        let fc = DVector::from_iterator(c.len(), c.iter().map(|&i| ff[i]));
        let fz = DVector::from_iterator(z.len(), z.iter().map(|&i| ff[i]));
        let inv = kzz.clone().cholesky().ok_or_else(|| {
            JoistFloorError("a joist piece is a mechanism (internal error)".into())
        })?;
        let kzc = kcz.transpose();
        let z0 = inv.solve(&fz);
        let zu = inv.solve(&(&kzc * &t));
        let f = t.transpose() * (fc - &kcz * &z0);
        let k = match joists {
            FloorJoists::Elements => {
                let k = t.transpose() * (kcc * &t - &kcz * &zu);
                (&k + k.transpose()) * 0.5
            }
            FloorJoists::Static => DMatrix::zeros(0, 0),
        };
        Ok(Chain {
            ext,
            k,
            f,
            s: st.to_vec(),
            support: st.iter().map(|s| is_level(*s)).collect(),
            dofs,
            t,
            z0,
            zu,
            q,
            xy: Vec::new(),
            bears: Vec::new(),
            standing: Vec::new(),
        })
    }

    /// The joists as framed: per piece, its chains' stations, what each bears on and each segment's load per unit pressure.
    pub fn framing(&self) -> Vec<JoistPieceFraming> {
        self.pieces
            .iter()
            .map(|p| JoistPieceFraming {
                t: p.t,
                s0: p.s0,
                s1: p.s1,
                chains: self.chains[p.chains.clone()]
                    .iter()
                    .map(|c| JoistChainFraming {
                        s: c.s.clone(),
                        xy: c.xy.clone(),
                        bears: c.bears.clone(),
                        standing: c.standing.clone(),
                        q: c.q.clone(),
                    })
                    .collect(),
            })
            .collect()
    }

    pub fn nodes(&self) -> &[K] {
        &self.nodes
    }
    pub fn layout(&self) -> &JoistFloorLayout {
        &self.layout
    }
    pub fn dof_mask<const NDIM: usize, const NDOF: usize>(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, K>,
    ) -> DofMask {
        DofMask::none().with(self.layout.up)
    }
    pub fn accepts_load(&self, load: &ElementLoad3) -> bool {
        !load.has_uniform() && !load.has_body() && !load.has_wall()
    }
    pub fn validate<const NDIM: usize, const NDOF: usize>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, K>,
    ) -> Result<(), &'static str> {
        let tol = Plan::new(&self.layout)
            .map_err(|_| "invalid joist floor layout")?
            .tol;
        for (id, c) in self.nodes.iter().zip(&self.coords) {
            let p = nodes.get(*id).coords;
            if (0..NDIM.min(3)).any(|k| (p[k] - c[k]).abs() > tol) {
                return Err("joist floor node is not where the floor was built with it");
            }
        }
        Ok(())
    }
    fn u<const NDIM: usize, const NDOF: usize>(
        &self,
        c: &Chain,
        nodes: &NodeView<'_, NDIM, NDOF, K>,
    ) -> DVector<f64> {
        DVector::from_iterator(
            c.ext.len(),
            c.ext
                .iter()
                .map(|&i| nodes.get(self.nodes[i]).displacement[self.layout.up]),
        )
    }
    fn dofs(&self, c: &Chain) -> Vec<(K, u8)> {
        c.ext
            .iter()
            .map(|&i| (self.nodes[i], self.layout.up as u8))
            .collect()
    }
    pub fn assemble_tangent<const NDIM: usize, const NDOF: usize, S: TangentSink<K>>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, K>,
        sink: &mut S,
    ) {
        if self.layout.joists == FloorJoists::Static {
            return;
        }
        for c in &self.chains {
            let r = &c.k * self.u(c, nodes);
            sink.add_dyn(&self.dofs(c), c.k.as_slice(), r.as_slice());
        }
    }
    pub fn assemble_load<const NDIM: usize, const NDOF: usize, S: VectorSink<K>>(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, K>,
        load: Option<&ElementLoad3>,
        sink: &mut S,
    ) {
        let p = load.map_or(0., |l| l.pressure);
        if p == 0. {
            return;
        }
        for c in &self.chains {
            sink.add_dyn(&self.dofs(c), (&c.f * p).as_slice());
        }
    }
    pub fn local_force_width(&self) -> usize {
        self.nodes.len()
    }
    /// The vertical force each node applies to the floor from its displacement (`K u`; zero in Static).
    pub fn local_force<const NDIM: usize, const NDOF: usize>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, K>,
    ) -> ElementForce {
        let mut out = vec![0.; self.nodes.len()];
        if self.layout.joists == FloorJoists::Elements {
            for c in &self.chains {
                for (a, v) in (&c.k * self.u(c, nodes)).iter().enumerate() {
                    out[c.ext[a]] += v;
                }
            }
        }
        ElementForce::from_vec(out)
    }
    /// The load's nodal equivalent (`p F`, downward negative), so `element_end_force` is `K u − p F`: upward positive where the
    /// supports carry the floor.
    pub fn local_load_force<const NDIM: usize, const NDOF: usize>(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, K>,
        load: Option<&ElementLoad3>,
    ) -> ElementForce {
        let p = load.map_or(0., |l| l.pressure);
        let mut out = vec![0.; self.nodes.len()];
        for c in &self.chains {
            for (a, v) in c.f.iter().enumerate() {
                out[c.ext[a]] += p * v;
            }
        }
        ElementForce::from_vec(out)
    }

    /// Every joist piece's response under pressure `p` (the patterns' summed load). In Static the supports are at rest.
    pub fn response<const NDIM: usize, const NDOF: usize>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, K>,
        p: f64,
    ) -> JoistFloorResponse {
        let ei = self.layout.ei;
        let joists = self
            .pieces
            .iter()
            .map(|piece| {
                let mut r = JoistResponse {
                    t: piece.t,
                    s0: piece.s0,
                    s1: piece.s1,
                    min_moment: f64::INFINITY,
                    max_moment: f64::NEG_INFINITY,
                    ..Default::default()
                };
                // Station displacements per chain, then the supports' w for the relative deflection.
                let mut segs: Vec<(f64, f64, [f64; 4], f64)> = Vec::new(); // s_a, h, [w, θ, w, θ], q
                let mut sup: Vec<(f64, f64)> = Vec::new();
                for c in &self.chains[piece.chains.clone()] {
                    let u = match self.layout.joists {
                        FloorJoists::Elements => self.u(c, nodes),
                        FloorJoists::Static => DVector::zeros(c.ext.len()),
                    };
                    let qc = &c.t * &u;
                    let z = &c.z0 * p - &c.zu * &u;
                    let d: Vec<f64> = c
                        .dofs
                        .iter()
                        .map(|x| match x {
                            Ok(i) => qc[*i],
                            Err(i) => z[*i],
                        })
                        .collect();
                    for (i, s) in c.s.iter().enumerate() {
                        if c.support[i] {
                            sup.push((*s, d[2 * i]));
                        }
                    }
                    for e in 0..c.s.len() - 1 {
                        segs.push((
                            c.s[e],
                            c.s[e + 1] - c.s[e],
                            [d[2 * e], d[2 * e + 1], d[2 * e + 2], d[2 * e + 3]],
                            c.q[e] * p,
                        ));
                    }
                }
                sup.sort_by(|a, b| a.0.total_cmp(&b.0));
                let rel = |s: f64, w: f64| -> f64 {
                    let base = match sup.iter().position(|x| x.0 >= s) {
                        Some(0) => sup[0].1,
                        None => sup[sup.len() - 1].1,
                        Some(j) => {
                            let ((sa, wa), (sb, wb)) = (sup[j - 1], sup[j]);
                            if sb - sa > 0. {
                                wa + (wb - wa) * (s - sa) / (sb - sa)
                            } else {
                                wa
                            }
                        }
                    };
                    base - w
                };
                let ke = if ei > 0. { ei } else { 1. };
                for (i, &(sa, h, d, q)) in segs.iter().enumerate() {
                    let (k, f) = beam(ke, h);
                    let fe: Vec<f64> = (0..4)
                        .map(|a| (0..4).map(|b| k[a][b] * d[b]).sum::<f64>() - q * f[a])
                        .collect();
                    let (m0, v0) = (-fe[1], fe[0]);
                    let m1 = fe[3];
                    r.stations.push(JoistStation {
                        s: sa,
                        w: d[0],
                        moment: m0,
                        shear: v0,
                    });
                    let mut moments = vec![m0, m1];
                    if q != 0. {
                        let x = v0 / q;
                        if x > 0. && x < h {
                            moments.push(m0 + v0 * x - q * x * x / 2.);
                        }
                    }
                    for m in moments {
                        r.max_moment = r.max_moment.max(m);
                        r.min_moment = r.min_moment.min(m);
                    }
                    r.max_shear = r.max_shear.max(v0.abs()).max((v0 - q * h).abs());
                    let mut seg_deflection = 0f64;
                    if ei > 0. {
                        for j in 0..=8 {
                            let x = h * j as f64 / 8.;
                            let xi = x / h;
                            let (h1, h2, h3, h4) = (
                                1. - 3. * xi * xi + 2. * xi.powi(3),
                                x * (1. - xi).powi(2),
                                3. * xi * xi - 2. * xi.powi(3),
                                x * (xi * xi - xi),
                            );
                            let w = h1 * d[0] + h2 * d[1] + h3 * d[2] + h4 * d[3]
                                - q * x * x * (h - x).powi(2) / (24. * ei);
                            seg_deflection = seg_deflection.max(rel(sa + x, w));
                        }
                    }
                    r.max_deflection = r.max_deflection.max(seg_deflection);
                    r.segments.push(JoistSegment {
                        s0: sa,
                        s1: sa + h,
                        moment: m0,
                        shear: v0,
                        q,
                        max_deflection: seg_deflection,
                    });
                    // Reactions: each support station's vertical end forces (both sides; a hinge's two stations sum).
                    for (s, fw) in [(sa, fe[0]), (sa + h, fe[2])] {
                        if sup.iter().any(|x| (x.0 - s).abs() <= 1e-9 * h.max(1.)) {
                            match r
                                .reactions
                                .iter_mut()
                                .find(|x| (x.0 - s).abs() <= 1e-9 * h.max(1.))
                            {
                                Some(e) => e.1 += fw,
                                None => r.reactions.push((s, fw)),
                            }
                        }
                    }
                    if i == segs.len() - 1 {
                        r.stations.push(JoistStation {
                            s: sa + h,
                            w: d[2],
                            moment: m1,
                            shear: v0 - q * h,
                        });
                    }
                }
                if r.stations.is_empty() {
                    (r.max_moment, r.min_moment) = (0., 0.);
                }
                r
            })
            .collect();
        JoistFloorResponse { joists }
    }
}
