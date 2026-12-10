//! The triangulation: flat triangle arrays with ghost triangles closing the convex hull, Bowyer–Watson insertion
//! with cavities bounded by constraint edges, and constrained-edge insertion.
//!
//! Triangle `t` has vertices `v[t]` (counter-clockwise). Edge `i` of `t` is the one opposite vertex `i`, from
//! `v[t][i+1]` to `v[t][i+2]`. `n[t][i]` is the handle `3·t' + i'` of the same edge seen from the neighbour `t'`;
//! `c[t][i]` is the constraint (segment piece) id on that edge or `NONE`. A ghost triangle has `GHOST` as its third
//! vertex; its first two are a hull edge seen from outside. Exterior triangles (outside the domain or in holes) stay
//! in the structure with region `EXTERIOR`, so splitting a boundary segment needs no special case.

use crate::geom::{circumcenter, dist2, incircle, orient, P};

pub const NONE: u32 = u32::MAX;
pub const GHOST: u32 = u32::MAX;
const DEAD: u32 = u32::MAX - 1;
pub const EXTERIOR: u32 = u32::MAX;
pub const UNSET: u32 = u32::MAX - 1;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    /// An input point or a crossing point found by preprocessing.
    Input,
    /// A point added on a segment piece (`vseg` holds the piece).
    Segment,
    /// A point added in the interior.
    Free,
}

/// An edge on the boundary of a cavity: `a → b` as seen from inside, the handle of the outside triangle's edge, its
/// constraint and the region of the cavity triangle it bounded.
#[derive(Clone, Copy, Debug)]
pub struct Bnd {
    pub a: u32,
    pub b: u32,
    pub out: u32,
    pub con: u32,
    pub reg: u32,
}

#[derive(Default)]
pub struct Tri {
    pub p: Vec<P>,
    pub kind: Vec<Kind>,
    pub vseg: Vec<u32>,
    pub vtri: Vec<u32>,
    pub v: Vec<[u32; 3]>,
    pub n: Vec<[u32; 3]>,
    pub c: Vec<[u32; 3]>,
    pub reg: Vec<u32>,
    /// Refinement gave up on this triangle (cleared when the slot is reused).
    pub skip: Vec<bool>,
    /// Cached refinement verdict: 0 unknown, 1 good, 2 bad (cleared when the slot is reused; a triangle's verdict
    /// depends only on its vertices and region).
    pub verdict: Vec<std::cell::Cell<u8>>,
    free: Vec<u32>,
    mark: Vec<u32>,
    epoch: u32,
    pub cavity: Vec<u32>,
    stack: Vec<u32>,
    pub bnd: Vec<Bnd>,
    inner: Vec<(u32, u32, u32)>,
    /// Triangles created by the last `replace`.
    pub created: Vec<u32>,
    rng: u64,
    pub last: u32,
    /// Building is finished (regions assigned).
    pub assigned: bool,
}

#[derive(Debug)]
pub enum TriError {
    Collinear,
    /// Two constraint pieces cross (should not happen after preprocessing).
    Cross(u32, u32),
    /// A point could not be placed without inverting a triangle (floating-point trouble).
    Numerical(P),
}

impl Tri {
    #[inline]
    pub fn edge(&self, t: u32, i: usize) -> (u32, u32) {
        let v = self.v[t as usize];
        (v[(i + 1) % 3], v[(i + 2) % 3])
    }
    #[inline]
    pub fn is_ghost(&self, t: u32) -> bool {
        self.v[t as usize][2] == GHOST
    }
    #[inline]
    pub fn alive(&self, t: u32) -> bool {
        self.v[t as usize][0] != DEAD
    }
    #[inline]
    pub fn interior(&self, t: u32) -> bool {
        self.reg[t as usize] != EXTERIOR
    }
    pub fn ntri(&self) -> usize {
        self.v.len()
    }
    #[inline]
    pub fn pt(&self, i: u32) -> P {
        self.p[i as usize]
    }

    pub fn add_point(&mut self, p: P, kind: Kind, seg: u32) -> u32 {
        self.p.push(p);
        self.kind.push(kind);
        self.vseg.push(seg);
        self.vtri.push(NONE);
        (self.p.len() - 1) as u32
    }

    /// Whether `q` lies strictly inside the circumcircle of `t` (for a ghost: strictly beyond its hull edge, or on
    /// the open hull edge).
    pub fn in_circle(&self, t: u32, q: P) -> bool {
        let v = self.v[t as usize];
        if v[2] == GHOST {
            let (a, b) = (self.pt(v[0]), self.pt(v[1]));
            let o = orient(a, b, q);
            if o != 0.0 {
                return o > 0.0;
            }
            let d = [b[0] - a[0], b[1] - a[1]];
            let s = (q[0] - a[0]) * d[0] + (q[1] - a[1]) * d[1];
            return s > 0.0 && s < d[0] * d[0] + d[1] * d[1];
        }
        incircle(self.pt(v[0]), self.pt(v[1]), self.pt(v[2]), q) > 0.0
    }

    pub fn circumcenter(&self, t: u32) -> P {
        let v = self.v[t as usize];
        circumcenter(self.pt(v[0]), self.pt(v[1]), self.pt(v[2]))
    }

    fn alloc(&mut self, mut tv: [u32; 3], mut reg: u32) -> u32 {
        if tv.contains(&GHOST) {
            reg = EXTERIOR;
        }
        if tv[0] == GHOST {
            tv = [tv[1], tv[2], GHOST];
        } else if tv[1] == GHOST {
            tv = [tv[2], tv[0], GHOST];
        }
        let t = if let Some(t) = self.free.pop() {
            let u = t as usize;
            self.v[u] = tv;
            self.n[u] = [NONE; 3];
            self.c[u] = [NONE; 3];
            self.reg[u] = reg;
            self.skip[u] = false;
            self.verdict[u].set(0);
            t
        } else {
            self.v.push(tv);
            self.n.push([NONE; 3]);
            self.c.push([NONE; 3]);
            self.reg.push(reg);
            self.skip.push(false);
            self.verdict.push(std::cell::Cell::new(0));
            self.mark.push(0);
            (self.v.len() - 1) as u32
        };
        for &x in &tv {
            if x != GHOST {
                self.vtri[x as usize] = t;
            }
        }
        if tv[2] != GHOST {
            self.last = t;
        }
        t
    }

    fn next_epoch(&mut self) -> u32 {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.mark.iter_mut().for_each(|m| *m = 0);
            self.epoch = 1;
        }
        self.epoch
    }

    /// Bowyer–Watson cavity of `q` grown from `seeds` (always included) through edges whose far triangle has `q` in
    /// its circumcircle. With `respect`, constraint edges stop it. Fills `cavity` and `bnd`.
    pub fn grow_cavity(&mut self, seeds: &[u32], q: P, respect: bool) {
        let e = self.next_epoch();
        self.cavity.clear();
        self.stack.clear();
        for &s in seeds {
            if self.mark[s as usize] != e {
                self.mark[s as usize] = e;
                self.cavity.push(s);
                self.stack.push(s);
            }
        }
        while let Some(t) = self.stack.pop() {
            for i in 0..3 {
                if respect && self.c[t as usize][i] != NONE {
                    continue;
                }
                let nt = self.n[t as usize][i] / 3;
                // After the initial build the hull may be slightly non-convex (points split onto hull segments),
                // so cavities stay out of ghosts unless seeded there. Exterior triangles likewise: only the one
                // across a boundary segment being split is replaced, so their (unused) geometry never matters.
                if self.mark[nt as usize] == e
                    || (self.assigned && (self.is_ghost(nt) || self.reg[nt as usize] == EXTERIOR))
                    || !self.in_circle(nt, q)
                {
                    continue;
                }
                self.mark[nt as usize] = e;
                self.cavity.push(nt);
                self.stack.push(nt);
            }
        }
        self.bnd.clear();
        for k in 0..self.cavity.len() {
            let t = self.cavity[k];
            for i in 0..3 {
                let h = self.n[t as usize][i];
                if self.mark[(h / 3) as usize] != e {
                    let (a, b) = self.edge(t, i);
                    let con = self.c[t as usize][i];
                    // A real triangle grown out of a ghost (a point outside the hull) is not yet assigned.
                    let reg = if self.is_ghost(t) {
                        UNSET
                    } else {
                        self.reg[t as usize]
                    };
                    self.bnd.push(Bnd {
                        a,
                        b,
                        out: h,
                        con,
                        reg,
                    });
                }
            }
        }
    }

    /// Replace the triangles in `cavity` with `new` (vertex triples and regions), linking them to each other and
    /// to the outside through `bnd`.
    pub fn replace(&mut self, new: &[([u32; 3], u32)]) {
        for k in 0..self.cavity.len() {
            let t = self.cavity[k];
            self.v[t as usize] = [DEAD; 3];
            self.free.push(t);
        }
        self.created.clear();
        self.inner.clear();
        for &(tv, reg) in new {
            let t = self.alloc(tv, reg);
            self.created.push(t);
            for i in 0..3 {
                let (a, b) = self.edge(t, i);
                let h = 3 * t + i as u32;
                if let Some(k) = self.bnd.iter().position(|e| e.a == a && e.b == b) {
                    let e = self.bnd[k];
                    self.n[t as usize][i] = e.out;
                    self.n[(e.out / 3) as usize][(e.out % 3) as usize] = h;
                    self.c[t as usize][i] = e.con;
                } else if let Some(k) = self.inner.iter().position(|&(x, y, _)| x == b && y == a) {
                    let (_, _, h2) = self.inner.swap_remove(k);
                    self.n[t as usize][i] = h2;
                    self.n[(h2 / 3) as usize][(h2 % 3) as usize] = h;
                } else {
                    self.inner.push((a, b, h));
                }
            }
        }
        debug_assert!(self.inner.is_empty(), "unlinked edges after replace");
    }

    /// Fill the current cavity with a fan around the new vertex `q`.
    pub fn commit_fan(&mut self, q: u32) {
        if self.bnd.iter().any(|e| e.a == GHOST || e.b == GHOST) {
            let new: Vec<([u32; 3], u32)> =
                self.bnd.iter().map(|e| ([e.a, e.b, q], e.reg)).collect();
            self.replace(&new);
            return;
        }
        // Fast path: fan triangle `j` is `(a_j, b_j, q)`; edge 2 faces outwards and edge 0 `(b_j, q)` meets edge 1
        // `(q, a_k)` of the triangle with `a_k = b_j`.
        for k in 0..self.cavity.len() {
            let t = self.cavity[k];
            self.v[t as usize] = [DEAD; 3];
            self.free.push(t);
        }
        self.created.clear();
        for j in 0..self.bnd.len() {
            let e = self.bnd[j];
            let t = self.alloc([e.a, e.b, q], e.reg);
            self.n[t as usize][2] = e.out;
            self.n[(e.out / 3) as usize][(e.out % 3) as usize] = 3 * t + 2;
            self.c[t as usize][2] = e.con;
            self.created.push(t);
        }
        for j in 0..self.created.len() {
            let t = self.created[j];
            let b = self.v[t as usize][1];
            let k = self
                .bnd
                .iter()
                .position(|e| e.a == b)
                .expect("cavity boundary is a closed loop");
            let tk = self.created[k];
            self.n[t as usize][0] = 3 * tk + 1;
            self.n[tk as usize][1] = 3 * t;
        }
    }

    /// Whether every real interior triangle of the fan from `q` over the current cavity boundary would be positive
    /// (exterior ones are never output and may be degenerate).
    pub fn fan_valid(&self, q: P) -> bool {
        self.bnd.iter().all(|e| {
            e.a == GHOST
                || e.b == GHOST
                || e.reg == EXTERIOR
                || orient(self.pt(e.a), self.pt(e.b), q) > 0.0
        })
    }

    pub fn set_con(&mut self, t: u32, i: usize, id: u32) {
        self.c[t as usize][i] = id;
        let h = self.n[t as usize][i];
        self.c[(h / 3) as usize][(h % 3) as usize] = id;
    }

    /// The triangles around vertex `a`, in counter-clockwise order.
    pub fn star(&self, a: u32, out: &mut Vec<u32>) {
        out.clear();
        let t0 = self.vtri[a as usize];
        let mut t = t0;
        loop {
            out.push(t);
            let k = self.index_of(t, a);
            t = self.n[t as usize][(k + 1) % 3] / 3;
            if t == t0 || out.len() > 1_000_000 {
                break;
            }
        }
    }

    #[inline]
    pub fn index_of(&self, t: u32, a: u32) -> usize {
        let v = self.v[t as usize];
        if v[0] == a {
            0
        } else if v[1] == a {
            1
        } else {
            debug_assert_eq!(v[2], a);
            2
        }
    }

    /// The edge `a → b` as (triangle, edge index), if it exists.
    pub fn find_edge(&self, a: u32, b: u32, buf: &mut Vec<u32>) -> Option<(u32, usize)> {
        self.star(a, buf);
        for &t in buf.iter() {
            let k = self.index_of(t, a);
            if self.v[t as usize][(k + 1) % 3] == b {
                return Some((t, (k + 2) % 3));
            }
        }
        None
    }

    fn rand(&mut self) -> usize {
        self.rng ^= self.rng << 13;
        self.rng ^= self.rng >> 7;
        self.rng ^= self.rng << 17;
        (self.rng % 3) as usize
    }

    /// The triangle containing `q` (a ghost when `q` is outside the hull), by a remembering stochastic walk that
    /// ignores constraints.
    pub fn locate(&mut self, start: u32, q: P) -> u32 {
        let mut t = if self.alive(start) && !self.is_ghost(start) {
            start
        } else {
            self.any_real()
        };
        let mut prev = NONE;
        let limit = 4 * self.ntri() + 64;
        for _ in 0..limit {
            let r = self.rand();
            let mut moved = false;
            for k in 0..3 {
                let i = (k + r) % 3;
                let nt = self.n[t as usize][i] / 3;
                if nt == prev {
                    continue;
                }
                let (a, b) = self.edge(t, i);
                if orient(self.pt(a), self.pt(b), q) < 0.0 {
                    if self.is_ghost(nt) {
                        return nt;
                    }
                    prev = t;
                    t = nt;
                    moved = true;
                    break;
                }
            }
            if !moved {
                // `prev` was skipped; confirm q is not beyond that edge either.
                let ok = (0..3).all(|i| {
                    let (a, b) = self.edge(t, i);
                    orient(self.pt(a), self.pt(b), q) >= 0.0
                });
                if ok {
                    return t;
                }
                prev = NONE;
            }
        }
        // Fallback: scan.
        for t in 0..self.ntri() as u32 {
            if self.alive(t) && !self.is_ghost(t) {
                let ok = (0..3).all(|i| {
                    let (a, b) = self.edge(t, i);
                    orient(self.pt(a), self.pt(b), q) >= 0.0
                });
                if ok {
                    return t;
                }
            }
        }
        (0..self.ntri() as u32)
            .find(|&t| self.alive(t) && self.is_ghost(t) && self.in_circle(t, q))
            .unwrap()
    }

    pub fn any_real(&self) -> u32 {
        if self.alive(self.last) && !self.is_ghost(self.last) {
            return self.last;
        }
        (0..self.ntri() as u32)
            .find(|&t| self.alive(t) && !self.is_ghost(t))
            .unwrap()
    }

    /// Delaunay triangulation of the points `order` (indices into `p`, distinct coordinates).
    pub fn build(&mut self, order: &[u32]) -> Result<(), TriError> {
        self.rng = 0x9E37_79B9_7F4A_7C15;
        let (a, b) = (order[0], order[1]);
        let k = (2..order.len())
            .find(|&k| orient(self.pt(a), self.pt(b), self.pt(order[k])) != 0.0)
            .ok_or(TriError::Collinear)?;
        let mut c = order[k];
        let mut b = b;
        if orient(self.pt(a), self.pt(b), self.pt(c)) < 0.0 {
            std::mem::swap(&mut b, &mut c);
        }
        self.cavity.clear();
        self.bnd.clear();
        let r = UNSET;
        self.replace(&[
            ([a, b, c], r),
            ([b, a, GHOST], EXTERIOR),
            ([c, b, GHOST], EXTERIOR),
            ([a, c, GHOST], EXTERIOR),
        ]);
        for (j, &q) in order.iter().enumerate() {
            if j < 2 || j == k {
                continue;
            }
            let qp = self.pt(q);
            let t = self.locate(self.last, qp);
            self.grow_cavity(&[t], qp, false);
            self.commit_fan(q);
        }
        Ok(())
    }

    /// Insert the constraint `a → b` (piece id `id`), splitting it at vertices lying exactly on it.
    pub fn insert_segment(
        &mut self,
        mut a: u32,
        b: u32,
        id: u32,
        buf: &mut Vec<u32>,
    ) -> Result<(), TriError> {
        'outer: while a != b {
            let (pa, pb) = (self.pt(a), self.pt(b));
            self.star(a, buf);
            let star = std::mem::take(buf);
            for &t in &star {
                if self.is_ghost(t) {
                    continue;
                }
                let k = self.index_of(t, a);
                let (x, y) = (
                    self.v[t as usize][(k + 1) % 3],
                    self.v[t as usize][(k + 2) % 3],
                );
                for (w, ei) in [(x, (k + 2) % 3), (y, (k + 1) % 3)] {
                    let pw = self.pt(w);
                    if w == b
                        || (orient(pa, pw, pb) == 0.0
                            && (pw[0] - pa[0]) * (pb[0] - pa[0])
                                + (pw[1] - pa[1]) * (pb[1] - pa[1])
                                > 0.0)
                    {
                        let cur = self.c[t as usize][ei];
                        if cur != NONE && cur != id {
                            // Overlapping pieces (duplicates after preprocessing): keep the first id.
                        } else {
                            self.set_con(t, ei, id);
                        }
                        a = w;
                        *buf = star;
                        continue 'outer;
                    }
                }
                let (px, py) = (self.pt(x), self.pt(y));
                if orient(pa, px, pb) > 0.0 && orient(pa, pb, py) > 0.0 {
                    let end = self.cross_and_fill(a, b, t, k, id)?;
                    a = end;
                    *buf = star;
                    continue 'outer;
                }
            }
            *buf = star;
            return Err(TriError::Numerical(pa));
        }
        Ok(())
    }

    /// Remove the triangles crossed by `a → b` (starting in `t0`, whose vertex `k0` is `a`), retriangulate the two
    /// sides, and mark the new edge. Returns where the new edge ends (`b`, or a vertex exactly on the segment).
    fn cross_and_fill(
        &mut self,
        a: u32,
        b: u32,
        t0: u32,
        k0: usize,
        id: u32,
    ) -> Result<u32, TriError> {
        let (pa, pb) = (self.pt(a), self.pt(b));
        let mut crossed = vec![t0];
        let v0 = self.v[t0 as usize];
        let mut right = vec![v0[(k0 + 1) % 3]];
        let mut left = vec![v0[(k0 + 2) % 3]];
        let (mut cur, mut k) = (t0, k0);
        let end;
        loop {
            if self.c[cur as usize][k] != NONE {
                return Err(TriError::Cross(id, self.c[cur as usize][k]));
            }
            let h = self.n[cur as usize][k];
            let (nt, j) = (h / 3, (h % 3) as usize);
            crossed.push(nt);
            let w = self.v[nt as usize][j];
            if w == b {
                end = b;
                break;
            }
            let o = orient(pa, pb, self.pt(w));
            if o == 0.0 {
                end = w;
                break;
            }
            if o > 0.0 {
                let prev_left = *left.last().unwrap();
                left.push(w);
                k = self.index_of(nt, prev_left);
            } else {
                let prev_right = *right.last().unwrap();
                right.push(w);
                k = self.index_of(nt, prev_right);
            }
            cur = nt;
        }
        let e = self.next_epoch();
        for &t in &crossed {
            self.mark[t as usize] = e;
        }
        self.cavity = crossed;
        self.bnd.clear();
        for kk in 0..self.cavity.len() {
            let t = self.cavity[kk];
            for i in 0..3 {
                let h = self.n[t as usize][i];
                if self.mark[(h / 3) as usize] != e {
                    let (x, y) = self.edge(t, i);
                    let (con, reg) = (self.c[t as usize][i], self.reg[t as usize]);
                    self.bnd.push(Bnd {
                        a: x,
                        b: y,
                        out: h,
                        con,
                        reg,
                    });
                }
            }
        }
        // Constraint edges between two removed triangles that the new segment does not cross (the removed region
        // can wrap around them when two of its triangles form a non-convex pair): restore them afterwards.
        let mut inner_cons = Vec::new();
        for &t in &self.cavity {
            for i in 0..3 {
                let h = self.n[t as usize][i];
                let c = self.c[t as usize][i];
                if c != NONE && self.mark[(h / 3) as usize] == e && t < h / 3 {
                    inner_cons.push((self.edge(t, i), c));
                }
            }
        }
        let reg = self.reg[t0 as usize];
        let mut new = Vec::new();
        self.fill_pseudo(a, end, &left, reg, &mut new);
        right.reverse();
        self.fill_pseudo(end, a, &right, reg, &mut new);
        self.replace(&new);
        for k in 0..self.created.len() {
            let t = self.created[k];
            for i in 0..3 {
                let (x, y) = self.edge(t, i);
                if x == a && y == end {
                    self.set_con(t, i, id);
                }
            }
        }
        let mut buf = Vec::new();
        for ((u, w), c) in inner_cons {
            match self.find_edge(u, w, &mut buf) {
                Some((t, i)) => self.set_con(t, i, c),
                None => self.insert_segment(u, w, c, &mut buf)?,
            }
        }
        Ok(end)
    }

    /// Constrained Delaunay triangulation of the pseudo-polygon with base `u → v` and `chain` (left of the base,
    /// ordered from the `u` side).
    fn fill_pseudo(&self, u: u32, v: u32, chain: &[u32], reg: u32, out: &mut Vec<([u32; 3], u32)>) {
        if chain.is_empty() {
            return;
        }
        let (pu, pv) = (self.pt(u), self.pt(v));
        let mut ci = 0;
        for j in 1..chain.len() {
            if incircle(pu, pv, self.pt(chain[ci]), self.pt(chain[j])) > 0.0 {
                ci = j;
            }
        }
        out.push(([u, v, chain[ci]], reg));
        self.fill_pseudo(u, chain[ci], &chain[..ci], reg, out);
        self.fill_pseudo(chain[ci], v, &chain[ci + 1..], reg, out);
    }

    /// Insert `q` on constraint edge `i` of `t`, splitting the piece. The cavity spans both sides.
    pub fn split_edge(&mut self, t: u32, i: usize, q: P, kind: Kind) -> Result<u32, TriError> {
        let id = self.c[t as usize][i];
        let (u, w) = self.edge(t, i);
        let nt = self.n[t as usize][i] / 3;
        self.set_con(t, i, NONE);
        self.grow_cavity(&[t, nt], q, true);
        if !self.fan_valid(q) {
            self.set_con(t, i, id);
            return Err(TriError::Numerical(q));
        }
        let x = self.add_point(q, kind, id);
        self.commit_fan(x);
        for k in 0..self.created.len() {
            let tt = self.created[k];
            for j in 0..3 {
                let (a, b) = self.edge(tt, j);
                if (a == u && b == x) || (a == x && b == w) {
                    self.c[tt as usize][j] = id;
                    let h = self.n[tt as usize][j];
                    self.c[(h / 3) as usize][(h % 3) as usize] = id;
                }
            }
        }
        Ok(x)
    }

    /// Lawson flip of edge `i` of `t` (both sides real, not a constraint).
    pub fn flip(&mut self, t: u32, i: usize) {
        let h = self.n[t as usize][i];
        let (t2, j) = (h / 3, (h % 3) as usize);
        let a = self.v[t as usize][i];
        let (b, c) = self.edge(t, i);
        let d = self.v[t2 as usize][j];
        let e = self.next_epoch();
        self.mark[t as usize] = e;
        self.mark[t2 as usize] = e;
        self.cavity.clear();
        self.cavity.extend([t, t2]);
        self.bnd.clear();
        for &tt in &[t, t2] {
            for k in 0..3 {
                let hh = self.n[tt as usize][k];
                if self.mark[(hh / 3) as usize] != e {
                    let (x, y) = self.edge(tt, k);
                    let (con, reg) = (self.c[tt as usize][k], self.reg[tt as usize]);
                    self.bnd.push(Bnd {
                        a: x,
                        b: y,
                        out: hh,
                        con,
                        reg,
                    });
                }
            }
        }
        let reg = self.reg[t as usize];
        self.replace(&[([a, b, d], reg), ([a, d, c], reg)]);
    }

    pub fn dist2(&self, a: u32, b: u32) -> f64 {
        dist2(self.pt(a), self.pt(b))
    }
}
