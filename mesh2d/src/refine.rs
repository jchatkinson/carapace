//! Building the constrained triangulation, holes and regions, Delaunay refinement and smoothing.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::geom::{dist2, dot, lerp, orient, seg_dist, shape, sub, P};
use crate::pre::Pre;
use crate::tri::{Kind, Tri, TriError, EXTERIOR, GHOST, NONE, UNSET};
use crate::{FixedEncroachment, MeshError, MeshOptions, Placement, Pslg, SegmentSplitting};

/// Circumradius allowed before a triangle counts as too large, relative to the equilateral circumradius `h/√3` of
/// the target size `h`. Tuned so the median edge length lands near `h` (see the tests).
const SIZE_SLACK: f64 = 1.3;

/// Smoothing leaves a point alone when every triangle around it has its smallest angle above about 37° (this is
/// the sine of that angle).
const SMOOTH_SKIP: f64 = 0.6;

/// Frontal placement under an area bound aims at equilateral triangles of this fraction of the bound.
const AREA_AIM: f64 = 0.7;

#[derive(Clone, Copy, PartialEq)]
pub struct RegionProps {
    pub attribute: i32,
    pub size: Option<f64>,
    pub max_area: Option<f64>,
}

struct Source {
    a: P,
    b: P,
    size: f64,
}

#[derive(PartialEq)]
struct Entry {
    key: f64,
    t: u32,
    v: [u32; 3],
}
impl Eq for Entry {}
impl Ord for Entry {
    fn cmp(&self, o: &Self) -> Ordering {
        self.key.total_cmp(&o.key).then_with(|| o.t.cmp(&self.t))
    }
}
impl PartialOrd for Entry {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

struct Bad {
    key: f64,
    angle: bool,
    /// Too large for the size field or area bound (frontal placement applies only to these).
    size: bool,
    /// Shortest edge index.
    short: usize,
}

pub struct Mesher<'a> {
    pub t: Tri,
    pub opts: &'a MeshOptions,
    pub regions: Vec<RegionProps>,
    pub pieces: Vec<[u32; 2]>,
    pub piece_parent: Vec<u32>,
    /// Pieces of `Pslg::fixed_segments`, never split.
    fixed: Vec<bool>,
    vpieces: Vec<Vec<u32>>,
    sources: Vec<Source>,
    pub has_size: bool,
    sin_min: f64,
    tan_half: f64,
    pub added: u32,
    pub n_pre: usize,
    min_len2: f64,
    buf: Vec<u32>,
    heap: BinaryHeap<Entry>,
    segq: Vec<(u32, u32)>,
    frontal: bool,
}

fn hilbert(x: u32, y: u32) -> u64 {
    let (mut x, mut y, mut d) = (x, y, 0u64);
    let mut s = 1u32 << 15;
    while s > 0 {
        let rx = u32::from(x & s > 0);
        let ry = u32::from(y & s > 0);
        d += u64::from(s) * u64::from(s) * u64::from((3 * rx) ^ ry);
        if ry == 0 {
            if rx == 1 {
                x = s.wrapping_mul(2).wrapping_sub(1).wrapping_sub(x) & 0xFFFF;
                y = s.wrapping_mul(2).wrapping_sub(1).wrapping_sub(y) & 0xFFFF;
            }
            std::mem::swap(&mut x, &mut y);
        }
        s >>= 1;
    }
    d
}

fn tri_err(e: TriError, m: &Pre) -> MeshError {
    match e {
        TriError::Collinear => MeshError::Degenerate,
        TriError::Cross(a, b) => MeshError::SegmentsCross {
            a: m.piece_parent[a as usize],
            b: m.piece_parent[b as usize],
        },
        TriError::Numerical(at) => MeshError::Numerical { at },
    }
}

impl<'a> Mesher<'a> {
    pub fn new(pslg: &Pslg, opts: &'a MeshOptions, pre: &Pre) -> Result<Self, MeshError> {
        if pre.points.len() < 3 {
            return Err(MeshError::Degenerate);
        }
        let mut t = Tri::default();
        for &p in &pre.points {
            t.add_point(p, Kind::Input, NONE);
        }
        // Insertion order along a Hilbert curve.
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in &pre.points {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let span = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(f64::MIN_POSITIVE);
        let q = |v: f64, l: f64| (((v - l) / span) * 65535.0).clamp(0.0, 65535.0) as u32;
        let mut order: Vec<u32> = (0..pre.points.len() as u32).collect();
        order.sort_by_key(|&i| {
            let p = pre.points[i as usize];
            (hilbert(q(p[0], lo[0]), q(p[1], lo[1])), i)
        });
        t.build(&order).map_err(|e| tri_err(e, pre))?;
        let mut buf = Vec::new();
        for (k, &[a, b]) in pre.pieces.iter().enumerate() {
            t.insert_segment(a, b, k as u32, &mut buf)
                .map_err(|e| tri_err(e, pre))?;
        }
        let mut vpieces = vec![Vec::new(); pre.points.len()];
        for (k, &[a, b]) in pre.pieces.iter().enumerate() {
            vpieces[a as usize].push(k as u32);
            vpieces[b as usize].push(k as u32);
        }
        let mut regions: Vec<RegionProps> = pslg
            .regions
            .iter()
            .map(|r| RegionProps {
                attribute: r.attribute,
                size: r.size,
                max_area: r.max_area,
            })
            .collect();
        regions.push(RegionProps {
            attribute: 0,
            size: None,
            max_area: None,
        });
        let a = opts.min_angle.to_radians();
        let mut m = Mesher {
            t,
            opts,
            regions,
            pieces: pre.pieces.clone(),
            piece_parent: pre.piece_parent.clone(),
            fixed: {
                let mut f = vec![false; pslg.segments.len()];
                for &s in &pslg.fixed_segments {
                    f[s as usize] = true;
                }
                pre.piece_parent.iter().map(|&s| f[s as usize]).collect()
            },
            vpieces,
            sources: Vec::new(),
            has_size: false,
            sin_min: a.sin(),
            tan_half: (a / 2.0).tan(),
            added: 0,
            n_pre: pre.points.len(),
            min_len2: (1e-9 * span).powi(2),
            buf,
            heap: BinaryHeap::new(),
            segq: Vec::new(),
            frontal: false,
        };
        m.assign_regions(pslg)?;
        m.t.assigned = true;
        m.build_sources();
        Ok(m)
    }

    fn flood(&mut self, start: u32, value: u32) {
        let from = self.t.reg[start as usize];
        let mut stack = vec![start];
        self.t.reg[start as usize] = value;
        while let Some(t) = stack.pop() {
            for i in 0..3 {
                if self.t.c[t as usize][i] != NONE {
                    continue;
                }
                let nt = self.t.n[t as usize][i] / 3;
                if !self.t.is_ghost(nt) && self.t.reg[nt as usize] == from {
                    self.t.reg[nt as usize] = value;
                    stack.push(nt);
                }
            }
        }
    }

    fn assign_regions(&mut self, pslg: &Pslg) -> Result<(), MeshError> {
        let nt = self.t.ntri() as u32;
        if !self.opts.convex_hull {
            for g in 0..nt {
                if self.t.alive(g) && self.t.is_ghost(g) && self.t.c[g as usize][2] == NONE {
                    let r = self.t.n[g as usize][2] / 3;
                    if self.t.reg[r as usize] == UNSET {
                        self.flood(r, EXTERIOR);
                    }
                }
            }
        }
        for (k, &h) in pslg.holes.iter().enumerate() {
            let s = self.t.any_real();
            let t = self.t.locate(s, h);
            if self.t.is_ghost(t) || self.t.reg[t as usize] == EXTERIOR {
                return Err(MeshError::HoleOutsideDomain { hole: k as u32 });
            }
            self.flood(t, EXTERIOR);
        }
        let mut owner: Vec<u32> = Vec::new();
        for (k, r) in pslg.regions.iter().enumerate() {
            let s = self.t.any_real();
            let t = self.t.locate(s, r.seed);
            let cur = self.t.reg[t as usize];
            if self.t.is_ghost(t) || cur == EXTERIOR {
                return Err(MeshError::RegionOutsideDomain { region: k as u32 });
            }
            if cur == UNSET {
                self.flood(t, k as u32);
                owner.push(k as u32);
            } else if self.regions[cur as usize] != self.regions[k] {
                return Err(MeshError::ConflictingRegions {
                    a: cur,
                    b: k as u32,
                });
            }
        }
        let default = (self.regions.len() - 1) as u32;
        let mut any = false;
        for t in 0..nt {
            if self.t.alive(t) && !self.t.is_ghost(t) {
                if self.t.reg[t as usize] == UNSET {
                    self.t.reg[t as usize] = default;
                }
                any |= self.t.reg[t as usize] != EXTERIOR;
            }
        }
        if !any {
            return Err(MeshError::EmptyMesh);
        }
        Ok(())
    }

    fn region_size(&self, r: u32) -> f64 {
        self.regions[r as usize]
            .size
            .or(self.opts.size)
            .unwrap_or(f64::INFINITY)
    }

    fn build_sources(&mut self) {
        for s in &self.opts.sources {
            self.sources.push(Source {
                a: s.at,
                b: s.to.unwrap_or(s.at),
                size: s.size,
            });
        }
        // A region with a smaller size than its neighbour grades into it from their shared boundary.
        for t in 0..self.t.ntri() as u32 {
            if !self.t.alive(t) || self.t.is_ghost(t) || !self.t.interior(t) {
                continue;
            }
            for i in 0..3 {
                if self.t.c[t as usize][i] == NONE {
                    continue;
                }
                let nt = self.t.n[t as usize][i] / 3;
                let hs = self.region_size(self.t.reg[t as usize]);
                let ho = if self.t.is_ghost(nt) || !self.t.interior(nt) {
                    f64::INFINITY
                } else {
                    self.region_size(self.t.reg[nt as usize])
                };
                if hs < ho && ho.is_finite() {
                    let (a, b) = self.t.edge(t, i);
                    self.sources.push(Source {
                        a: self.t.pt(a),
                        b: self.t.pt(b),
                        size: hs,
                    });
                }
            }
        }
        self.has_size = self.opts.size.is_some()
            || !self.sources.is_empty()
            || self.regions.iter().any(|r| r.size.is_some());
    }

    /// Target edge length at `x` in region `r`.
    pub(crate) fn size_at(&self, x: P, r: u32) -> f64 {
        let mut h = self.region_size(r);
        for s in &self.sources {
            h = h.min(s.size + self.opts.gradation * seg_dist(x, s.a, s.b));
        }
        h
    }

    /// The target edge length: the size field, else the edge of an equilateral triangle at the area bound.
    fn target_h(&self, x: P, r: u32) -> f64 {
        let h = self.size_at(x, r);
        if h.is_finite() {
            return h;
        }
        // Aim below the bound: an equilateral triangle exactly at it fails the (hard) area test after any perturbation.
        (4.0 * AREA_AIM * self.area_bound(r) / 3f64.sqrt()).sqrt()
    }

    fn area_bound(&self, r: u32) -> f64 {
        let a = self.regions[r as usize].max_area.unwrap_or(f64::INFINITY);
        a.min(self.opts.max_area.unwrap_or(f64::INFINITY))
    }

    fn segs_of(&self, v: u32) -> &[u32] {
        match self.t.kind[v as usize] {
            Kind::Segment => std::slice::from_ref(&self.t.vseg[v as usize]),
            Kind::Input => &self.vpieces[v as usize],
            Kind::Free => &[],
        }
    }

    /// A small angle forced by the input: the shortest edge `u–w` joins two segments that meet at less than 60°, and
    /// the triangle sits in the corner (its third vertex `z` is the corner, or nearer to it than `u` and `w`, which
    /// are on the same concentric shell). Refining such a triangle cannot succeed, so it is left.
    fn forced(&self, u: u32, w: u32, z: u32) -> bool {
        for &s1 in self.segs_of(u) {
            for &s2 in self.segs_of(w) {
                if s1 == s2 {
                    continue;
                }
                let [a1, b1] = self.pieces[s1 as usize];
                let [a2, b2] = self.pieces[s2 as usize];
                let apex = if a1 == a2 || a1 == b2 {
                    a1
                } else if b1 == a2 || b1 == b2 {
                    b1
                } else {
                    continue;
                };
                let o1 = if a1 == apex { b1 } else { a1 };
                let o2 = if a2 == apex { b2 } else { a2 };
                let (p, x, y) = (self.t.pt(apex), self.t.pt(o1), self.t.pt(o2));
                let (d1, d2) = (sub(x, p), sub(y, p));
                let cos = dot(d1, d2) / (dot(d1, d1) * dot(d2, d2)).sqrt();
                // Only when the edge spans the corner at equal distances (concentric shells); elsewhere the
                // triangle can be improved by refining towards the corner.
                let (du, dw) = (dist2(self.t.pt(u), p).sqrt(), dist2(self.t.pt(w), p).sqrt());
                let dz = dist2(self.t.pt(z), p).sqrt();
                let inside_shell =
                    z == apex || ((du - dw).abs() <= 0.01 * du.max(dw) && dz < du.min(dw));
                if cos > 0.5 && inside_shell {
                    return true;
                }
            }
        }
        false
    }

    fn classify(&self, t: u32) -> Option<Bad> {
        let tt = &self.t;
        if !tt.alive(t) || tt.is_ghost(t) || !tt.interior(t) || tt.skip[t as usize] {
            return None;
        }
        let v = tt.v[t as usize];
        let (a, b, c) = (tt.pt(v[0]), tt.pt(v[1]), tt.pt(v[2]));
        let s = shape(a, b, c);
        let short = (0..3).min_by(|&i, &j| s.l2[i].total_cmp(&s.l2[j])).unwrap();
        let mut key: f64 = 0.0;
        let mut angle = false;
        let mut size = false;
        if self.sin_min > 0.0 {
            let sin_t = s.l2[short].sqrt() / (2.0 * s.r);
            if sin_t < self.sin_min * (1.0 - 1e-9) {
                let (u, w) = tt.edge(t, short);
                if !self.forced(u, w, v[short]) {
                    angle = true;
                    key = key.max(self.sin_min / sin_t);
                }
            }
        }
        let reg = tt.reg[t as usize];
        let amax = self.area_bound(reg);
        if self.has_size || amax.is_finite() {
            let g = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0];
            let h = self.target_h(g, reg);
            let sb = s.r * 3f64.sqrt() / (SIZE_SLACK * h);
            if sb > 1.0 {
                key = key.max(sb);
                size = true;
            }
        }
        if s.area2 / 2.0 > amax {
            key = key.max(s.area2 / 2.0 / amax);
            size = true;
        }
        (angle || size).then_some(Bad {
            key,
            angle,
            size,
            short,
        })
    }

    /// Whether `t` needs no refinement (cached per triangle slot).
    fn good(&self, t: u32) -> bool {
        let v = self.t.verdict[t as usize].get();
        if v != 0 {
            return v == 1 && !self.t.skip[t as usize] || self.t.skip[t as usize];
        }
        let good = self.classify(t).is_none();
        self.t.verdict[t as usize].set(if good { 1 } else { 2 });
        good
    }

    fn push(&mut self, t: u32) {
        if let Some(b) = self.classify(t) {
            if self.frontal && b.size && self.front_edge(t).is_none() {
                return;
            }
            self.heap.push(Entry {
                key: b.key,
                t,
                v: self.t.v[t as usize],
            });
        }
    }

    fn splittable(&self, t: u32, i: usize) -> bool {
        // Below this length (relative to the domain) a split only chases rounding error, as in cascades near very
        // sharp input corners; such a segment is treated as fixed and the triangle left as it is.
        let (u, w) = self.t.edge(t, i);
        if self.t.dist2(u, w) < self.min_len2 || self.fixed[self.t.c[t as usize][i] as usize] {
            return false;
        }
        match self.opts.segment_splitting {
            SegmentSplitting::Split => true,
            SegmentSplitting::KeepAll => false,
            SegmentSplitting::KeepBoundary => {
                let nt = self.t.n[t as usize][i] / 3;
                self.t.interior(t) && !self.t.is_ghost(nt) && self.t.interior(nt)
            }
        }
    }

    /// Whether an interior apex on either side lies inside the diametral circle of constraint edge `i` of `t`.
    fn encroached(&self, t: u32, i: usize) -> bool {
        let (u, w) = self.t.edge(t, i);
        let (pu, pw) = (self.t.pt(u), self.t.pt(w));
        let h = self.t.n[t as usize][i];
        for (tt, k) in [(t, i), (h / 3, (h % 3) as usize)] {
            if self.t.is_ghost(tt) || !self.t.interior(tt) {
                continue;
            }
            let x = self.t.pt(self.t.v[tt as usize][k]);
            if dot(sub(pu, x), sub(pw, x)) < 0.0 {
                return true;
            }
        }
        false
    }

    /// Split constraint edge `i` of `t`: at a power-of-two distance from an input vertex (concentric shells, so
    /// splits near a sharp corner do not cascade), else at the midpoint.
    fn split_segment(&mut self, t: u32, i: usize) -> Result<u32, MeshError> {
        let (u, w) = self.t.edge(t, i);
        let (pu, pw) = (self.t.pt(u), self.t.pt(w));
        let len = dist2(pu, pw).sqrt();
        let (iu, iw) = (
            self.t.kind[u as usize] == Kind::Input,
            self.t.kind[w as usize] == Kind::Input,
        );
        let q = if iu != iw {
            let s = 2f64.powf((2.0 * len / 3.0).log2().floor());
            let f = s / len;
            if iu {
                lerp(pu, pw, f)
            } else {
                lerp(pw, pu, f)
            }
        } else {
            lerp(pu, pw, 0.5)
        };
        self.insert_on_segment(t, i, q)
    }

    fn insert_on_segment(&mut self, t: u32, i: usize, q: P) -> Result<u32, MeshError> {
        self.bump()?;
        self.t
            .split_edge(t, i, q, Kind::Segment)
            .map_err(|_| MeshError::Numerical { at: q })
    }

    fn bump(&mut self) -> Result<(), MeshError> {
        self.added += 1;
        if self.added > self.opts.max_added_points {
            return Err(MeshError::TooManyPoints {
                limit: self.opts.max_added_points,
            });
        }
        Ok(())
    }

    /// Queue encroached constraint edges around `x` and classify the triangles of its star.
    fn after_insert(&mut self, x: u32) {
        let mut star = std::mem::take(&mut self.buf);
        self.t.star(x, &mut star);
        for &t in &star {
            if self.t.is_ghost(t) {
                continue;
            }
            for i in 0..3 {
                if self.t.c[t as usize][i] != NONE && self.splittable(t, i) && self.encroached(t, i)
                {
                    let (a, b) = self.t.edge(t, i);
                    self.segq.push((a, b));
                }
            }
            self.push(t);
            if self.frontal && self.good(t) {
                for i in 0..3 {
                    let nt = self.t.n[t as usize][i] / 3;
                    self.push(nt);
                }
            }
        }
        self.buf = star;
    }

    /// The edge of `t` on the front (a constraint, or shared with a good interior triangle) whose length is closest
    /// to the local size.
    fn front_edge(&self, t: u32) -> Option<usize> {
        let mut best: Option<(f64, usize)> = None;
        let v = self.t.v[t as usize];
        let target = {
            let g = self.centroid(t);
            self.size_at(g, self.t.reg[t as usize])
        };
        for i in 0..3 {
            let nt = self.t.n[t as usize][i] / 3;
            let front = self.t.c[t as usize][i] != NONE || (!self.t.is_ghost(nt) && self.good(nt));
            if front {
                let l = self.t.dist2(v[(i + 1) % 3], v[(i + 2) % 3]).sqrt();
                let d = if target.is_finite() {
                    (l - target).abs()
                } else {
                    -l
                };
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, i));
                }
            }
        }
        best.map(|(_, i)| i)
    }

    fn centroid(&self, t: u32) -> P {
        let v = self.t.v[t as usize];
        let (a, b, c) = (self.t.pt(v[0]), self.t.pt(v[1]), self.t.pt(v[2]));
        [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0]
    }

    fn off_centre(&self, t: u32, bad: &Bad) -> P {
        let cc = self.t.circumcenter(t);
        if !bad.angle {
            return cc;
        }
        let (u, w) = self.t.edge(t, bad.short);
        let (pu, pw) = (self.t.pt(u), self.t.pt(w));
        let m = lerp(pu, pw, 0.5);
        let d_off = dist2(pu, pw).sqrt() / (2.0 * self.tan_half);
        let d_cc = dist2(m, cc).sqrt();
        if d_off < d_cc {
            lerp(m, cc, d_off / d_cc)
        } else {
            cc
        }
    }

    /// Frontal point: on the perpendicular bisector of front edge `i`, at the apex of the triangle with circumradius
    /// `max(h/√3, half edge)`, kept inside the circumcircle of `t`.
    fn frontal(&self, t: u32, i: usize, bad: &Bad) -> P {
        let (u, w) = self.t.edge(t, i);
        let (pu, pw) = (self.t.pt(u), self.t.pt(w));
        let m = lerp(pu, pw, 0.5);
        let e = sub(pw, pu);
        let len = dot(e, e).sqrt();
        let nrm = [-e[1] / len, e[0] / len];
        let h = self.target_h(m, self.t.reg[t as usize]);
        if !h.is_finite() {
            return self.off_centre(t, bad);
        }
        let half = len / 2.0;
        let rho = (h / 3f64.sqrt()).max(half);
        let mut d = rho + (rho * rho - half * half).max(0.0).sqrt();
        let cc = self.t.circumcenter(t);
        let r = dist2(cc, pu).sqrt();
        let qs = dot(sub(cc, m), nrm);
        d = d.min(qs + 0.95 * r);
        if d <= 0.0 {
            return self.off_centre(t, bad);
        }
        [m[0] + nrm[0] * d, m[1] + nrm[1] * d]
    }

    fn drain_segments(&mut self) -> Result<(), MeshError> {
        while let Some((a, b)) = self.segq.pop() {
            let mut buf = std::mem::take(&mut self.buf);
            let e = self.t.find_edge(a, b, &mut buf);
            self.buf = buf;
            let Some((t, i)) = e else { continue };
            if self.t.c[t as usize][i] == NONE || !self.splittable(t, i) || !self.encroached(t, i) {
                continue;
            }
            let x = self.split_segment(t, i)?;
            self.after_insert(x);
        }
        Ok(())
    }

    /// Split segments to the size field before refining, so the boundary starts at the target spacing.
    fn presplit(&mut self) -> Result<(), MeshError> {
        let mut edges = Vec::new();
        for t in 0..self.t.ntri() as u32 {
            if !self.t.alive(t) {
                continue;
            }
            for i in 0..3 {
                let nt = self.t.n[t as usize][i] / 3;
                if self.t.c[t as usize][i] != NONE
                    && (t < nt || self.t.is_ghost(nt))
                    && !self.t.is_ghost(t)
                {
                    edges.push((t, i, self.t.edge(t, i)));
                }
            }
        }
        for (_, _, (u, w)) in edges {
            // Earlier splits reuse triangle slots, so look the edge up again.
            let mut buf = std::mem::take(&mut self.buf);
            let e = self.t.find_edge(u, w, &mut buf);
            self.buf = buf;
            let Some((t, i)) = e else { continue };
            if self.t.c[t as usize][i] == NONE || !self.splittable(t, i) {
                continue;
            }
            let nt = self.t.n[t as usize][i] / 3;
            let regs: Vec<u32> = [t, nt]
                .into_iter()
                .filter(|&x| !self.t.is_ghost(x) && self.t.interior(x))
                .map(|x| self.t.reg[x as usize])
                .collect();
            if regs.is_empty() {
                continue;
            }
            let (pu, pw) = (self.t.pt(u), self.t.pt(w));
            let len = dist2(pu, pw).sqrt();
            let h = |s: f64| {
                regs.iter()
                    .map(|&r| self.target_h(lerp(pu, pw, s), r))
                    .fold(f64::INFINITY, f64::min)
            };
            const K: usize = 32;
            let mut cum = vec![0.0; K + 1];
            for k in 0..K {
                let s0 = k as f64 / K as f64;
                let s1 = (k + 1) as f64 / K as f64;
                let hm = h((s0 + s1) / 2.0);
                if !hm.is_finite() {
                    cum.clear();
                    break;
                }
                cum[k + 1] = cum[k] + len / K as f64 / hm;
            }
            if cum.is_empty() {
                continue;
            }
            let n = cum[K].round() as usize;
            let mut cur = u;
            for j in 1..n {
                let target = cum[K] * j as f64 / n as f64;
                let k = cum.partition_point(|&c| c < target).clamp(1, K);
                let s = ((k - 1) as f64 + (target - cum[k - 1]) / (cum[k] - cum[k - 1])) / K as f64;
                let mut buf = std::mem::take(&mut self.buf);
                let e = self.t.find_edge(cur, w, &mut buf);
                self.buf = buf;
                let Some((tt, ii)) = e else { break };
                cur = self.insert_on_segment(tt, ii, lerp(pu, pw, s))?;
            }
        }
        Ok(())
    }

    pub fn refine(&mut self) -> Result<(), MeshError> {
        let quality = self.sin_min > 0.0;
        let area =
            self.opts.max_area.is_some() || self.regions.iter().any(|r| r.max_area.is_some());
        if !quality && !self.has_size && !area {
            return Ok(());
        }
        if self.has_size || area {
            self.presplit()?;
        }
        for t in 0..self.t.ntri() as u32 {
            if !self.t.alive(t) || self.t.is_ghost(t) || !self.t.interior(t) {
                continue;
            }
            for i in 0..3 {
                if self.t.c[t as usize][i] != NONE && self.splittable(t, i) && self.encroached(t, i)
                {
                    let (a, b) = self.t.edge(t, i);
                    self.segq.push((a, b));
                }
            }
        }
        self.drain_segments()?;
        self.frontal = self.opts.placement == Placement::Frontal;
        for t in 0..self.t.ntri() as u32 {
            self.push(t);
        }
        self.run_queue()?;
        if self.frontal {
            // Bad triangles the front did not reach: finish them with off-centres.
            self.frontal = false;
            for t in 0..self.t.ntri() as u32 {
                self.push(t);
            }
            self.run_queue()?;
        }
        Ok(())
    }

    fn run_queue(&mut self) -> Result<(), MeshError> {
        let frontal = self.frontal;
        while let Some(en) = self.heap.pop() {
            let t = en.t;
            if !self.t.alive(t) || self.t.v[t as usize] != en.v {
                continue;
            }
            let Some(bad) = self.classify(t) else {
                continue;
            };
            let front = frontal && bad.size;
            let mut q = if front {
                match self.front_edge(t) {
                    Some(i) => self.frontal(t, i, &bad),
                    None => continue,
                }
            } else {
                self.off_centre(t, &bad)
            };
            if !q[0].is_finite() || !q[1].is_finite() || !self.t.in_circle(t, q) {
                self.t.skip[t as usize] = true;
                continue;
            }
            self.t.grow_cavity(&[t], q, true);
            if front {
                // Where two fronts meet, the frontal point can land next to an existing vertex and leave a cluster
                // of small triangles; use the circumcentre there instead.
                let h = self.target_h(q, self.t.reg[t as usize]);
                let clash = self
                    .t
                    .bnd
                    .iter()
                    .any(|e| e.a != GHOST && dist2(self.t.pt(e.a), q) < 0.25 * h * h);
                if clash {
                    q = self.off_centre(t, &bad);
                    if !self.t.in_circle(t, q) {
                        self.t.skip[t as usize] = true;
                        continue;
                    }
                    self.t.grow_cavity(&[t], q, true);
                }
            }
            let mut split_any = false;
            let mut blocked = false;
            for k in 0..self.t.bnd.len() {
                let e = self.t.bnd[k];
                if e.con == NONE {
                    continue;
                }
                let (pa, pb) = (self.t.pt(e.a), self.t.pt(e.b));
                let crosses = orient(pa, pb, q) <= 0.0;
                if crosses || dot(sub(pa, q), sub(pb, q)) < 0.0 {
                    let h = self.t.n[(e.out / 3) as usize][(e.out % 3) as usize];
                    let (tt, ii) = (h / 3, (h % 3) as usize);
                    if self.splittable(tt, ii) {
                        self.segq.push((e.a, e.b));
                        split_any = true;
                    } else {
                        // A segment that may not be split: a point beyond it is impossible, and one close to it
                        // would leave a sliver against it. With `Reject`, any encroaching point is refused, as in
                        // Triangle, except next to segments fixed only because they are below `min_len2`.
                        let len2 = dist2(pa, pb);
                        let o = orient(pa, pb, q);
                        let reject = self.opts.fixed_encroachment == FixedEncroachment::Reject
                            && len2 >= self.min_len2;
                        blocked |= crosses || reject || o * o < 0.0625 * len2 * len2;
                    }
                }
            }
            if split_any {
                self.heap.push(en);
                let edges = std::mem::take(&mut self.segq);
                for (a, b) in edges {
                    let mut buf = std::mem::take(&mut self.buf);
                    let e = self.t.find_edge(a, b, &mut buf);
                    self.buf = buf;
                    if let Some((tt, ii)) = e {
                        let x = self.split_segment(tt, ii)?;
                        self.after_insert(x);
                    }
                }
                self.drain_segments()?;
                continue;
            }
            if blocked || !self.t.fan_valid(q) {
                self.t.skip[t as usize] = true;
                continue;
            }
            let v = self.t.v[t as usize];
            let lmin = (0..3)
                .map(|i| self.t.dist2(v[i], v[(i + 1) % 3]))
                .fold(f64::INFINITY, f64::min);
            let near = self
                .t
                .bnd
                .iter()
                .any(|e| e.a != GHOST && dist2(self.t.pt(e.a), q) < 1e-6 * lmin);
            if near {
                self.t.skip[t as usize] = true;
                continue;
            }
            self.bump()?;
            let x = self.t.add_point(q, Kind::Free, NONE);
            self.t.commit_fan(x);
            self.after_insert(x);
            self.drain_segments()?;
        }
        Ok(())
    }

    /// Area bounds are hard limits (as in Triangle), so smoothing may not break them.
    fn star_within_area(&self, star: &[u32]) -> bool {
        star.iter().all(|&t| {
            let v = self.t.v[t as usize];
            let a2 = orient(self.t.pt(v[0]), self.t.pt(v[1]), self.t.pt(v[2]));
            a2 / 2.0 <= self.area_bound(self.t.reg[t as usize])
        })
    }

    fn star_quality(&self, star: &[u32]) -> f64 {
        let mut worst = f64::INFINITY;
        for &t in star {
            let v = self.t.v[t as usize];
            let (a, b, c) = (self.t.pt(v[0]), self.t.pt(v[1]), self.t.pt(v[2]));
            if orient(a, b, c) <= 0.0 {
                return f64::NEG_INFINITY;
            }
            let s = shape(a, b, c);
            let lmin = s.l2.iter().cloned().fold(f64::INFINITY, f64::min).sqrt();
            worst = worst.min(lmin / (2.0 * s.r));
        }
        worst
    }

    /// Smoothing of interior added points: optimal-Delaunay (area-weighted circumcentre) or Laplacian moves,
    /// accepted only when the worst triangle around the point does not get worse, then Delaunay flips.
    pub fn smooth(&mut self, passes: u32) {
        let mut star = Vec::new();
        let mut moved = Vec::new();
        for _ in 0..passes {
            moved.clear();
            for x in 0..self.t.p.len() as u32 {
                if self.t.kind[x as usize] != Kind::Free {
                    continue;
                }
                self.t.star(x, &mut star);
                if star
                    .iter()
                    .any(|&t| self.t.is_ghost(t) || !self.t.interior(t))
                {
                    continue;
                }
                let old = self.t.pt(x);
                let q0 = self.star_quality(&star);
                // Smoothing aims at the worst triangles; a point whose triangles are all good stays put.
                if q0 >= SMOOTH_SKIP {
                    continue;
                }
                let (mut odt, mut lap, mut wsum) = ([0.0; 2], [0.0; 2], 0.0);
                for &t in &star {
                    let v = self.t.v[t as usize];
                    let (a, b, c) = (self.t.pt(v[0]), self.t.pt(v[1]), self.t.pt(v[2]));
                    let w = orient(a, b, c).abs();
                    let cc = self.t.circumcenter(t);
                    odt = [odt[0] + w * cc[0], odt[1] + w * cc[1]];
                    wsum += w;
                    let k = self.t.index_of(t, x);
                    let nb = self.t.pt(v[(k + 1) % 3]);
                    lap = [lap[0] + nb[0], lap[1] + nb[1]];
                }
                let n = star.len() as f64;
                let cands = [[odt[0] / wsum, odt[1] / wsum], [lap[0] / n, lap[1] / n]];
                for c in cands {
                    if !c[0].is_finite() || !c[1].is_finite() {
                        continue;
                    }
                    self.t.p[x as usize] = c;
                    if self.star_quality(&star) >= q0
                        && self.star_within_area(&star)
                        && !self.encroaches_fixed(&star, x)
                    {
                        moved.extend_from_slice(&star);
                        break;
                    }
                    self.t.p[x as usize] = old;
                }
            }
            moved.sort_unstable();
            moved.dedup();
            self.lawson(&moved);
        }
    }

    /// With `Reject`, whether `x` lies inside the diametral circle of a segment it may not split on the link of its
    /// star, so smoothing does not move a point where insertion would have refused it.
    fn encroaches_fixed(&self, star: &[u32], x: u32) -> bool {
        if self.opts.fixed_encroachment != FixedEncroachment::Reject {
            return false;
        }
        let q = self.t.pt(x);
        star.iter().any(|&t| {
            let i = self.t.index_of(t, x);
            if self.t.c[t as usize][i] == NONE || self.splittable(t, i) {
                return false;
            }
            let (a, b) = self.t.edge(t, i);
            let (pa, pb) = (self.t.pt(a), self.t.pt(b));
            dist2(pa, pb) >= self.min_len2 && dot(sub(pa, q), sub(pb, q)) < 0.0
        })
    }

    /// Delaunay flips starting from `seed` triangles (those around moved points).
    fn lawson(&mut self, seed: &[u32]) {
        let mut stack: Vec<u32> = seed.to_vec();
        let mut guard = 0usize;
        while let Some(t) = stack.pop() {
            guard += 1;
            if guard > 50 * self.t.ntri() + 1000 {
                break;
            }
            if !self.t.alive(t) || self.t.is_ghost(t) {
                continue;
            }
            for i in 0..3 {
                if self.t.c[t as usize][i] != NONE {
                    continue;
                }
                let h = self.t.n[t as usize][i];
                let (nt, j) = (h / 3, (h % 3) as usize);
                if self.t.is_ghost(nt) || !self.t.interior(nt) {
                    continue;
                }
                let d = self.t.pt(self.t.v[nt as usize][j]);
                if self.t.in_circle(t, d) {
                    self.t.flip(t, i);
                    stack.extend_from_slice(&self.t.created);
                    break;
                }
            }
        }
    }
}
