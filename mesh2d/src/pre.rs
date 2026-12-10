//! Preprocessing: merge points closer than the tolerance, split segments at points lying on them and at crossings.
//! The result is a set of distinct points and segment pieces that meet only at their ends.

use std::collections::HashMap;

use crate::geom::{dist2, dot, orient, seg_dist, sub, P};
use crate::{Preprocessing, Pslg};

pub struct Pre {
    /// Distinct points: kept input points in input order, then crossing points.
    pub points: Vec<P>,
    /// Input point → distinct point.
    pub input_map: Vec<u32>,
    pub pieces: Vec<[u32; 2]>,
    /// Input segment of each piece.
    pub piece_parent: Vec<u32>,
    pub info: Preprocessing,
    /// Absolute merge tolerance.
    pub tol: f64,
}

struct Grid {
    cell: f64,
    map: HashMap<(i64, i64), Vec<u32>>,
}

impl Grid {
    fn key(&self, p: P) -> (i64, i64) {
        (
            (p[0] / self.cell).floor() as i64,
            (p[1] / self.cell).floor() as i64,
        )
    }
    /// The lowest-numbered point within `tol` of `p`.
    fn find(&self, pts: &[P], p: P, tol: f64) -> Option<u32> {
        let (kx, ky) = self.key(p);
        let mut best: Option<u32> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(list) = self.map.get(&(kx + dx, ky + dy)) {
                    for &i in list {
                        if dist2(pts[i as usize], p) <= tol * tol && best.is_none_or(|b| i < b) {
                            best = Some(i);
                        }
                    }
                }
            }
        }
        best
    }
    fn add(&mut self, p: P, i: u32) {
        let k = self.key(p);
        self.map.entry(k).or_default().push(i);
    }
}

pub fn preprocess(pslg: &Pslg, merge_tolerance: f64) -> Pre {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &pslg.points {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let diag = if pslg.points.is_empty() {
        0.0
    } else {
        dist2(lo, hi).sqrt()
    };
    let tol = merge_tolerance * diag;
    let mut grid = Grid {
        cell: tol.max(diag * 1e-14).max(f64::MIN_POSITIVE),
        map: HashMap::new(),
    };
    let mut info = Preprocessing::default();
    let mut points: Vec<P> = Vec::with_capacity(pslg.points.len());
    let mut input_map = Vec::with_capacity(pslg.points.len());
    let mut first_input: Vec<u32> = Vec::new();
    for (i, &p) in pslg.points.iter().enumerate() {
        if let Some(j) = grid.find(&points, p, tol) {
            input_map.push(j);
            info.merged_points.push([i as u32, first_input[j as usize]]);
        } else {
            let j = points.len() as u32;
            points.push(p);
            first_input.push(i as u32);
            grid.add(p, j);
            input_map.push(j);
        }
    }

    // Segments in distinct points; zero-length ones are reported and dropped.
    let mut segs: Vec<(u32, u32, u32)> = Vec::new();
    for (s, &[a, b]) in pslg.segments.iter().enumerate() {
        let (a, b) = (input_map[a as usize], input_map[b as usize]);
        if a == b {
            info.zero_length_segments.push(s as u32);
        } else {
            segs.push((a, b, s as u32));
        }
    }

    // Split parameters per segment.
    let mut splits: Vec<Vec<(f64, u32)>> = vec![Vec::new(); segs.len()];
    let bbox = |a: P, b: P| {
        (
            [a[0].min(b[0]), a[1].min(b[1])],
            [a[0].max(b[0]), a[1].max(b[1])],
        )
    };
    let param = |p: P, a: P, b: P| {
        let ab = sub(b, a);
        dot(sub(p, a), ab) / dot(ab, ab)
    };

    // Points on segments.
    let mut by_x: Vec<u32> = (0..points.len() as u32).collect();
    by_x.sort_by(|&i, &j| {
        points[i as usize][0]
            .total_cmp(&points[j as usize][0])
            .then(i.cmp(&j))
    });
    let xs: Vec<f64> = by_x.iter().map(|&i| points[i as usize][0]).collect();
    for (k, &(a, b, _)) in segs.iter().enumerate() {
        let (pa, pb) = (points[a as usize], points[b as usize]);
        let (blo, bhi) = bbox(pa, pb);
        let start = xs.partition_point(|&x| x < blo[0] - tol);
        for &i in &by_x[start..] {
            let p = points[i as usize];
            if p[0] > bhi[0] + tol {
                break;
            }
            if i == a || i == b || p[1] < blo[1] - tol || p[1] > bhi[1] + tol {
                continue;
            }
            let on = if tol > 0.0 {
                seg_dist(p, pa, pb) <= tol
            } else {
                orient(pa, pb, p) == 0.0
            };
            let t = param(p, pa, pb);
            if on && t > 0.0 && t < 1.0 {
                splits[k].push((t, i));
            }
        }
    }

    // Proper crossings.
    let mut order: Vec<usize> = (0..segs.len()).collect();
    let lo_x = |k: usize| points[segs[k].0 as usize][0].min(points[segs[k].1 as usize][0]);
    order.sort_by(|&i, &j| lo_x(i).total_cmp(&lo_x(j)).then(i.cmp(&j)));
    for oi in 0..order.len() {
        let i = order[oi];
        let (a, b, _) = segs[i];
        let (pa, pb) = (points[a as usize], points[b as usize]);
        let (ilo, ihi) = bbox(pa, pb);
        for &j in &order[oi + 1..] {
            let (c, d, _) = segs[j];
            let (pc, pd) = (points[c as usize], points[d as usize]);
            let (jlo, jhi) = bbox(pc, pd);
            if jlo[0] > ihi[0] {
                break;
            }
            if jlo[1] > ihi[1] || jhi[1] < ilo[1] || a == c || a == d || b == c || b == d {
                continue;
            }
            let (o1, o2) = (orient(pa, pb, pc), orient(pa, pb, pd));
            let (o3, o4) = (orient(pc, pd, pa), orient(pc, pd, pb));
            if o1 * o2 < 0.0 && o3 * o4 < 0.0 {
                let t = o3 / (o3 - o4);
                let x = [pa[0] + t * (pb[0] - pa[0]), pa[1] + t * (pb[1] - pa[1])];
                let v = match grid.find(&points, x, tol) {
                    Some(v) => v,
                    None => {
                        let v = points.len() as u32;
                        points.push(x);
                        grid.add(x, v);
                        info.crossings += 1;
                        v
                    }
                };
                if v != a && v != b {
                    splits[i].push((param(points[v as usize], pa, pb), v));
                }
                if v != c && v != d {
                    splits[j].push((param(points[v as usize], pc, pd), v));
                }
            }
        }
    }

    let mut pieces = Vec::new();
    let mut piece_parent = Vec::new();
    for (k, &(a, b, s)) in segs.iter().enumerate() {
        let sp = &mut splits[k];
        sp.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut prev = a;
        for &(_, v) in sp.iter().chain(std::iter::once(&(1.0, b))) {
            if v != prev {
                pieces.push([prev, v]);
                piece_parent.push(s);
                prev = v;
            }
        }
    }
    Pre {
        points,
        input_map,
        pieces,
        piece_parent,
        info,
        tol,
    }
}
