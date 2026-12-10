//! mesh2d: randomized robustness. Deterministic pseudo-random inputs (star-shaped outlines, random interior
//! segments that cross each other and the outline, loose points, near-collinear and duplicate points) are meshed
//! with random options; every mesh must pass `common::check` (conforming, constrained Delaunay, positive
//! triangles, segment chains) or fail with a reported error, never panic or hang.

mod common;
use common::*;

use carapace_mesh2d::{
    triangulate, FixedEncroachment, MeshError, MeshOptions, Order, Placement, Pslg,
    SegmentSplitting,
};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.next()
    }
}

fn random_case(r: &mut Rng) -> (Pslg, MeshOptions) {
    let mut g = Pslg::default();
    let n = 3 + (r.next() * 12.0) as usize;
    let outline: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let a = 2.0 * std::f64::consts::PI * (i as f64 + r.range(0.0, 0.8)) / n as f64;
            let rad = r.range(3.0, 10.0);
            [rad * a.cos(), rad * a.sin()]
        })
        .collect();
    polygon(&mut g, &outline);
    // Interior segments between random points inside the outline's inscribed circle about the origin (they may
    // cross each other but not the outline, so the meshed area is the outline's area).
    let r_in = (0..n)
        .map(|i| {
            let (a, b) = (outline[i], outline[(i + 1) % n]);
            (a[0] * b[1] - a[1] * b[0]).abs()
                / ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt()
        })
        .fold(f64::INFINITY, f64::min)
        * 0.95;
    // With few vertices the origin can fall outside the outline; then there is no interior to put features in.
    let inside = (0..n).all(|i| {
        let (a, b) = (outline[i], outline[(i + 1) % n]);
        a[0] * b[1] - a[1] * b[0] > 0.0
    });
    let features = if inside { 1.0 } else { 0.0 };
    for _ in 0..(features * r.next() * 6.0) as usize {
        let base = g.points.len() as u32;
        for _ in 0..2 {
            let (a, d) = (r.range(0.0, 6.3), r.range(0.0, r_in));
            g.points.push([d * a.cos(), d * a.sin()]);
        }
        g.segments.push([base, base + 1]);
    }
    // Loose points, one duplicate, one nearly on a segment.
    for _ in 0..(features * r.next() * 5.0) as usize {
        let (a, d) = (r.range(0.0, 6.3), r.range(0.0, r_in));
        g.points.push([d * a.cos(), d * a.sin()]);
    }
    if r.next() < 0.3 {
        let p = g.points[0];
        g.points.push(p);
    }
    if r.next() < 0.3 {
        let (a, b) = (g.points[0], g.points[1]);
        let t = r.range(0.2, 0.8);
        g.points
            .push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]) + 1e-13]);
    }
    let o = MeshOptions {
        min_angle: [0.0, 20.0, 28.0, 33.0][(r.next() * 4.0) as usize],
        size: (r.next() < 0.6).then(|| r.range(0.3, 2.0)),
        max_area: (r.next() < 0.3).then(|| r.range(0.05, 1.0)),
        placement: if r.next() < 0.5 {
            Placement::Frontal
        } else {
            Placement::OffCentre
        },
        segment_splitting: [
            SegmentSplitting::Split,
            SegmentSplitting::KeepBoundary,
            SegmentSplitting::KeepAll,
        ][(r.next() * 3.0) as usize],
        smoothing: (r.next() * 4.0) as u32,
        order: if r.next() < 0.2 {
            Order::Tri6
        } else {
            Order::Tri3
        },
        fixed_encroachment: if r.next() < 0.5 {
            FixedEncroachment::Near
        } else {
            FixedEncroachment::Reject
        },
        max_added_points: 200_000,
        ..MeshOptions::default()
    };
    (g, o)
}

/// 400 random inputs (`MESH2D_RANDOM_CASES`, `MESH2D_RANDOM_SEED` to run more): valid meshes with the domain's
/// area to 1e-9 relative, or the added-point cap (at most 1 % of cases, from 33° requests near sharp corners).
#[test]
fn random_pslgs() {
    let seed = std::env::var("MESH2D_RANDOM_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(0x2545_F491_4F6C_DD1D);
    let mut r = Rng(seed);
    let mut capped = 0;
    let cases = std::env::var("MESH2D_RANDOM_CASES")
        .ok()
        .and_then(|n| n.parse().ok())
        .unwrap_or(400);
    for case in 0..cases {
        let (g, o) = random_case(&mut r);
        if let Ok(dir) = std::env::var("MESH2D_CASE_DIR") {
            let json = serde_json::json!({ "pslg": g, "options": o });
            std::fs::write(format!("{dir}/case.json"), json.to_string()).unwrap();
        }
        match triangulate(&g, &o) {
            Ok(m) => {
                let area = check(&m, &g, &o);
                let expect = poly_area(&g.points[..first_ring_len(&g)]);
                assert!(
                    (area - expect).abs() <= 1e-9 * expect,
                    "case {case}: area {area} vs {expect}"
                );
            }
            Err(MeshError::TooManyPoints { .. }) => capped += 1,
            Err(e) => panic!("case {case}: {e}\n{g:?}\n{o:?}"),
        }
    }
    eprintln!("{capped} of {cases} cases hit the added-point cap");
    assert!(
        capped * 100 <= cases,
        "{capped} cases hit the added-point cap"
    );
}

fn first_ring_len(g: &Pslg) -> usize {
    // The outline is the first closed ring of segments.
    g.segments.iter().position(|s| s[1] == 0).unwrap() + 1
}
