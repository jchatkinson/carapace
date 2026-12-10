//! mesh2d: CalcsApp-shaped inputs built in code (stand-ins until fixtures are exported from real CalcsApp
//! models): a W section with root fillets, a hollow box, a mat with a sloped edge, a rotated wall, a circular
//! column and an opening, and a CSFM wall with openings meshed through fixed guide segments (Triangle's `YY`).
//! Each passes `common::check`, keeps the area of the domain to 1e-9 relative and the requested minimum angle
//! (except at sharp input corners), and writes an SVG when `MESH2D_SVG_DIR` is set.

mod common;
use common::*;

use carapace_mesh2d::{MeshOptions, Pslg, Region, SegmentSplitting};

fn arc(c: [f64; 2], r: f64, a0: f64, a1: f64, n: usize) -> Vec<[f64; 2]> {
    (0..=n)
        .map(|i| {
            let a = a0 + (a1 - a0) * i as f64 / n as f64;
            [c[0] + r * a.cos(), c[1] + r * a.sin()]
        })
        .collect()
}

/// A W section (W360×51-ish, mm): flanges 171×11.6, web 7.2, depth 355, root fillets r = 11.4 as 8-segment arcs.
fn w_section() -> Vec<[f64; 2]> {
    use std::f64::consts::PI;
    let (d, bf, tf, tw, r) = (355.0, 171.0, 11.6, 7.2, 11.4);
    let (x1, x2, y1, y2) = (tw / 2.0, bf / 2.0, d / 2.0 - tf, d / 2.0);
    let mut p = vec![[-x2, -y2], [x2, -y2], [x2, -y1]];
    p.extend(arc([x1 + r, -y1 + r], r, -PI / 2.0, -PI, 8));
    p.extend(arc([x1 + r, y1 - r], r, PI, PI / 2.0, 8));
    p.extend([[x2, y1], [x2, y2], [-x2, y2], [-x2, y1]]);
    p.extend(arc([-x1 - r, y1 - r], r, PI / 2.0, 0.0, 8));
    p.extend(arc([-x1 - r, -y1 + r], r, 0.0, -PI / 2.0, 8));
    p.push([-x2, -y1]);
    p
}

/// W section with root fillets at size 8: area exact, no triangle below 28°.
#[test]
fn w_section_with_fillets() {
    let mut g = Pslg::default();
    let ring = w_section();
    polygon(&mut g, &ring);
    let o = MeshOptions {
        size: Some(8.0),
        ..MeshOptions::default()
    };
    let m = run("w_section", &g, &o);
    let a = check(&m, &g, &o);
    assert!((a - poly_area(&ring)).abs() < 1e-9 * a, "area {a}");
    assert_eq!(m.quality.below_min_angle, 0, "{:?}", m.quality);
}

/// Hollow box with a finer steel ring and a concrete core as two regions: area exact, both attributes present.
#[test]
fn hollow_box_two_materials() {
    // An HSS 200×200×10 filled with concrete: steel ring and concrete core as two regions.
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 200.0, 200.0));
    polygon(&mut g, &rect(10.0, 10.0, 190.0, 190.0));
    g.regions.push(Region {
        size: Some(5.0),
        ..region(5.0, 100.0, 1)
    });
    g.regions.push(region(100.0, 100.0, 2));
    let o = MeshOptions {
        size: Some(15.0),
        ..MeshOptions::default()
    };
    let m = run("hollow_box", &g, &o);
    assert!((check(&m, &g, &o) - 40000.0).abs() < 1e-9 * 40000.0);
    assert!(m.triangle_attributes.contains(&1) && m.triangle_attributes.contains(&2));
}

/// Mat with a sloped edge, a rotated wall, a column, an opening and an overlapping thick zone: area exact.
#[test]
fn mat_foundation_layout() {
    // A 12 × 8 m mat with one sloped edge, a rotated wall footprint (30°), a circular column, an opening and a
    // thicker zone overlapping the opening's neighbourhood (outlines overlap; the mesher splits the crossings).
    let mut g = Pslg::default();
    polygon(
        &mut g,
        &[[0.0, 0.0], [12.0, 0.0], [12.0, 5.0], [9.0, 8.0], [0.0, 8.0]],
    );
    let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let wall: Vec<[f64; 2]> = [[-1.5, -0.1], [1.5, -0.1], [1.5, 0.1], [-1.5, 0.1]]
        .iter()
        .map(|p| [3.0 + c * p[0] - s * p[1], 5.0 + s * p[0] + c * p[1]])
        .collect();
    polygon(&mut g, &wall);
    polygon(&mut g, &circle(8.0, 3.0, 0.25, 24));
    polygon(&mut g, &rect(5.0, 1.0, 6.0, 2.0));
    g.holes.push([5.5, 1.5]);
    polygon(&mut g, &rect(4.5, 0.5, 7.5, 3.5)); // thick zone around the opening
    g.regions.push(Region {
        size: Some(0.15),
        ..region(3.0, 5.0, 3)
    }); // wall
    g.regions.push(Region {
        size: Some(0.1),
        ..region(8.0, 3.0, 4)
    }); // column
    g.regions.push(region(4.7, 3.3, 2)); // thick zone
    g.regions.push(region(1.0, 1.0, 1));
    let o = MeshOptions {
        size: Some(0.5),
        ..MeshOptions::default()
    };
    let m = run("mat", &g, &o);
    let a = check(&m, &g, &o);
    let expect = 12.0 * 8.0 - 0.5 * 3.0 * 3.0 - 1.0;
    assert!((a - expect).abs() < 1e-9 * expect, "area {a} vs {expect}");
    eprintln!("mat: {:?}", m.quality);
}

/// CSFM wall with a door and a window, all segments fixed: no segment gains a node; area exact.
#[test]
fn csfm_wall_with_fixed_guides() {
    // A 4 × 3 m wall with a door and a window; the caller seeds a guide grid (as femWorker.js does) and fixes all
    // segments (`YY`): no added point may land on any segment, so the mesh meets the guides exactly at their ends.
    let mut g = Pslg::default();
    let (w, h, step) = (4.0, 3.0, 0.25);
    let n = (w / step) as usize;
    let m_ = (h / step) as usize;
    let mut outline = Vec::new();
    for i in 0..n {
        outline.push([i as f64 * step, 0.0]);
    }
    for j in 0..m_ {
        outline.push([w, j as f64 * step]);
    }
    for i in (1..=n).rev() {
        outline.push([i as f64 * step, h]);
    }
    for j in (1..=m_).rev() {
        outline.push([0.0, j as f64 * step]);
    }
    polygon(&mut g, &outline);
    for (x0, y0, x1, y1) in [(0.5, 0.0, 1.5, 2.25), (2.5, 1.0, 3.5, 2.0)] {
        // Openings, already subdivided at the guide spacing.
        let mut ring = Vec::new();
        let (nx, ny) = (((x1 - x0) / step) as usize, ((y1 - y0) / step) as usize);
        for i in 0..nx {
            ring.push([x0 + i as f64 * step, y0]);
        }
        for j in 0..ny {
            ring.push([x1, y0 + j as f64 * step]);
        }
        for i in (1..=nx).rev() {
            ring.push([x0 + i as f64 * step, y1]);
        }
        for j in (1..=ny).rev() {
            ring.push([x0, y0 + j as f64 * step]);
        }
        if y0 == 0.0 {
            // The door cuts the bottom edge: drop its bottom side (the outline points there split the outline).
            ring.retain(|p| p[1] > 0.0 || p[0] == x0 || p[0] == x1);
            let base = g.points.len() as u32;
            g.points.extend_from_slice(&ring);
            for k in 0..ring.len() as u32 - 1 {
                if !(ring[k as usize][1] == 0.0 && ring[k as usize + 1][1] == 0.0) {
                    g.segments.push([base + k, base + k + 1]);
                }
            }
            g.segments.push([base + ring.len() as u32 - 1, base]);
            g.holes.push([(x0 + x1) / 2.0, 1.0]);
        } else {
            polygon(&mut g, &ring);
            g.holes.push([(x0 + x1) / 2.0, (y0 + y1) / 2.0]);
        }
    }
    let o = MeshOptions {
        max_area: Some(step * step / 2.0 * 1.0001),
        segment_splitting: SegmentSplitting::KeepAll,
        ..MeshOptions::default()
    };
    let m = run("csfm_wall", &g, &o);
    let a = check(&m, &g, &o);
    let expect = w * h - 1.0 * 2.25 - 1.0;
    assert!((a - expect).abs() < 1e-9 * expect, "area {a} vs {expect}");
    for (s, nodes) in m.segment_nodes.iter().enumerate() {
        assert_eq!(nodes.len(), 2, "segment {s} received an added point");
    }
    eprintln!("csfm: {:?}", m.quality);
}
