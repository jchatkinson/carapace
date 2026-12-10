//! Native timing of `triangulate` on two domains at several sizes, for each placement:
//! `cargo run --release -p carapace-mesh2d --example bench`.
use std::time::Instant;

use carapace_mesh2d::{triangulate, MeshOptions, Placement, Pslg};

fn polygon(g: &mut Pslg, pts: &[[f64; 2]]) {
    let b = g.points.len() as u32;
    let n = pts.len() as u32;
    g.points.extend_from_slice(pts);
    for i in 0..n {
        g.segments.push([b + i, b + (i + 1) % n]);
    }
}

fn plate_with_holes() -> Pslg {
    let mut g = Pslg::default();
    polygon(
        &mut g,
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]],
    );
    for i in 0..5 {
        for j in 0..2 {
            let (cx, cy) = (2.0 + 4.0 * i as f64, 2.5 + 5.0 * j as f64);
            let c: Vec<[f64; 2]> = (0..32)
                .map(|k| {
                    let a = 2.0 * std::f64::consts::PI * k as f64 / 32.0;
                    [cx + a.cos(), cy + a.sin()]
                })
                .collect();
            polygon(&mut g, &c);
            g.holes.push([cx, cy]);
        }
    }
    g
}

fn main() {
    let mut square = Pslg::default();
    polygon(
        &mut square,
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
    );
    let holes = plate_with_holes();
    println!("| domain | placement | size | triangles | ms | triangles/s | min angle | median min angle |");
    println!("|---|---|---|---|---|---|---|---|");
    for (name, g, sizes) in [
        ("square", &square, [1.0, 0.3, 0.1, 0.03]),
        ("plate, 10 holes", &holes, [1.0, 0.3, 0.1, 0.05]),
    ] {
        for placement in [Placement::Frontal, Placement::OffCentre] {
            for size in sizes {
                let o = MeshOptions {
                    size: Some(size),
                    placement,
                    ..MeshOptions::default()
                };
                let reps = 3;
                let mut best = f64::INFINITY;
                let mut m = None;
                for _ in 0..reps {
                    let t = Instant::now();
                    let r = triangulate(g, &o).unwrap();
                    best = best.min(t.elapsed().as_secs_f64());
                    m = Some(r);
                }
                let q = m.unwrap().quality;
                println!(
                    "| {name} | {placement:?} | {size} | {} | {:.1} | {:.2e} | {:.1} | {:.1} |",
                    q.triangles,
                    best * 1e3,
                    q.triangles as f64 / best,
                    q.min_angle,
                    q.median_min_angle
                );
            }
        }
    }
}
