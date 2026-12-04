//! Section-level microbenchmark: `FiberSection::trial` and `commit` alone, no element or solver.
//!
//! Drives an RC section (Concrete02 core and cover, Steel02 bars) through a cyclic curvature history with
//! axial compression, `trials` trial evaluations per committed step (as Newton iterations would), and
//! reports nanoseconds per fiber evaluation plus a bit fingerprint of every response.
//!
//! Usage:
//!   cargo run --release -p carapace-core --example benchmark_fiber_section -- [--core-layers N] [--steps N]
//!       [--trials N] [--sections N] [--steel] [--materials 01] [--3d] [--json]
//!
//! `--steel` uses an all-steel section of `--core-layers` layers instead of the RC one. `--materials 01`
//! uses `Concrete01`/`Steel01` instead of `Concrete02`/`Steel02`. `--3d` drives a `FiberSection3` that
//! splits every layer into 4 fibers across the width, with a second curvature about local y.

use std::env;
use std::time::Instant;

use carapace_core::model::{Fiber, Fiber3, FiberSection, FiberSection3, Material};

fn steel(fy: f64, b: f64, materials01: bool) -> Material {
    match materials01 {
        true => Material::steel01(fy, 200000.0, b, 0.0, 1.0, 0.0, 1.0),
        false => Material::steel02(fy, 200000.0, b, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0),
    }
}

fn rc_section(core_layers: usize, materials01: bool) -> Vec<Fiber> {
    let (width, depth, cover) = (500.0, 500.0, 40.0);
    let core = || match materials01 {
        true => Material::concrete01(42.0, 0.0025, 30.0, 0.02),
        false => Material::concrete02(42.0, 0.0025, 30.0, 0.02, 0.1, 3.0, 1500.0),
    };
    let unconfined = || match materials01 {
        true => Material::concrete01(35.0, 0.002, 7.0, 0.006),
        false => Material::concrete02(35.0, 0.002, 7.0, 0.006, 0.1, 3.0, 1500.0),
    };
    let steel = || steel(420.0, 0.01, materials01);
    let mut fibers = Vec::new();
    let core_depth = depth - 2.0 * cover;
    let t = core_depth / core_layers as f64;
    for k in 0..core_layers {
        fibers.push(Fiber::new(
            -core_depth / 2.0 + (k as f64 + 0.5) * t,
            width * t,
            core(),
        ));
    }
    for side in [1.0, -1.0] {
        for k in 0..2 {
            fibers.push(Fiber::new(
                side * (core_depth / 2.0 + (k as f64 + 0.5) * 20.0),
                width * 20.0,
                unconfined(),
            ));
        }
    }
    let y_bar = depth / 2.0 - cover;
    let bar = |n: f64| n * std::f64::consts::PI * 25.0 * 25.0 / 4.0;
    for (y, area) in [(y_bar, bar(4.0)), (0.0, bar(2.0)), (-y_bar, bar(4.0))] {
        fibers.push(Fiber::new(y, area, steel()));
    }
    fibers
}

/// A steel wide-flange-like section of `layers` steel layers (flanges and web), all one material.
fn steel_section(layers: usize, materials01: bool) -> Vec<Fiber> {
    let steel = || match materials01 {
        true => steel(355.0, 0.01, true),
        false => Material::steel02(355.0, 200000.0, 0.01, 20.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0),
    };
    let depth = 400.0;
    let t = depth / layers as f64;
    (0..layers)
        .map(|k| {
            let y = -depth / 2.0 + (k as f64 + 0.5) * t;
            let width = if y.abs() > depth / 2.0 - 20.0 {
                200.0
            } else {
                10.0
            };
            Fiber::new(y, width * t, steel())
        })
        .collect()
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let get = |name: &str, default: usize| {
        args.iter()
            .position(|a| a == name)
            .map(|i| args[i + 1].parse().expect("integer option"))
            .unwrap_or(default)
    };
    let (core_layers, steps, trials, n_sections) = (
        get("--core-layers", 24),
        get("--steps", 2000),
        get("--trials", 3),
        get("--sections", 64),
    );
    let json = args.iter().any(|a| a == "--json");

    let steel_only = args.iter().any(|a| a == "--steel");
    let three_d = args.iter().any(|a| a == "--3d");
    let materials01 = args
        .windows(2)
        .any(|w| w[0] == "--materials" && w[1] == "01");
    let fibers = if steel_only {
        steel_section(core_layers, materials01)
    } else {
        rc_section(core_layers, materials01)
    };
    // 3D: each fiber split into 4 across a 400 mm width, in the 2D order.
    let fibers3: Vec<Fiber3> = fibers
        .iter()
        .flat_map(|f| {
            (0..4).map(move |k| {
                Fiber3::new(
                    f.y,
                    -150.0 + 100.0 * k as f64,
                    f.area / 4.0,
                    f.material.clone(),
                )
            })
        })
        .collect();
    let n_fibers = if three_d { fibers3.len() } else { fibers.len() };
    // Many independent sections, as in a real model, so the working set is not one hot cache line.
    let mut sections: Vec<FiberSection> = (0..n_sections)
        .map(|_| FiberSection::new(fibers.clone()))
        .collect();
    let mut sections3: Vec<FiberSection3> = (0..n_sections)
        .map(|_| FiberSection3::new(fibers3.clone()))
        .collect();

    let mut hash = 0xcbf29ce484222325_u64;
    let mut mix = |v: f64| hash = (hash ^ v.to_bits()).wrapping_mul(0x100000001b3);
    let start = Instant::now();
    for step in 0..steps {
        // Cyclic curvature with growing amplitude (to about 4x yield curvature), constant axial compression.
        let phase = step as f64 / 50.0 * std::f64::consts::TAU;
        let amp = 4.0e-5 * (1.0 + step as f64 / steps as f64 * 3.0);
        if three_d {
            for (s, section) in sections3.iter_mut().enumerate() {
                let offset = 1.0 + 0.01 * s as f64;
                let (kz, ky) = (
                    amp * offset * phase.sin(),
                    0.5 * amp * offset * (0.7 * phase).cos(),
                );
                let eps0 = -4.0e-4;
                for t in 0..trials {
                    let scale = 1.0 - 0.1 * (trials - 1 - t) as f64;
                    let (n, mz, my, k) = section.trial(eps0, kz * scale, ky * scale);
                    for v in [
                        n, mz, my, k[0][0], k[0][1], k[0][2], k[1][1], k[1][2], k[2][2],
                    ] {
                        mix(v);
                    }
                }
                section.commit(eps0, kz, ky);
            }
            continue;
        }
        for (s, section) in sections.iter_mut().enumerate() {
            let offset = 1.0 + 0.01 * s as f64;
            let kappa = amp * offset * phase.sin();
            let eps0 = -4.0e-4;
            for t in 0..trials {
                let scale = 1.0 - 0.1 * (trials - 1 - t) as f64;
                let (n, m, k) = section.trial(eps0, kappa * scale);
                mix(n);
                mix(m);
                mix(k[0][0]);
                mix(k[0][1]);
                mix(k[1][1]);
            }
            section.commit(eps0, kappa);
        }
    }
    let elapsed = start.elapsed().as_secs_f64();
    let evaluations = (steps * n_sections * (trials + 1) * n_fibers) as f64;
    let ns = elapsed * 1e9 / evaluations;
    if json {
        println!(
            "{{\"fibers\": {n_fibers}, \"steps\": {steps}, \"trials\": {trials}, \"sections\": {n_sections}, \
             \"seconds\": {elapsed:.6}, \"ns_per_fiber\": {ns:.4}, \"fingerprint\": \"{hash:016x}\"}}"
        );
    } else {
        println!(
            "{n_fibers} fibers, {steps} steps x {trials} trials + commit, {n_sections} sections"
        );
        println!("{elapsed:.3} s, {ns:.2} ns per fiber evaluation, fingerprint {hash:016x}");
    }
}
