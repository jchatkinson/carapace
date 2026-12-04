//! Reinforced-concrete fiber frame under a cyclic roof-displacement history.
//!
//! Every column and beam is a 2D `DispBeamColumn` whose section is the usual OpenSees-style RC layout:
//! a confined core patch, two cover patches (`Concrete02`) and three rebar layers (`Steel02`). Unlike
//! `benchmark_frame --model fiber` (two `Steel01` fibers per section), the material update dominates,
//! so this is the case for measuring the fiber-section kernels.
//!
//! Usage:
//!   cargo run --release -p carapace-core --example benchmark_rc_frame -- [OPTIONS]
//!
//! Options:
//!   --stories <usize>        Stories (default 5)
//!   --bays <usize>           Bays (default 3)
//!   --core-layers <usize>    Core-concrete layers per section (default 24); cover is 2 layers per side
//!   --points <usize>         Legendre points per element (default 5)
//!   --steps <usize>          Steps per quarter cycle (default 10)
//!   --drifts <list>          Comma-separated roof drift amplitudes in % (default 0.25,0.5,1,2)
//!   --json                   Machine-readable output

use std::collections::HashMap;
use std::env;
use std::time::Instant;

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{
    BeamIntegration, DispBeamColumn, Domain, Element, Fiber, Material, Node,
};

struct Config {
    stories: usize,
    bays: usize,
    core_layers: usize,
    points: usize,
    steps: usize,
    drifts: Vec<f64>,
    json: bool,
}

fn parse_args() -> Config {
    let mut c = Config {
        stories: 5,
        bays: 3,
        core_layers: 24,
        points: 5,
        steps: 10,
        drifts: vec![0.25, 0.5, 1.0, 2.0],
        json: false,
    };
    let args: Vec<String> = env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        let value = || args.get(i + 1).expect("missing option value").clone();
        match args[i].as_str() {
            "--stories" => c.stories = value().parse().expect("stories"),
            "--bays" => c.bays = value().parse().expect("bays"),
            "--core-layers" => c.core_layers = value().parse().expect("core layers"),
            "--points" => c.points = value().parse().expect("points"),
            "--steps" => c.steps = value().parse().expect("steps"),
            "--drifts" => {
                c.drifts = value()
                    .split(',')
                    .map(|s| s.trim().parse().expect("drift"))
                    .collect()
            }
            "--json" => {
                c.json = true;
                i += 1;
                continue;
            }
            other => panic!("unknown option {other}"),
        }
        i += 2;
    }
    c
}

/// RC rectangle `width x depth` (mm): core patch, top and bottom cover patches, then three rebar layers
/// (top, middle, bottom), in that order — the order OpenSees `patch`/`layer` commands produce.
fn rc_section(
    width: f64,
    depth: f64,
    cover: f64,
    core_layers: usize,
    bars: [f64; 3],
) -> Vec<Fiber> {
    let core = || Material::concrete02(42.0, 0.0025, 30.0, 0.02, 0.1, 3.0, 1500.0);
    let unconfined = || Material::concrete02(35.0, 0.002, 7.0, 0.006, 0.1, 3.0, 1500.0);
    let steel = || Material::steel02(420.0, 200000.0, 0.01, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0);

    let mut fibers = Vec::new();
    let core_depth = depth - 2.0 * cover;
    let t = core_depth / core_layers as f64;
    for k in 0..core_layers {
        let y = -core_depth / 2.0 + (k as f64 + 0.5) * t;
        fibers.push(Fiber::new(y, width * t, core()));
    }
    let cover_layers = 2;
    let tc = cover / cover_layers as f64;
    for side in [1.0, -1.0] {
        for k in 0..cover_layers {
            let y = side * (core_depth / 2.0 + (k as f64 + 0.5) * tc);
            fibers.push(Fiber::new(y, width * tc, unconfined()));
        }
    }
    let y_bar = depth / 2.0 - cover;
    for (y, area) in [(y_bar, bars[0]), (0.0, bars[1]), (-y_bar, bars[2])] {
        fibers.push(Fiber::new(y, area, steel()));
    }
    fibers
}

fn main() {
    let c = parse_args();
    let (h_story, l_bay) = (3500.0_f64, 6000.0_f64);
    let bar = |n: f64, d: f64| n * std::f64::consts::PI * d * d / 4.0;
    let col = rc_section(
        500.0,
        500.0,
        40.0,
        c.core_layers,
        [bar(4.0, 25.0), bar(2.0, 25.0), bar(4.0, 25.0)],
    );
    let beam = rc_section(
        400.0,
        600.0,
        40.0,
        c.core_layers,
        [bar(4.0, 22.0), bar(2.0, 16.0), bar(3.0, 22.0)],
    );
    let fibers_per_section = col.len();

    let setup_start = Instant::now();
    let mut domain = Domain::new();
    let mut nodes = HashMap::new();
    for s in 0..=c.stories {
        for b in 0..=c.bays {
            let mut node = Node::new([b as f64 * l_bay, s as f64 * h_story]);
            if s == 0 {
                node = node.fix(0).fix(1).fix(2);
            }
            nodes.insert((s, b), domain.add_node(node));
        }
    }
    let integration = BeamIntegration::Legendre { points: c.points };
    let mut elements = 0;
    for s in 0..c.stories {
        for b in 0..=c.bays {
            domain.add_element(Element::DispBeamColumn(DispBeamColumn::new(
                nodes[&(s, b)],
                nodes[&(s + 1, b)],
                col.clone(),
                integration,
            )));
            elements += 1;
        }
    }
    for s in 1..=c.stories {
        for b in 0..c.bays {
            domain.add_element(Element::DispBeamColumn(DispBeamColumn::new(
                nodes[&(s, b)],
                nodes[&(s, b + 1)],
                beam.clone(),
                integration,
            )));
            elements += 1;
        }
    }
    for s in 1..=c.stories {
        domain.load_node(nodes[&(s, 0)], 0, 1000.0 * s as f64);
    }
    let roof = nodes[&(c.stories, 0)];
    let height = c.stories as f64 * h_story;

    // Quarter cycles: 0 -> +a, +a -> 0, 0 -> -a, -a -> 0 for each amplitude.
    let mut quarters = Vec::new();
    for &drift in &c.drifts {
        let a = drift / 100.0 * height;
        quarters.extend([a, -a, -a, a]);
    }
    let control = |increment: f64| Integrator::DisplacementControl {
        node: roof,
        dof: 0,
        increment,
    };
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(control(quarters[0] / c.steps as f64))
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-6,
            max_iter: 50,
        })
        .build(domain);
    let setup_ms = setup_start.elapsed().as_secs_f64() * 1000.0;

    let mut load_factors = Vec::new();
    let mut iterations = 0;
    let solve_start = Instant::now();
    for &quarter in &quarters {
        analysis.set_integrator(control(quarter / c.steps as f64));
        for _ in 0..c.steps {
            let result = analysis.step().expect("step failed to converge");
            iterations += result.iterations;
            load_factors.push(result.load_factor);
        }
    }
    let solve_ms = solve_start.elapsed().as_secs_f64() * 1000.0;

    // Order-sensitive fingerprint of the exact load-factor bits, to check that two builds agree bit for bit.
    let fingerprint = load_factors.iter().fold(0xcbf29ce484222325_u64, |h, v| {
        (h ^ v.to_bits()).wrapping_mul(0x100000001b3)
    });
    let peak = load_factors.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let steps = load_factors.len();
    if c.json {
        let history: Vec<String> = load_factors.iter().map(|v| format!("{v:.17e}")).collect();
        println!(
            "{{\"elements\": {elements}, \"fibers_per_section\": {fibers_per_section}, \"points\": {}, \"steps\": {steps}, \
             \"iterations\": {iterations}, \"setup_ms\": {setup_ms:.4}, \"solve_ms\": {solve_ms:.4}, \
             \"fingerprint\": \"{fingerprint:016x}\", \"peak_load_factor\": {peak:.17e}, \"load_factor_history\": [{}]}}",
            c.points,
            history.join(", ")
        );
    } else {
        println!(
            "RC frame {}x{}: {elements} elements, {fibers_per_section} fibers x {} points, {steps} steps, {iterations} iterations",
            c.stories, c.bays, c.points
        );
        println!(
            "solve {solve_ms:.1} ms ({:.3} ms/iteration), setup {setup_ms:.1} ms",
            solve_ms / iterations as f64
        );
        println!("peak load factor {peak:.6e}, fingerprint {fingerprint:016x}");
    }
}
