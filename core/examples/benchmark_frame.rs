//! Multi-story multi-bay structural frame benchmark for Carapace.
//!
//! Evaluates model assembly time, Newton-Raphson iteration solve time,
//! and tracks roof displacement and base shear across load steps.
//!
//! Usage:
//!   cargo run --release -p carapace-core --example benchmark_frame -- [OPTIONS]
//!
//! Options:
//!   --stories <usize>   Number of stories (default: 10)
//!   --bays <usize>      Number of bays (default: 3)
//!   --steps <usize>     Number of load steps (default: 50)
//!   --model <str>       Model type: 'elastic' or 'fiber' (default: 'elastic')
//!   --displacement-increment <f64>  Control roof x displacement per step (mm)
//!   --load-base <f64>   Lateral load per story index (N); default 10000 (elastic) or 25000 (fiber)
//!   --transient         3D elastic frame (`--bays` in both plan directions, default 30 stories, 200 steps)
//!                       under a uniform ground motion: linear Newmark, mass-proportional Rayleigh damping
//!                       (betaK = 0), dt = 0.01 s. Reports time per step and the solver's counters.
//!   --line-search <bisection|regula-falsi>  Newton line search (OpenSees' defaults: tol 0.8, maxIter 10,
//!                       maxEta 10)
//!   --json              Output machine-readable JSON
//!   --threads <usize>   Solver and assembly threads (`--features parallel` builds only)

use std::collections::HashMap;
use std::env;
use std::time::Instant;

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, GroundMotion, Integrator,
    LineSearch, RayleighDamping, TangentStrategy, TransientAnalysis3,
};
use carapace_core::model::{
    BeamIntegration, DispBeamColumn, Domain, Domain3, ElasticBeamColumn, ElasticBeamColumn3,
    Element, Element3, Fiber, GeomTransf, GeomTransf3, LoadSeries, Material, Node, Node3,
};

struct BenchmarkConfig {
    stories: usize,
    bays: usize,
    steps: usize,
    model: String,
    displacement_increment: Option<f64>,
    load_base: Option<f64>,
    transient: bool,
    stories_set: bool,
    steps_set: bool,
    line_search: Option<LineSearch>,
    json: bool,
}

fn parse_args() -> BenchmarkConfig {
    let args: Vec<String> = env::args().collect();
    let mut config = BenchmarkConfig {
        stories: 10,
        bays: 3,
        steps: 50,
        model: "elastic".to_string(),
        displacement_increment: None,
        load_base: None,
        transient: false,
        stories_set: false,
        steps_set: false,
        line_search: None,
        json: false,
    };

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--stories" => {
                if i + 1 < args.len() {
                    config.stories = args[i + 1].parse().unwrap_or(10);
                    config.stories_set = true;
                    i += 1;
                }
            }
            "--bays" => {
                if i + 1 < args.len() {
                    config.bays = args[i + 1].parse().unwrap_or(3);
                    i += 1;
                }
            }
            "--steps" => {
                if i + 1 < args.len() {
                    config.steps = args[i + 1].parse().unwrap_or(50);
                    config.steps_set = true;
                    i += 1;
                }
            }
            "--model" => {
                if i + 1 < args.len() {
                    config.model = args[i + 1].clone();
                    i += 1;
                }
            }
            "--displacement-increment" => {
                i += 1;
                config.displacement_increment = Some(
                    args.get(i)
                        .expect("missing displacement increment")
                        .parse()
                        .expect("displacement increment must be a number"),
                );
            }
            "--load-base" => {
                i += 1;
                config.load_base = Some(
                    args.get(i)
                        .expect("missing load base")
                        .parse()
                        .expect("load base must be a number"),
                );
            }
            "--threads" => {
                i += 1;
                let threads = args[i].parse().expect("--threads <usize>");
                carapace_core::analysis::set_parallelism(
                    carapace_core::analysis::Parallelism::Threads(threads),
                );
            }
            "--transient" => config.transient = true,
            "--line-search" => {
                i += 1;
                let (tol, max_iter, max_eta) = (0.8, 10, 10.0);
                config.line_search = Some(match args[i].as_str() {
                    "bisection" => LineSearch::Bisection {
                        tol,
                        max_iter,
                        max_eta,
                    },
                    "regula-falsi" => LineSearch::RegulaFalsi {
                        tol,
                        max_iter,
                        max_eta,
                    },
                    other => panic!("unknown line search {other}"),
                });
            }
            "--json" => {
                config.json = true;
            }
            _ => {}
        }
        i += 1;
    }
    config
}

fn main() {
    let config = parse_args();
    assert!(config.stories >= 1, "stories must be >= 1");
    assert!(config.bays >= 1, "bays must be >= 1");
    assert!(config.steps >= 1, "steps must be >= 1");
    if config.transient {
        return run_transient(&config);
    }

    let h_story: f64 = 3000.0; // mm
    let l_bay: f64 = 6000.0; // mm

    let col_area: f64 = 8000.0; // mm^2
    let col_iz: f64 = 2.0e8; // mm^4
    let beam_area: f64 = 6000.0; // mm^2
    let beam_iz: f64 = 3.0e8; // mm^4
    let e_modulus: f64 = 200000.0; // MPa

    let p_base: f64 = config.load_base.unwrap_or(if config.model == "fiber" {
        25000.0
    } else {
        10000.0
    }); // N

    let setup_start = Instant::now();
    let mut domain = Domain::new();
    let mut nodes = HashMap::new();

    // 1. Create nodes: (stories + 1) rows, (bays + 1) columns
    for s in 0..=config.stories {
        for b in 0..=config.bays {
            let x = b as f64 * l_bay;
            let y = s as f64 * h_story;
            let mut node = Node::new([x, y]);
            if s == 0 {
                // Fixed base
                node = node.fix(0).fix(1).fix(2);
            }
            let id = domain.add_node(node);
            nodes.insert((s, b), id);
        }
    }

    // Fiber definitions if needed
    let col_h = (col_iz / col_area).sqrt();
    let col_fibers = vec![
        Fiber::new(
            col_h,
            col_area / 2.0,
            Material::steel01(355.0, e_modulus, 0.02, 0.0, 1.0, 0.0, 1.0),
        ),
        Fiber::new(
            -col_h,
            col_area / 2.0,
            Material::steel01(355.0, e_modulus, 0.02, 0.0, 1.0, 0.0, 1.0),
        ),
    ];

    let beam_h = (beam_iz / beam_area).sqrt();
    let beam_fibers = vec![
        Fiber::new(
            beam_h,
            beam_area / 2.0,
            Material::steel01(355.0, e_modulus, 0.02, 0.0, 1.0, 0.0, 1.0),
        ),
        Fiber::new(
            -beam_h,
            beam_area / 2.0,
            Material::steel01(355.0, e_modulus, 0.02, 0.0, 1.0, 0.0, 1.0),
        ),
    ];

    let mut element_count = 0;

    // 2. Add column elements: stories * (bays + 1)
    for s in 0..config.stories {
        for b in 0..=config.bays {
            let n1 = nodes[&(s, b)];
            let n2 = nodes[&((s + 1), b)];
            if config.model == "fiber" {
                domain.add_element(Element::DispBeamColumn(DispBeamColumn::new(
                    n1,
                    n2,
                    col_fibers.clone(),
                    BeamIntegration::Legendre { points: 3 },
                )));
            } else {
                domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
                    n1,
                    n2,
                    e_modulus,
                    col_area,
                    col_iz,
                    GeomTransf::Linear,
                )));
            }
            element_count += 1;
        }
    }

    // 3. Add beam elements: stories * bays
    for s in 1..=config.stories {
        for b in 0..config.bays {
            let n1 = nodes[&(s, b)];
            let n2 = nodes[&(s, b + 1)];
            if config.model == "fiber" {
                domain.add_element(Element::DispBeamColumn(DispBeamColumn::new(
                    n1,
                    n2,
                    beam_fibers.clone(),
                    BeamIntegration::Legendre { points: 3 },
                )));
            } else {
                domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
                    n1,
                    n2,
                    e_modulus,
                    beam_area,
                    beam_iz,
                    GeomTransf::Linear,
                )));
            }
            element_count += 1;
        }
    }

    // 4. Apply lateral floor loads (inverted triangular distribution)
    for s in 1..=config.stories {
        let load_mag = p_base * s as f64;
        let left_node = nodes[&(s, 0)];
        domain.load_node(left_node, 0, load_mag);
    }

    let increment = 1.0 / config.steps as f64;
    let roof_node = nodes[&(config.stories, 0)];
    let integrator = match config.displacement_increment {
        Some(increment) => Integrator::DisplacementControl {
            node: roof_node,
            dof: 0,
            increment,
        },
        None => Integrator::LoadControl { increment },
    };
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(integrator)
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: config.line_search,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-6,
            max_iter: 30,
        })
        .build(domain);

    let setup_elapsed = setup_start.elapsed();

    // 5. Solve loop
    let mut roof_history = Vec::with_capacity(config.steps);
    let mut load_factor_history = Vec::with_capacity(config.steps);
    let mut iterations = 0;

    let solve_start = Instant::now();
    for _ in 0..config.steps {
        let result = analysis.step().expect("step should converge successfully");
        load_factor_history.push(result.load_factor);
        iterations += result.iterations;
        let disp = analysis.domain().node(roof_node).displacement[0];
        roof_history.push(disp);
    }
    let solve_elapsed = solve_start.elapsed();

    let total_elapsed = setup_elapsed + solve_elapsed;
    let total_nodes = (config.stories + 1) * (config.bays + 1);
    let free_dofs = config.stories * (config.bays + 1) * 3;
    let final_roof_disp = *roof_history.last().unwrap_or(&0.0);

    let setup_ms = setup_elapsed.as_secs_f64() * 1000.0;
    let solve_ms = solve_elapsed.as_secs_f64() * 1000.0;
    let total_ms = total_elapsed.as_secs_f64() * 1000.0;

    if config.json {
        let history_str: Vec<String> = roof_history.iter().map(|d| format!("{:.10}", d)).collect();
        let load_history_str: Vec<String> = load_factor_history
            .iter()
            .map(|value| format!("{:.10}", value))
            .collect();
        println!(
            "{{\n  \"engine\": \"carapace\",\n  \"model\": \"{}\",\n  \"stories\": {},\n  \"bays\": {},\n  \"nodes\": {},\n  \"elements\": {},\n  \"free_dofs\": {},\n  \"steps\": {},\n  \"setup_ms\": {:.4},\n  \"solve_ms\": {:.4},\n  \"total_ms\": {:.4},\n  \"final_roof_disp\": {:.10},\n  \"roof_disp_history\": [{}],\n  \"load_factor_history\": [{}],\n  \"iterations\": {}\n}}",
            config.model,
            config.stories,
            config.bays,
            total_nodes,
            element_count,
            free_dofs,
            config.steps,
            setup_ms,
            solve_ms,
            total_ms,
            final_roof_disp,
            history_str.join(", "),
            load_history_str.join(", "),
            iterations,
        );
    } else {
        println!("============================================================");
        println!("  Carapace Frame Benchmark");
        println!("============================================================");
        println!("  Model type:      {}", config.model);
        println!(
            "  Grid dimensions: {} stories x {} bays",
            config.stories, config.bays
        );
        println!(
            "  Mesh statistics: {} nodes, {} elements, {} free DOFs",
            total_nodes, element_count, free_dofs
        );
        println!("  Load steps:      {}", config.steps);
        println!("------------------------------------------------------------");
        println!("  Setup time:      {:.3} ms", setup_ms);
        println!(
            "  Solve time:      {:.3} ms ({:.3} ms/step)",
            solve_ms,
            solve_ms / config.steps as f64
        );
        println!("  Total time:      {:.3} ms", total_ms);
        println!("  Final roof disp: {:.6} mm", final_roof_disp);
        println!("============================================================");
    }
}

/// `--transient`: a 3D elastic frame, `stories` stories of `bays x bays` bays (z vertical), 10 t lumped at
/// every floor node in x, y and z, under a synthetic x ground motion (0.3 g peak). Linear Newmark (average
/// acceleration), `alphaM = 0.3`, `betaK = 0`, `dt = 0.01`. The fingerprint covers the roof x displacement
/// after every step, bit for bit.
fn run_transient(config: &BenchmarkConfig) {
    let stories = if config.stories_set {
        config.stories
    } else {
        30
    };
    let steps = if config.steps_set { config.steps } else { 200 };
    let bays = config.bays;
    let (h_story, l_bay, dt) = (3500.0_f64, 6000.0_f64, 0.01);
    let (e, g) = (200_000.0, 77_000.0);
    // Column: A, J, Iy, Iz; beam: same order (mm, mm^4).
    let col = (12_000.0, 1.0e7, 2.0e8, 2.0e8);
    let beam = (8_000.0, 5.0e6, 5.0e7, 3.0e8);

    let setup_start = Instant::now();
    let mut domain = Domain3::new();
    let mut nodes = HashMap::new();
    for s in 0..=stories {
        for a in 0..=bays {
            for b in 0..=bays {
                let mut node = Node3::new([a as f64 * l_bay, b as f64 * l_bay, s as f64 * h_story]);
                node = if s == 0 {
                    (0..6).fold(node, |n, d| n.fix(d))
                } else {
                    (0..3).fold(node, |n, d| n.with_mass(d, 10.0))
                };
                nodes.insert((s, a, b), domain.add_node(node));
            }
        }
    }
    let mut elements = 0;
    let mut add = |domain: &mut Domain3, i, k, vec_xz, (area, j, iy, iz): (f64, f64, f64, f64)| {
        domain.add_element(Element3::ElasticBeamColumn3(ElasticBeamColumn3::new(
            nodes[&i],
            nodes[&k],
            e,
            g,
            area,
            j,
            iy,
            iz,
            GeomTransf3::Linear3 { vec_xz },
        )));
        elements += 1;
    };
    for s in 0..stories {
        for a in 0..=bays {
            for b in 0..=bays {
                add(&mut domain, (s, a, b), (s + 1, a, b), [1.0, 0.0, 0.0], col);
            }
        }
    }
    for s in 1..=stories {
        for a in 0..=bays {
            for b in 0..=bays {
                if a < bays {
                    add(&mut domain, (s, a, b), (s, a + 1, b), [0.0, 0.0, 1.0], beam);
                }
                if b < bays {
                    add(&mut domain, (s, a, b), (s, a, b + 1), [0.0, 0.0, 1.0], beam);
                }
            }
        }
    }
    let roof = nodes[&(stories, 0, 0)];
    let mut analysis = TransientAnalysis3::new(domain, RayleighDamping::new(0.3, 0.0), dt)
        .expect("transient analysis")
        .with_ground_motion(GroundMotion::new(0, ground_motion(steps as f64 * dt)))
        .unwrap();
    let setup_ms = setup_start.elapsed().as_secs_f64() * 1000.0;

    let mut history = Vec::with_capacity(steps);
    let mut factorizations = 0;
    let solve_start = Instant::now();
    for _ in 0..steps {
        let result = analysis.step().expect("linear transient step");
        factorizations += result.factorizations;
        history.push(analysis.domain().node(roof).displacement[0]);
    }
    let solve_ms = solve_start.elapsed().as_secs_f64() * 1000.0;
    let fingerprint = history.iter().fold(0xcbf29ce484222325_u64, |h, v| {
        (h ^ v.to_bits()).wrapping_mul(0x100000001b3)
    });
    let free_dofs = stories * (bays + 1) * (bays + 1) * 6;
    let numeric = analysis.solver().numeric_factorizations();
    let ms_per_step = solve_ms / steps as f64;
    if config.json {
        println!(
            "{{\"model\": \"elastic3d-transient\", \"stories\": {stories}, \"bays\": {bays}, \"elements\": {elements}, \
             \"free_dofs\": {free_dofs}, \"steps\": {steps}, \"setup_ms\": {setup_ms:.4}, \"solve_ms\": {solve_ms:.4}, \
             \"ms_per_step\": {ms_per_step:.4}, \"factor_requests\": {factorizations}, \"numeric_factorizations\": {numeric}, \
             \"fingerprint\": \"{fingerprint:016x}\"}}"
        );
    } else {
        println!(
            "3D elastic frame {stories} stories x {bays}x{bays} bays: {elements} elements, {free_dofs} free DOFs, {steps} steps"
        );
        println!("solve {solve_ms:.1} ms ({ms_per_step:.3} ms/step), setup {setup_ms:.1} ms");
        println!(
            "factor requests {factorizations}, numeric factorizations {numeric}, fingerprint {fingerprint:016x}"
        );
    }
}

/// A synthetic accelerogram (mm/s^2, dt 0.01 s): five sines from 0.7 to 5 Hz under a build-up, strong-motion
/// and decay envelope, scaled to a 0.3 g peak.
fn ground_motion(duration: f64) -> LoadSeries {
    let dt = 0.01;
    let n = (duration / dt).round() as usize + 1;
    let times: Vec<f64> = (0..n).map(|k| k as f64 * dt).collect();
    let raw: Vec<f64> = times
        .iter()
        .map(|&t| {
            let envelope = (t / 0.5).min(1.0) * (-(t - 0.6 * duration).max(0.0) / 2.0).exp();
            let sum: f64 = [(0.7, 0.0), (1.3, 1.1), (2.1, 2.3), (3.4, 0.4), (5.0, 1.7)]
                .iter()
                .map(|&(f, phase)| (std::f64::consts::TAU * f * t + phase).sin() / f.sqrt())
                .sum();
            envelope * sum
        })
        .collect();
    let peak = raw.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let factors = raw.iter().map(|v| v / peak * 0.3 * 9806.65).collect();
    LoadSeries::Path { times, factors }
}
