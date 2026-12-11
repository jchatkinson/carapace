//! Reinforced-concrete fiber frame under a cyclic roof-displacement history.
//!
//! Every column and beam is a 2D `DispBeamColumn` whose section is the usual OpenSees-style RC layout:
//! a confined core patch, two cover patches (`Concrete02`) and three rebar layers (`Steel02`). Unlike
//! `benchmark_frame --model fiber` (two `Steel01` fibers per section), the material update dominates,
//! so this is the case for measuring the fiber-section kernels.
//!
//! `--materials 01` uses `Concrete01` and `Steel01` instead. `--3d` builds a 3D frame of `DispBeamColumn3`
//! (`--bays` in both plan directions) whose sections split each concrete layer into 4 strips across the
//! width and each bar layer into 2 bars, pushed diagonally so every section bends about both axes.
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
//!   --materials <02|01>      Concrete02/Steel02 (default) or Concrete01/Steel01
//!   --3d                     3D frame
//!   --transient              2D frame under a synthetic ground motion instead (Newmark, Newton)
//!   --duration <f64>         Ground-motion duration in s for --transient (default 10, dt 0.01)
//!   --beta-k <f64>           Current-tangent Rayleigh beta for --transient (default 0; alphaM is 0.3)
//!   --beta-k-comm <f64>      Committed-tangent Rayleigh beta (OpenSees betaKcomm) for --transient (default 0)
//!   --arclength              2D pushover under arc-length control to --drifts' last value instead
//!   --json                   Machine-readable output
//!   --threads <usize>        Solver and assembly threads (`--features parallel` builds only)
//!   --line-search <bisection|regula-falsi>  Newton line search for the static cyclic and --transient runs
//!                            (OpenSees' defaults: tol 0.8, maxIter 10, maxEta 10). Built with
//!                            `--features perf-counters`, also prints form_system calls by purpose.

use std::collections::HashMap;
use std::env;
use std::time::Instant;

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ArcLength, ArcScales, ConstraintHandler, ConvergenceTest,
    DisplacementTarget, GroundMotion, Integrator, LineSearch, RayleighDamping, TangentStrategy,
    TransientAnalysis,
};
use carapace_core::model::{
    BeamIntegration, DispBeamColumn, DispBeamColumn3, Domain, Domain3, Element, Element3, Fiber,
    Fiber3, LoadSeries, Material, Node, Node3,
};

struct Config {
    stories: usize,
    bays: usize,
    core_layers: usize,
    points: usize,
    steps: usize,
    drifts: Vec<f64>,
    materials01: bool,
    three_d: bool,
    transient: bool,
    duration: f64,
    arclength: bool,
    json: bool,
    beta_k: f64,
    beta_k_comm: f64,
    line_search: Option<LineSearch>,
}

fn parse_args() -> Config {
    let mut c = Config {
        stories: 5,
        bays: 3,
        core_layers: 24,
        points: 5,
        steps: 10,
        drifts: vec![0.25, 0.5, 1.0, 2.0],
        materials01: false,
        three_d: false,
        transient: false,
        duration: 10.0,
        arclength: false,
        json: false,
        beta_k: 0.0,
        beta_k_comm: 0.0,
        line_search: None,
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
            "--materials" => c.materials01 = value() == "01",
            "--beta-k-comm" => c.beta_k_comm = value().parse().expect("beta-k-comm"),
            "--beta-k" => c.beta_k = value().parse().expect("beta-k"),
            "--duration" => c.duration = value().parse().expect("duration"),
            "--line-search" => c.line_search = Some(parse_line_search(&value())),
            "--threads" => {
                carapace_core::analysis::set_parallelism(
                    carapace_core::analysis::Parallelism::Threads(
                        value().parse().expect("threads"),
                    ),
                );
            }
            "--json" | "--3d" | "--transient" | "--arclength" => {
                c.json |= args[i] == "--json";
                c.three_d |= args[i] == "--3d";
                c.transient |= args[i] == "--transient";
                c.arclength |= args[i] == "--arclength";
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
    materials01: bool,
) -> Vec<Fiber> {
    let core = || match materials01 {
        true => Material::concrete01(42.0, 0.0025, 30.0, 0.02),
        false => Material::concrete02(42.0, 0.0025, 30.0, 0.02, 0.1, 3.0, 1500.0),
    };
    let unconfined = || match materials01 {
        true => Material::concrete01(35.0, 0.002, 7.0, 0.006),
        false => Material::concrete02(35.0, 0.002, 7.0, 0.006, 0.1, 3.0, 1500.0),
    };
    let steel = || match materials01 {
        true => Material::steel01(420.0, 200000.0, 0.01, 0.0, 1.0, 0.0, 1.0),
        false => Material::steel02(420.0, 200000.0, 0.01, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0),
    };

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

/// The 3D version of a 2D section: each concrete layer split into 4 strips across `width`, each bar layer
/// into 2 bars at `±(width / 2 - cover)`, in the 2D section's order.
fn section_3d(fibers: &[Fiber], width: f64, cover: f64) -> Vec<Fiber3> {
    let mut out = Vec::new();
    for f in fibers {
        let concrete = !matches!(
            f.material,
            Material::Steel01 { .. } | Material::Steel02 { .. }
        );
        if concrete {
            for k in 0..4 {
                let z = -width / 2.0 + (k as f64 + 0.5) * width / 4.0;
                out.push(Fiber3::new(f.y, z, f.area / 4.0, f.material.clone()));
            }
        } else {
            for z in [width / 2.0 - cover, -(width / 2.0 - cover)] {
                out.push(Fiber3::new(f.y, z, f.area / 2.0, f.material.clone()));
            }
        }
    }
    out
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
        c.materials01,
    );
    let beam = rc_section(
        400.0,
        600.0,
        40.0,
        c.core_layers,
        [bar(4.0, 22.0), bar(2.0, 16.0), bar(3.0, 22.0)],
        c.materials01,
    );
    if c.three_d {
        let (col, beam) = (
            section_3d(&col, 500.0, 40.0),
            section_3d(&beam, 400.0, 40.0),
        );
        return run_3d(&c, col, beam);
    }
    let fibers_per_section = col.len();

    let setup_start = Instant::now();
    let mut domain = Domain::new();
    let mut nodes = HashMap::new();
    for s in 0..=c.stories {
        for b in 0..=c.bays {
            let mut node = Node::new([b as f64 * l_bay, s as f64 * h_story]);
            if s == 0 {
                node = node.fix(0).fix(1).fix(2);
            } else if c.transient {
                node = node.with_mass(0, 50.0).with_mass(1, 50.0); // tonnes (N, mm, s)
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
        if c.transient {
            // Gravity from the floor masses, applied statically before the ground motion.
            for b in 0..=c.bays {
                domain.load_node(nodes[&(s, b)], 1, -50.0 * 9806.65);
            }
        } else {
            domain.load_node(nodes[&(s, 0)], 0, 1000.0 * s as f64);
        }
    }
    let roof = nodes[&(c.stories, 0)];
    let height = c.stories as f64 * h_story;
    if c.transient {
        return run_transient(&c, domain, roof, elements, fibers_per_section, setup_start);
    }
    if c.arclength {
        let target = c.drifts.last().expect("drifts") / 100.0 * height;
        return run_arclength(
            &c,
            domain,
            roof,
            target,
            elements,
            fibers_per_section,
            setup_start,
        );
    }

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
            line_search: c.line_search,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-6,
            max_iter: 50,
        })
        .build(domain);
    let setup_ms = setup_start.elapsed().as_secs_f64() * 1000.0;

    let mut load_factors = Vec::new();
    let mut iterations = 0;
    carapace_core::perf::reset();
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
    report_perf(solve_ms, iterations);

    report(
        &c,
        elements,
        fibers_per_section,
        iterations,
        setup_ms,
        solve_ms,
        &load_factors,
    );
}

/// The 3D frame: `stories` stories of `bays x bays` bays, z vertical, pushed along the plan diagonal by
/// controlling the x displacement of one roof corner.
fn run_3d(c: &Config, col: Vec<Fiber3>, beam: Vec<Fiber3>) {
    let (h_story, l_bay) = (3500.0_f64, 6000.0_f64);
    let (g, j) = (12000.0, 0.14 * 500.0_f64.powi(4));
    let fibers_per_section = col.len();
    let setup_start = Instant::now();
    let mut domain = Domain3::new();
    let mut nodes = HashMap::new();
    for s in 0..=c.stories {
        for a in 0..=c.bays {
            for b in 0..=c.bays {
                let mut node = Node3::new([a as f64 * l_bay, b as f64 * l_bay, s as f64 * h_story]);
                if s == 0 {
                    node = (0..6).fold(node, |n, d| n.fix(d));
                }
                nodes.insert((s, a, b), domain.add_node(node));
            }
        }
    }
    let integration = BeamIntegration::Legendre { points: c.points };
    let mut elements = 0;
    let mut add = |domain: &mut Domain3, i, k, vec_xz, fibers: &Vec<Fiber3>| {
        domain.add_element(Element3::DispBeamColumn3(DispBeamColumn3::new(
            nodes[&i],
            nodes[&k],
            g,
            j,
            vec_xz,
            fibers.clone(),
            integration,
        )));
        elements += 1;
    };
    for s in 0..c.stories {
        for a in 0..=c.bays {
            for b in 0..=c.bays {
                add(&mut domain, (s, a, b), (s + 1, a, b), [1.0, 0.0, 0.0], &col);
            }
        }
    }
    for s in 1..=c.stories {
        for a in 0..=c.bays {
            for b in 0..=c.bays {
                if a < c.bays {
                    add(
                        &mut domain,
                        (s, a, b),
                        (s, a + 1, b),
                        [0.0, 0.0, 1.0],
                        &beam,
                    );
                }
                if b < c.bays {
                    add(
                        &mut domain,
                        (s, a, b),
                        (s, a, b + 1),
                        [0.0, 0.0, 1.0],
                        &beam,
                    );
                }
            }
        }
    }
    for s in 1..=c.stories {
        domain.load_node(nodes[&(s, 0, 0)], 0, 1000.0 * s as f64);
        domain.load_node(nodes[&(s, 0, 0)], 1, 700.0 * s as f64);
    }
    let roof = nodes[&(c.stories, 0, 0)];
    let height = c.stories as f64 * h_story;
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
            line_search: c.line_search,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-6,
            max_iter: 50,
        })
        .build(domain);
    let setup_ms = setup_start.elapsed().as_secs_f64() * 1000.0;
    let mut load_factors = Vec::new();
    let mut iterations = 0;
    carapace_core::perf::reset();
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
    report_perf(solve_ms, iterations);
    report(
        c,
        elements,
        fibers_per_section,
        iterations,
        setup_ms,
        solve_ms,
        &load_factors,
    );
}

fn report(
    c: &Config,
    elements: usize,
    fibers_per_section: usize,
    iterations: usize,
    setup_ms: f64,
    solve_ms: f64,
    load_factors: &[f64],
) {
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

/// A synthetic accelerogram (mm/s^2, dt 0.01 s): five sines from 0.7 to 5 Hz under a build-up, strong-motion
/// and decay envelope, scaled to a 0.4 g peak.
fn ground_motion(duration: f64) -> LoadSeries {
    let dt = 0.01;
    let n = (duration / dt).round() as usize + 1;
    let times: Vec<f64> = (0..n).map(|k| k as f64 * dt).collect();
    let raw: Vec<f64> = times
        .iter()
        .map(|&t| {
            let envelope = (t / 2.0).min(1.0) * (-(t - 0.6 * duration).max(0.0) / 2.0).exp();
            let sum: f64 = [(0.7, 0.0), (1.3, 1.1), (2.1, 2.3), (3.4, 0.4), (5.0, 1.7)]
                .iter()
                .map(|&(f, phase)| (std::f64::consts::TAU * f * t + phase).sin() / f.sqrt())
                .sum();
            envelope * sum
        })
        .collect();
    let peak = raw.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let factors = raw.iter().map(|v| v / peak * 0.4 * 9806.65).collect();
    LoadSeries::Path { times, factors }
}

/// `--transient`: gravity applied statically and held, then Newmark (average acceleration) with Newton
/// iterations and mass-proportional damping (with stiffness-proportional damping on the current tangent,
/// Newton stalls once the concrete cracks); the fingerprint covers the roof displacement after every step.
fn run_transient(
    c: &Config,
    domain: Domain,
    roof: carapace_core::model::NodeId,
    elements: usize,
    fibers_per_section: usize,
    setup_start: Instant,
) {
    let dt = 0.01;
    let mut gravity = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 0.1 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-8,
            max_iter: 50,
        })
        .build(domain);
    for _ in 0..10 {
        gravity.step().expect("gravity step failed to converge");
    }
    let mut domain = gravity.into_domain();
    domain.hold_pattern_constant(domain.default_pattern(), 1.0);
    let mut analysis = TransientAnalysis::new(
        domain,
        RayleighDamping::new(0.3, c.beta_k).with_committed_stiffness(c.beta_k_comm),
        dt,
    )
    .expect("transient analysis")
    .with_algorithm(
        Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: c.line_search,
        },
        ConvergenceTest::NormDispIncr {
            tol: 1e-6,
            max_iter: 50,
        },
    )
    .with_ground_motion(GroundMotion::new(0, ground_motion(c.duration)));
    let setup_ms = setup_start.elapsed().as_secs_f64() * 1000.0;
    let steps = (c.duration / dt).round() as usize;
    let (mut history, mut iterations) = (Vec::with_capacity(steps), 0);
    carapace_core::perf::reset();
    let solve_start = Instant::now();
    for _ in 0..steps {
        let result = match analysis.step() {
            Ok(r) => r,
            Err(e) => {
                let roof_now = analysis.domain().node(roof).displacement[0];
                let step = history.len() + 1;
                println!("FAILED at step {step} ({e:?}), roof {roof_now:.3} mm, iterations so far {iterations}");
                std::process::exit(1);
            }
        };
        iterations += result.iterations;
        history.push(analysis.domain().node(roof).displacement[0]);
    }
    let solve_ms = solve_start.elapsed().as_secs_f64() * 1000.0;
    report_perf(solve_ms, iterations);
    report(
        c,
        elements,
        fibers_per_section,
        iterations,
        setup_ms,
        solve_ms,
        &history,
    );
}

/// `--arclength`: the lateral load pattern under adaptive arc-length control until the roof reaches
/// `target`, landing on it exactly; the fingerprint covers every accepted load factor.
fn run_arclength(
    c: &Config,
    domain: Domain,
    roof: carapace_core::model::NodeId,
    target: f64,
    elements: usize,
    fibers_per_section: usize,
    setup_start: Instant,
) {
    let mut arc = ArcLength::adaptive(1.0, 0.01, 2.0, ArcScales::Auto { load: 5.0 });
    arc.stop.displacement = Some(DisplacementTarget {
        node: roof,
        dof: 0,
        value: target,
        exact: true,
    });
    arc.stop.max_steps = Some(2000);
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::ArcLength(arc))
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::Combined {
            force_tol: 1e-2,
            moment_tol: 10.0,
            relative_tol: 1e-9,
            displacement_tol: None,
            max_iter: 30,
        })
        .build(domain);
    let setup_ms = setup_start.elapsed().as_secs_f64() * 1000.0;
    let (mut load_factors, mut iterations) = (Vec::new(), 0);
    let solve_start = Instant::now();
    loop {
        match analysis.step() {
            Ok(result) => {
                iterations += result.iterations;
                load_factors.push(result.load_factor);
                if result.arc.as_ref().is_some_and(|info| info.stop.is_some()) {
                    break;
                }
            }
            Err(e) => panic!("arc-length step failed: {e:?}"),
        }
    }
    let solve_ms = solve_start.elapsed().as_secs_f64() * 1000.0;
    report(
        c,
        elements,
        fibers_per_section,
        iterations,
        setup_ms,
        solve_ms,
        &load_factors,
    );
}

/// `--line-search`: OpenSees' (and PySees') defaults, `tol 0.8`, `maxIter 10`, `maxEta 10`.
fn parse_line_search(kind: &str) -> LineSearch {
    let (tol, max_iter, max_eta) = (0.8, 10, 10.0);
    match kind {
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
    }
}

/// With `--features perf-counters`: `form_system` calls by purpose, their time and scatter time, and the
/// scatter time of tangents formed and then thrown away unfactored, as a share of the solve.
fn report_perf(solve_ms: f64, iterations: usize) {
    if !cfg!(feature = "perf-counters") {
        return;
    }
    let c = carapace_core::perf::snapshot();
    let ms = |ns: u64| ns as f64 / 1e6;
    let [i, t, f] = c.calls;
    println!(
        "perf: form_system calls: iteration {i}, line-search trial {t}, line-search final {f}; {iterations} Newton \
         iterations, {} line searches, {:.2} trials per iteration",
        c.line_searches,
        t as f64 / iterations.max(1) as f64
    );
    println!(
        "perf: form_system ms (iteration / trial / final): {:.1} / {:.1} / {:.1}; of which scatter {:.1} / {:.1} / {:.1}",
        ms(c.form_ns[0]),
        ms(c.form_ns[1]),
        ms(c.form_ns[2]),
        ms(c.scatter_ns[0]),
        ms(c.scatter_ns[1]),
        ms(c.scatter_ns[2])
    );
    println!(
        "perf: discarded tangents {}, their scatter {:.2} ms = {:.2}% of the {solve_ms:.1} ms solve",
        c.discarded_tangents,
        ms(c.discarded_scatter_ns),
        100.0 * ms(c.discarded_scatter_ns) / solve_ms
    );
}
