//! Recorder overhead through the wire-format `Session`: an elastic frame under a ground motion, run with
//! no recorders, with PySees-style per-scalar recorders, or with the equivalent `bulk` recorders, and
//! advanced either one step per call (`advance(1)`, as a worker checking for cancellation does) or in one
//! call.
//!
//! Usage:
//!   cargo run --release -p carapace-input --example benchmark_recorders -- [OPTIONS]
//!
//! Options:
//!   --ndm <2|3>              Frame dimension (default 3; `--bays` in both plan directions in 3D)
//!   --stories <usize>        Stories (default 10)
//!   --bays <usize>           Bays (default 3)
//!   --steps <u32>            Transient steps (default 200, dt 0.01)
//!   --recorders <none|scalar|bulk>
//!                            `none`: one roof displacement. `scalar`: one recorder per node and DOF for
//!                            displacement, velocity, acceleration and reaction, plus one per element end-force
//!                            component. `bulk`: the same quantities as five `bulk` recorders. (default scalar)
//!   --reactions <supports|all>  Nodes the scalar/bulk reaction recorders cover (default all)
//!   --static                 A static pushover (lateral nodal loads plus uniform beam loads, Newton) instead
//!   --budget <u32>           Steps per `advance` call (default 1)
//!   --dump-input <path>      Write the decoded input as JSON (for the wasm harness) and exit
//!   --input <path>           Run this `CarapaceInputV1` JSON instead of the generated frame (e.g. from
//!                            comparison/wall60.py). Steps of a stage with id `gravity` are taken one per call
//!                            and timed apart; `run_ms` is the rest
//!   --json                   Machine-readable output

use std::env;
use std::time::Instant;

use carapace_input::input_v1::{decode, CarapaceInputV1};
use serde_json::{json, Value};

struct Config {
    ndm: u8,
    stories: usize,
    bays: usize,
    steps: u32,
    recorders: String,
    all_reactions: bool,
    budget: u32,
    static_stage: bool,
    dump: Option<String>,
    input: Option<String>,
    json: bool,
}

fn parse_args() -> Config {
    let mut c = Config {
        ndm: 3,
        stories: 10,
        bays: 3,
        steps: 200,
        recorders: "scalar".into(),
        all_reactions: true,
        budget: 1,
        static_stage: false,
        dump: None,
        input: None,
        json: false,
    };
    let args: Vec<String> = env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        let value = || args.get(i + 1).expect("missing value").clone();
        match args[i].as_str() {
            "--json" | "--static" => {
                c.json |= args[i] == "--json";
                c.static_stage |= args[i] == "--static";
                i += 1;
                continue;
            }
            "--ndm" => c.ndm = value().parse().expect("ndm"),
            "--stories" => c.stories = value().parse().expect("stories"),
            "--bays" => c.bays = value().parse().expect("bays"),
            "--steps" => c.steps = value().parse().expect("steps"),
            "--recorders" => c.recorders = value(),
            "--reactions" => c.all_reactions = value() == "all",
            "--budget" => c.budget = value().parse().expect("budget"),
            "--dump-input" => c.dump = Some(value()),
            "--input" => c.input = Some(value()),
            other => panic!("unknown option {other}"),
        }
        i += 2;
    }
    c
}

/// Builds the frame. Returns the input and its node and element counts.
fn build(c: &Config) -> (Value, usize, usize) {
    let three = c.ndm == 3;
    let ndf: u8 = if three { 6 } else { 3 };
    let (nx, ny) = (c.bays + 1, if three { c.bays + 1 } else { 1 });
    let idx = |s: usize, i: usize, j: usize| (s * ny + j) * nx + i;
    let (mut coords, mut fixed, mut mass_nodes, mut mass) = (vec![], vec![], vec![], vec![]);
    for s in 0..=c.stories {
        for j in 0..ny {
            for i in 0..nx {
                let (x, y, z) = (i as f64 * 6000.0, s as f64 * 3000.0, j as f64 * 6000.0);
                if three {
                    coords.extend([x, y, z]);
                } else {
                    coords.extend([x, y]);
                }
                fixed.push(if s == 0 { (1u32 << ndf) - 1 } else { 0 });
                if s > 0 {
                    mass_nodes.push(idx(s, i, j));
                    let mut m = vec![0.0; ndf as usize];
                    m[0] = 2.0;
                    m[1] = 2.0;
                    if three {
                        m[2] = 2.0;
                    }
                    mass.extend(m);
                }
            }
        }
    }
    let mut members = vec![];
    for s in 0..c.stories {
        for j in 0..ny {
            for i in 0..nx {
                members.push((idx(s, i, j), idx(s + 1, i, j), true));
            }
        }
    }
    for s in 1..=c.stories {
        for j in 0..ny {
            for i in 0..nx {
                if i + 1 < nx {
                    members.push((idx(s, i, j), idx(s, i + 1, j), false));
                }
                if three && j + 1 < ny {
                    members.push((idx(s, i, j), idx(s, i, j + 1), false));
                }
            }
        }
    }
    let n = members.len();
    let col = |m: &(usize, usize, bool), a: f64, b: f64| if m.2 { a } else { b };
    let node_i: Vec<_> = members.iter().map(|m| m.0).collect();
    let node_j: Vec<_> = members.iter().map(|m| m.1).collect();
    let area: Vec<_> = members.iter().map(|m| col(m, 8000.0, 6000.0)).collect();
    let inertia: Vec<_> = members.iter().map(|m| col(m, 2e8, 3e8)).collect();
    let (kind, table) = if three {
        let transform: Vec<_> = members
            .iter()
            .map(|m| {
                let v = if m.2 {
                    [1.0, 0.0, 0.0]
                } else {
                    [0.0, 1.0, 0.0]
                };
                json!({ "kind": "linear3", "vecXz": v })
            })
            .collect();
        (
            "elasticBeamColumn3d",
            json!({ "elasticBeamColumns3d": {
                "nodeI": node_i, "nodeJ": node_j, "e": vec![200000.0; n], "g": vec![80000.0; n],
                "a": area, "j": vec![1e8; n], "iy": inertia, "iz": inertia,
                "transform": transform, "density": vec![0.0; n],
            }}),
        )
    } else {
        (
            "elasticBeamColumn2d",
            json!({ "elasticBeamColumns2d": {
                "nodeI": node_i, "nodeJ": node_j, "e": vec![200000.0; n], "a": area, "iz": inertia,
                "transform": vec!["linear"; n], "density": vec![0.0; n],
            }}),
        )
    };
    let nodes = coords.len() / c.ndm as usize;
    let supports: Vec<usize> = (0..nx * ny).collect();
    let reaction_nodes: Vec<usize> = if c.all_reactions {
        (0..nodes).collect()
    } else {
        supports.clone()
    };
    let force_width = 2 * ndf;
    let mut recorders = vec![];
    match c.recorders.as_str() {
        "none" => recorders
            .push(json!({ "response": "nodeDisp", "node": idx(c.stories, 0, 0), "dof": 0 })),
        "scalar" => {
            for response in ["nodeDisp", "nodeVel", "nodeAccel"] {
                for node in 0..nodes {
                    for dof in 0..ndf {
                        recorders.push(json!({ "response": response, "node": node, "dof": dof }));
                    }
                }
            }
            for &node in &reaction_nodes {
                for dof in 0..ndf {
                    recorders.push(json!({ "response": "reaction", "node": node, "dof": dof }));
                }
            }
            for e in 0..n {
                for component in 0..force_width {
                    recorders.push(json!({ "response": "elementForce", "elementKind": kind,
                        "elementIndex": e, "component": component }));
                }
            }
        }
        "bulk" => {
            for quantity in ["displacement", "velocity", "acceleration"] {
                recorders
                    .push(json!({ "response": "bulk", "table": "nodes", "quantity": quantity }));
            }
            let mut reaction =
                json!({ "response": "bulk", "table": "nodes", "quantity": "reaction" });
            if !c.all_reactions {
                reaction["rows"] = json!(supports);
            }
            recorders.push(reaction);
            recorders.push(
                json!({ "response": "bulk", "table": "elements", "elementKind": kind,
                "quantity": "endForce" }),
            );
        }
        other => panic!("unknown recorder set {other}"),
    }
    let motion: Vec<f64> = (0..=1000)
        .map(|k| {
            let t = k as f64 * 0.01;
            0.4 * 9810.0 * (2.0 * std::f64::consts::PI * 1.5 * t).sin() * (-0.2 * t).exp()
        })
        .collect();
    let times: Vec<f64> = (0..=1000).map(|k| k as f64 * 0.01).collect();
    let stage = if c.static_stage {
        json!({
            "kind": "static", "id": "push", "steps": c.steps,
            "integrator": { "kind": "loadControl", "increment": 1.0 / c.steps as f64 },
            "algorithm": { "kind": "newton", "tangent": "current" },
            "convergence": { "kind": "normDispIncr", "tol": 1e-8, "maxIter": 20 },
            "holdPatternsAfter": [],
        })
    } else {
        json!({
            "kind": "transient", "id": "quake", "steps": c.steps, "dt": 0.01,
            "damping": { "alphaM": 0.3, "betaK": 0.0 },
            "groundMotions": [{ "direction": 0, "scaleFactor": 1.0,
                "series": { "kind": "path", "times": times, "factors": motion } }],
            "algorithm": { "kind": "linear" },
        })
    };
    let mut input = json!({
        "header": { "schemaVersion": 1, "ndm": c.ndm, "engineVersion": "bench" },
        "nodes": { "coords": coords, "fixed": fixed, "massNodeIndex": mass_nodes, "mass": mass },
        "sequence": { "recorders": recorders, "stages": [stage] },
    });
    if c.static_stage {
        // Lateral loads at every story node and a gravity load on every beam, so the free nodes' reactions
        // subtract both nodal and element loads.
        let story_nodes: Vec<usize> = (nx * ny..nodes).collect();
        let beams: Vec<usize> = (0..n).filter(|&e| !members[e].2).collect();
        input["loadPatterns"] =
            json!({ "series": [{ "kind": "linear", "slope": 1.0 }], "scaleFactor": [1.0] });
        input["nodalLoads"] = json!({
            "pattern": vec![0; story_nodes.len()], "node": story_nodes, "dof": vec![0; story_nodes.len()],
            "value": vec![5000.0; story_nodes.len()], "stage": vec![0; story_nodes.len()],
        });
        input["elementLoads"] = json!({
            "pattern": vec![0; beams.len()], "elementKind": vec![kind; beams.len()],
            "elementIndex": beams, "stage": vec![0; beams.len()],
            "load": vec![json!({ "kind": "uniform", "wx": 0.0, "wy": -10.0 }); beams.len()],
        });
    }
    for (k, v) in table.as_object().unwrap() {
        input[k] = v.clone();
    }
    (input, nodes, n)
}

fn main() {
    let c = parse_args();
    let (value, nodes, elements) = match &c.input {
        Some(path) => {
            let v: Value =
                serde_json::from_str(&std::fs::read_to_string(path).expect("read input"))
                    .expect("input JSON");
            let nodes = v["nodes"]["fixed"].as_array().map_or(0, |a| a.len());
            (v, nodes, 0)
        }
        None => build(&c),
    };
    if let Some(path) = &c.dump {
        std::fs::write(path, serde_json::to_string(&value).unwrap()).expect("write input");
        return;
    }
    let recorder_count = value["sequence"]["recorders"].as_array().unwrap().len();
    let setup = Instant::now();
    let input: CarapaceInputV1 = serde_json::from_value(value).expect("valid input");
    let mut session = decode(input).expect("decodes");
    let setup_ms = setup.elapsed().as_secs_f64() * 1e3;
    let (mut calls, mut steps, mut values) = (0u64, 0u32, 0u64);
    // Order-sensitive FNV-1a over every recorded value's bits, to check that two builds record the same results.
    let mut fingerprint = 0xcbf29ce484222325_u64;
    let mut hash = |v: f64| fingerprint = (fingerprint ^ v.to_bits()).wrapping_mul(0x100000001b3);
    let mut gravity_ms = 0.0;
    // The last sample of the last scalar recorder, to compare final states across engines.
    let mut last: Option<f64> = None;
    let (mut iters, mut facts) = (0u64, 0u64);
    let mut solve = Instant::now();
    loop {
        let gravity = session.current_stage_id() == Some("gravity");
        let outcome = session.advance(if gravity { 1 } else { c.budget });
        if gravity && session.current_stage_id() != Some("gravity") {
            gravity_ms = solve.elapsed().as_secs_f64() * 1e3;
            solve = Instant::now();
        }
        calls += 1;
        steps += outcome.steps_taken;
        for st in &outcome.step_diagnostics {
            iters += st.iterations as u64;
            facts += st.factorizations as u64;
        }
        if let Some(error) = outcome.error {
            panic!("analysis failed: {error:?}");
        }
        for batch in &outcome.recorder_samples.batches() {
            values += batch.samples.len() as u64;
            if let Some(&(_, v)) = batch.samples.last() {
                last = last.or(Some(v)).map(|_| v);
            }
            for &(t, v) in &batch.samples {
                hash(t);
                hash(v);
            }
        }
        for batch in &outcome.bulk_batches {
            values += batch.values.len() as u64;
            batch
                .progress
                .iter()
                .chain(&batch.values)
                .for_each(|&v| hash(v));
        }
        if outcome.done {
            break;
        }
    }
    let run_ms = solve.elapsed().as_secs_f64() * 1e3;
    if c.json {
        println!(
            "{{\"ndm\": {}, \"nodes\": {nodes}, \"elements\": {elements}, \"recorders\": \"{}\", \
             \"recorder_count\": {recorder_count}, \"budget\": {}, \"steps\": {steps}, \"calls\": {calls}, \
             \"values\": {values}, \"setup_ms\": {setup_ms:.3}, \"gravity_ms\": {gravity_ms:.3}, \"run_ms\": {run_ms:.3}, \"fingerprint\": \"{fingerprint:016x}\", \"last\": {}, \"iterations\": {iters}, \"factorizations\": {facts}}}",
            c.ndm, c.recorders, c.budget, last.map_or("null".into(), |v| format!("{v:e}"))
        );
    } else {
        println!(
            "{}D frame {}x{}: {nodes} nodes, {elements} elements; recorders {} ({recorder_count}), budget {}",
            c.ndm, c.stories, c.bays, c.recorders, c.budget
        );
        println!(
            "{steps} steps in {calls} calls, {values} values ({:.1} MB as f64): run {run_ms:.1} ms \
             ({:.3} ms/step), setup {setup_ms:.1} ms, fingerprint {fingerprint:016x}",
            values as f64 * 8.0 / 1e6,
            run_ms / steps as f64
        );
    }
}
