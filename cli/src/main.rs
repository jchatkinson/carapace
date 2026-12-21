//! `carapace`: run and validate `CarapaceInputV1` models from the command line (JSON in, JSON out).
//!
//! Exit codes: `0` success, `1` the model is invalid or the analysis failed (the JSON report on stdout
//! says why), `2` usage or I/O problem. stdout is always one JSON document; progress lines (`--progress`)
//! go to stderr as JSON lines, so a script can pipe stdout straight into a parser.

use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::atomic::AtomicBool;

use carapace_core::analysis::{set_parallelism, Parallelism};
use carapace_input::building::{expand, BuildingSpec, ExpandOptions, UpAxis};
use carapace_input::input_v1::diagnostics::DiagnosticsSpec;
use carapace_input::input_v1::{decode, run_many, CarapaceInputV1, RunOptions, Session};
use carapace_input::store::{
    self, DirSink, Precision, StoreFile, StoreOptions, StoreReader, StoreWriter,
};
use clap::{Parser, Subcommand};
use serde::Serialize;

#[derive(Parser)]
#[command(
    version,
    about = "Carapace finite-element engine: run and validate JSON models"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum StoreCommand {
    /// The manifest, the sizes and the per-stage sample counts of a results store.
    Info { dir: PathBuf },
}

#[derive(Subcommand)]
enum Command {
    /// Decode a model and report every problem found, without running it.
    Validate {
        /// Model file, or `-` for stdin.
        model: PathBuf,
    },
    /// Decode and run a model to completion; print the results as JSON.
    Run {
        /// Model file, or `-` for stdin.
        model: PathBuf,
        /// Write the report here instead of stdout.
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Steps per slice between progress reports and cancellation checks.
        #[arg(long, default_value_t = 64)]
        step_budget: u32,
        /// Print one JSON line per slice to stderr.
        #[arg(long)]
        progress: bool,
        /// Pretty-print the JSON.
        #[arg(long)]
        pretty: bool,
        /// Threads for the solver and element assembly (`0` = all cores). Results do not depend on it.
        #[arg(long, default_value_t = 1)]
        threads: usize,
        /// Write the results to a results store in this directory (`docs/results-store.md`) instead of a JSON report.
        /// stdout then gets one JSON summary at the end; `cancel` on stdin (a model file, not `-`) stops the run.
        #[arg(long)]
        store: Option<PathBuf>,
        /// Stored value precision: `f32` or `f64`.
        #[arg(long, default_value = "f32")]
        precision: String,
        /// Keep every n-th sample's frame (and each stage's first and last); summaries still see every sample. One n for
        /// every stage, or one per stage separated by commas (`1,1,4,1`).
        #[arg(long, default_value = "1", value_delimiter = ',')]
        record_every: Vec<u32>,
        /// Recorded with the store, for a frontend to match results to its model. Default: the SHA-256 of the model file's
        /// bytes (what PySees records for a model it exports).
        #[arg(long)]
        input_hash: Option<String>,
        /// Convergence diagnostics: `normal` or `high` (overrides the model's `header.diagnostics`).
        #[arg(long)]
        diagnostics: Option<String>,
    },
    /// Inspect a results store.
    Store {
        #[command(subcommand)]
        command: StoreCommand,
    },
    /// Print this build's versions as JSON.
    Version,
    /// Run several independent models concurrently; one result per model, in argument order.
    Batch {
        /// Model files.
        #[arg(required = true)]
        models: Vec<PathBuf>,
        /// Models run at once (`0` = all cores).
        #[arg(long, default_value_t = 0)]
        threads: usize,
        /// Pretty-print the JSON.
        #[arg(long)]
        pretty: bool,
    },
    /// Print the JSON Schema of the model format (`--building`: of the building spec `expand` reads).
    Schema {
        #[arg(long)]
        building: bool,
    },
    /// Expand a stud-wall building spec into an ordinary model and an index map; print `{ "input", "map" }`.
    Expand {
        /// `BuildingSpec` file, or `-` for stdin.
        spec: PathBuf,
        /// Which model axis is vertical (plan x-z maps to model x-y for `z`).
        #[arg(long, value_enum, default_value_t = Up::Y)]
        up: Up,
        /// An analysis sequence (`SequenceSpec` JSON) to put in the model. Its recorders address the map's rows.
        #[arg(long)]
        sequence: Option<PathBuf>,
        /// Print only the model (`input`), ready for `carapace run`.
        #[arg(long)]
        model_only: bool,
        /// Write the JSON here instead of stdout.
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Pretty-print the JSON.
        #[arg(long)]
        pretty: bool,
    },
    /// Triangulate a 2D domain (`{ "pslg": Pslg, "options": MeshOptions }`, see carapace-mesh2d); print
    /// `{ "ok": true, "mesh" }` or `{ "ok": false, "error" }`.
    Mesh {
        /// Request file, or `-` for stdin.
        input: PathBuf,
        /// Write the JSON here instead of stdout.
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Pretty-print the JSON.
        #[arg(long)]
        pretty: bool,
    },
    /// Mesh area objects and divide members (`AreaMeshInput`, see carapace-areamesh); print
    /// `{ "ok": true, "mesh": AreaMeshOutput }` or `{ "ok": false, "errors" }`.
    MeshAreas {
        /// Input file, or `-` for stdin.
        input: PathBuf,
        /// Write the JSON here instead of stdout.
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Pretty-print the JSON.
        #[arg(long)]
        pretty: bool,
    },
    /// Re-mesh shells (`ShellMeshInput`, see carapace-areamesh); print `{ "ok": true, "mesh": ShellMeshOutput }`
    /// or `{ "ok": false, "errors" }`.
    SubdivideShells {
        /// Input file, or `-` for stdin.
        input: PathBuf,
        /// Write the JSON here instead of stdout.
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Pretty-print the JSON.
        #[arg(long)]
        pretty: bool,
    },
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct MeshRequest {
    pslg: carapace_mesh2d::Pslg,
    #[serde(default)]
    options: carapace_mesh2d::MeshOptions,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum Up {
    Y,
    Z,
}

/// `mesh-areas` and `subdivide-shells`: JSON in, `{ "ok": true, "mesh" }` or `{ "ok": false, "errors" }` out.
fn geometry<I: serde::de::DeserializeOwned, O: Serialize, E: std::fmt::Display>(
    input: &PathBuf,
    out: Option<&PathBuf>,
    pretty: bool,
    run: fn(&I) -> Result<O, E>,
) -> std::io::Result<bool> {
    let fail = |diagnostic: Diagnostic| -> std::io::Result<bool> {
        emit(
            &serde_json::json!({ "ok": false, "errors": [diagnostic] }),
            pretty,
            None,
        )?;
        Ok(false)
    };
    let value = match parse_json(&read_source(input)?) {
        Ok(value) => value,
        Err(diagnostic) => return fail(diagnostic),
    };
    let request: I = match serde_path_to_error::deserialize(value) {
        Ok(request) => request,
        Err(e) => return fail(parse_diagnostic(&e)),
    };
    match run(&request) {
        Ok(mesh) => {
            emit(
                &serde_json::json!({ "ok": true, "mesh": mesh }),
                pretty,
                out,
            )?;
            Ok(true)
        }
        Err(error) => fail(Diagnostic {
            stage: "input",
            path: None,
            detail: serde_json::Value::String(error.to_string()),
        }),
    }
}

/// A problem with the input, in the shape agents can act on: where it is and what it is.
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Diagnostic {
    /// `parse` (not valid JSON or does not match the schema), `decode` (a model error) or `input` (`mesh-areas`,
    /// `subdivide-shells`: input it cannot mesh at all, such as an index past the points).
    stage: &'static str,
    /// JSON path of the offending value (`parse` only).
    #[serde(skip_serializing_if = "Option::is_none")]
    path: Option<String>,
    /// The message (`parse`) or the tagged `DecodeError` object (`decode`).
    detail: serde_json::Value,
}

fn read_source(path: &PathBuf) -> std::io::Result<String> {
    if path.as_os_str() == "-" {
        let mut text = String::new();
        std::io::stdin().read_to_string(&mut text)?;
        Ok(text)
    } else {
        std::fs::read_to_string(path)
    }
}

/// Seconds since the first call: the clock convergence diagnostics measure attempts and steps on.
fn clock() -> f64 {
    static START: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();
    START
        .get_or_init(std::time::Instant::now)
        .elapsed()
        .as_secs_f64()
}

fn load(
    path: &PathBuf,
    diagnostics: Option<DiagnosticsSpec>,
) -> Result<Result<Session, Diagnostic>, std::io::Error> {
    let text = read_source(path)?;
    let mut de = serde_json::Deserializer::from_str(&text);
    let mut input: CarapaceInputV1 = match serde_path_to_error::deserialize(&mut de) {
        Ok(input) => input,
        Err(e) => {
            return Ok(Err(Diagnostic {
                stage: "parse",
                path: Some(e.path().to_string()),
                detail: e.inner().to_string().into(),
            }))
        }
    };
    if diagnostics.is_some() {
        input.header.diagnostics = diagnostics;
    }
    Ok(decode(input).map_err(|e| Diagnostic {
        stage: "decode",
        path: None,
        detail: serde_json::to_value(&e).unwrap_or_default(),
    }))
}

fn parse_json(text: &str) -> Result<serde_json::Value, Diagnostic> {
    serde_json::from_str(text).map_err(|e| Diagnostic {
        stage: "parse",
        path: None,
        detail: e.to_string().into(),
    })
}

fn parse_diagnostic(e: &serde_path_to_error::Error<serde_json::Error>) -> Diagnostic {
    Diagnostic {
        stage: "parse",
        path: Some(e.path().to_string()),
        detail: e.inner().to_string().into(),
    }
}

fn emit(value: &impl Serialize, pretty: bool, out: Option<&PathBuf>) -> std::io::Result<()> {
    let text = if pretty {
        serde_json::to_string_pretty(value)
    } else {
        serde_json::to_string(value)
    }
    .map_err(std::io::Error::other)?;
    match out {
        Some(path) => std::fs::write(path, text + "\n"),
        None => writeln!(std::io::stdout(), "{text}"),
    }
}

fn execute(cli: Cli) -> std::io::Result<bool> {
    match cli.command {
        Command::Mesh { input, out, pretty } => {
            let fail = |diagnostic: Diagnostic| -> std::io::Result<bool> {
                emit(
                    &serde_json::json!({ "ok": false, "errors": [diagnostic] }),
                    pretty,
                    None,
                )?;
                Ok(false)
            };
            let value = match parse_json(&read_source(&input)?) {
                Ok(value) => value,
                Err(diagnostic) => return fail(diagnostic),
            };
            let request: MeshRequest = match serde_path_to_error::deserialize(value) {
                Ok(request) => request,
                Err(e) => return fail(parse_diagnostic(&e)),
            };
            match carapace_mesh2d::triangulate(&request.pslg, &request.options) {
                Ok(mesh) => {
                    emit(
                        &serde_json::json!({ "ok": true, "mesh": mesh }),
                        pretty,
                        out.as_ref(),
                    )?;
                    Ok(true)
                }
                Err(error) => {
                    let report = serde_json::json!({ "ok": false, "error": error, "message": error.to_string() });
                    emit(&report, pretty, out.as_ref())?;
                    Ok(false)
                }
            }
        }
        Command::MeshAreas { input, out, pretty } => {
            geometry(&input, out.as_ref(), pretty, carapace_areamesh::mesh_areas)
        }
        Command::SubdivideShells { input, out, pretty } => geometry(
            &input,
            out.as_ref(),
            pretty,
            carapace_areamesh::subdivide_shells,
        ),
        Command::Schema { building } => {
            if building {
                emit(&schemars::schema_for!(BuildingSpec), true, None)?;
            } else {
                emit(&schemars::schema_for!(CarapaceInputV1), true, None)?;
            }
            Ok(true)
        }
        Command::Expand {
            spec,
            up,
            sequence,
            model_only,
            out,
            pretty,
        } => {
            let fail = |diagnostic: Diagnostic| -> std::io::Result<bool> {
                emit(
                    &serde_json::json!({ "valid": false, "errors": [diagnostic] }),
                    pretty,
                    None,
                )?;
                Ok(false)
            };
            let parse = |path: &PathBuf| -> std::io::Result<Result<serde_json::Value, Diagnostic>> {
                Ok(parse_json(&read_source(path)?))
            };
            let spec: BuildingSpec = match parse(&spec)? {
                Ok(value) => match serde_path_to_error::deserialize(value) {
                    Ok(spec) => spec,
                    Err(e) => return fail(parse_diagnostic(&e)),
                },
                Err(diagnostic) => return fail(diagnostic),
            };
            let options = ExpandOptions {
                up: match up {
                    Up::Y => UpAxis::Y,
                    Up::Z => UpAxis::Z,
                },
            };
            let mut expansion = match expand(&spec, &options) {
                Ok(expansion) => expansion,
                Err(e) => {
                    return fail(Diagnostic {
                        stage: "expand",
                        path: None,
                        detail: e.to_string().into(),
                    })
                }
            };
            if let Some(path) = sequence {
                match parse(&path)? {
                    Ok(value) => match serde_path_to_error::deserialize(value) {
                        Ok(sequence) => expansion.input.sequence = sequence,
                        Err(e) => return fail(parse_diagnostic(&e)),
                    },
                    Err(diagnostic) => return fail(diagnostic),
                }
            }
            if model_only {
                emit(&expansion.input, pretty, out.as_ref())?;
            } else {
                emit(&expansion, pretty, out.as_ref())?;
            }
            Ok(true)
        }
        Command::Validate { model } => match load(&model, None)? {
            Ok(session) => {
                let ndm = if matches!(session, Session::D2(_)) {
                    2
                } else {
                    3
                };
                emit(
                    &serde_json::json!({ "valid": true, "ndm": ndm, "warnings": session.model_output().warnings }),
                    false,
                    None,
                )?;
                Ok(true)
            }
            Err(diagnostic) => {
                emit(
                    &serde_json::json!({ "valid": false, "errors": [diagnostic] }),
                    false,
                    None,
                )?;
                Ok(false)
            }
        },
        Command::Batch {
            models,
            threads,
            pretty,
        } => {
            let mut results = vec![serde_json::Value::Null; models.len()];
            let mut inputs = Vec::new();
            let mut slots = Vec::new();
            for (at, path) in models.iter().enumerate() {
                let text = read_source(path)?;
                let mut de = serde_json::Deserializer::from_str(&text);
                match serde_path_to_error::deserialize::<_, CarapaceInputV1>(&mut de) {
                    Ok(input) => {
                        inputs.push(input);
                        slots.push(at);
                    }
                    Err(e) => {
                        results[at] = serde_json::json!({ "valid": false, "errors": [Diagnostic {
                            stage: "parse", path: Some(e.path().to_string()), detail: e.inner().to_string().into(),
                        }] })
                    }
                }
            }
            let options = RunOptions::default();
            for (at, outcome) in slots.into_iter().zip(run_many(inputs, threads, &options)) {
                results[at] = match outcome {
                    Ok(report) => serde_json::json!({ "valid": true, "report": report }),
                    Err(e) => serde_json::json!({ "valid": false, "errors": [Diagnostic {
                        stage: "decode", path: None, detail: serde_json::to_value(&e).unwrap_or_default(),
                    }] }),
                };
            }
            for (result, path) in results.iter_mut().zip(&models) {
                result["path"] = path.display().to_string().into();
            }
            let ok = results
                .iter()
                .all(|r| r["valid"] == true && r["report"]["completed"] == true);
            emit(&serde_json::json!({ "results": results }), pretty, None)?;
            Ok(ok)
        }
        Command::Version => {
            emit(
                &serde_json::json!({
                    "engineVersion": env!("CARGO_PKG_VERSION"),
                    "storeVersion": store::STORE_VERSION,
                    "release": option_env!("CARAPACE_RELEASE"),
                    "commit": option_env!("CARAPACE_COMMIT"),
                    "dirty": option_env!("CARAPACE_DIRTY") == Some("true"),
                    "features": ["parallel", "store"],
                }),
                false,
                None,
            )?;
            Ok(true)
        }
        Command::Store {
            command: StoreCommand::Info { dir },
        } => {
            let reader = match StoreReader::open_dir(&dir) {
                Ok(reader) => reader,
                Err(e) => return Err(std::io::Error::other(e)),
            };
            let steps = reader.steps().map_err(std::io::Error::other)?;
            let m = &reader.manifest;
            let bytes: u64 = StoreFile::ALL
                .iter()
                .map(|f| dir.join(f.name()).metadata().map_or(0, |m| m.len()))
                .sum();
            emit(
                &serde_json::json!({
                    "status": m.status, "precision": m.precision, "columns": m.columns, "channels": m.channels.len(),
                    "stages": m.stages, "engineSamples": steps.len(), "recordedSamples": reader.recorded_samples(),
                    "frameChunks": reader.frames.len(), "tiles": reader.tiles.len(), "bytes": bytes, "error": m.error,
                }),
                true,
                None,
            )?;
            Ok(true)
        }
        Command::Run {
            model,
            out,
            step_budget,
            progress,
            pretty,
            threads,
            store,
            precision,
            record_every,
            input_hash,
            diagnostics,
        } => {
            let diagnostics = match diagnostics.as_deref() {
                None => None,
                Some("normal") => Some(DiagnosticsSpec::Normal),
                Some("high") => Some(DiagnosticsSpec::High),
                Some(other) => {
                    return Err(std::io::Error::other(format!(
                        "--diagnostics {other}: normal or high"
                    )))
                }
            };
            if threads != 1 {
                set_parallelism(Parallelism::Threads(threads));
            }
            if let Some(dir) = store {
                let precision = match precision.as_str() {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    other => {
                        return Err(std::io::Error::other(format!(
                            "--precision {other}: f32 or f64"
                        )))
                    }
                };
                return run_store(
                    &model,
                    &dir,
                    step_budget,
                    progress,
                    precision,
                    record_every,
                    input_hash,
                    diagnostics,
                );
            }
            let mut session = match load(&model, diagnostics)? {
                Ok(session) => session,
                Err(diagnostic) => {
                    emit(
                        &serde_json::json!({ "valid": false, "errors": [diagnostic] }),
                        pretty,
                        None,
                    )?;
                    return Ok(false);
                }
            };
            session.set_diagnostics_clock(clock);
            let cancel = AtomicBool::new(false);
            let options = RunOptions {
                step_budget,
                cancel: Some(&cancel),
            };
            let report = session.run(&options, |outcome| {
                if progress {
                    eprintln!(
                        "{}",
                        serde_json::json!({
                            "stepsTaken": outcome.steps_taken,
                            "loadFactor": outcome.load_factor,
                            "done": outcome.done,
                        })
                    );
                }
            });
            let ok = report.completed;
            emit(
                &serde_json::json!({ "valid": true, "report": report }),
                pretty,
                out.as_ref(),
            )?;
            Ok(ok)
        }
    }
}

/// `run --store`: steps the session, writing every outcome to a results store, checkpointing every two seconds so a reader
/// can follow the run. Prints one JSON summary on stdout; `--progress` writes a JSON line per slice to stderr.
#[allow(clippy::too_many_arguments)]
fn run_store(
    model: &PathBuf,
    dir: &PathBuf,
    step_budget: u32,
    progress: bool,
    precision: Precision,
    record_every: Vec<u32>,
    input_hash: Option<String>,
    diagnostics: Option<DiagnosticsSpec>,
) -> std::io::Result<bool> {
    let text = read_source(model)?;
    let input_hash = input_hash.unwrap_or_else(|| store::sha256_hex(text.as_bytes()));
    let mut input: CarapaceInputV1 = match serde_json::from_str(&text) {
        Ok(input) => input,
        Err(e) => {
            emit(
                &serde_json::json!({ "valid": false, "errors": [Diagnostic { stage: "parse", path: None, detail: e.to_string().into() }] }),
                false,
                None,
            )?;
            return Ok(false);
        }
    };
    if diagnostics.is_some() {
        input.header.diagnostics = diagnostics;
    }
    let header = input.header.clone();
    let stages = store::stages_of(&input);
    let options = StoreOptions {
        precision,
        record_every: match record_every.as_slice() {
            [n] => vec![*n; stages.len()],
            list => list.to_vec(),
        },
        input_hash,
        ..StoreOptions::default()
    };
    let mut session = match decode(input) {
        Ok(session) => session,
        Err(e) => {
            let detail = serde_json::to_value(&e).unwrap_or_default();
            emit(
                &serde_json::json!({ "valid": false, "errors": [Diagnostic { stage: "decode", path: None, detail }] }),
                false,
                None,
            )?;
            return Ok(false);
        }
    };
    let sink = DirSink::create(dir).map_err(std::io::Error::other)?;
    let mut tracker = store::ProgressTracker::new(stages.clone());
    let mut last_progress: Option<std::time::Instant> = None;
    session.set_diagnostics_clock(clock);
    let mut writer = StoreWriter::new(sink, &header, session.store_channels(), stages, options)
        .map_err(std::io::Error::other)?;
    writer
        .describe_session(session.diagnostics().name(), session.model_output())
        .map_err(std::io::Error::other)?;
    let cancel = std::sync::Arc::new(AtomicBool::new(false));
    if model.as_os_str() != "-" {
        let cancel = cancel.clone();
        std::thread::spawn(move || {
            let mut line = String::new();
            while std::io::stdin().read_line(&mut line).is_ok_and(|n| n > 0) {
                if line.trim() == "cancel" {
                    cancel.store(true, std::sync::atomic::Ordering::Relaxed);
                    return;
                }
                line.clear();
            }
        });
    }
    let started = std::time::Instant::now();
    let mut last_checkpoint = started;
    let mut steps = 0u64;
    let (status, error) = loop {
        if cancel.load(std::sync::atomic::Ordering::Relaxed) {
            break ("cancelled", None);
        }
        let stage_id = session.current_stage_id().map(str::to_owned);
        let outcome = session.advance(step_budget.max(1));
        steps += u64::from(outcome.steps_taken);
        let elapsed = started.elapsed().as_secs_f64();
        tracker.observe(&outcome, stage_id.as_deref());
        writer
            .push(&outcome, elapsed)
            .map_err(std::io::Error::other)?;
        if outcome.stage_complete || last_checkpoint.elapsed().as_secs_f64() > 2.0 {
            writer.checkpoint().map_err(std::io::Error::other)?;
            last_checkpoint = std::time::Instant::now();
        }
        // A progress record at most every 250 ms, and at each stage end and at the end.
        let due = last_progress.is_none_or(|t| t.elapsed().as_millis() >= 250);
        if progress && (due || outcome.stage_complete || outcome.done || outcome.error.is_some()) {
            let mut record = serde_json::to_value(tracker.record(elapsed)).unwrap_or_default();
            record["recordedSamples"] = writer.manifest().recorded_samples.into();
            record["storeBytes"] = writer.bytes_written().into();
            eprintln!("{record}");
            last_progress = Some(std::time::Instant::now());
        }
        if let Some(error) = &outcome.error {
            break (
                "failed",
                Some(serde_json::to_value(error).unwrap_or_default()),
            );
        }
        if outcome.done {
            break ("complete", None);
        }
    };
    let modal = serde_json::to_vec(&session.modal_results()).map_err(std::io::Error::other)?;
    writer.set_modal(&modal).map_err(std::io::Error::other)?;
    writer
        .finish(status, error.clone())
        .map_err(std::io::Error::other)?;
    let m = writer.manifest();
    emit(
        &serde_json::json!({
            "valid": true, "status": status, "error": error, "store": dir, "steps": steps,
            "engineSamples": m.engine_samples, "recordedSamples": m.recorded_samples,
            "elapsed": started.elapsed().as_secs_f64(), "warnings": session.model_output().warnings,
        }),
        false,
        None,
    )?;
    Ok(status == "complete")
}

fn main() -> ExitCode {
    match execute(Cli::parse()) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("carapace: {e}");
            ExitCode::from(2)
        }
    }
}
