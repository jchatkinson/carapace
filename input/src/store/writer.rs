//! The store writer: packs each `advance()` outcome into row chunks, column tiles, per-stage summaries and step records,
//! and hands the bytes to a [`StoreSink`]. No I/O, clock or threads of its own.

use std::collections::HashMap;
use std::fs::{self, File, OpenOptions};
use std::io::{Seek, SeekFrom, Write};
use std::path::PathBuf;

use super::{
    crc32, pack_recovery_detail, AlgorithmCostEntry, Manifest, Precision, StageConvergence,
    StoreChannel, StoreFile, StoreStage, SummaryEntry, INDEX_RECORD, MAX_TILE_SAMPLES,
    STEP_CARRIED, STEP_CUTBACK, STEP_INITIAL, STEP_RECORDED, STEP_VERDICT_SHIFT, STORE_VERSION,
    TILE_COLUMNS,
};
use crate::input_v1::StepOutcome;

/// Where a store's bytes go. `write` puts bytes at an offset of a file (extending it); `replace` sets a file's whole content
/// (the manifest and modal results); `flush` makes what was written durable.
pub trait StoreSink {
    fn write(&mut self, file: StoreFile, at: u64, bytes: &[u8]) -> Result<(), String>;
    fn replace(&mut self, file: StoreFile, bytes: &[u8]) -> Result<(), String>;
    fn flush(&mut self) -> Result<(), String>;
}

/// A store in memory (tests, and anything that wants the bytes).
#[derive(Debug, Default, Clone)]
pub struct MemorySink {
    pub files: HashMap<StoreFile, Vec<u8>>,
}

impl StoreSink for MemorySink {
    fn write(&mut self, file: StoreFile, at: u64, bytes: &[u8]) -> Result<(), String> {
        let data = self.files.entry(file).or_default();
        let at = at as usize;
        if data.len() < at + bytes.len() {
            data.resize(at + bytes.len(), 0);
        }
        data[at..at + bytes.len()].copy_from_slice(bytes);
        Ok(())
    }
    fn replace(&mut self, file: StoreFile, bytes: &[u8]) -> Result<(), String> {
        self.files.insert(file, bytes.to_vec());
        Ok(())
    }
    fn flush(&mut self) -> Result<(), String> {
        Ok(())
    }
}

/// A store in a directory. `replace` writes a temporary file and renames it, so a reader never sees half a manifest.
pub struct DirSink {
    dir: PathBuf,
    files: HashMap<StoreFile, File>,
}

impl DirSink {
    /// Creates `dir` (and its parents) and truncates any store files already in it.
    pub fn create(dir: impl Into<PathBuf>) -> Result<Self, String> {
        let dir = dir.into();
        fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        for file in StoreFile::ALL {
            let _ = fs::remove_file(dir.join(file.name()));
        }
        Ok(DirSink {
            dir,
            files: HashMap::new(),
        })
    }

    fn file(&mut self, file: StoreFile) -> Result<&mut File, String> {
        if !self.files.contains_key(&file) {
            let path = self.dir.join(file.name());
            let handle = OpenOptions::new()
                .create(true)
                .truncate(false)
                .read(true)
                .write(true)
                .open(&path)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            self.files.insert(file, handle);
        }
        Ok(self.files.get_mut(&file).unwrap())
    }
}

impl StoreSink for DirSink {
    fn write(&mut self, file: StoreFile, at: u64, bytes: &[u8]) -> Result<(), String> {
        let handle = self.file(file)?;
        handle
            .seek(SeekFrom::Start(at))
            .map_err(|e| e.to_string())?;
        handle.write_all(bytes).map_err(|e| e.to_string())
    }
    fn replace(&mut self, file: StoreFile, bytes: &[u8]) -> Result<(), String> {
        let path = self.dir.join(file.name());
        let tmp = self.dir.join(format!("{}.tmp", file.name()));
        fs::write(&tmp, bytes).map_err(|e| format!("{}: {e}", tmp.display()))?;
        fs::rename(&tmp, &path).map_err(|e| format!("{}: {e}", path.display()))
    }
    fn flush(&mut self) -> Result<(), String> {
        for handle in self.files.values_mut() {
            handle.flush().map_err(|e| e.to_string())?;
            handle.sync_data().map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

/// How a store is laid out. `buffer_bytes` bounds the tile buffer (samples per tile follow from it and the column count);
/// `chunk_bytes` is the target size of a row chunk.
#[derive(Debug, Clone)]
pub struct StoreOptions {
    pub precision: Precision,
    pub buffer_bytes: usize,
    pub chunk_bytes: usize,
    /// Per stage, keep every n-th sample's frame (missing or 0 = every sample).
    pub record_every: Vec<u32>,
    pub input_hash: String,
}

impl Default for StoreOptions {
    fn default() -> Self {
        StoreOptions {
            precision: Precision::F32,
            buffer_bytes: 64 << 20,
            chunk_bytes: 8 << 20,
            record_every: Vec::new(),
            input_hash: String::new(),
        }
    }
}

/// One stage's running summary over every sample it produced.
struct Summary {
    initial: Vec<f64>,
    last: Vec<f64>,
    min: Vec<f64>,
    max: Vec<f64>,
    argmin: Vec<f64>,
    argmax: Vec<f64>,
    samples: u32,
    first_sample: u32,
}

impl Summary {
    fn new(c: usize, first_sample: u32) -> Self {
        Summary {
            initial: vec![f64::NAN; c],
            last: vec![f64::NAN; c],
            min: vec![f64::INFINITY; c],
            max: vec![f64::NEG_INFINITY; c],
            argmin: vec![f64::NAN; c],
            argmax: vec![f64::NAN; c],
            samples: 0,
            first_sample,
        }
    }

    fn add(&mut self, row: &[f64], sample: u32) {
        if self.samples == 0 {
            self.initial.copy_from_slice(row);
        }
        self.last.copy_from_slice(row);
        let s = f64::from(sample);
        for (c, &v) in row.iter().enumerate() {
            if v < self.min[c] {
                self.min[c] = v;
                self.argmin[c] = s;
            }
            if v > self.max[c] {
                self.max[c] = v;
                self.argmax[c] = s;
            }
        }
        self.samples += 1;
    }

    fn bytes(&self, stage: u32, complete: bool, out: &mut Vec<u8>) {
        out.clear();
        for v in [stage, u32::from(complete), self.samples, self.first_sample] {
            out.extend_from_slice(&v.to_le_bytes());
        }
        let finite = |v: f64| if v.is_finite() { v } else { f64::NAN };
        for array in [&self.initial, &self.last] {
            array
                .iter()
                .for_each(|v| out.extend_from_slice(&v.to_le_bytes()));
        }
        for array in [&self.min, &self.max] {
            array
                .iter()
                .for_each(|v| out.extend_from_slice(&finite(*v).to_le_bytes()));
        }
        for array in [&self.argmin, &self.argmax] {
            array
                .iter()
                .for_each(|v| out.extend_from_slice(&v.to_le_bytes()));
        }
    }
}

/// A sample not kept as a frame (recording interval), held in case it turns out to be its stage's last.
struct Pending {
    row: Vec<f64>,
    stage: u32,
    step_record: u64,
    /// Its step record's flags, rewritten with `STEP_RECORDED` once it is kept.
    flags: u32,
}

/// Writes a run's results store. Feed it every `advance()` outcome with [`StoreWriter::push`]; call
/// [`StoreWriter::checkpoint`] every few seconds (so a live reader sees recent samples and the running summary) and
/// [`StoreWriter::finish`] at the end. Errors are sticky: after one, every call returns it.
pub struct StoreWriter<S: StoreSink> {
    sink: S,
    manifest: Manifest,
    record_every: Vec<u32>,
    c: usize,
    value_bytes: usize,
    chunk_samples: usize,
    tile_samples: usize,
    buffer: Vec<f64>,
    buffer_stage: Vec<u32>,
    rows: usize,
    chunk_start: usize,
    tile_first: u32,
    frames_at: u64,
    frames_idx_at: u64,
    tiles_at: u64,
    tiles_idx_at: u64,
    steps: Vec<u8>,
    steps_flushed: u64,
    stage: Option<u32>,
    stage_samples: u32,
    summary: Summary,
    pending: Option<Pending>,
    row: Vec<f64>,
    bytes: Vec<u8>,
    channel_of: Vec<Option<(usize, usize)>>,
    error: Option<String>,
    /// Bytes written to `attempts.jsonl` and `events.jsonl`.
    attempts_at: u64,
    events_at: u64,
    line: Vec<u8>,
}

impl<S: StoreSink> StoreWriter<S> {
    /// Starts a store for a run with these recorder channels (`Session::store_channels`) and stages
    /// (`store::stages_of`). Writes the manifest at once.
    pub fn new(
        sink: S,
        header: &crate::input_v1::Header,
        channels: Vec<StoreChannel>,
        mut stages: Vec<StoreStage>,
        options: StoreOptions,
    ) -> Result<Self, String> {
        let c: usize = channels.iter().map(|ch| ch.width as usize).sum();
        let value_bytes = options.precision.bytes();
        let tile_samples = (options.buffer_bytes / (c.max(1) * 8)).clamp(1, MAX_TILE_SAMPLES);
        let chunk_samples = (options.chunk_bytes / (c.max(1) * value_bytes)).clamp(1, tile_samples);
        for stage in &mut stages {
            stage.record_every = options
                .record_every
                .get(stage.index as usize)
                .copied()
                .filter(|n| *n > 0)
                .unwrap_or(1);
        }
        let recorders = channels
            .iter()
            .map(|ch| ch.recorder as usize + 1)
            .max()
            .unwrap_or(0);
        let mut channel_of = vec![None; recorders];
        for ch in &channels {
            channel_of[ch.recorder as usize] = Some((ch.column as usize, ch.width as usize));
        }
        let manifest = Manifest {
            format: "carapace-results".into(),
            store_version: STORE_VERSION,
            schema_version: header.schema_version,
            engine_version: header.engine_version.clone(),
            ndm: header.ndm,
            input_hash: options.input_hash.clone(),
            precision: options.precision,
            codec: "none".into(),
            columns: c as u32,
            chunk_samples: chunk_samples as u32,
            tile_samples: tile_samples as u32,
            tile_columns: TILE_COLUMNS as u32,
            channels,
            stages,
            summaries: Vec::new(),
            engine_samples: 0,
            recorded_samples: 0,
            status: "running".into(),
            error: None,
            modal: false,
            diagnostics: None,
            convergence: Vec::new(),
            install_state: Vec::new(),
            warnings: Vec::new(),
        };
        let mut writer = StoreWriter {
            sink,
            record_every: manifest.stages.iter().map(|s| s.record_every).collect(),
            manifest,
            c,
            value_bytes,
            chunk_samples,
            tile_samples,
            buffer: vec![0.0; tile_samples * c],
            buffer_stage: vec![0; tile_samples],
            rows: 0,
            chunk_start: 0,
            tile_first: 0,
            frames_at: 0,
            frames_idx_at: 0,
            tiles_at: 0,
            tiles_idx_at: 0,
            steps: Vec::new(),
            steps_flushed: 0,
            stage: None,
            stage_samples: 0,
            summary: Summary::new(c, 0),
            pending: None,
            row: vec![f64::NAN; c],
            bytes: Vec::new(),
            channel_of,
            error: None,
            attempts_at: 0,
            events_at: 0,
            line: Vec::new(),
        };
        writer.write_manifest()?;
        Ok(writer)
    }

    pub fn manifest(&self) -> &Manifest {
        &self.manifest
    }

    /// Records the run's diagnostics level, the nodes staged stages install and the pre-flight warnings
    /// (`Session::diagnostics`, `ModelOutput`), and rewrites the manifest.
    pub fn describe_session(
        &mut self,
        diagnostics: &str,
        output: &crate::input_v1::ModelOutput,
    ) -> Result<(), String> {
        self.check()?;
        self.manifest.diagnostics = Some(diagnostics.into());
        self.manifest.install_state = output.install_state.clone();
        self.manifest.warnings = output.warnings.clone();
        let result = self.write_manifest();
        self.sticky(result)
    }

    pub fn sink(&self) -> &S {
        &self.sink
    }

    pub fn into_sink(self) -> S {
        self.sink
    }

    /// Bytes written to the data files so far.
    pub fn bytes_written(&self) -> u64 {
        self.frames_at + self.tiles_at + self.steps_flushed + self.steps.len() as u64
    }

    fn check(&self) -> Result<(), String> {
        self.error.clone().map_or(Ok(()), Err)
    }

    fn sticky<T>(&mut self, result: Result<T, String>) -> Result<T, String> {
        if let Err(e) = &result {
            self.error.get_or_insert_with(|| e.clone());
        }
        result
    }

    /// Adds one `advance()` call's samples. `elapsed` is the run's wall time so far in seconds (for `steps.dat`).
    pub fn push(&mut self, outcome: &StepOutcome, elapsed: f64) -> Result<(), String> {
        self.check()?;
        let result = self.push_inner(outcome, elapsed);
        self.sticky(result)
    }

    fn push_inner(&mut self, outcome: &StepOutcome, elapsed: f64) -> Result<(), String> {
        self.push_convergence(outcome)?;
        let scalars = &outcome.recorder_samples;
        let bulks = &outcome.bulk_batches;
        let count = match bulks.first() {
            Some(b) => b.progress.len(),
            None if !scalars.recorder_index.is_empty() => {
                (scalars.offsets[1] - scalars.offsets[0]) as usize
            }
            None => 0,
        };
        if count > 0 {
            let stage = bulks.first().map_or(scalars.stage_index, |b| b.stage_index) as u32;
            if self.stage != Some(stage) {
                self.end_stage()?;
                self.stage = Some(stage);
                self.stage_samples = 0;
                self.summary = Summary::new(self.c, self.manifest.engine_samples);
                self.manifest.summaries.push(SummaryEntry {
                    stage,
                    block: self.manifest.summaries.len() as u32,
                    complete: false,
                });
            }
            let times: &[f64] = match bulks.first() {
                Some(b) => &b.progress,
                None => &scalars.progress[..count],
            };
            for b in bulks {
                if b.progress.len() != count || b.stage_index as u32 != stage {
                    return Err(format!(
                        "bulk recorder {} returned {} samples, others {count}",
                        b.recorder_index,
                        b.progress.len()
                    ));
                }
            }
            for k in 0..scalars.recorder_index.len() {
                if (scalars.offsets[k + 1] - scalars.offsets[k]) as usize != count {
                    return Err(format!(
                        "recorder {} returned a different sample count",
                        scalars.recorder_index[k]
                    ));
                }
            }
            let diagnostics = &outcome.step_diagnostics;
            let first_step = count.saturating_sub(diagnostics.len());
            // With step seconds (a clock), each step's elapsed time is the push's less the steps after it.
            let mut later = vec![0.0; diagnostics.len() + 1];
            for i in (0..diagnostics.len()).rev() {
                later[i] = later[i + 1] + diagnostics[i].seconds;
            }
            let every = self
                .record_every
                .get(stage as usize)
                .copied()
                .unwrap_or(1)
                .max(1);
            for f in 0..count {
                self.row.fill(f64::NAN);
                for k in 0..scalars.recorder_index.len() {
                    if let Some(Some((column, _))) =
                        self.channel_of.get(scalars.recorder_index[k] as usize)
                    {
                        self.row[*column] = scalars.values[scalars.offsets[k] as usize + f];
                    }
                }
                for b in bulks {
                    if let Some(Some((column, width))) = self.channel_of.get(b.recorder_index) {
                        self.row[*column..column + width]
                            .copy_from_slice(&b.values[f * width..(f + 1) * width]);
                    }
                }
                let sample = self.manifest.engine_samples;
                self.summary.add(&self.row, sample);
                let keep = self.stage_samples.is_multiple_of(every);
                let diagnostic = (f >= first_step).then(|| diagnostics[f - first_step]);
                let mut flags = if keep { STEP_RECORDED } else { 0 };
                if diagnostic.is_some_and(|d| d.cutback.is_some() || d.recovery.is_some()) {
                    flags |= STEP_CUTBACK;
                }
                let recovery = diagnostic.and_then(|d| d.recovery);
                if let Some(r) = recovery {
                    flags |= r.verdict.map_or(0, |v| v.code()) << STEP_VERDICT_SHIFT;
                    if r.carried {
                        flags |= STEP_CARRIED;
                    }
                }
                let detail = recovery.map_or(0, |r| {
                    pack_recovery_detail(r.deepest_halving, r.end_halving, r.converged_rung)
                });
                let step_elapsed = match diagnostic {
                    Some(_) if later[0] > 0.0 => elapsed - later[f - first_step + 1],
                    _ => elapsed,
                };
                if diagnostic.is_none() && self.stage_samples == 0 && !diagnostics.is_empty() {
                    flags |= STEP_INITIAL;
                }
                let recorded = if keep {
                    self.manifest.recorded_samples as i32
                } else {
                    -1
                };
                let record_at = self.steps_flushed + self.steps.len() as u64;
                let d =
                    diagnostic.map_or((0, 0, 0), |d| (d.iterations, d.factorizations, d.retries()));
                self.push_step(stage, flags, times[f], recorded, d, detail, step_elapsed);
                if keep {
                    self.pending = None;
                    let row = std::mem::take(&mut self.row);
                    let result = self.record(&row, stage);
                    self.row = row;
                    result?;
                } else {
                    let pending = self.pending.get_or_insert_with(|| Pending {
                        row: Vec::new(),
                        stage,
                        step_record: 0,
                        flags: 0,
                    });
                    pending.row.clear();
                    pending.row.extend_from_slice(&self.row);
                    pending.stage = stage;
                    pending.step_record = record_at;
                    pending.flags = flags;
                }
                self.manifest.engine_samples += 1;
                self.stage_samples += 1;
            }
        }
        if outcome.stage_complete || outcome.done {
            self.end_stage()?;
        }
        Ok(())
    }

    /// Appends the outcome's failed attempts and events to their logs and adds every attempt to its stage's totals.
    fn push_convergence(&mut self, outcome: &StepOutcome) -> Result<(), String> {
        if outcome.attempts.is_empty()
            && outcome.events.is_empty()
            && outcome.step_diagnostics.is_empty()
        {
            return Ok(());
        }
        // The stage the `advance` call ran in (a call never runs past a stage's end).
        let stage = outcome.recorder_samples.stage_index as u32;
        if outcome.attempts.is_empty() && outcome.events.is_empty() {
            // Steps without attempts (static) carry no convergence totals.
            if outcome
                .step_diagnostics
                .iter()
                .all(|d| d.recovery.is_none())
            {
                return Ok(());
            }
        }
        let entry = match self
            .manifest
            .convergence
            .iter()
            .position(|c| c.stage == stage)
        {
            Some(i) => i,
            None => {
                self.manifest.convergence.push(StageConvergence {
                    stage,
                    ..Default::default()
                });
                self.manifest.convergence.len() - 1
            }
        };
        let totals = &mut self.manifest.convergence[entry];
        for d in &outcome.step_diagnostics {
            if let Some(r) = d.recovery {
                totals.recovered_steps += 1;
                totals.failed_attempts += r.failed_attempts;
                totals.deepest_halving = totals.deepest_halving.max(r.deepest_halving);
                if let Some(v) = r.verdict {
                    totals.verdicts[v.code() as usize - 1] += 1;
                }
            }
        }
        for a in &outcome.attempts {
            let cost = match totals
                .algorithms
                .iter()
                .position(|c| c.algorithm == a.algorithm)
            {
                Some(i) => &mut totals.algorithms[i],
                None => {
                    totals.algorithms.push(AlgorithmCostEntry {
                        algorithm: a.algorithm.clone(),
                        ..Default::default()
                    });
                    totals.algorithms.last_mut().unwrap()
                }
            };
            cost.attempts += 1;
            if a.converged {
                cost.converged += 1;
                cost.seconds_converged += a.seconds;
            } else {
                cost.seconds_failed += a.seconds;
            }
        }
        #[derive(serde::Serialize)]
        struct Line<'a, T: serde::Serialize> {
            stage: u32,
            #[serde(flatten)]
            item: &'a T,
        }
        let mut line = std::mem::take(&mut self.line);
        line.clear();
        for a in outcome.attempts.iter().filter(|a| !a.converged) {
            serde_json::to_writer(&mut line, &Line { stage, item: a })
                .map_err(|e| e.to_string())?;
            line.push(b'\n');
        }
        if !line.is_empty() {
            self.sink
                .write(StoreFile::Attempts, self.attempts_at, &line)?;
            self.attempts_at += line.len() as u64;
        }
        line.clear();
        for e in &outcome.events {
            serde_json::to_writer(&mut line, &Line { stage, item: e })
                .map_err(|e| e.to_string())?;
            line.push(b'\n');
        }
        if !line.is_empty() {
            self.sink.write(StoreFile::Events, self.events_at, &line)?;
            self.events_at += line.len() as u64;
        }
        self.line = line;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn push_step(
        &mut self,
        stage: u32,
        flags: u32,
        time: f64,
        recorded: i32,
        d: (u32, u32, u32),
        detail: u16,
        elapsed: f64,
    ) {
        let s = &mut self.steps;
        s.extend_from_slice(&stage.to_le_bytes());
        s.extend_from_slice(&flags.to_le_bytes());
        s.extend_from_slice(&time.to_le_bytes());
        s.extend_from_slice(&recorded.to_le_bytes());
        s.extend_from_slice(&(d.0.min(u16::MAX as u32) as u16).to_le_bytes());
        s.extend_from_slice(&(d.1.min(u16::MAX as u32) as u16).to_le_bytes());
        s.extend_from_slice(&(d.2.min(u16::MAX as u32) as u16).to_le_bytes());
        s.extend_from_slice(&detail.to_le_bytes());
        s.extend_from_slice(&(elapsed as f32).to_le_bytes());
    }

    /// Keeps a row as the next recorded sample.
    fn record(&mut self, row: &[f64], stage: u32) -> Result<(), String> {
        let c = self.c;
        self.buffer[self.rows * c..(self.rows + 1) * c].copy_from_slice(row);
        self.buffer_stage[self.rows] = stage;
        self.rows += 1;
        self.manifest.recorded_samples += 1;
        if self.rows - self.chunk_start == self.chunk_samples {
            self.write_chunk()?;
        }
        if self.rows == self.tile_samples {
            self.write_tiles()?;
        }
        Ok(())
    }

    fn encode(&mut self, values: impl Iterator<Item = f64>) {
        self.bytes.clear();
        match self.value_bytes {
            4 => values.for_each(|v| self.bytes.extend_from_slice(&(v as f32).to_le_bytes())),
            _ => values.for_each(|v| self.bytes.extend_from_slice(&v.to_le_bytes())),
        }
    }

    fn write_chunk(&mut self) -> Result<(), String> {
        if self.rows == self.chunk_start {
            return Ok(());
        }
        let (c, from, to) = (self.c, self.chunk_start, self.rows);
        let values = std::mem::take(&mut self.buffer);
        self.encode(values[from * c..to * c].iter().copied());
        self.buffer = values;
        let crc = crc32(&self.bytes);
        let length = self.bytes.len() as u64;
        self.sink
            .write(StoreFile::Frames, self.frames_at, &self.bytes)?;
        let mut record = Vec::with_capacity(INDEX_RECORD);
        for v in [
            self.tile_first + from as u32,
            (to - from) as u32,
            self.buffer_stage[from],
            crc,
        ] {
            record.extend_from_slice(&v.to_le_bytes());
        }
        record.extend_from_slice(&self.frames_at.to_le_bytes());
        record.extend_from_slice(&length.to_le_bytes());
        self.sink
            .write(StoreFile::FramesIdx, self.frames_idx_at, &record)?;
        self.frames_at += length;
        self.frames_idx_at += INDEX_RECORD as u64;
        self.chunk_start = to;
        Ok(())
    }

    fn write_tiles(&mut self) -> Result<(), String> {
        self.write_chunk()?;
        if self.rows == 0 {
            return Ok(());
        }
        let (c, rows) = (self.c, self.rows);
        let values = std::mem::take(&mut self.buffer);
        let mut result = Ok(());
        for g0 in (0..c).step_by(TILE_COLUMNS) {
            let gc = TILE_COLUMNS.min(c - g0);
            self.encode(
                (0..gc)
                    .flat_map(|k| (0..rows).map(move |r| (r, k)))
                    .map(|(r, k)| values[r * c + g0 + k]),
            );
            let crc = crc32(&self.bytes);
            let length = self.bytes.len() as u32;
            let mut record = Vec::with_capacity(INDEX_RECORD);
            for v in [g0 as u32, gc as u32, self.tile_first, rows as u32] {
                record.extend_from_slice(&v.to_le_bytes());
            }
            record.extend_from_slice(&self.tiles_at.to_le_bytes());
            record.extend_from_slice(&length.to_le_bytes());
            record.extend_from_slice(&crc.to_le_bytes());
            result = self
                .sink
                .write(StoreFile::Tiles, self.tiles_at, &self.bytes)
                .and_then(|_| {
                    self.sink
                        .write(StoreFile::TilesIdx, self.tiles_idx_at, &record)
                });
            if result.is_err() {
                break;
            }
            self.tiles_at += u64::from(length);
            self.tiles_idx_at += INDEX_RECORD as u64;
        }
        self.buffer = values;
        result?;
        self.tile_first += rows as u32;
        self.rows = 0;
        self.chunk_start = 0;
        Ok(())
    }

    fn write_steps(&mut self) -> Result<(), String> {
        if self.steps.is_empty() {
            return Ok(());
        }
        self.sink
            .write(StoreFile::Steps, self.steps_flushed, &self.steps)?;
        self.steps_flushed += self.steps.len() as u64;
        self.steps.clear();
        Ok(())
    }

    /// Patches the `recorded` field of the step record at `at` (an absolute offset in `steps.dat`), whose flags were
    /// `flags`.
    fn patch_step(&mut self, at: u64, recorded: i32, flags_before: u32) -> Result<(), String> {
        let field = at + 16;
        if field >= self.steps_flushed {
            let i = (field - self.steps_flushed) as usize;
            self.steps[i..i + 4].copy_from_slice(&recorded.to_le_bytes());
            let flags = (field - 12 - self.steps_flushed) as usize;
            let f = u32::from_le_bytes(self.steps[flags..flags + 4].try_into().unwrap())
                | STEP_RECORDED;
            self.steps[flags..flags + 4].copy_from_slice(&f.to_le_bytes());
            Ok(())
        } else {
            self.sink
                .write(StoreFile::Steps, field, &recorded.to_le_bytes())?;
            self.sink.write(
                StoreFile::Steps,
                at + 4,
                &(flags_before | STEP_RECORDED).to_le_bytes(),
            )
        }
    }

    fn write_summary(&mut self, complete: bool) -> Result<(), String> {
        let Some(stage) = self.stage else {
            return Ok(());
        };
        let entry = self.manifest.summaries.last_mut().unwrap();
        entry.complete = complete;
        let at = entry.block as u64 * self.manifest.summary_block_bytes() as u64;
        let mut bytes = std::mem::take(&mut self.bytes);
        self.summary.bytes(stage, complete, &mut bytes);
        let result = self.sink.write(StoreFile::Summary, at, &bytes);
        self.bytes = bytes;
        result
    }

    /// Closes the current stage: keeps its held last sample, writes its tiles and final summary.
    fn end_stage(&mut self) -> Result<(), String> {
        if self.stage.is_none() {
            return Ok(());
        }
        if let Some(pending) = self.pending.take() {
            let recorded = self.manifest.recorded_samples as i32;
            self.patch_step(pending.step_record, recorded, pending.flags)?;
            self.record(&pending.row, pending.stage)?;
        }
        self.write_tiles()?;
        self.write_steps()?;
        self.write_summary(true)?;
        self.stage = None;
        self.write_manifest()
    }

    fn write_manifest(&mut self) -> Result<(), String> {
        let json = serde_json::to_vec_pretty(&self.manifest).map_err(|e| e.to_string())?;
        self.sink.replace(StoreFile::Manifest, &json)
    }

    /// Makes recent samples, the step table and the current stage's running summary visible to a reader.
    pub fn checkpoint(&mut self) -> Result<(), String> {
        self.check()?;
        let result = (|| {
            self.write_chunk()?;
            self.write_steps()?;
            self.write_summary(false)?;
            self.write_manifest()
        })();
        self.sticky(result)
    }

    /// Writes the modal results (`Session::modal_results`, serialized as JSON).
    pub fn set_modal(&mut self, json: &[u8]) -> Result<(), String> {
        self.check()?;
        let result = self.sink.replace(StoreFile::Modal, json);
        if result.is_ok() {
            self.manifest.modal = true;
        }
        self.sticky(result)
    }

    /// Ends the run: closes the current stage, records `status` (`complete`, `failed`, `cancelled`) and an error, flushes.
    pub fn finish(&mut self, status: &str, error: Option<serde_json::Value>) -> Result<(), String> {
        self.check()?;
        let result = (|| {
            self.end_stage()?;
            self.write_steps()?;
            self.manifest.status = status.into();
            self.manifest.error = error;
            self.write_manifest()?;
            self.sink.flush()
        })();
        self.sticky(result)
    }
}
