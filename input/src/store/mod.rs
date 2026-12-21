//! The results store (`docs/results-store.md`): what a run writes for a frontend to read back by step, by column and by
//! stage summary. One format for every host: native runs write a directory ([`DirSink`]), the wasm boundary writes through a
//! JS sink (OPFS in PySees), tests write to memory ([`MemorySink`]).
//!
//! The writer ([`StoreWriter`]) is fed each `Session::advance` outcome and does no I/O itself: it hands byte ranges to a
//! [`StoreSink`]. The reader ([`StoreReader`]) reads any [`StoreSource`].

mod crc;
mod progress;
mod reader;
mod sha256;
mod writer;

pub use crc::crc32;
pub use progress::{IterationStats, ProgressRecord, ProgressTracker};
pub use reader::{FrameChunk, StageSummary, StepRecord, StoreReader, StoreSource, Tile};
pub use sha256::sha256_hex;
pub use writer::{DirSink, MemorySink, StoreOptions, StoreSink, StoreWriter};

use serde::{Deserialize, Serialize};

use crate::input_v1::{sequence::StageSpec, CarapaceInputV1};

/// Bumped on any incompatible change to the files below; readers refuse a version they don't know.
pub const STORE_VERSION: u32 = 1;
/// Bytes of one `steps.dat` record.
pub const STEP_RECORD: usize = 32;
/// Bytes of one `frames.idx` or `tiles.idx` record.
pub const INDEX_RECORD: usize = 32;
/// Bytes of a `summary.dat` block's header (before its six arrays).
pub const SUMMARY_HEADER: usize = 16;
/// Columns per tile.
pub const TILE_COLUMNS: usize = 64;
/// Most samples per tile.
pub const MAX_TILE_SAMPLES: usize = 16_384;

/// `steps.dat` flags.
pub const STEP_RECORDED: u32 = 1;
pub const STEP_CUTBACK: u32 = 2;
/// The sample `header.recordInitial` adds at a stage's start (no step taken).
pub const STEP_INITIAL: u32 = 4;
/// Bits 8–10: the verdict on the step's last failed attempt (`VerdictDetail::code`; 0 when none failed).
pub const STEP_VERDICT_SHIFT: u32 = 8;
pub const STEP_VERDICT_MASK: u32 = 0x7 << STEP_VERDICT_SHIFT;
/// The step went on in the previous step's recovery pieces, without a whole-step attempt.
pub const STEP_CARRIED: u32 = 1 << 11;

/// Packs a recovered step's `recoveryDetail` (the `u16` at offset 26 of its `steps.dat` record): bits 0–4 the deepest
/// halving, 5–9 the halving it ended at (carried into the next step), 10–15 the rung of the attempt that converged last.
pub fn pack_recovery_detail(deepest: u32, end: u32, rung: u32) -> u16 {
    (deepest.min(31) | end.min(31) << 5 | rung.min(63) << 10) as u16
}

/// `(deepest halving, end halving, converged rung)` of a `recoveryDetail`.
pub fn unpack_recovery_detail(detail: u16) -> (u32, u32, u32) {
    let d = u32::from(detail);
    (d & 31, (d >> 5) & 31, d >> 10)
}

/// The files of a store, by role. Their names are [`StoreFile::name`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StoreFile {
    Manifest,
    Steps,
    Frames,
    FramesIdx,
    Tiles,
    TilesIdx,
    Summary,
    Modal,
    /// One JSON line per failed transient attempt (`AttemptDetail` plus `stage`); absent on a clean run.
    Attempts,
    /// At `high` diagnostics, one JSON line per transient step (`StepEventDetail` plus `stage`).
    Events,
}

impl StoreFile {
    pub const ALL: [StoreFile; 10] = [
        StoreFile::Manifest,
        StoreFile::Steps,
        StoreFile::Frames,
        StoreFile::FramesIdx,
        StoreFile::Tiles,
        StoreFile::TilesIdx,
        StoreFile::Summary,
        StoreFile::Modal,
        StoreFile::Attempts,
        StoreFile::Events,
    ];

    pub fn name(self) -> &'static str {
        match self {
            StoreFile::Manifest => "manifest.json",
            StoreFile::Steps => "steps.dat",
            StoreFile::Frames => "frames.dat",
            StoreFile::FramesIdx => "frames.idx",
            StoreFile::Tiles => "tiles.dat",
            StoreFile::TilesIdx => "tiles.idx",
            StoreFile::Summary => "summary.dat",
            StoreFile::Modal => "modal.json",
            StoreFile::Attempts => "attempts.jsonl",
            StoreFile::Events => "events.jsonl",
        }
    }

    /// The number a JS sink receives for this file (its position in [`StoreFile::ALL`]).
    pub fn index(self) -> u32 {
        StoreFile::ALL.iter().position(|f| *f == self).unwrap() as u32
    }
}

/// Stored value precision. Pseudo-time, load factor and summaries are always f64.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum Precision {
    #[default]
    F32,
    F64,
}

impl Precision {
    pub fn bytes(self) -> usize {
        match self {
            Precision::F32 => 4,
            Precision::F64 => 8,
        }
    }
}

/// One recorder's columns: recorder `recorder`'s frame values are columns `column .. column + width` of every row, in the
/// order the session reports them (a bulk recorder row-major over `rows × points × components`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct StoreChannel {
    pub recorder: u32,
    pub kind: String,
    pub column: u32,
    pub width: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rows: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub components: Option<u32>,
}

/// One stage of the sequence as the store describes it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct StoreStage {
    pub index: u32,
    pub id: String,
    pub kind: String,
    /// Steps the stage asks for (`steps`; modes for a response spectrum; 0 for stages that take none).
    pub planned_steps: u32,
    /// Keep every n-th sample's frame (and the stage's first and last); summaries see every sample.
    pub record_every: u32,
}

/// Where a stage's summary block is in `summary.dat`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SummaryEntry {
    pub stage: u32,
    pub block: u32,
    pub complete: bool,
}

/// `manifest.json`. Rewritten whole (atomically by a directory sink) at stage ends, checkpoints and the finish; the `.idx`
/// files and `steps.dat` are the record of what has been written so far.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Manifest {
    pub format: String,
    pub store_version: u32,
    pub schema_version: u32,
    pub engine_version: String,
    pub ndm: u8,
    pub input_hash: String,
    pub precision: Precision,
    pub codec: String,
    pub columns: u32,
    pub chunk_samples: u32,
    pub tile_samples: u32,
    pub tile_columns: u32,
    pub channels: Vec<StoreChannel>,
    pub stages: Vec<StoreStage>,
    pub summaries: Vec<SummaryEntry>,
    /// Samples the engine produced (`steps.dat` records).
    pub engine_samples: u32,
    /// Samples kept as frames.
    pub recorded_samples: u32,
    /// `running`, `complete`, `failed` or `cancelled`.
    pub status: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<serde_json::Value>,
    pub modal: bool,
    /// The run's diagnostics level (`normal` or `high`); absent in stores written before diagnostics existed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostics: Option<String>,
    /// Per transient stage that made any attempt: how recovery went and what each algorithm cost.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub convergence: Vec<StageConvergence>,
    /// Nodes that join the model at an `installStaged` stage (`ModelOutput::install_state`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub install_state: Vec<crate::input_v1::model_output::InstallState>,
    /// The pre-flight warnings (`ModelOutput::warnings`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<crate::input_v1::model_output::PreflightWarning>,
}

/// A transient stage's convergence totals (`Manifest::convergence`).
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct StageConvergence {
    pub stage: u32,
    /// Steps recovery took (failed at first, or went on in pieces).
    pub recovered_steps: u32,
    pub failed_attempts: u32,
    pub deepest_halving: u32,
    /// Recovered steps by the verdict on their last failed attempt: diverging, oscillating, stalling, slow, singular.
    pub verdicts: [u32; 5],
    /// Per algorithm (wire name), in first-use order.
    pub algorithms: Vec<AlgorithmCostEntry>,
}

/// What one algorithm cost over a stage.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AlgorithmCostEntry {
    pub algorithm: String,
    pub attempts: u32,
    pub converged: u32,
    pub seconds_converged: f64,
    pub seconds_failed: f64,
}

impl Manifest {
    /// Bytes of one summary block.
    pub fn summary_block_bytes(&self) -> usize {
        SUMMARY_HEADER + 6 * 8 * self.columns as usize
    }
}

/// The store's stage list for a sequence.
pub fn stages_of(input: &CarapaceInputV1) -> Vec<StoreStage> {
    input
        .sequence
        .stages
        .iter()
        .enumerate()
        .map(|(index, stage)| {
            let (id, kind, planned_steps) = match stage {
                StageSpec::Static { id, steps, .. } => (id, "static", *steps),
                StageSpec::Transient { id, steps, .. } => (id, "transient", *steps),
                StageSpec::Modal { id, .. } => (id, "modal", 0),
                StageSpec::ResponseSpectrum { id, modes, .. } => (id, "responseSpectrum", *modes),
                StageSpec::Reset { id } => (id, "reset", 0),
                StageSpec::InstallSheathing { id } => (id, "installSheathing", 0),
                StageSpec::InstallStaged { id } => (id, "installStaged", 0),
            };
            StoreStage {
                index: index as u32,
                id: id.clone(),
                kind: kind.into(),
                planned_steps,
                record_every: 1,
            }
        })
        .collect()
}
