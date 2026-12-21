//! `CarapaceInputV1` — the pysees ↔ Carapace wire format and its decoder,
//! (see `docs/input-format.md`). Header/table DTOs, the hand-written per-table
//! decoder into a `carapace-core` `Domain`/`Analysis`, and the stepped
//! `Session`/`advance` API. Every type here derives `serde`'s
//! `Serialize`/`Deserialize` so `../boundary.rs` can hand them across
//! `wasm_bindgen` via `serde-wasm-bindgen` — but that boundary today
//! accepts plain JS objects/arrays, not the structured-clone-plus-
//! transferable-typed-array shapes `postMessage` will eventually carry.
//! That optimization is deferred until `pysees`'s compiler exists to
//! actually produce `CarapaceInputV1` bytes; see each table's doc comment
//! for the exact correspondence once it does.

pub mod diagnostics;
pub mod error;
pub mod materials;
pub mod model_output;
pub mod sequence;
pub mod tables;
pub mod walls;

mod decode;
mod preflight;
mod run;
#[cfg(feature = "parallel")]
mod run_many;
mod session;

pub use decode::decode;
pub use error::DecodeError;
pub use materials::MaterialSpec;
pub use model_output::{EmbeddedBarGroup, EmbeddedBarSegment, ModelOutput, RebarRouting};
pub use run::{RecorderSeries, RunOptions, RunReport};
#[cfg(feature = "parallel")]
pub use run_many::run_many;
pub use session::{
    AnalysisErrorDetail, ArcFailureDetail, ContinuationDetail, ContinuationStopDetail,
    CutbackDetail, LimitKindDetail, LimitSample, ModalResultsReport, ModalStageResult, ModeResult,
    RecorderBatch, RecorderSamples, Session, Session2, Session3, StepDiagnostic, StepOutcome,
    StopReasonDetail,
};

use sequence::SequenceSpec;
use serde::{Deserialize, Serialize};
use tables::{
    DiaphragmSpec, ElasticBeamColumn2dTable, ElasticBeamColumn3dTable, ElementLoadTable,
    EmbeddedBarSpec, EqualDofTable, FiberBeamColumn2dTable, FiberBeamColumn3dTable, FiberTable,
    LinearConstraintTable, LoadPatternTable, NodalLoadTable, NodeTable, PlaneMaterialSpec,
    QuadTable, RigidDiaphragmTable, RigidLinkTable, Shell3Table, Shell4Table, ShellSectionSpec,
    ShellT3Table, StudWallSpec, TriangleTable, TrussTable, ZeroLengthSectionTable, ZeroLengthTable,
};

/// Small structured-clone header fields — everything else in
/// `CarapaceInputV1` is a bulk table.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct Header {
    /// The wire format's own version, independent of `engine_version`.
    pub schema_version: u32,
    /// Model dimension: `2` (`NDM=2`/`NDF=3`) or `3` (`NDM=3`/`NDF=6`).
    /// [`decode`] rejects any other value.
    pub ndm: u8,
    /// `carapace-core`'s version, recorded for run provenance.
    pub engine_version: String,
    /// Record one sample of every supported recorder at the start of each `Static`/`Transient`
    /// stage, before its first step (the stage's initial conditions, at load factor/time `0`).
    /// Off by default: every stage's samples are then only the ones its steps produce.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub record_initial: bool,
    /// How much the run records about convergence (`normal` when absent; `docs/input-format.md`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub diagnostics: Option<diagnostics::DiagnosticsSpec>,
}

/// The full wire payload: header plus one table per entity kind, mirroring
/// `core`'s closed-enum element/material catalog.
///
/// One format for both profiles (`header.ndm`). Dimension-agnostic entities
/// share a table; formulations that differ between 2D and 3D have a table per
/// formulation (`*2d`/`*3d`), and the other profile's must be empty or
/// omitted ([`DecodeError::TableNotInProfile`]). Every table may be omitted,
/// which is the same as empty.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CarapaceInputV1 {
    pub header: Header,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub nodes: NodeTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub materials: Vec<MaterialSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub fibers: FiberTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub trusses: TrussTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub elastic_beam_columns_2d: ElasticBeamColumn2dTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub elastic_beam_columns_3d: ElasticBeamColumn3dTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub disp_beam_columns_2d: FiberBeamColumn2dTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub disp_beam_columns_3d: FiberBeamColumn3dTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub force_beam_columns_2d: FiberBeamColumn2dTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub force_beam_columns_3d: FiberBeamColumn3dTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub zero_lengths: ZeroLengthTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub zero_length_sections: ZeroLengthSectionTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub equal_dofs: EqualDofTable,
    /// Arena of plane materials for `triangles`/`quads` (2D models only).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub plane_materials: Vec<PlaneMaterialSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub triangles: TriangleTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub quads: QuadTable,
    /// Rebar polylines embedded in the `triangles`/`quads` continuum (2D models only), one row
    /// per bar. Each is discretized into `embeddedBar` segments; see `ModelOutput`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub embedded_bars: Vec<EmbeddedBarSpec>,
    /// Arena of shell sections for `shell3s`, `shellT3s` and `shell4s` (3D models only).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub shell_sections: Vec<ShellSectionSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub shell3s: Shell3Table,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub shell_t3s: ShellT3Table,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub shell4s: Shell4Table,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub fiber_walls: tables::FiberWallTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub staged_elements: tables::StagedElementTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub stud_walls: Vec<StudWallSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub diaphragms: Vec<DiaphragmSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub joist_floors: Vec<tables::JoistFloorSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub floor_loads: Vec<tables::FloorTransferSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub rigid_diaphragms: RigidDiaphragmTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub rigid_links: RigidLinkTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub linear_constraints: LinearConstraintTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub load_patterns: LoadPatternTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub nodal_loads: NodalLoadTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub element_loads: ElementLoadTable,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub sequence: SequenceSpec,
}
