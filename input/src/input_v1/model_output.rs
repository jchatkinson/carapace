//! `ModelOutput`: what decoding resolved that the caller cannot recompute cheaply and needs to
//! interpret results (plan `docs/csfm-plan.md` §2.6, §2.7). Today that is the embedded-bar
//! segment table, which `embedded_bars` rows are discretized into, with the TCM/POM routing and
//! crack spacing each bar's `csfmRebar` material resolved to.

use serde::{Deserialize, Serialize};

use super::tables::ElementKind;

/// Which average-strain model a `csfmRebar` bar's effective reinforcement ratio routed to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub enum RebarRouting {
    /// Tension Chord Model (`rhoEff >= rho_crit`).
    Tcm,
    /// Pull-Out Model.
    Pom,
}

/// One discretized piece of an embedded bar, in the undeformed configuration.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct EmbeddedBarSegment {
    /// `[x, y]` of the segment start, in the bar's drawing direction.
    pub start: [f64; 2],
    pub end: [f64; 2],
    pub length: f64,
    /// The host element's kind (`tri3` or `quad4`).
    pub host_kind: ElementKind,
    /// The host's nodes as `nodes` table rows, in the host's own node order.
    pub host_nodes: Vec<u32>,
}

/// One `embeddedBars` row's segments. Results are indexed `(bar, segment)`: the segment `s` of
/// bar `b` is element `embeddedBar` index `firstSegment + s`.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct EmbeddedBarGroup {
    pub first_segment: u32,
    pub segments: Vec<EmbeddedBarSegment>,
    /// `Some` only for a `csfmRebar` material.
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub routing: Option<RebarRouting>,
    /// Crack spacing `sr` (mm; `0` for POM). `Some` only for a `csfmRebar` material.
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub sr: Option<f64>,
    /// Present when the bar has a `bond` spec: where each bar point went.
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub bond: Option<BondGroup>,
}

/// The bond-slip discretization of one bar: one entry per bar point, in polyline order (segment `s` joins
/// points `s` and `s + 1`).
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct BondGroup {
    pub points: Vec<BondPointInfo>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct BondPointInfo {
    /// Undeformed position `[x, y]` (mm).
    pub position: [f64; 2],
    /// Unit tangent used for the slip direction.
    pub tangent: [f64; 2],
    /// `true` at a slip-locked vertex (no bond spring there).
    pub locked: bool,
    /// Tributary length of the bond spring (mm); `0` at a locked vertex.
    pub tributary: f64,
    /// Row of the bond spring in the `zeroLengths` table (the table's own rows first, then the bond springs).
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub spring: Option<u32>,
    /// Row of the anchorage spring, at a bar end that has one.
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub end_spring: Option<u32>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ModelOutput {
    pub embedded_bars: Vec<EmbeddedBarGroup>,
    /// Nodes that join the model at an `installStaged` stage: their displacements are measured from the state they
    /// join at, so a frontend draws them offset by their partner's displacement then.
    #[serde(default)]
    pub install_state: Vec<InstallState>,
    /// Pre-flight warnings (`docs/input-format.md` § Pre-flight): model features that often defeat convergence.
    #[serde(default)]
    pub warnings: Vec<PreflightWarning>,
}

/// A node that joins the model at stage `stage` (an `installStaged` stage), and the node it is coincident with and
/// joined to by a staged zero-length element, when it has one (`partner`, a `nodes` row).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct InstallState {
    pub node: u32,
    pub stage: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub partner: Option<u32>,
}

/// A pre-flight warning: `kind` (`masslessNonlinear`, `masslessSpringPair`, `penaltySpring`, `flatBranch`,
/// `stagedNodeMass`), a sentence, and the rows it names.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct PreflightWarning {
    pub kind: String,
    pub message: String,
    /// `nodes` rows.
    #[serde(default)]
    pub nodes: Vec<u32>,
    /// Elements as `(kind, row)`.
    #[serde(default)]
    pub elements: Vec<(ElementKind, u32)>,
    /// `materials` rows.
    #[serde(default)]
    pub materials: Vec<u32>,
}
