//! Wire-format `AnalysisSequence` — mirrors the PySees
//! `AnalysisStage` discriminated union: `Static` (pushover-style), `Modal`
//! (eigenvalue), and `Transient` (Newmark time-history, optionally driven
//! by `GroundMotionSpec`).

use serde::{Deserialize, Serialize};

use super::tables::{ElementKind, TimeSeriesSpec};

// `ArcLength` is much larger than the other variants; these are decoded a
// handful of times per input, so boxing would only complicate the wire type.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum IntegratorSpec {
    LoadControl {
        increment: f64,
    },
    /// `loadControl` with adaptive substepping (`core::Integrator::LoadControlCutbacks`): a step
    /// that fails to converge is reverted and retried at half its size, down to `minIncrement`
    /// (`0 < minIncrement <= increment`), after which the stage fails with
    /// `loadControlExhausted`. The stage's `steps` counts **nominal** increments: it ends once
    /// `steps * increment` of load factor has been accepted, however many substeps that took. Each
    /// accepted substep counts against an `advance` budget and records one sample of every
    /// recorder; the uncovered remainder of a cut-back step is requested again by the next
    /// substep.
    LoadControlCutbacks {
        increment: f64,
        min_increment: f64,
    },
    /// `node`/`dof` index into `NodeTable`; the compiler is responsible for
    /// having registered a reference load with nonzero sensitivity on that
    /// DOF — decode does not re-derive that check.
    DisplacementControl {
        node: u32,
        dof: u8,
        increment: f64,
    },
    /// Arc-length continuation (`core::ArcLength`, docs/arclength.md):
    /// traces the equilibrium path through load limits and snap-back. The
    /// stage's `steps` is the step cap; `stop` can end the stage earlier.
    /// Requires a Newton algorithm with the current tangent and no line
    /// search, and a `normUnbalance` or `combined` convergence test (a
    /// `combined` test is the default when `convergence` is omitted).
    ArcLength(ArcLengthSpec),
}

/// Wire form of `core::ArcLength`. Omitted `minRadius`/`maxRadius` default
/// to `initialRadius` (a fixed-radius run).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ArcLengthSpec {
    pub initial_radius: f64,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub min_radius: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub max_radius: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub target_iterations: Option<u32>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub max_retries: Option<u32>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub direction: ArcDirectionSpec,
    pub scales: ArcScalesSpec,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub predictor: ArcPredictorSpec,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub seed: Option<ArcSeedSpec>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub arc_tolerance: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub correction_tolerance: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub backtracking: Option<BacktrackingSpec>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub stop: Option<ArcStopSpec>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum ArcDirectionSpec {
    #[default]
    Increasing,
    Decreasing,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum ArcPredictorSpec {
    #[default]
    Secant,
    Tangent,
}

/// The continuation metric's scales (`core::ArcScales`): explicit
/// characteristic translation/rotation/load-factor sizes, or `auto`
/// (translation/rotation scales derived from the first elastic tangent).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum ArcScalesSpec {
    Explicit {
        displacement: f64,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        rotation: Option<f64>,
        load: f64,
    },
    Auto {
        load: f64,
    },
}

/// One component of a seed direction: `node`/`dof` index into `NodeTable`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ArcSeedComponentSpec {
    pub node: u32,
    pub dof: u8,
    pub value: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ArcSeedSpec {
    pub components: Vec<ArcSeedComponentSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub load: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct BacktrackingSpec {
    pub armijo: f64,
    pub min_step: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct DisplacementTargetSpec {
    pub node: u32,
    pub dof: u8,
    pub value: f64,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub exact: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct LoadFactorTargetSpec {
    pub value: f64,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub exact: bool,
}

/// Optional criteria that end an arc-length stage before its step cap.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ArcStopSpec {
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub displacement: Option<DisplacementTargetSpec>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub load_factor: Option<LoadFactorTargetSpec>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub load_factor_zero_crossing: bool,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub max_chord_length: Option<f64>,
    /// Stop when the controlling material-limit utilization reaches `1` (CSFM crushing or rebar
    /// rupture, optionally tightened by user strain limits).
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub material_limit: Option<MaterialLimitSpec>,
}

/// Wire form of `core::MaterialLimitTarget`. The target is always utilization `1`. With
/// `exact` the bracketing step is retaken so the stage ends on it. The optional strain limits
/// (positive, finite) are `core::LimitStateConfig`'s: without them only the always-on limits
/// are checked, i.e. concrete crushing at `|eps_cu2| = 0.0035` and rebar rupture.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct MaterialLimitSpec {
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub exact: bool,
    /// Replaces the default crushing strain limit `0.0035`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub concrete_crushing_limit: Option<f64>,
    /// Enables the concrete tensile-strain limit (`eps_1 / limit`).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub concrete_tensile_limit: Option<f64>,
    /// Enables a user rebar strain limit (`|eps| / limit`).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub rebar_strain_limit: Option<f64>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum TangentStrategySpec {
    #[default]
    Current,
    ReuseAtStepStart,
    Initial,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum LineSearchSpec {
    Bisection {
        tol: f64,
        max_iter: u32,
        max_eta: f64,
    },
    RegulaFalsi {
        tol: f64,
        max_iter: u32,
        max_eta: f64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum AlgorithmSpec {
    Linear,
    Newton {
        #[serde(default)]
        tangent: TangentStrategySpec,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        line_search: Option<LineSearchSpec>,
    },
    KrylovNewton {
        tangent: TangentStrategySpec,
        max_dimension: u32,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum ConvergenceSpec {
    NormUnbalance {
        tol: f64,
        max_iter: u32,
    },
    NormDispIncr {
        tol: f64,
        max_iter: u32,
    },
    EnergyIncr {
        tol: f64,
        max_iter: u32,
    },
    /// `core::ConvergenceTest::Combined`: per-equation force equilibrium
    /// (`|r_i| <= forceTol|momentTol + relativeTol * F_ref_i`), plus an
    /// optional displacement-correction bound; all must pass. `momentTol`
    /// defaults to `forceTol`, `relativeTol` to `1e-6`.
    Combined {
        force_tol: f64,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        moment_tol: Option<f64>,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        relative_tol: Option<f64>,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        displacement_tol: Option<f64>,
        max_iter: u32,
    },
}

impl ConvergenceSpec {
    /// The decoder's default when a stage omits `convergence` — the
    /// TS type marks the field optional but does not name a
    /// default, so this one is this decoder's own choice.
    pub const DEFAULT: ConvergenceSpec = ConvergenceSpec::NormUnbalance {
        tol: 1e-6,
        max_iter: 20,
    };

    /// The default for an arc-length stage that omits `convergence`: force
    /// equilibrium per equation (an arc-length step always also has to meet
    /// its constraint tolerance).
    pub const ARC_LENGTH_DEFAULT: ConvergenceSpec = ConvergenceSpec::Combined {
        force_tol: 1e-6,
        moment_tol: None,
        relative_tol: None,
        displacement_tol: None,
        max_iter: 30,
    };
}

/// Rayleigh damping, OpenSees' `rayleigh alphaM betaK betaKinit betaKcomm`:
/// `C = alpha_m*M + beta_k*K_t + beta_k_comm*K_c` (`K_t` the current tangent, `K_c` the tangent at the last
/// committed state) — see `core::RayleighDamping`'s doc comment. Use `alpha_m: 0.0, beta_k: 0.0` for
/// undamped (`core::RayleighDamping::NONE`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct DampingSpec {
    pub alpha_m: f64,
    pub beta_k: f64,
    /// OpenSees' `betaKinit` (initial-stiffness damping). Not supported yet: a nonzero value fails decoding.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub beta_k_init: Option<f64>,
    /// OpenSees' `betaKcomm` (committed-stiffness damping; absent means 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub beta_k_comm: Option<f64>,
    /// Resolve these modal anchors from the current domain at transient-stage entry.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub modal_anchors: Option<ModalDampingAnchors>,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ModalDampingAnchors {
    pub mode1: u32,
    pub mode2: u32,
    pub ratio: f64,
    /// Which stiffness the anchored beta multiplies (absent means `current`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub stiffness: Option<DampingStiffnessSpec>,
}

/// The stiffness a modally anchored Rayleigh beta multiplies: the current tangent (`betaK`) or the tangent at
/// the last committed state (`betaKComm`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum DampingStiffnessSpec {
    #[default]
    Current,
    Committed,
}

/// One `core::GroundMotion`: a uniform acceleration time history applied
/// along one global translational axis (`direction`: `0`=x, `1`=y, and for
/// the spatial profile `2`=z — never a rotational DOF). `series` is
/// typically `TimeSeriesSpec::Path` (the accelerogram itself), reusing the
/// same wire type a static `LoadPatternTable` entry uses — an accelerogram
/// is exactly a piecewise-linear series, no separate representation needed
/// (`core::GroundMotion`'s own doc comment).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct GroundMotionSpec {
    pub direction: u8,
    pub series: TimeSeriesSpec,
    pub scale_factor: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
#[allow(clippy::large_enum_variant)] // see `IntegratorSpec`
pub enum StageSpec {
    Static {
        id: String,
        steps: u32,
        integrator: IntegratorSpec,
        algorithm: AlgorithmSpec,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        convergence: Option<ConvergenceSpec>,
        /// Indices into `LoadPatternTable` to freeze (via
        /// `Domain::hold_pattern_constant`) at this stage's final load
        /// factor once it completes.
        hold_patterns_after: Vec<u32>,
    },
    /// A single eigenvalue solve (`core::modal_analysis`) for the domain's
    /// current state — not iterative like `Static`/`Transient`, so this
    /// stage always takes exactly one `advance()` step regardless of the
    /// caller's step budget (`decode.rs`'s `compile_stages` hardcodes
    /// `steps: 1` for it). `modes` is the number of lowest-frequency modes
    /// to compute (`1..=free_dof_count`).
    Modal { id: String, modes: u32 },
    /// Response spectrum analysis (OpenSees `eigen` then `responseSpectrumAnalysis` mode by mode): an
    /// eigensolve for the `modes` lowest modes of the domain's current state, then one recorded step per
    /// mode holding that mode's peak response, `u = phi Gamma Sa(T) scale / omega^2`, with `Gamma` the
    /// participation factor along global translation `direction` and `Sa(T)` the `series` evaluated at
    /// the mode's period (`series.factor(T)`, as OpenSees reads a time series at the period). Each mode's
    /// response is linear and on its own: it is imposed on the as-built model with no load acting, so the
    /// recorded displacements, reactions and element forces are the mode's alone, and the domain the next
    /// stage gets is the one this stage started with. Combining the modes (SRSS, CQC) is the caller's.
    /// The stage's modes are reported like a `Modal` stage's (`ModalStageResult`); a recorded step's
    /// progress is its mode number, 1-based.
    ResponseSpectrum {
        id: String,
        modes: u32,
        direction: u8,
        series: TimeSeriesSpec,
        scale_factor: f64,
    },
    /// Reverts the model to its initial state (OpenSees `reset`): displacements, velocities and
    /// every element/material history return to their as-built values and time to `0`. Like
    /// OpenSees, it does not undo `holdPatternsAfter` freezes (`loadConst`): a held pattern
    /// stays applied at its frozen factor, so a later stage sees that load in full from its
    /// first step; patterns that were not held ramp again from `0`. Load patterns and their
    /// loads stay defined. Takes no steps and records nothing.
    Reset { id: String },
    /// Installs the stud walls' sheathing (pier shear fields and floor-zone bays) at the current state
    /// (`Domain::install_stud_wall_sheathing`, `docs/stud-wall-panel.md` §6.1): with one of these in the sequence every
    /// sheathed or floor-zone wall is built uninstalled, so the stages before it take gravity down the framing alone
    /// (the stick takedown) and the sheathing carries only what the stages after it apply. Takes no steps and records
    /// nothing; a second one installs nothing more.
    InstallSheathing { id: String },
    /// Installs every `stagedElements` row not installed yet, stress-free at the committed state (3D only). Takes no steps and
    /// records nothing; a second one installs nothing more.
    InstallStaged { id: String },
    /// Newmark-beta time-history analysis (`core::TransientAnalysis`,
    /// fixed at the unconditionally-stable "average acceleration"
    /// parameters — see its own doc comment). `steps` fixed-size `dt`
    /// increments; `ground_motions` (zero or more) each add a uniform
    /// inertial excitation along one axis, on top of whatever `LoadPattern`
    /// reference loads are already active (e.g. a preceding `Static`
    /// stage's frozen gravity).
    Transient {
        id: String,
        steps: u32,
        dt: f64,
        damping: DampingSpec,
        ground_motions: Vec<GroundMotionSpec>,
        /// Omitted means Newton on the current tangent, OpenSees' default algorithm.
        #[serde(default = "AlgorithmSpec::transient_default")]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        algorithm: AlgorithmSpec,
        #[cfg_attr(feature = "tsify", tsify(optional))]
        convergence: Option<ConvergenceSpec>,
        /// Where the stage's initial acceleration comes from; omitted means `committed` (OpenSees).
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        initial_acceleration: InitialAccelerationSpec,
        /// What to do when a step fails to converge; omitted means the stage fails at that step.
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        recovery: Option<RecoverySpec>,
    },
}

/// A transient stage's recovery from a step that fails to converge (`core::Recovery`): the step is restored and
/// retried at the same size with each of `attempts` in turn (each algorithm with its own `maxIter`; same test type
/// and tolerance), then taken in pieces that get the same ladder: a failed piece halves the size (down to
/// `dt / 2^maxHalvings`), two converged pieces in a row double it (up to `dt / 2`). `maxFailedAttempts` caps the
/// failed attempts one step may spend (absent: no cap).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct RecoverySpec {
    pub attempts: Vec<RecoveryAttemptSpec>,
    pub max_halvings: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub max_failed_attempts: Option<u32>,
}

/// One fallback of `RecoverySpec`: an algorithm (not `linear`) and the iterations it is allowed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct RecoveryAttemptSpec {
    pub algorithm: AlgorithmSpec,
    pub max_iter: u32,
}

/// `committed`: the node accelerations the stage starts from (zero after a static stage, the last step's after
/// a transient one), as OpenSees' `Newmark`. `equilibrium`: solved from equilibrium at `t = 0`,
/// `M a0 = F0 - R(u0) - C v0 - M ι ag(0)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum InitialAccelerationSpec {
    #[default]
    Committed,
    Equilibrium,
}

impl AlgorithmSpec {
    /// A transient stage's algorithm when the input omits it: Newton on the current tangent, no line search.
    pub fn transient_default() -> Self {
        AlgorithmSpec::Newton {
            tangent: TangentStrategySpec::Current,
            line_search: None,
        }
    }
}

impl StageSpec {
    pub fn id(&self) -> &str {
        match self {
            StageSpec::Static { id, .. }
            | StageSpec::Modal { id, .. }
            | StageSpec::ResponseSpectrum { id, .. }
            | StageSpec::Reset { id }
            | StageSpec::InstallSheathing { id }
            | StageSpec::InstallStaged { id }
            | StageSpec::Transient { id, .. } => id,
        }
    }
}

/// One recorder: a single scalar channel's history against its stage's load
/// factor. `NodeDisp` was the first variant (node displacement/load-factor
/// history for a static pushover); `ElementForce` (results-storage-indexeddb.md's
/// "several more types of recorders" plan) is the second, sharing the exact
/// same batching/storage machinery — see `session::ResolvedRecorder` and
/// `StepOutcome::recorder_samples`, neither of which needed to change shape
/// to add it. `ElementForce`'s `element_kind`/`element_index` pair mirrors
/// `ElementLoadTable`'s existing disambiguation between per-kind element
/// tables (`ElasticBeamColumn2dTable`, `FiberBeamColumn3dTable`, ...) — there is
/// no single flat element table to index into directly, unlike `NodeTable`.
/// Adding a future response kind (velocity, acceleration, ...) is one more
/// variant here plus one more match arm in `ModelSession::record_sample`,
/// not a new parallel type or a new `Session`/`StepOutcome` field.
/// Which half of a fiber's `(strain, stress)` pair (`core::FiberSection::
/// fiber_responses`'s doc comment) a `RecorderSpec::Fiber` reads — one scalar channel per recorder, same as every other
/// kind here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum FiberResponseKind {
    Strain,
    Stress,
}

/// Whether a [`RecorderSpec::GaussPoint`] reads strain or stress.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum GaussQuantity {
    Strain,
    Stress,
    /// Principal strains of a plane point: components `0`, `1`, `2` are `eps_1 >= eps_2` and the
    /// angle `theta` (radians, counter-clockwise from global x to the `eps_1` direction). Records
    /// nothing for a shell.
    PrincipalStrain,
    /// Principal stresses `sigma_1 >= sigma_2` and `theta`, as `PrincipalStrain`.
    PrincipalStress,
    /// Kaufmann's compression-softening coefficient `kc2` of a `csfmConcrete` point (component `0`
    /// only; `1` with softening off or without principal tension). Any other point is
    /// `DecodeError::RecorderNotApplicable`.
    Kc2,
}

/// Which element table a [`RecorderSpec::Bulk`] records.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum BulkTable {
    Triangles,
    Quads,
    /// Every embedded-bar segment, in the flat order of `modelOutput`'s segment table.
    EmbeddedBars,
    /// Every node, in input node-table order; one point per node and one component per DOF.
    Nodes,
    /// Every `zeroLength` element, in table order and then the bond and anchorage springs of bonded
    /// bars (`modelOutput` lists those rows); one value per element, along its first material direction.
    ZeroLengths,
    /// The element table `elementKind` names, in table order: `endForce` and `load` on any frame,
    /// truss or shell table, `strain`/`stress` on a shell or continuum table.
    Elements,
}

/// What a [`RecorderSpec::Bulk`] reads. `strain`/`stress`/`principalStrain`/`principalStress`/`kc2`
/// mean the same as [`GaussQuantity`] (on `triangles`/`quads`; `strain` and `stress` also on
/// `embeddedBars`, one value per segment); `axialForce` and `ruptured` are
/// [`EmbeddedBarQuantity`]'s and belong to `embeddedBars` only.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum BulkQuantity {
    Strain,
    Stress,
    PrincipalStrain,
    PrincipalStress,
    Kc2,
    AxialForce,
    Ruptured,
    /// `nodes` only: the node's displacement, `ndf` components (the fixed DOFs report their
    /// prescribed value, `0` for a support).
    Displacement,
    /// `nodes` only: the support reaction, `ndf` components (`0` on a free DOF).
    Reaction,
    /// `zeroLengths` only: the relative displacement along the element's first material direction (mm for a
    /// bond or anchorage spring: the slip).
    Deformation,
    /// `zeroLengths` only: the force the material returns for that deformation (N).
    Force,
    /// `nodes` only: the node's velocity, `ndf` components (`0` outside a `Transient` stage).
    Velocity,
    /// `nodes` only: the node's acceleration, `ndf` components (`0` outside a `Transient` stage).
    Acceleration,
    /// `elements` only: the element's end forces, what `RecorderSpec::ElementForce` records, all
    /// `ElementOps::local_force_width` components.
    EndForce,
    /// `elements` only: the uniform beam load the element carries (`wx`, `wy` and in 3D `wz`, local
    /// axes), `RecorderSpec::ElementLoad`'s first `ndm` components.
    Load,
    /// `elements` with `elementKind: studWall` only: every framing member's axial force (tension positive,
    /// `StudWallResponse`). Per wall: the counts `[studs, jacks, cripples]`, then one `[x, bottom, top]` triple per
    /// full-height stud, jack and cripple in that order (a jack's or cripple's `bottom` and `top` are its one force).
    /// `3 + 3 · members` components; every row must have as many members (record one wall per recorder otherwise).
    MemberForce,
    /// `elements` with `elementKind: joistFloor` only: the joist count, then one `[t, maxMoment, minMoment, maxShear,
    /// maxDeflection]` per joist piece (`JoistFloorResponse`; moments sagging positive, deflection downward relative to the
    /// supports). `1 + 5 · joists` components; record one floor per recorder unless they have as many joists.
    Joists,
    /// `elements` (any `elementKind`) or `zeroLengths`: the element's nonlinear state (convergence diagnostics),
    /// `[tangentRatio, regime]`: the smallest tangent over initial tangent among its nonlinear materials or fibers, and
    /// that ratio's regime (0 elastic, 1 hardening, 2 flat, 3 softening). `NaN` for an element with nothing nonlinear.
    Nonlinearity,
}

/// What a [`RecorderSpec::EmbeddedBar`] reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum EmbeddedBarQuantity {
    /// `stress * area` (N, tension positive).
    AxialForce,
    Strain,
    Stress,
    /// `1` when a `csfmRebar` segment is past its rupture strain, else `0` (always `0` for any other
    /// material).
    Ruptured,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "response",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum RecorderSpec {
    /// One local result from a stud-wall pier (pier index is zero-based).
    StudWallPier {
        element_kind: ElementKind,
        element_index: u32,
        pier: u32,
        quantity: StudWallQuantity,
    },
    /// A stud wall's total base reaction in wall-local axes (`StudWallResponse::base`).
    StudWallBase {
        element_kind: ElementKind,
        element_index: u32,
        component: StudWallBaseComponent,
    },
    DiaphragmBay {
        element_index: u32,
        bay: u32,
        quantity: WallBayQuantity,
    },
    NodeDifference {
        node: u32,
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        other_node: Option<u32>,
        dof: u8,
    },
    /// `node`/`dof` index into `NodeTable`.
    NodeDisp { node: u32, dof: u8 },
    /// Only meaningful during a `Transient` stage — `analysis.domain()`'s
    /// node velocity is otherwise always zero (a `Static` stage never
    /// touches it), so this recorder simply contributes no sample outside
    /// one.
    NodeVel { node: u32, dof: u8 },
    /// See `NodeVel`'s doc comment — same restriction, for acceleration.
    NodeAccel { node: u32, dof: u8 },
    /// `element_index` indexes into whichever per-kind table `element_kind`
    /// names (e.g. `ForceBeamColumnTable`), not a flat cross-kind element
    /// list. `component` indexes the element's local nodal force vector
    /// (`ElementOps::local_force` — axial/shear/moment at each end, in the
    /// element's own axis frame), width `2 * dofsPerNode` (6 in 2D, 12 in
    /// 3D); a `component` past `ElementOps::local_force_width` is
    /// `DecodeError::InvalidRecorderComponent`.
    ElementForce {
        element_kind: ElementKind,
        element_index: u32,
        component: u8,
    },
    /// The uniform load an element carries at the sample's pseudo-time
    /// (every pattern's load on it, scaled by its factor, summed — frozen
    /// patterns included): `component` `0` = `wx`, `1` = `wy`, `2` = `wz`
    /// (3D only), local axes; past the load's width it is
    /// `DecodeError::InvalidRecorderComponent`.
    /// What a consumer needs to recover internal-force diagrams from
    /// `ElementForce`'s end forces. `0` for an unloaded element.
    ElementLoad {
        element_kind: ElementKind,
        element_index: u32,
        component: u8,
    },
    /// Only meaningful during a `Modal` stage: `mode` indexes that stage's
    /// computed `Vec<Mode>` (ascending frequency, `0` = lowest), `node`/
    /// `dof` locate one entry of that mode's free-DOF-indexed shape vector
    /// (`core::Mode::shape`) via `Domain::equation_of` — a fixed DOF has no
    /// equation number and reads as `0.0` (trivially true: a fixed DOF
    /// can't participate in any mode shape). The recorded "time" component
    /// is the mode's frequency (rad/time), not a pseudo-time or load
    /// factor — there's no more natural scalar to pair a mode's shape
    /// component with.
    ModeShape { mode: u32, node: u32, dof: u8 },
    /// Support/equilibrium reaction at `node`/`dof` (`core::Domain::
    /// reaction`'s doc comment) — most useful at a fixed DOF, but not
    /// restricted to one. Valid during `Static` and `Transient` stages
    /// (paired with the stage's own load factor/time, same as `NodeDisp`);
    /// records nothing during a `Modal` stage, which has no applied-load
    /// state for `reaction` to evaluate against.
    Reaction { node: u32, dof: u8 },
    /// One fiber's strain or stress, at one integration point, of one
    /// `DispBeamColumn`/`ForceBeamColumn` element (`core::Domain::
    /// element_fiber_responses`'s doc comment) — `element_kind`/
    /// `element_index` mirror `ElementForce`'s own disambiguation.
    /// `point`/`fiber` index into that element's own integration-point/
    /// fiber ordering, exactly as originally given to its constructor
    /// (`point` therefore also matches `IntegrationSpec`'s point count,
    /// and `fiber` matches `FiberTable`'s per-section fiber range).
    /// Records nothing for any other element kind (no fiber section to
    /// read) or an out-of-range `point`/`fiber` — the same "unresolved by
    /// runtime state, not a decode-time error" handling `ModeShape` uses,
    /// since neither can be checked before the analysis actually runs.
    Fiber {
        element_kind: ElementKind,
        element_index: u32,
        point: u32,
        fiber: u32,
        quantity: FiberResponseKind,
    },
    /// One component of the strain or stress at one Gauss point of a continuum
    /// element (`tri3`: 1 point, `quad4`: 4, in `core`'s Gauss-point order).
    /// `component` is `0..3` = `x, y, xy` (engineering shear for strain). Valid
    /// during `Static` and `Transient` stages; records nothing during `Modal`.
    /// `point` past the element's Gauss-point count (or any point of a
    /// non-continuum kind) is `DecodeError::InvalidGaussPoint`; `component`
    /// past 2 is `InvalidRecorderComponent`.
    GaussPoint {
        element_kind: ElementKind,
        element_index: u32,
        point: u32,
        quantity: GaussQuantity,
        component: u8,
    },
    /// One quantity of one embedded-bar segment (`bar` is an `embeddedBars` row, `segment` its
    /// piece in `modelOutput`'s segment table). Valid during `Static` and `Transient` stages.
    /// A `bar` past the table is `UnknownElementIndex`, a `segment` past the bar's piece count
    /// `InvalidEmbeddedBarSegment`, and the recorder in a 3D model `ElementKindNotInProfile`.
    EmbeddedBar {
        bar: u32,
        segment: u32,
        quantity: EmbeddedBarQuantity,
    },
    /// Every element (and Gauss point) of a table, every accepted step, as flat arrays: the
    /// plotting form, since one scalar recorder per point would make batches enormous. Results
    /// come back in `StepOutcome::bulkBatches`, not `recorderBatches`; this recorder's slot in
    /// `recorderBatches` stays empty. Valid during `Static` and `Transient` stages. An empty
    /// table, a quantity the table cannot produce (`axialForce`/`ruptured` on a continuum
    /// table, principal values or `kc2` on `embeddedBars`), or `kc2` where a point is not
    /// `csfmConcrete` is `DecodeError::RecorderNotApplicable`; a table of the other profile is
    /// `ElementKindNotInProfile`.
    ///
    /// `rows` (optional) records only those rows of the table, in the order given (an OpenSees
    /// `-node`/`-ele` list); without it every row is recorded. `elementKind` names the table of
    /// `table: elements` and is not allowed with any other table.
    Bulk {
        table: BulkTable,
        quantity: BulkQuantity,
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        element_kind: Option<ElementKind>,
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        rows: Option<Vec<u32>>,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum StudWallQuantity {
    Q,
    Gamma,
    MomentBase,
    MomentTop,
    ChordLeft,
    ChordRight,
}

/// Components of a stud wall's base reaction, the sums over its base nodes: `shear` (local x), `axial`
/// (local y, up positive: the gravity takedown is positive) and `moment` (`Σ (x − L/2) f_y`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum StudWallBaseComponent {
    Shear,
    Axial,
    Moment,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum WallBayQuantity {
    Q,
    Gamma,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct SequenceSpec {
    pub stages: Vec<StageSpec>,
    pub recorders: Vec<RecorderSpec>,
}
