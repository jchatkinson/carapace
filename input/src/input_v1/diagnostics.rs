//! Convergence diagnostics on the wire (`docs/plans/convergence-diagnostics.md`): the level a run asks for
//! (`header.diagnostics`), and what `advance` reports about each attempt, the step under way and, at `high`, each step's
//! nonlinear events.

use carapace_core::analysis::{
    Algorithm, AttemptReport, CostSplit, IterationRecord, TangentStrategy, Verdict,
};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

use super::tables::ElementKind;

/// `header.diagnostics`: `normal` (the default) records what the solver computes anyway; `high` adds the equations and
/// elements behind each failed attempt, per-step nonlinear events and the time split, for a few percent more run time.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum DiagnosticsSpec {
    #[default]
    Normal,
    High,
}

impl DiagnosticsSpec {
    pub fn level(self) -> carapace_core::analysis::DiagnosticsLevel {
        match self {
            DiagnosticsSpec::Normal => carapace_core::analysis::DiagnosticsLevel::Normal,
            DiagnosticsSpec::High => carapace_core::analysis::DiagnosticsLevel::High,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            DiagnosticsSpec::Normal => "normal",
            DiagnosticsSpec::High => "high",
        }
    }
}

/// Why a failed attempt failed (`core::Verdict`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub enum VerdictDetail {
    Diverging,
    Oscillating,
    Stalling,
    Slow,
    Singular,
}

impl From<Verdict> for VerdictDetail {
    fn from(v: Verdict) -> Self {
        match v {
            Verdict::Diverging => VerdictDetail::Diverging,
            Verdict::Oscillating => VerdictDetail::Oscillating,
            Verdict::Stalling => VerdictDetail::Stalling,
            Verdict::Slow => VerdictDetail::Slow,
            Verdict::Singular => VerdictDetail::Singular,
        }
    }
}

impl VerdictDetail {
    /// The code `steps.dat` stores (flag bits 8–10).
    pub fn code(self) -> u32 {
        match self {
            VerdictDetail::Diverging => 1,
            VerdictDetail::Oscillating => 2,
            VerdictDetail::Stalling => 3,
            VerdictDetail::Slow => 4,
            VerdictDetail::Singular => 5,
        }
    }

    pub fn from_code(code: u32) -> Option<Self> {
        Some(match code {
            1 => VerdictDetail::Diverging,
            2 => VerdictDetail::Oscillating,
            3 => VerdictDetail::Stalling,
            4 => VerdictDetail::Slow,
            5 => VerdictDetail::Singular,
            _ => return None,
        })
    }
}

/// One Newton iteration of a failed attempt (`core::IterationRecord`): `du` the correction norm the test saw, `residual`
/// the residual norm at the accepted state (`null` when a displacement test passed before reassembly), `eta` the
/// line-search factor.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct IterationDetail {
    pub du: f64,
    pub residual: f64,
    pub eta: f64,
    pub factored: bool,
}

impl From<&IterationRecord> for IterationDetail {
    fn from(r: &IterationRecord) -> Self {
        IterationDetail {
            du: r.du,
            residual: r.residual,
            eta: r.eta,
            factored: r.factored,
        }
    }
}

/// A node DOF that moved most on a failed attempt (`high`): its largest correction and largest (scaled) residual.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct HotDofDetail {
    /// Row of the `nodes` table.
    pub node: u32,
    pub dof: u8,
    pub du: f64,
    pub residual: f64,
}

/// An element blamed for a failed attempt (`high`): regime flips within the attempt, hot DOFs it touches, and its
/// tangent ratio and regime at the end (0 elastic, 1 hardening, 2 flat, 3 softening).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct BlameDetail {
    pub element_kind: ElementKind,
    pub row: u32,
    pub flips: u32,
    pub hot: u32,
    pub tangent_ratio: f64,
    pub regime: u8,
}

/// Seconds in assembly, factorization, solves and commit (`high`).
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct CostDetail {
    pub assembly: f64,
    pub factorization: f64,
    pub solve: f64,
    pub commit: f64,
}

impl From<CostSplit> for CostDetail {
    fn from(c: CostSplit) -> Self {
        CostDetail {
            assembly: c.assembly,
            factorization: c.factorization,
            solve: c.solve,
            commit: c.commit,
        }
    }
}

impl CostDetail {
    pub fn add(&mut self, other: &CostDetail) {
        self.assembly += other.assembly;
        self.factorization += other.factorization;
        self.solve += other.solve;
        self.commit += other.commit;
    }
}

/// One attempt at a transient step or a piece of it. Every attempt is reported (for the cost by algorithm); only failed
/// ones carry their iteration record, verdict and, at `high`, hot DOFs, blamed elements and time split.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct AttemptDetail {
    /// The stage step it belongs to (1-based).
    pub stage_step: u32,
    /// Attempts made at this step before this one.
    pub index: u32,
    /// Piece size `dt / 2^halvings` (0: the whole step).
    pub halvings: u32,
    /// 0: the stage's own algorithm; `k`: the `k`-th recovery fallback.
    pub rung: u32,
    /// `newton`, `modifiedNewton`, `newtonInitial`, `krylovNewton` or `linear`, `+lineSearch` with a line search.
    pub algorithm: String,
    pub max_iter: u32,
    pub iterations: u32,
    pub converged: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub verdict: Option<VerdictDetail>,
    pub seconds: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub record: Vec<IterationDetail>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub hot: Vec<HotDofDetail>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub blame: Vec<BlameDetail>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub cost: Option<CostDetail>,
}

/// A step under way when `advance` returned (it returns between the attempts of a recovering step).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct InStepDetail {
    pub stage_step: u32,
    pub attempts: u32,
    pub failed_attempts: u32,
    /// The piece size being tried, `dt / 2^halvings`.
    pub halvings: u32,
    /// The share of the step already converged.
    pub fraction: f64,
    pub next_algorithm: String,
    /// Seconds in this step so far (0 without a clock).
    pub seconds: f64,
}

/// What changed among the nonlinear elements at one step (`high`): how many left the elastic range, reached a flat
/// branch, started softening or returned to elastic, and the step's time split.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct StepEventDetail {
    pub stage_step: u32,
    pub yielded: u32,
    pub flat: u32,
    pub softening: u32,
    pub unloaded: u32,
    pub cost: CostDetail,
}

/// The wire name of an algorithm (`AttemptDetail::algorithm`).
pub fn algorithm_name(algorithm: &Algorithm) -> String {
    match algorithm {
        Algorithm::Linear => "linear".into(),
        Algorithm::KrylovNewton { .. } => "krylovNewton".into(),
        Algorithm::Newton {
            tangent,
            line_search,
        } => {
            let base = match tangent {
                TangentStrategy::Current => "newton",
                TangentStrategy::ReuseAtStepStart => "modifiedNewton",
                TangentStrategy::Initial => "newtonInitial",
            };
            if line_search.is_some() {
                format!("{base}+lineSearch")
            } else {
                base.into()
            }
        }
    }
}

/// An attempt report on the wire: element handles as `(kind, row)`, equations as `(node row, dof)`.
pub(super) fn attempt_detail<EId: std::hash::Hash + Eq>(
    report: &AttemptReport<EId>,
    locations: &HashMap<EId, (ElementKind, u32)>,
    equations: &[(u32, u8)],
) -> AttemptDetail {
    AttemptDetail {
        stage_step: report.step as u32,
        index: report.index,
        halvings: report.halvings,
        rung: report.rung,
        algorithm: algorithm_name(&report.algorithm),
        max_iter: report.max_iter as u32,
        iterations: report.iterations as u32,
        converged: report.converged,
        verdict: report.verdict.map(Into::into),
        seconds: report.seconds,
        record: report.record.iter().map(Into::into).collect(),
        hot: report
            .hot
            .iter()
            .filter_map(|h| {
                let &(node, dof) = equations.get(h.equation)?;
                Some(HotDofDetail {
                    node,
                    dof,
                    du: h.du,
                    residual: h.residual,
                })
            })
            .collect(),
        blame: report
            .blame
            .iter()
            .filter_map(|b| {
                let &(element_kind, row) = locations.get(&b.element)?;
                Some(BlameDetail {
                    element_kind,
                    row,
                    flips: b.flips,
                    hot: b.hot,
                    tangent_ratio: b.tangent_ratio,
                    regime: b.regime as u8,
                })
            })
            .collect(),
        cost: report.cost.map(Into::into),
    }
}
