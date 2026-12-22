//! `Session`/`StageRunner`/`advance` — `Session` is chosen once at decode time from the
//! header's `ndm` discriminant and never branches on it again; stepping
//! is driven by the caller via a step budget rather than run to completion
//! inside one call, the mechanism cooperative cancellation is built on.
//!
//! `ModelSession<NDIM, NDOF, NId, E>` is generic over the same
//! kinematic profile `core`'s own `Domain`/`Analysis` are generic over
//! (`AnalysisBuilder::build` already infers that whole profile from its
//! `domain` argument — see its doc comment) — the 2D/3D split only
//! actually differs in element physics and DTO shapes (`decode/elements_2d.rs`/
//! `elements_3d.rs`), never in this stepping/
//! recording bookkeeping, so `Session2`/`Session3` are just two
//! instantiations of one implementation rather than two hand-duplicated
//! ones.

use carapace_core::analysis::{
    modal_analysis, modal_key, Algorithm, Analysis, AnalysisBuilder, AnalysisError, ArcFailure,
    ArcStepInfo, Clock, ConstraintHandler, ConvergenceTest, Diagnostics, GroundMotion,
    InitialAcceleration, Integrator, ModalKey, Mode, RayleighDamping, Recovery, Regime, StopReason,
    TransientAnalysis,
};
use carapace_core::model::NodeKey;
use carapace_core::model::{
    Domain, Element, Element3, ElementError, ElementFailure, ElementForce, ElementOps, LimitKind,
    LimitStateConfig, LoadPatternId, LoadSeries, Node3Id, NodeId, NDF, PLANAR_NDIM, SPATIAL_NDF,
    SPATIAL_NDIM,
};
use serde::Serialize;
use std::collections::HashMap;
use std::sync::Arc;

use super::diagnostics::{
    algorithm_name, attempt_detail, AttemptDetail, CostDetail, DiagnosticsSpec, InStepDetail,
    StepEventDetail, VerdictDetail,
};
use super::error::ModelErrorDetail;
use super::model_output::ModelOutput;
use super::sequence::{
    DampingStiffnessSpec, EmbeddedBarQuantity, FiberResponseKind, GaussQuantity,
    ModalDampingAnchors,
};
use super::tables::ElementKind;

/// Shared by `record_sample`'s `Static`/`Transient` arms: resolves a
/// `ResolvedRecorder::Fiber` against whatever `element`'s current fiber
/// state is, or `None` if that element has no fiber section at all
/// (`Domain::element_fiber_responses`'s doc comment) or `point`/`fiber`
/// is out of range for it — the same graceful-skip handling `ModeShape`'s
/// out-of-range `mode` gets, since neither can be checked before the
/// analysis actually runs.
fn fiber_value(
    responses: &[Vec<(f64, f64)>],
    point: u32,
    fiber: u32,
    response: FiberResponseKind,
) -> Option<f64> {
    let &(strain, stress) = responses.get(point as usize)?.get(fiber as usize)?;
    Some(match response {
        FiberResponseKind::Strain => strain,
        FiberResponseKind::Stress => stress,
    })
}

fn wall_pier_value<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    element: E::Id,
    pier: u32,
    quantity: super::sequence::StudWallQuantity,
    progress: f64,
) -> Option<f64>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let p = domain
        .element_stud_wall_response(element, progress)?
        .piers
        .get(pier as usize)
        .copied()?;
    Some(match quantity {
        super::sequence::StudWallQuantity::Q => p.q,
        super::sequence::StudWallQuantity::Gamma => p.gamma,
        super::sequence::StudWallQuantity::MomentBase => p.moment_base,
        super::sequence::StudWallQuantity::MomentTop => p.moment_top,
        super::sequence::StudWallQuantity::ChordLeft => p.chords[0],
        super::sequence::StudWallQuantity::ChordRight => p.chords[1],
    })
}

fn diaphragm_bay_value<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    element: E::Id,
    bay: u32,
    quantity: super::sequence::WallBayQuantity,
) -> Option<f64>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let response = domain.element_diaphragm_response(element)?;
    let b = response.bays.get(bay as usize)?;
    Some(match quantity {
        super::sequence::WallBayQuantity::Q => b.q,
        super::sequence::WallBayQuantity::Gamma => b.gamma,
    })
}

/// Principal values `(v1, v2, theta)` of a plane tensor `[x, y, xy]`, `v1 >= v2`, with `theta` the
/// counter-clockwise angle from global x to the `v1` direction. `shear_is_engineering` is true for
/// strain, whose `xy` is `gamma = 2 * eps_xy`.
fn principal(values: [f64; 3], shear_is_engineering: bool) -> [f64; 3] {
    let half_shear = if shear_is_engineering {
        values[2] / 2.0
    } else {
        values[2]
    };
    let average = (values[0] + values[1]) / 2.0;
    let radius = ((values[0] - values[1]) / 2.0).hypot(half_shear);
    let theta = 0.5 * (2.0 * half_shear).atan2(values[0] - values[1]);
    [average + radius, average - radius, theta]
}

fn gauss_value<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    element: E::Id,
    point: u32,
    quantity: GaussQuantity,
    component: u8,
) -> Option<f64>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    if let Some(responses) = domain.element_shell_responses(element) {
        let response = responses.get(point as usize)?;
        let values = match quantity {
            GaussQuantity::Strain => response.strain,
            GaussQuantity::Stress => response.resultant,
            GaussQuantity::PrincipalStrain
            | GaussQuantity::PrincipalStress
            | GaussQuantity::Kc2 => return None,
        };
        return values.get(component as usize).copied();
    }
    if quantity == GaussQuantity::Kc2 {
        return (component == 0)
            .then(|| domain.element_gauss_kc2(element, point as usize))
            .flatten();
    }
    let response = *domain
        .element_gauss_responses(element)?
        .get(point as usize)?;
    let values = match quantity {
        GaussQuantity::Strain => response.strain,
        GaussQuantity::Stress => response.stress,
        GaussQuantity::PrincipalStrain => principal(response.strain, true),
        GaussQuantity::PrincipalStress => principal(response.stress, false),
        GaussQuantity::Kc2 => unreachable!("handled above"),
    };
    values.get(component as usize).copied()
}

/// `Domain::element_fiber_responses`: per integration point, per fiber `(strain, stress)`.
type FiberResponses = Vec<Vec<(f64, f64)>>;

/// Every node's reaction (`Domain::reactions_all`).
type Reactions<NId, const NDOF: usize> = slotmap::SecondaryMap<NId, [f64; NDOF]>;

/// One sample of every scalar and bulk recorder from `domain` at `progress`: a static or transient step, or the
/// reset state a stage after a `Reset` records as its initial row (`dynamic`: a transient stage, whose velocity
/// and acceleration recorders read the nodes). `reactions` gives every node's reaction (with the ground-motion
/// inertial load in a transient stage); it runs once per sample, and only if a recorder reads reactions. It runs
/// before any row is written, so its `Err` leaves every batch as it was.
///
/// Per-element results are computed once per element per sample, not once per recorder: recorders of one element
/// are adjacent in a typical recorder list (all end-force components, all fibers of a section), so each keeps the
/// last element it evaluated.
#[allow(clippy::too_many_arguments)]
fn sample_domain<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    progress: f64,
    dynamic: bool,
    reactions: &dyn Fn() -> Result<Reactions<NId, NDOF>, ElementError>,
    recorders: &[ResolvedRecorder<NId, E::Id>],
    batches: &mut [Vec<(f64, f64)>],
    bulks: &[ResolvedBulk<NId, E::Id>],
    bulk_out: &mut [(Vec<f64>, Vec<f64>)],
) -> Result<(), ElementError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let reads_reactions = recorders
        .iter()
        .any(|r| matches!(r, ResolvedRecorder::Reaction { .. }))
        || bulks.iter().any(|b| {
            matches!(b.source, BulkSource::Nodes)
                && b.quantity == super::sequence::BulkQuantity::Reaction
        });
    let reactions = if reads_reactions {
        reactions()?
    } else {
        Reactions::new()
    };
    let mut end_force: Option<(E::Id, ElementForce)> = None;
    let mut fibers: Option<(E::Id, Option<FiberResponses>)> = None;
    for (recorder, batch) in recorders.iter().zip(batches.iter_mut()) {
        let value = match *recorder {
            ResolvedRecorder::StudWallPier {
                element,
                pier,
                quantity,
            } => wall_pier_value(domain, element, pier, quantity, progress),
            ResolvedRecorder::StudWallBase { element, component } => domain
                .element_stud_wall_response(element, progress)
                .map(|r| r.base[component as usize]),
            ResolvedRecorder::DiaphragmBay {
                element,
                bay,
                quantity,
            } => diaphragm_bay_value(domain, element, bay, quantity),
            ResolvedRecorder::NodeDisp { node, dof } => {
                Some(domain.node(node).displacement[dof as usize])
            }
            ResolvedRecorder::NodeDifference {
                node,
                other_node,
                dof,
            } => Some(
                domain.node(node).displacement[dof as usize]
                    - other_node.map_or(0., |n| domain.node(n).displacement[dof as usize]),
            ),
            ResolvedRecorder::ElementForce { element, component } => {
                if end_force.as_ref().is_none_or(|(id, _)| *id != element) {
                    end_force = Some((element, domain.element_end_force(element, progress)));
                }
                end_force
                    .as_ref()
                    .map(|(_, force)| force[component as usize])
            }
            ResolvedRecorder::ElementLoad { element, component } => {
                Some(domain.element_load_component(element, progress, component as usize))
            }
            ResolvedRecorder::Reaction { node, dof } => Some(reactions[node][dof as usize]),
            ResolvedRecorder::Fiber {
                element,
                point,
                fiber,
                response,
            } => {
                if fibers.as_ref().is_none_or(|(id, _)| *id != element) {
                    fibers = Some((element, domain.element_fiber_responses(element)));
                }
                fibers
                    .as_ref()
                    .and_then(|(_, all)| all.as_ref())
                    .and_then(|all| fiber_value(all, point, fiber, response))
            }
            ResolvedRecorder::GaussPoint {
                element,
                point,
                quantity,
                component,
            } => gauss_value(domain, element, point, quantity, component),
            ResolvedRecorder::EmbeddedBar { element, quantity } => {
                embedded_bar_value(domain, element, quantity)
            }
            ResolvedRecorder::NodeVel { node, dof } if dynamic => {
                Some(domain.node(node).velocity[dof as usize])
            }
            ResolvedRecorder::NodeAccel { node, dof } if dynamic => {
                Some(domain.node(node).acceleration[dof as usize])
            }
            ResolvedRecorder::NodeVel { .. }
            | ResolvedRecorder::NodeAccel { .. }
            | ResolvedRecorder::ModeShape { .. }
            | ResolvedRecorder::Bulk { .. } => None,
        };
        if let Some(value) = value {
            batch.push((progress, value));
        }
    }
    for (bulk, (frames, values)) in bulks.iter().zip(bulk_out.iter_mut()) {
        frames.push(progress);
        append_bulk_values(domain, bulk, progress, dynamic, &reactions, values);
    }
    Ok(())
}

/// Appends one frame of `bulk`'s values (row, then point, then component order). A value the
/// model cannot produce (it never happens for a decoded recorder) is `NaN`, so frames keep their
/// width. `dynamic` is false outside a `Transient` stage, where velocity and acceleration read `0`.
fn append_bulk_values<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    bulk: &ResolvedBulk<NId, E::Id>,
    progress: f64,
    dynamic: bool,
    reactions: &Reactions<NId, NDOF>,
    out: &mut Vec<f64>,
) where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    use super::sequence::BulkQuantity;
    let nan_frame = |out: &mut Vec<f64>| {
        out.extend(std::iter::repeat_n(
            f64::NAN,
            (bulk.points * bulk.components) as usize,
        ))
    };
    match bulk.source {
        BulkSource::Nodes => match bulk.quantity {
            BulkQuantity::Reaction => {
                out.extend(bulk.nodes.iter().flat_map(|&node| reactions[node]))
            }
            BulkQuantity::Velocity | BulkQuantity::Acceleration if !dynamic => {
                out.extend(std::iter::repeat_n(0.0, bulk.nodes.len() * NDOF))
            }
            quantity => {
                for &node in &bulk.nodes {
                    let node = domain.node(node);
                    out.extend_from_slice(match quantity {
                        BulkQuantity::Velocity => &node.velocity,
                        BulkQuantity::Acceleration => &node.acceleration,
                        _ => &node.displacement,
                    });
                }
            }
        },
        BulkSource::EndForce => {
            for force in domain.element_end_forces(&bulk.elements, progress) {
                let force = force.as_slice();
                if force.len() == bulk.components as usize {
                    out.extend_from_slice(force);
                } else {
                    nan_frame(out);
                }
            }
        }
        BulkSource::WallMembers => {
            for &element in &bulk.elements {
                match domain.element_stud_wall_response(element, progress) {
                    Some(r)
                        if 4 + 3
                            * (r.studs.len()
                                + r.jacks.len()
                                + r.cripples.len()
                                + r.header.len())
                            == bulk.components as usize =>
                    {
                        out.extend([
                            r.studs.len() as f64,
                            r.jacks.len() as f64,
                            r.cripples.len() as f64,
                        ]);
                        for s in &r.studs {
                            out.extend([s.x, s.bottom, s.top]);
                        }
                        for m in r.jacks.iter().chain(&r.cripples) {
                            out.extend([m.x, m.axial, m.axial]);
                        }
                        out.push(r.header.len() as f64);
                        for h in &r.header {
                            out.extend([h.x, h.shear, h.moment]);
                        }
                    }
                    _ => nan_frame(out),
                }
            }
        }
        BulkSource::Nonlinearity => {
            let probes = domain.probe_elements(&bulk.elements);
            for probe in probes {
                match probe {
                    Some(p) => out.extend([p.tangent_ratio, f64::from(p.regime as u8)]),
                    None => out.extend([f64::NAN, f64::NAN]),
                }
            }
        }
        BulkSource::Joists => {
            for &element in &bulk.elements {
                match domain.element_joist_floor_response(element, progress) {
                    Some(r) if joist_columns(&r) == bulk.components as usize => {
                        for j in &r.joists {
                            out.extend([j.max_moment, j.min_moment, j.max_shear, j.max_deflection]);
                            for g in &j.segments {
                                out.extend([g.moment, g.shear, g.q]);
                            }
                        }
                    }
                    _ => nan_frame(out),
                }
            }
        }
        BulkSource::Load => {
            for &element in &bulk.elements {
                for component in 0..bulk.components as usize {
                    out.push(domain.element_load_component(element, progress, component));
                }
            }
        }
        BulkSource::Shell => {
            for &element in &bulk.elements {
                let Some(responses) = domain.element_shell_responses(element) else {
                    nan_frame(out);
                    continue;
                };
                for point in 0..bulk.points as usize {
                    match responses.get(point) {
                        Some(r) => {
                            out.extend_from_slice(if bulk.quantity == BulkQuantity::Stress {
                                &r.resultant
                            } else {
                                &r.strain
                            })
                        }
                        None => out.extend(std::iter::repeat_n(f64::NAN, bulk.components as usize)),
                    }
                }
            }
        }
        BulkSource::ZeroLengths => {
            for &element in &bulk.elements {
                let value =
                    domain
                        .element_zero_length_response(element)
                        .map(|(deformation, force)| {
                            if bulk.quantity == BulkQuantity::Deformation {
                                deformation
                            } else {
                                force
                            }
                        });
                out.push(value.unwrap_or(f64::NAN));
            }
        }
        BulkSource::Bars => {
            let quantity = match bulk.quantity {
                BulkQuantity::AxialForce => EmbeddedBarQuantity::AxialForce,
                BulkQuantity::Strain => EmbeddedBarQuantity::Strain,
                BulkQuantity::Stress => EmbeddedBarQuantity::Stress,
                _ => EmbeddedBarQuantity::Ruptured,
            };
            for &element in &bulk.elements {
                out.push(embedded_bar_value(domain, element, quantity).unwrap_or(f64::NAN));
            }
        }
        BulkSource::Gauss if bulk.quantity == BulkQuantity::Kc2 => {
            for &element in &bulk.elements {
                for point in 0..bulk.points as usize {
                    out.push(domain.element_gauss_kc2(element, point).unwrap_or(f64::NAN));
                }
            }
        }
        BulkSource::Gauss => {
            for &element in &bulk.elements {
                let responses = domain.element_gauss_responses(element);
                for point in 0..bulk.points as usize {
                    let frame = responses
                        .as_ref()
                        .and_then(|r| r.get(point))
                        .map(|response| match bulk.quantity {
                            BulkQuantity::Stress => response.stress,
                            BulkQuantity::PrincipalStrain => principal(response.strain, true),
                            BulkQuantity::PrincipalStress => principal(response.stress, false),
                            _ => response.strain,
                        })
                        .unwrap_or([f64::NAN; 3]);
                    out.extend_from_slice(&frame);
                }
            }
        }
    }
}

fn embedded_bar_value<const NDIM: usize, const NDOF: usize, NId, E>(
    domain: &Domain<NDIM, NDOF, NId, E>,
    element: E::Id,
    quantity: EmbeddedBarQuantity,
) -> Option<f64>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let (force, strain, stress, ruptured) = domain.element_embedded_bar_response(element)?;
    Some(match quantity {
        EmbeddedBarQuantity::AxialForce => force,
        EmbeddedBarQuantity::Strain => strain,
        EmbeddedBarQuantity::Stress => stress,
        EmbeddedBarQuantity::Ruptured => f64::from(ruptured),
    })
}

/// `AnalysisError`'s fields, restated so `advance`'s result doesn't need to
/// name `carapace_core`'s error type directly — kept in the same tagged-
/// variant style.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum AnalysisErrorDetail {
    FailedToConverge {
        step: usize,
    },
    SingularSystem,
    InvalidConstraint,
    InvalidModeCount {
        requested: usize,
        free_dofs: usize,
    },
    /// A configuration value is out of range or unsupported in combination
    /// (`field` is its wire spelling). Decode rejects these up front; this
    /// covers anything only detectable once the model is known (e.g. a
    /// missing rotation scale for a model with rotational DOFs).
    InvalidOption {
        field: &'static str,
    },
    /// Arc length found an unfrozen `path` load series.
    UnsupportedLoadSeries,
    /// Arc length has no reference load to continue.
    ZeroLoadSensitivity,
    /// Arc length must start from equilibrium; `measure` is the force-test
    /// measure at entry.
    InitialStateNotInEquilibrium {
        measure: f64,
    },
    /// The first arc-length tangent is singular and no seed was given.
    MissingSeedDirection,
    /// Every arc-length attempt for `step` failed.
    CutbacksExhausted {
        step: usize,
        attempts: usize,
        radius: f64,
        last_failure: ArcFailureDetail,
    },
    /// An arc-length stop criterion already ended the stage.
    ContinuationComplete,
    /// The model failed `core`'s `Domain::validate` when the stage started,
    /// for example a nodal load registered by this stage on a DOF nothing
    /// uses.
    InvalidModel {
        error: ModelErrorDetail,
    },
    /// `core::AnalysisError::LoadControlExhausted`: a `loadControlCutbacks`
    /// stage halved its increment down to `minIncrement` and still failed
    /// to converge. `acceptedLoadFactor` is the last *committed* pseudo-time
    /// (from an earlier successful step, if any).
    LoadControlExhausted {
        step: usize,
        accepted_load_factor: f64,
    },
    /// `core::AnalysisError::ElementFailed`: element `element` (its index in
    /// the wire element order) could not determine its own state, so the
    /// step was rejected and nothing was committed. A `loadControlCutbacks`
    /// stage retries it like a non-converged step.
    ElementFailed {
        element: usize,
        failure: ElementFailureDetail,
    },
}

/// `core::ElementFailure`, restated for the wire.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum ElementFailureDetail {
    /// A force-based beam's internal state determination did not converge
    /// even after splitting the increment into `subdivisions` sub-steps.
    StateDetermination { subdivisions: usize },
}

impl From<ElementFailure> for ElementFailureDetail {
    fn from(failure: ElementFailure) -> Self {
        match failure {
            ElementFailure::StateDetermination { subdivisions } => {
                Self::StateDetermination { subdivisions }
            }
        }
    }
}

/// `core::ArcFailure`, restated for the wire.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub enum ArcFailureDetail {
    NotConverged,
    Stagnated,
    NoDescent,
    NonFinite,
    SingularSystem,
    InaccurateSolve,
    BranchOrientation,
    DegenerateConstraint,
    ElementState,
}

impl From<ArcFailure> for ArcFailureDetail {
    fn from(failure: ArcFailure) -> Self {
        match failure {
            ArcFailure::NotConverged => Self::NotConverged,
            ArcFailure::Stagnated => Self::Stagnated,
            ArcFailure::NoDescent => Self::NoDescent,
            ArcFailure::NonFinite => Self::NonFinite,
            ArcFailure::SingularSystem => Self::SingularSystem,
            ArcFailure::InaccurateSolve => Self::InaccurateSolve,
            ArcFailure::BranchOrientation => Self::BranchOrientation,
            ArcFailure::DegenerateConstraint => Self::DegenerateConstraint,
            ArcFailure::ElementState => Self::ElementState,
        }
    }
}

/// `core::ArcStepInfo` for the last accepted arc-length step of an
/// `advance()` call (`StepOutcome::continuation`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ContinuationDetail {
    pub radius: f64,
    pub next_radius: f64,
    pub retries: usize,
    pub corrector_solves: usize,
    pub factorizations: usize,
    pub force_measure: f64,
    pub arc_error: f64,
    pub chord_length: f64,
    pub det_sign: Option<i8>,
    pub bifurcation_suspected: bool,
    pub displacement_scale: f64,
    pub rotation_scale: Option<f64>,
    pub stop: Option<ContinuationStopDetail>,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ContinuationStopDetail {
    pub reason: StopReasonDetail,
    pub landed_exactly: bool,
    pub overshoot: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub enum StopReasonDetail {
    DisplacementTarget,
    LoadFactorTarget,
    LoadFactorZeroCrossing,
    ChordLength,
    StepCount,
    /// `core::analysis::StopReason::MaterialLimit` (CSFM plan §2.5 point
    /// 3), requested by `stop.materialLimit`.
    MaterialLimit,
}

impl From<ArcStepInfo> for ContinuationDetail {
    fn from(info: ArcStepInfo) -> Self {
        Self {
            radius: info.radius,
            next_radius: info.next_radius,
            retries: info.retries,
            corrector_solves: info.corrector_solves,
            factorizations: info.factorizations,
            force_measure: info.force_measure,
            arc_error: info.arc_error,
            chord_length: info.chord_length,
            det_sign: info.det_sign,
            bifurcation_suspected: info.bifurcation_suspected,
            displacement_scale: info.displacement_scale,
            rotation_scale: info.rotation_scale,
            stop: info.stop.map(|stop| ContinuationStopDetail {
                reason: match stop.reason {
                    StopReason::DisplacementTarget => StopReasonDetail::DisplacementTarget,
                    StopReason::LoadFactorTarget => StopReasonDetail::LoadFactorTarget,
                    StopReason::LoadFactorZeroCrossing => StopReasonDetail::LoadFactorZeroCrossing,
                    StopReason::ChordLength => StopReasonDetail::ChordLength,
                    StopReason::StepCount => StopReasonDetail::StepCount,
                    StopReason::MaterialLimit => StopReasonDetail::MaterialLimit,
                },
                landed_exactly: stop.landed_exactly,
                overshoot: stop.overshoot,
            }),
        }
    }
}

impl From<AnalysisError> for AnalysisErrorDetail {
    fn from(error: AnalysisError) -> Self {
        match error {
            AnalysisError::FailedToConverge { step } => {
                AnalysisErrorDetail::FailedToConverge { step }
            }
            AnalysisError::SingularSystem => AnalysisErrorDetail::SingularSystem,
            AnalysisError::InvalidConstraint => AnalysisErrorDetail::InvalidConstraint,
            AnalysisError::InvalidModeCount {
                requested,
                free_dofs,
            } => AnalysisErrorDetail::InvalidModeCount {
                requested,
                free_dofs,
            },
            AnalysisError::InvalidOption { field } => AnalysisErrorDetail::InvalidOption { field },
            AnalysisError::UnsupportedLoadSeries => AnalysisErrorDetail::UnsupportedLoadSeries,
            AnalysisError::ZeroLoadSensitivity => AnalysisErrorDetail::ZeroLoadSensitivity,
            AnalysisError::InitialStateNotInEquilibrium { measure } => {
                AnalysisErrorDetail::InitialStateNotInEquilibrium { measure }
            }
            AnalysisError::MissingSeedDirection => AnalysisErrorDetail::MissingSeedDirection,
            AnalysisError::CutbacksExhausted {
                step,
                attempts,
                radius,
                last_failure,
            } => AnalysisErrorDetail::CutbacksExhausted {
                step,
                attempts,
                radius,
                last_failure: last_failure.into(),
            },
            AnalysisError::ContinuationComplete => AnalysisErrorDetail::ContinuationComplete,
            AnalysisError::InvalidModel(error) => AnalysisErrorDetail::InvalidModel {
                error: error.into(),
            },
            AnalysisError::LoadControlExhausted {
                step,
                accepted_load_factor,
            } => AnalysisErrorDetail::LoadControlExhausted {
                step,
                accepted_load_factor,
            },
            AnalysisError::ElementFailed { element, failure } => {
                AnalysisErrorDetail::ElementFailed {
                    element,
                    failure: failure.into(),
                }
            }
        }
    }
}

/// A `RecorderSpec` resolved against a decoded `Domain` —
/// real node/element ID handles instead of wire-format table indices.
/// Generic over the profile's ID types so one definition serves both
/// `Session2` (`NodeId`/`ElementId`) and `Session3`
/// (`Node3Id`/`Element3Id`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ResolvedRecorder<NId, EId> {
    StudWallPier {
        element: EId,
        pier: u32,
        quantity: super::sequence::StudWallQuantity,
    },
    StudWallBase {
        element: EId,
        component: super::sequence::StudWallBaseComponent,
    },
    DiaphragmBay {
        element: EId,
        bay: u32,
        quantity: super::sequence::WallBayQuantity,
    },
    NodeDifference {
        node: NId,
        other_node: Option<NId>,
        dof: u8,
    },
    NodeDisp {
        node: NId,
        dof: u8,
    },
    /// Only meaningful during a `Transient` stage (`RecorderSpec::NodeVel`'s
    /// doc comment) — a `Static`/`Modal` stage's `record_sample` skips it.
    NodeVel {
        node: NId,
        dof: u8,
    },
    NodeAccel {
        node: NId,
        dof: u8,
    },
    ElementForce {
        element: EId,
        component: u8,
    },
    /// See `RecorderSpec::ElementLoad`; skipped during `Modal`.
    ElementLoad {
        element: EId,
        component: u8,
    },
    /// Only meaningful during a `Modal` stage (`RecorderSpec::ModeShape`'s
    /// doc comment).
    ModeShape {
        mode: u32,
        node: NId,
        dof: u8,
    },
    /// Valid during `Static`/`Transient` (`RecorderSpec::Reaction`'s doc
    /// comment); skipped during `Modal`.
    Reaction {
        node: NId,
        dof: u8,
    },
    /// Valid during `Static`/`Transient` (`RecorderSpec::Fiber`'s doc
    /// comment); skipped during `Modal`.
    Fiber {
        element: EId,
        point: u32,
        fiber: u32,
        response: super::sequence::FiberResponseKind,
    },
    /// Valid during `Static`/`Transient` (`RecorderSpec::GaussPoint`'s doc
    /// comment); skipped during `Modal`.
    GaussPoint {
        element: EId,
        point: u32,
        quantity: super::sequence::GaussQuantity,
        component: u8,
    },
    /// Valid during `Static`/`Transient` (`RecorderSpec::EmbeddedBar`'s doc comment); `element`
    /// is the segment's `EmbeddedBar` element.
    EmbeddedBar {
        element: EId,
        quantity: super::sequence::EmbeddedBarQuantity,
    },
    /// Index into `ModelSession::bulks`; contributes no scalar sample.
    Bulk {
        bulk: u32,
    },
}

impl From<LimitKind> for LimitKindDetail {
    fn from(kind: LimitKind) -> Self {
        match kind {
            LimitKind::ConcreteCrushing => LimitKindDetail::ConcreteCrushing,
            LimitKind::ConcreteTensileStrain => LimitKindDetail::ConcreteTensileStrain,
            LimitKind::RebarRupture => LimitKindDetail::RebarRupture,
            LimitKind::RebarStrainLimit => LimitKindDetail::RebarStrainLimit,
            LimitKind::BondSlip => LimitKindDetail::BondSlip,
            LimitKind::AnchorageSlip => LimitKindDetail::AnchorageSlip,
        }
    }
}

/// A decoded `RecorderSpec::Bulk`.
pub(super) struct ResolvedBulk<NId, EId> {
    pub recorder_index: usize,
    pub elements: Vec<EId>,
    /// The `nodes` table's rows (empty for an element table).
    pub nodes: Vec<NId>,
    pub points: u32,
    pub components: u32,
    pub quantity: super::sequence::BulkQuantity,
    pub source: BulkSource,
    pub emitted: u32,
}

/// Where a bulk recorder reads each row's values.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BulkSource {
    Nodes,
    /// Continuum Gauss points (`element_gauss_responses`, or `kc2`).
    Gauss,
    /// Shell Gauss points (`element_shell_responses`).
    Shell,
    Bars,
    ZeroLengths,
    EndForce,
    Load,
    /// Stud-wall framing members (`BulkQuantity::MemberForce`).
    WallMembers,
    /// Joist floor joists (`BulkQuantity::Joists`).
    Joists,
    /// `ElementOps::probe` (`BulkQuantity::Nonlinearity`).
    Nonlinearity,
}

impl<NId, EId> ResolvedBulk<NId, EId> {
    /// Rows per frame: the nodes of a `nodes` table, else the elements.
    pub fn count(&self) -> usize {
        self.nodes.len().max(self.elements.len())
    }
}

pub(super) struct CompiledStage<NId, EId, Load> {
    pub id: String,
    pub steps: u32,
    pub kind: CompiledStageKind<NId>,
    /// Registered on the `Domain` only when this stage starts — see
    /// `tables::NodalLoadTable::stage`.
    pub pending_nodal_loads: Vec<(LoadPatternId, NId, usize, f64)>,
    pub pending_element_loads: Vec<(LoadPatternId, EId, Load)>,
}

pub(super) enum CompiledStageKind<NId> {
    Static {
        integrator: Integrator<NId>,
        algorithm: Algorithm,
        convergence: ConvergenceTest,
        hold_patterns_after: Vec<LoadPatternId>,
    },
    /// A single eigensolve, not an iterative loop — `CompiledStage::steps`
    /// is always `1` for this kind (`decode.rs`'s `compile_stages`).
    Modal {
        num_modes: usize,
    },
    /// An eigensolve, then one step per mode (`StageSpec::ResponseSpectrum`).
    ResponseSpectrum {
        num_modes: usize,
        direction: usize,
        series: LoadSeries,
        scale: f64,
    },
    /// Swaps the domain for its as-built copy (`ModelSession::pristine`); `steps` is `0`.
    Reset,
    /// Installs the staged stud walls' sheathing; `steps` is `0`.
    InstallSheathing,
    InstallStaged,
    Transient {
        algorithm: Algorithm,
        convergence: ConvergenceTest,
        damping: RayleighDamping,
        modal_anchors: Option<ModalDampingAnchors>,
        dt: f64,
        ground_motions: Vec<GroundMotion>,
        initial_acceleration: InitialAcceleration,
        recovery: Option<Recovery>,
    },
}

enum StageRunner<const NDIM: usize, const NDOF: usize, NId, E>
where
    NId: NodeKey + Copy,
    E: ElementOps<NDIM, NDOF, NId> + Clone,
    E::Load: Clone,
{
    Static {
        analysis: Analysis<NDIM, NDOF, NId, E>,
        steps_remaining: u32,
    },
    /// `modal_analysis` already ran (in `start_current_stage`) by the time
    /// this variant exists — there's no `core` type to iteratively step
    /// the way `Analysis`/`TransientAnalysis` are, so this just holds the
    /// domain (handed back to `finish_current_stage`, exactly like
    /// `Analysis::into_domain` does for the other two kinds) alongside the
    /// already-computed modes.
    Modal {
        domain: Domain<NDIM, NDOF, NId, E>,
        modes: Arc<Vec<Mode>>,
        shapes_from: Option<usize>,
        steps_remaining: u32,
    },
    Transient {
        analysis: TransientAnalysis<NDIM, NDOF, NId, E>,
        steps_remaining: u32,
    },
    /// The stage's domain, untouched, with its modes and each mode's amplitude (`Gamma Sa scale /
    /// omega^2`); `state` is the as-built copy the last step imposed its mode on, what it records.
    ResponseSpectrum {
        domain: Domain<NDIM, NDOF, NId, E>,
        modes: Arc<Vec<Mode>>,
        shapes_from: Option<usize>,
        amplitudes: Vec<f64>,
        state: Option<Domain<NDIM, NDOF, NId, E>>,
        next: usize,
        steps_remaining: u32,
    },
    /// The restored domain, handed to the next stage by `finish_current_stage`.
    Reset {
        domain: Domain<NDIM, NDOF, NId, E>,
        steps_remaining: u32,
    },
}

/// The modes of an eigenproblem and the stage that solved it, which reports their shapes.
struct SolvedModes {
    key: ModalKey,
    modes: Arc<Vec<Mode>>,
    stage: usize,
}

/// The model's lowest `num_modes` modes for stage `stage`: those of the last solve when stiffness, mass and count are all
/// unchanged (with the stage that solved them), else solved now and kept. `unchanged` says the last solve is known to be this
/// model's, so `K` need not be assembled to compare.
fn solve_modes<const NDIM: usize, const NDOF: usize, NId, E>(
    solved: &mut Option<SolvedModes>,
    domain: &mut Domain<NDIM, NDOF, NId, E>,
    num_modes: usize,
    stage: usize,
    unchanged: bool,
) -> Result<(Arc<Vec<Mode>>, Option<usize>), AnalysisError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    let key = match solved {
        Some(s) if unchanged => s.key,
        _ => modal_key(domain)?,
    };
    if let Some(s) = solved
        .as_ref()
        .filter(|s| s.key == key && s.modes.len() == num_modes)
    {
        return Ok((s.modes.clone(), Some(s.stage)));
    }
    *solved = None;
    let modes = Arc::new(modal_analysis(domain, num_modes)?);
    *solved = Some(SolvedModes {
        key,
        modes: modes.clone(),
        stage,
    });
    Ok((modes, None))
}

/// `advance`'s result — `{ done, stageComplete, stepsTaken,
/// progressSnapshot, recorderBatch? }`, minus the parts that
/// are the worker/JS boundary's job (`progressSnapshot`'s throttling,
/// `recorderBatch`'s `response_blocks` byte layout): `load_factor` here is
/// the raw signal those would be built from — for a `Static` stage the
/// integrator's load factor, for a `Transient` stage the elapsed time
/// (`TransientAnalysis::time`), and for a `Modal` stage always `0.0` (a
/// single eigensolve has no comparable incremental progress scalar; read
/// `Mode::frequency` from a `ModeShape` recorder's batch instead). `error`,
/// once set, is sticky — later stages are not attempted, matching "a
/// stage's `AnalysisError` stops the sequence".
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct StepOutcome {
    pub done: bool,
    pub stage_complete: bool,
    pub steps_taken: u32,
    pub load_factor: f64,
    pub error: Option<AnalysisErrorDetail>,
    /// Diagnostics of the last accepted arc-length step this call took
    /// (radius, retries, solves, chord length, determinant sign, stop
    /// criterion), or `None` when it took none. With arc length the load
    /// factor can decrease and repeat, so samples are ordered by their
    /// sample index, never by load factor.
    pub continuation: Option<ContinuationDetail>,
    /// Only the samples *this* `advance()` call produced by the scalar recorders, packed: one batch per
    /// recorder that recorded at least one sample this call (every recorder samples every step today, so
    /// in practice none, when no step was taken, or one per non-bulk recorder). The results-storage plan's
    /// (docs/results-storage-indexeddb.md) `recorderBatch`es; the caller assigns `blockIndex` and packs
    /// `data`, since neither concept exists on this side of the wasm boundary.
    pub recorder_samples: RecorderSamples,
    /// This call's `bulk` recorder output, one entry per bulk recorder that recorded a step.
    pub bulk_batches: Vec<BulkBatch>,
    /// For a `Static` stage whose model has a CSFM limit state (any `csfmConcrete` or `csfmRebar`):
    /// one entry per sample the stage recorded this call (every accepted step, plus the initial
    /// state with `header.recordInitial`), naming the controlling material-limit utilization and
    /// where it is. Always empty for a model with no limit state or for other stage kinds.
    pub limit_history: Vec<LimitSample>,
    /// For a `Static` or `Transient` stage: one entry per step this call took, in order, with the
    /// solver work it cost (`progress` is the load factor or the time). They line up with the frames
    /// of `bulkBatches` and the entries of `limitHistory`, except that the initial sample
    /// `header.recordInitial` adds has no step. Empty for other stage kinds.
    pub step_diagnostics: Vec<StepDiagnostic>,
    /// Every attempt at a transient step this call made, in order (`AttemptDetail`): converged ones with their cost
    /// only, failed ones with their iteration record and verdict.
    pub attempts: Vec<AttemptDetail>,
    /// The transient step under way when the call returned: a recovering step returns between its attempts, so a
    /// long one is never silent. `None` between steps.
    pub in_step: Option<InStepDetail>,
    /// At `header.diagnostics: high`, one entry per transient step this call took: what changed among the nonlinear
    /// elements, and the step's time split.
    pub events: Vec<StepEventDetail>,
}

/// What one accepted `Static` or `Transient` step cost.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct StepDiagnostic {
    /// The load factor (or arc-length continuation parameter) the step ended at.
    pub progress: f64,
    /// Newton iterations of the accepted attempt (corrector solves under arc length).
    pub iterations: u32,
    /// Tangent factorizations over the step, failed attempts included.
    pub factorizations: u32,
    /// Present under `loadControlCutbacks` only.
    pub cutback: Option<CutbackDetail>,
    /// Present for a transient step that `recovery` took: it failed at first, or went on in the pieces the step before ended with.
    pub recovery: Option<RecoveryDetail>,
    /// Seconds the step took (0 without a clock: `Session::set_diagnostics_clock`).
    pub seconds: f64,
}

impl StepDiagnostic {
    /// Failed attempts before the step was accepted: halvings under `loadControlCutbacks`, retries under a
    /// transient stage's `recovery` (the results store's `retries`).
    pub fn retries(&self) -> u32 {
        self.cutback.map_or(0, |c| c.retries) + self.recovery.map_or(0, |r| r.failed_attempts)
    }
}

/// How `recovery` took a transient step (`core::RecoveryInfo`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct RecoveryDetail {
    /// Attempts that failed, the first one included.
    pub failed_attempts: u32,
    /// Converged pieces the step was taken in (`1`: a fallback algorithm took it whole).
    pub pieces: u32,
    /// The smallest piece's size.
    pub smallest_dt: f64,
    /// The deepest halving reached (0: no pieces).
    pub deepest_halving: u32,
    /// The halving the step ended at, carried into the next step (0: whole steps again).
    pub end_halving: u32,
    /// The ladder rung of the attempt that converged last (0: the stage's own algorithm, `k`: the `k`-th fallback).
    pub converged_rung: u32,
    /// The step went on in the previous step's pieces, without a whole-step attempt.
    pub carried: bool,
    /// The verdict on the step's last failed attempt.
    pub verdict: Option<VerdictDetail>,
}

/// `loadControlCutbacks` substepping of one step: it asked for `nominalIncrement` and halved
/// `retries` times to land on `acceptedIncrement`; the uncovered remainder is requested again by
/// the next step.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct CutbackDetail {
    pub nominal_increment: f64,
    pub accepted_increment: f64,
    pub retries: u32,
}

/// Which material limit controls (`core::LimitKind`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub enum LimitKindDetail {
    ConcreteCrushing,
    ConcreteTensileStrain,
    RebarRupture,
    RebarStrainLimit,
    BondSlip,
    AnchorageSlip,
}

/// The controlling material-limit utilization at one recorded sample, under the always-on limits
/// (concrete crushing at `|eps_cu2| = 0.0035` and rebar rupture; the optional strain limits are
/// only applied by `stop.materialLimit`). `utilization >= 1` means the limit is reached. The
/// location is element-level: `elementKind` and `elementIndex` are the row in that kind's table
/// (the flat segment index for `embeddedBar`; `modelOutput` maps it to `(bar, segment)`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct LimitSample {
    pub progress: f64,
    pub utilization: f64,
    pub kind: LimitKindDetail,
    pub element_kind: ElementKind,
    pub element_index: u32,
}

/// One bulk recorder's output over the accepted steps of one `advance` call. `values` holds
/// `progress.len()` consecutive frames of `elements * points * components` numbers each, in
/// element, then point, then component order (element = table row, or flat segment index for
/// `embeddedBars`); `progress[i]` is frame `i`'s load factor or time.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct BulkBatch {
    pub recorder_index: usize,
    pub stage_index: usize,
    pub first_sample: u32,
    pub elements: u32,
    pub points: u32,
    pub components: u32,
    /// A `Float64Array` across the wasm boundary (the `advance` binding moves it, not a
    /// `number[]`), so a worker can transfer its buffer.
    #[cfg_attr(feature = "tsify", tsify(type = "Float64Array"))]
    pub progress: Vec<f64>,
    /// A `Float64Array` across the wasm boundary, like `progress`.
    #[cfg_attr(feature = "tsify", tsify(type = "Float64Array"))]
    pub values: Vec<f64>,
}

/// One computed mode of a finished `Modal` stage. `shape` is node-major over every node in the
/// input's node-table order (`shape[node * ndf + dof]`, fixed DOFs `0.0`), M-normalized and
/// sign-fixed so its largest-magnitude entry is positive. `participation[d]` is the modal
/// participation factor `phi^T M r_d` for global translation direction `d`, and `mass_ratio[d]`
/// the effective modal mass `participation^2` as a fraction of `ModalStageResult::total_mass[d]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ModeResult {
    /// Natural circular frequency, rad/time.
    pub frequency: f64,
    pub shape: Vec<f64>,
    pub participation: Vec<f64>,
    pub mass_ratio: Vec<f64>,
}

/// Everything a finished `Modal` stage computed.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ModalStageResult {
    pub stage_index: usize,
    pub stage_id: String,
    /// DOFs per node (the stride of `ModeResult::shape`).
    pub ndf: usize,
    /// Set when an earlier stage solved the same eigenproblem: that stage's `stage_index`. Its modes are this stage's
    /// too, and `shape` is left empty here (a large model's shapes, repeated for every spectrum case, would not fit).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shapes_from: Option<usize>,
    pub modes: Vec<ModeResult>,
    /// `r_d^T M r_d` per translation direction `d`: the mass the mass ratios are relative to.
    pub total_mass: Vec<f64>,
}

/// `Session::modal_results`'s payload: every `Modal` stage that has finished so far, in order.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ModalResultsReport {
    pub stages: Vec<ModalStageResult>,
}

/// The scalar recorders' new samples from one `advance()` call, all recorders in one object of flat
/// arrays: batch `k` is recorder `recorder_index[k]`'s samples `first_sample[k]..` (its own sample count
/// before this call), stored at `offsets[k]..offsets[k + 1]` of `progress` and `values`. `first_sample`
/// plus the batch length gives the sample range a batch covers, so a caller can retry a failed persist
/// without renumbering — the "each `advance()` batch deterministic and identifies its first sample/count"
/// contract from results-storage-indexeddb.md's "Failure and cancellation contract". Every batch of a
/// call belongs to `stage_index` (a call never crosses a stage). Across the wasm boundary the five arrays
/// are typed arrays, each on its own buffer, so a worker can transfer them.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[serde(rename_all = "camelCase")]
pub struct RecorderSamples {
    pub stage_index: usize,
    #[cfg_attr(feature = "tsify", tsify(type = "Uint32Array"))]
    pub recorder_index: Vec<u32>,
    #[cfg_attr(feature = "tsify", tsify(type = "Uint32Array"))]
    pub first_sample: Vec<u32>,
    /// `recorder_index.len() + 1` entries, starting at 0.
    #[cfg_attr(feature = "tsify", tsify(type = "Uint32Array"))]
    pub offsets: Vec<u32>,
    #[cfg_attr(feature = "tsify", tsify(type = "Float64Array"))]
    pub progress: Vec<f64>,
    #[cfg_attr(feature = "tsify", tsify(type = "Float64Array"))]
    pub values: Vec<f64>,
}

impl RecorderSamples {
    fn empty(stage_index: usize) -> Self {
        RecorderSamples {
            stage_index,
            recorder_index: Vec::new(),
            first_sample: Vec::new(),
            offsets: vec![0],
            progress: Vec::new(),
            values: Vec::new(),
        }
    }

    /// Batches in this call.
    pub fn len(&self) -> usize {
        self.recorder_index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.recorder_index.is_empty()
    }

    /// Batch `k` as `(progress, value)` pairs.
    pub fn samples(&self, k: usize) -> Vec<(f64, f64)> {
        let range = self.offsets[k] as usize..self.offsets[k + 1] as usize;
        self.progress[range.clone()]
            .iter()
            .copied()
            .zip(self.values[range].iter().copied())
            .collect()
    }

    /// Every batch unpacked, for native callers that read one recorder at a time.
    pub fn batches(&self) -> Vec<RecorderBatch> {
        (0..self.len())
            .map(|k| RecorderBatch {
                recorder_index: self.recorder_index[k] as usize,
                stage_index: self.stage_index,
                first_sample: self.first_sample[k],
                samples: self.samples(k),
            })
            .collect()
    }
}

/// One batch of `RecorderSamples`, unpacked (native convenience; not part of the wire format).
#[derive(Debug, Clone, PartialEq)]
pub struct RecorderBatch {
    pub recorder_index: usize,
    pub stage_index: usize,
    pub first_sample: u32,
    pub samples: Vec<(f64, f64)>,
}

/// One opaque handle exposed to the caller, chosen once from `ndm` at
/// decode time.
#[derive(Debug)]
pub enum Session {
    D2(Session2),
    D3(Session3),
}

impl Session {
    pub fn advance(&mut self, step_budget: u32) -> StepOutcome {
        match self {
            Session::D2(session) => session.advance(step_budget),
            Session::D3(session) => session.advance(step_budget),
        }
    }

    /// What decoding resolved about the model (embedded-bar segment table and routing).
    pub fn model_output(&self) -> &ModelOutput {
        match self {
            Session::D2(session) => session.model_output(),
            Session::D3(session) => session.model_output(),
        }
    }

    /// Every `Modal` stage finished so far (see `ModalStageResult`).
    pub fn modal_results(&self) -> ModalResultsReport {
        match self {
            Session::D2(session) => session.modal_results(),
            Session::D3(session) => session.modal_results(),
        }
    }

    /// The `AnalysisSequence` stage id `advance` is currently in (or, once
    /// `done`, the id of whichever stage stopped it) — for surfacing which
    /// stage an `error` belongs to, so a failed run can be marked with the error's
    /// structured detail.
    pub fn current_stage_id(&self) -> Option<&str> {
        match self {
            Session::D2(session) => session.current_stage_id(),
            Session::D3(session) => session.current_stage_id(),
        }
    }

    /// Every recorder's columns in a results store (`crate::store`), in recorder order.
    pub fn store_channels(&self) -> Vec<crate::store::StoreChannel> {
        match self {
            Session::D2(session) => session.store_channels(),
            Session::D3(session) => session.store_channels(),
        }
    }

    /// The clock attempt and step seconds are measured on (the host's: `core` reads none). Without one they are 0.
    pub fn set_diagnostics_clock(&mut self, clock: Clock) {
        match self {
            Session::D2(session) => session.diagnostics.clock = Some(clock),
            Session::D3(session) => session.diagnostics.clock = Some(clock),
        }
    }

    /// The level `header.diagnostics` asked for.
    pub fn diagnostics(&self) -> DiagnosticsSpec {
        let level = match self {
            Session::D2(session) => session.diagnostics.level,
            Session::D3(session) => session.diagnostics.level,
        };
        match level {
            carapace_core::analysis::DiagnosticsLevel::High => DiagnosticsSpec::High,
            carapace_core::analysis::DiagnosticsLevel::Normal => DiagnosticsSpec::Normal,
        }
    }
}

fn scalar_recorder_kind<NId, EId>(recorder: &ResolvedRecorder<NId, EId>) -> &'static str {
    match recorder {
        ResolvedRecorder::StudWallPier { .. } => "studWallPier",
        ResolvedRecorder::StudWallBase { .. } => "studWallBase",
        ResolvedRecorder::DiaphragmBay { .. } => "diaphragmBay",
        ResolvedRecorder::NodeDifference { .. } => "nodeDifference",
        ResolvedRecorder::NodeDisp { .. } => "nodeDisp",
        ResolvedRecorder::NodeVel { .. } => "nodeVel",
        ResolvedRecorder::NodeAccel { .. } => "nodeAccel",
        ResolvedRecorder::ElementForce { .. } => "elementForce",
        ResolvedRecorder::ElementLoad { .. } => "elementLoad",
        ResolvedRecorder::ModeShape { .. } => "modeShape",
        ResolvedRecorder::Reaction { .. } => "reaction",
        ResolvedRecorder::Fiber { .. } => "fiber",
        ResolvedRecorder::GaussPoint { .. } => "gaussPoint",
        ResolvedRecorder::EmbeddedBar { .. } => "embeddedBar",
        ResolvedRecorder::Bulk { .. } => "bulk",
    }
}

pub type Session2 = ModelSession<PLANAR_NDIM, NDF, NodeId, Element>;
pub type Session3 = ModelSession<SPATIAL_NDIM, SPATIAL_NDF, Node3Id, Element3>;

pub struct ModelSession<const NDIM: usize, const NDOF: usize, NId, E>
where
    NId: NodeKey + Copy,
    E: ElementOps<NDIM, NDOF, NId> + Clone,
    E::Load: Clone,
{
    domain: Option<Domain<NDIM, NDOF, NId, E>>,
    // Node handles in input node-table order, for `ModeResult::shape`.
    node_ids: Vec<NId>,
    modal_results: Vec<ModalStageResult>,
    // The last eigenproblem solved, for the next modal or response spectrum stage on the same model.
    solved: Option<SolvedModes>,
    // The domain as built, kept only when a `Reset` stage exists.
    pristine: Option<Domain<NDIM, NDOF, NId, E>>,
    // Every `holdPatternsAfter` freeze applied so far, in order, so a `Reset` can re-apply them.
    holds: Vec<(LoadPatternId, f64)>,
    // Set by a `Reset`: `holds` are not yet re-applied, so the next loading stage records the reset state as its
    // initial row (no load acting) and only then freezes them.
    holds_pending: bool,
    // The pseudo-time the next static stage starts from: where the last static stage ended, unless it held its
    // patterns (OpenSees' `loadConst -time 0`), or a reset or transient stage came since (`reset`/`setTime 0`).
    carried_load_factor: f64,
    record_initial: bool,
    stages: Vec<CompiledStage<NId, E::Id, E::Load>>,
    current_stage: usize,
    runner: Option<StageRunner<NDIM, NDOF, NId, E>>,
    load_factor: f64,
    error: Option<AnalysisErrorDetail>,
    recorders: Vec<ResolvedRecorder<NId, E::Id>>,
    // Per-advance only: the last arc-length step's diagnostics.
    continuation: Option<ContinuationDetail>,
    // Per-advance only: cleared at the top of every `advance()` call, drained into that call's
    // `StepOutcome::recorder_samples` at the end. Nothing here survives across calls except the
    // running counts below — this is results-storage-indexeddb.md's "Bound memory" step:
    // `recorder_history`'s old whole-run `Vec<Vec<(f64, f64)>>` is gone.
    current_batch: Vec<Vec<(f64, f64)>>,
    // Total samples emitted so far per recorder, so the next batch's `first_sample` is correct
    // without retaining the samples themselves.
    recorder_sample_counts: Vec<u32>,
    model_output: ModelOutput,
    bulks: Vec<ResolvedBulk<NId, E::Id>>,
    // Per bulk recorder, per-advance only: (progress per frame, flat values).
    current_bulk: Vec<(Vec<f64>, Vec<f64>)>,
    // Per-advance only: one entry per `Static` step taken.
    current_steps: Vec<StepDiagnostic>,
    locations: HashMap<E::Id, (ElementKind, u32)>,
    // Per-advance only, like `current_batch`.
    current_limits: Vec<LimitSample>,
    pub(super) diagnostics: Diagnostics,
    // Per-advance only: every transient attempt, and (high) each step's events.
    current_attempts: Vec<AttemptDetail>,
    current_events: Vec<StepEventDetail>,
    // High, per transient stage: equation -> (node row, dof), and the nonlinear elements with their last regime.
    equation_nodes: Vec<(u32, u8)>,
    regimes: Vec<(E::Id, Option<Regime>)>,
}

impl<const NDIM: usize, const NDOF: usize, NId, E> std::fmt::Debug
    for ModelSession<NDIM, NDOF, NId, E>
where
    NId: NodeKey + Copy,
    E: ElementOps<NDIM, NDOF, NId> + Clone,
    E::Load: Clone,
{
    // `Analysis` (inside `StageRunner`, held via `runner`/`domain`) doesn't
    // derive `Debug`, so this reports the fields useful for a test/error
    // message rather than the full solver state.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ModelSession")
            .field("current_stage", &self.current_stage)
            .field("load_factor", &self.load_factor)
            .field("error", &self.error)
            .finish()
    }
}

impl<const NDIM: usize, const NDOF: usize, NId, E> ModelSession<NDIM, NDOF, NId, E>
where
    NId: NodeKey + Copy,
    E: ElementOps<NDIM, NDOF, NId> + Clone,
    E::Load: Clone,
{
    pub fn model_output(&self) -> &ModelOutput {
        &self.model_output
    }

    pub(super) fn set_model_output(&mut self, model_output: ModelOutput) {
        self.model_output.embedded_bars = model_output.embedded_bars;
    }

    /// Runs the pre-flight checks on the decoded model (`preflight`) into `model_output`.
    pub(super) fn run_preflight(&mut self, facts: &super::preflight::WireFacts) {
        let Some(domain) = self.domain.as_ref() else {
            return;
        };
        let install_stage = self
            .stages
            .iter()
            .position(|s| matches!(s.kind, CompiledStageKind::InstallStaged))
            .map(|i| i as u32);
        let (warnings, install) = super::preflight::check(
            facts,
            domain,
            &self.node_ids,
            &self.locations,
            install_stage,
        );
        self.model_output.warnings = warnings;
        self.model_output.install_state = install;
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn new(
        domain: Domain<NDIM, NDOF, NId, E>,
        node_ids: Vec<NId>,
        stages: Vec<CompiledStage<NId, E::Id, E::Load>>,
        recorders: Vec<ResolvedRecorder<NId, E::Id>>,
        bulks: Vec<ResolvedBulk<NId, E::Id>>,
        locations: HashMap<E::Id, (ElementKind, u32)>,
        record_initial: bool,
        diagnostics: DiagnosticsSpec,
    ) -> Self {
        let pristine = stages
            .iter()
            .any(|stage| {
                matches!(
                    stage.kind,
                    CompiledStageKind::Reset | CompiledStageKind::ResponseSpectrum { .. }
                )
            })
            .then(|| domain.clone());
        let current_batch = vec![Vec::new(); recorders.len()];
        let recorder_sample_counts = vec![0; recorders.len()];
        Self {
            domain: Some(domain),
            node_ids,
            modal_results: Vec::new(),
            solved: None,
            pristine,
            holds: Vec::new(),
            holds_pending: false,
            carried_load_factor: 0.0,
            record_initial,
            stages,
            current_stage: 0,
            runner: None,
            load_factor: 0.0,
            error: None,
            recorders,
            continuation: None,
            current_batch,
            recorder_sample_counts,
            model_output: ModelOutput::default(),
            current_bulk: vec![(Vec::new(), Vec::new()); bulks.len()],
            bulks,
            locations,
            current_limits: Vec::new(),
            current_steps: Vec::new(),
            diagnostics: Diagnostics {
                level: diagnostics.level(),
                clock: None,
            },
            current_attempts: Vec::new(),
            current_events: Vec::new(),
            equation_nodes: Vec::new(),
            regimes: Vec::new(),
        }
    }

    /// The decoded domain with every stage's loads registered (as they are once their stage has started), the
    /// node handles in table order and the element handles by `(kind, row)`: for native callers that run their
    /// own analysis on a decoded model (`building::build`).
    pub(crate) fn into_loaded(mut self) -> LoadedModel<NDIM, NDOF, NId, E> {
        let mut domain = self
            .domain
            .take()
            .expect("domain held before the first stage");
        for stage in &self.stages {
            for &(pattern, node, dof, value) in &stage.pending_nodal_loads {
                domain.add_nodal_load(pattern, node, dof, value);
            }
            for (pattern, element, load) in &stage.pending_element_loads {
                domain.add_element_load(*pattern, *element, *load);
            }
        }
        (domain, self.node_ids, self.locations)
    }

    /// Every recorder's columns in a results store, in recorder order: one column per scalar recorder, a bulk recorder's
    /// `rows × points × components`.
    pub fn store_channels(&self) -> Vec<crate::store::StoreChannel> {
        let mut column = 0u32;
        self.recorders
            .iter()
            .enumerate()
            .map(|(i, recorder)| {
                let (kind, width, shape) = match *recorder {
                    ResolvedRecorder::Bulk { bulk } => {
                        let b = &self.bulks[bulk as usize];
                        let rows = b.count() as u32;
                        (
                            format!("bulk:{:?}", b.quantity),
                            rows * b.points * b.components,
                            Some((rows, b.points, b.components)),
                        )
                    }
                    ref other => (scalar_recorder_kind(other).to_string(), 1, None),
                };
                let channel = crate::store::StoreChannel {
                    recorder: i as u32,
                    kind,
                    column,
                    width,
                    rows: shape.map(|s| s.0),
                    points: shape.map(|s| s.1),
                    components: shape.map(|s| s.2),
                };
                column += width;
                channel
            })
            .collect()
    }

    pub fn modal_results(&self) -> ModalResultsReport {
        ModalResultsReport {
            stages: self.modal_results.clone(),
        }
    }

    pub fn current_stage_id(&self) -> Option<&str> {
        self.stages
            .get(self.current_stage)
            .map(|stage| stage.id.as_str())
    }

    /// Steps up to `step_budget` times, stopping early if the current stage
    /// completes or a step fails. Each call only ever executes up to
    /// `step_budget` steps before returning — the mechanism a worker's
    /// cooperative-cancellation loop is built on (checking a pending cancel
    /// between calls), even though there is no such loop calling this yet.
    pub fn advance(&mut self, step_budget: u32) -> StepOutcome {
        for batch in &mut self.current_batch {
            batch.clear();
        }
        for (progress, values) in &mut self.current_bulk {
            progress.clear();
            values.clear();
        }
        self.current_limits.clear();
        self.current_steps.clear();
        self.current_attempts.clear();
        self.current_events.clear();
        self.continuation = None;

        if self.error.is_none() && self.runner.is_none() && self.current_stage < self.stages.len() {
            self.start_current_stage();
        }
        if self.error.is_some() || self.current_stage >= self.stages.len() {
            return StepOutcome {
                done: true,
                stage_complete: false,
                steps_taken: 0,
                load_factor: self.load_factor,
                error: self.error,
                continuation: None,
                recorder_samples: RecorderSamples::empty(self.current_stage),
                bulk_batches: Vec::new(),
                limit_history: Vec::new(),
                step_diagnostics: Vec::new(),
                attempts: Vec::new(),
                in_step: None,
                events: Vec::new(),
            };
        }

        // Captured before stepping: `finish_current_stage` below advances `current_stage`, but
        // every sample this call records (the stepping loop never starts a new stage mid-call)
        // belongs to the stage active when the call began.
        let stage_index_for_batch = self.current_stage;

        let mut steps_taken = 0;
        let mut stage_complete = false;
        while steps_taken < step_budget {
            if self.steps_remaining() == 0 {
                stage_complete = true;
                break;
            }
            match self.step_once() {
                Ok(true) => {
                    steps_taken += 1;
                    if self.steps_remaining() == 0 {
                        stage_complete = true;
                        break;
                    }
                }
                // A recovering step returns between its attempts, so the caller can report it and cancel.
                Ok(false) => break,
                Err(error) => {
                    self.error = Some(error.into());
                    break;
                }
            }
        }

        let in_step = match self.runner.as_ref() {
            Some(StageRunner::Transient { analysis, .. }) => {
                analysis.in_step().map(|at| InStepDetail {
                    stage_step: at.step as u32,
                    attempts: at.attempts,
                    failed_attempts: at.failed_attempts,
                    halvings: at.halvings,
                    fraction: at.fraction,
                    next_algorithm: algorithm_name(&at.next_algorithm),
                    seconds: self.diagnostics.now() - at.started,
                })
            }
            _ => None,
        };
        if stage_complete {
            self.finish_current_stage();
        }

        let mut recorder_samples = RecorderSamples::empty(stage_index_for_batch);
        let total: usize = self.current_batch.iter().map(Vec::len).sum();
        recorder_samples.progress.reserve_exact(total);
        recorder_samples.values.reserve_exact(total);
        for (recorder_index, (samples, sample_count)) in self
            .current_batch
            .iter()
            .zip(self.recorder_sample_counts.iter_mut())
            .enumerate()
        {
            if samples.is_empty() {
                continue;
            }
            recorder_samples.recorder_index.push(recorder_index as u32);
            recorder_samples.first_sample.push(*sample_count);
            *sample_count += samples.len() as u32;
            for &(progress, value) in samples {
                recorder_samples.progress.push(progress);
                recorder_samples.values.push(value);
            }
            recorder_samples
                .offsets
                .push(recorder_samples.progress.len() as u32);
        }

        let bulk_batches = self
            .bulks
            .iter_mut()
            .zip(&self.current_bulk)
            .filter(|(_, (progress, _))| !progress.is_empty())
            .map(|(bulk, (progress, values))| {
                let first_sample = bulk.emitted;
                bulk.emitted += progress.len() as u32;
                BulkBatch {
                    recorder_index: bulk.recorder_index,
                    stage_index: stage_index_for_batch,
                    first_sample,
                    elements: bulk.count() as u32,
                    points: bulk.points,
                    components: bulk.components,
                    progress: progress.clone(),
                    values: values.clone(),
                }
            })
            .collect();

        StepOutcome {
            done: self.error.is_some() || self.current_stage >= self.stages.len(),
            stage_complete,
            steps_taken,
            load_factor: self.load_factor,
            error: self.error,
            continuation: self.continuation,
            recorder_samples,
            bulk_batches,
            limit_history: self.current_limits.clone(),
            step_diagnostics: self.current_steps.clone(),
            attempts: std::mem::take(&mut self.current_attempts),
            in_step,
            events: std::mem::take(&mut self.current_events),
        }
    }

    fn start_current_stage(&mut self) {
        let stage = &self.stages[self.current_stage];
        let mut domain = self.domain.take().expect("domain held between stages");
        if matches!(stage.kind, CompiledStageKind::Reset) {
            // As-built domain plus every load an earlier stage had registered (loads are
            // registered when their stage starts, so the pristine copy has none). Like OpenSees'
            // `reset`, this reverts the state but not which patterns are held constant (`loadConst`),
            // so a held pattern is applied in full from the first step after the reset. The freezes
            // are re-applied when the next loading stage starts, after it records its initial row:
            // the reset state, with no load acting yet (frozen element loads would otherwise show
            // their fixed-end forces at zero displacement).
            domain = self.pristine.clone().expect("kept for Reset stages");
            for earlier in &self.stages[..self.current_stage] {
                for &(pattern, node, dof, value) in &earlier.pending_nodal_loads {
                    domain.add_nodal_load(pattern, node, dof, value);
                }
                for (pattern, element, load) in &earlier.pending_element_loads {
                    domain.add_element_load(*pattern, *element, *load);
                }
            }
            self.holds_pending = true;
            self.runner = Some(StageRunner::Reset {
                domain,
                steps_remaining: 0,
            });
            self.load_factor = 0.0;
            return;
        }
        // The first loading stage after a reset re-applies the freezes, once it has recorded the reset state as its
        // initial row (a modal stage reads no loads and leaves them pending).
        let after_reset = self.holds_pending
            && !matches!(
                stage.kind,
                CompiledStageKind::Modal { .. } | CompiledStageKind::ResponseSpectrum { .. }
            );
        if after_reset {
            self.holds_pending = false;
            if matches!(stage.kind, CompiledStageKind::InstallSheathing) {
                for &(pattern, factor) in &self.holds {
                    domain.hold_pattern_constant(pattern, factor);
                }
            }
        }
        if matches!(stage.kind, CompiledStageKind::InstallStaged) {
            if after_reset {
                for &(pattern, factor) in &self.holds {
                    domain.hold_pattern_constant(pattern, factor);
                }
            }
            domain.install_staged_elements();
            self.runner = Some(StageRunner::Reset {
                domain,
                steps_remaining: 0,
            });
            self.load_factor = self.carried_load_factor;
            return;
        }
        if matches!(stage.kind, CompiledStageKind::InstallSheathing) {
            // At the committed state, with every pattern at its factor where the next stage starts. A no-step stage, held
            // like a reset's domain until it ends.
            domain.install_stud_wall_sheathing(self.carried_load_factor);
            self.runner = Some(StageRunner::Reset {
                domain,
                steps_remaining: 0,
            });
            self.load_factor = self.carried_load_factor;
            return;
        }
        // An eigensolve changes nothing in the model, so a stage right after one, adding no loads, has the same modes.
        let same_modes = stage.pending_nodal_loads.is_empty()
            && stage.pending_element_loads.is_empty()
            && self.current_stage > 0
            && matches!(
                self.stages[self.current_stage - 1].kind,
                CompiledStageKind::Modal { .. } | CompiledStageKind::ResponseSpectrum { .. }
            );
        for &(pattern, node, dof, value) in &stage.pending_nodal_loads {
            domain.add_nodal_load(pattern, node, dof, value);
        }
        for (pattern, element, load) in &stage.pending_element_loads {
            domain.add_element_load(*pattern, *element, *load);
        }
        if after_reset {
            if self.record_initial {
                let dynamic = matches!(stage.kind, CompiledStageKind::Transient { .. });
                let progress = self.carried_load_factor;
                let sampled = sample_domain(
                    &domain,
                    progress,
                    dynamic,
                    &|| domain.reactions_all(progress),
                    &self.recorders,
                    &mut self.current_batch,
                    &self.bulks,
                    &mut self.current_bulk,
                );
                if let Err(error) = sampled {
                    self.error = Some(AnalysisError::from(error).into());
                    return;
                }
            }
            for &(pattern, factor) in &self.holds {
                domain.hold_pattern_constant(pattern, factor);
            }
        }
        // `Transformation` resolves `equal_dof`/`rigid_diaphragm` ties;
        // `Plain` is a strictly cheaper no-op for a domain with none (and
        // `AnalysisBuilder::build` would reject `Plain` outright against a
        // domain that does have them — see its own doc comment) — so this
        // just asks the domain which one it actually needs rather than the
        // caller ever choosing.
        let constraint_handler = if domain.has_mp_constraints() {
            ConstraintHandler::Transformation
        } else {
            ConstraintHandler::Plain
        };
        match &stage.kind {
            CompiledStageKind::Static {
                integrator,
                algorithm,
                convergence,
                ..
            } => {
                match AnalysisBuilder::new()
                    .constraint_handler(constraint_handler)
                    .integrator(integrator.clone())
                    .algorithm(*algorithm)
                    .test(*convergence)
                    .try_build(domain)
                {
                    Ok(analysis) => {
                        self.runner = Some(StageRunner::Static {
                            analysis: analysis.with_load_factor(self.carried_load_factor),
                            steps_remaining: stage.steps,
                        });
                    }
                    Err(error) => self.error = Some(AnalysisError::InvalidModel(error).into()),
                }
            }
            // The eigensolve runs immediately, here, rather than lazily on
            // the first `step_once` call — there's no cheaper "start" step
            // to defer it to, unlike `Static`/`Transient`'s first Newton/
            // Newmark solve, which naturally happens on the first `step()`.
            CompiledStageKind::Modal { num_modes } => match solve_modes(
                &mut self.solved,
                &mut domain,
                *num_modes,
                self.current_stage,
                same_modes,
            ) {
                Ok((modes, shapes_from)) => {
                    self.runner = Some(StageRunner::Modal {
                        domain,
                        modes,
                        shapes_from,
                        steps_remaining: stage.steps,
                    });
                }
                Err(error) => self.error = Some(error.into()),
            },
            CompiledStageKind::ResponseSpectrum {
                num_modes,
                direction,
                series,
                scale,
            } => match solve_modes(
                &mut self.solved,
                &mut domain,
                *num_modes,
                self.current_stage,
                same_modes,
            ) {
                // One step per mode: a shorter list must fail here, not index past its end.
                Ok((modes, _)) if modes.len() < stage.steps as usize => {
                    self.error = Some(
                        AnalysisError::InvalidModeCount {
                            requested: stage.steps as usize,
                            free_dofs: modes.len(),
                        }
                        .into(),
                    )
                }
                Ok((modes, shapes_from)) => {
                    let mass = domain.assemble_mass_diagonal();
                    let influence = domain.direction_incidence(*direction);
                    let amplitudes = modes
                        .iter()
                        .map(|mode| {
                            let gamma: f64 = (0..mass.len())
                                .map(|i| mode.shape[i] * mass[i] * influence[i])
                                .sum();
                            let w2 = mode.frequency * mode.frequency;
                            if w2 > 0.0 {
                                let period = 2.0 * std::f64::consts::PI / mode.frequency;
                                gamma * series.factor(period) * scale / w2
                            } else {
                                0.0
                            }
                        })
                        .collect();
                    self.runner = Some(StageRunner::ResponseSpectrum {
                        domain,
                        modes,
                        shapes_from,
                        amplitudes,
                        state: None,
                        next: 0,
                        steps_remaining: stage.steps,
                    });
                }
                Err(error) => self.error = Some(error.into()),
            },
            CompiledStageKind::Reset
            | CompiledStageKind::InstallSheathing
            | CompiledStageKind::InstallStaged => {
                unreachable!("handled above")
            }
            CompiledStageKind::Transient {
                algorithm,
                convergence,
                damping,
                modal_anchors,
                dt,
                ground_motions,
                initial_acceleration,
                recovery,
            } => {
                let resolved = (|| -> Result<RayleighDamping, AnalysisError> {
                    let Some(anchors) = modal_anchors else {
                        return Ok(*damping);
                    };
                    let count = anchors.mode1.max(anchors.mode2) as usize;
                    let modes = modal_analysis(&mut domain, count)?;
                    let w1 = modes.get(anchors.mode1 as usize - 1).map(|m| m.frequency);
                    let w2 = modes.get(anchors.mode2 as usize - 1).map(|m| m.frequency);
                    let (Some(w1), Some(w2)) = (w1, w2) else {
                        return Err(AnalysisError::InvalidModeCount {
                            requested: count,
                            free_dofs: modes.len(),
                        });
                    };
                    if !w1.is_finite() || !w2.is_finite() || w1 <= 0.0 || w2 <= 0.0 {
                        return Err(AnalysisError::InvalidOption {
                            field: "damping.modalAnchors",
                        });
                    }
                    let alpha_m = 2.0 * anchors.ratio * w1 * w2 / (w1 + w2);
                    let beta = 2.0 * anchors.ratio / (w1 + w2);
                    Ok(match anchors.stiffness.unwrap_or_default() {
                        DampingStiffnessSpec::Current => RayleighDamping::new(alpha_m, beta),
                        DampingStiffnessSpec::Committed => {
                            RayleighDamping::new(alpha_m, 0.0).with_committed_stiffness(beta)
                        }
                    })
                })();
                match resolved.and_then(|damping| TransientAnalysis::new(domain, damping, *dt)) {
                    Ok(mut analysis) => {
                        analysis = analysis.with_algorithm(*algorithm, *convergence);
                        for motion in ground_motions.iter().cloned() {
                            analysis = match analysis.with_ground_motion(motion) {
                                Ok(analysis) => analysis,
                                Err(error) => {
                                    self.error = Some(error.into());
                                    return;
                                }
                            };
                        }
                        analysis = match analysis.with_initial_acceleration(*initial_acceleration) {
                            Ok(analysis) => analysis,
                            Err(error) => {
                                self.error = Some(error.into());
                                return;
                            }
                        };
                        if let Some(recovery) = recovery {
                            analysis = analysis.with_recovery(recovery.clone());
                        }
                        analysis = analysis.with_diagnostics(self.diagnostics);
                        if self.diagnostics.high() {
                            let d = analysis.domain();
                            let mut equations = vec![(u32::MAX, 0u8); d.num_free_dofs()];
                            for (row, &node) in self.node_ids.iter().enumerate() {
                                for dof in 0..NDOF {
                                    if let Some(eq) = d.equation_of(node, dof) {
                                        if equations[eq].0 == u32::MAX {
                                            equations[eq] = (row as u32, dof as u8);
                                        }
                                    }
                                }
                            }
                            self.equation_nodes = equations;
                            let ids = d.probed_elements();
                            let probes = d.probe_elements(&ids);
                            self.regimes = ids
                                .into_iter()
                                .zip(probes)
                                .map(|(id, p)| (id, p.map(|p| p.regime)))
                                .collect();
                        }
                        self.runner = Some(StageRunner::Transient {
                            analysis,
                            steps_remaining: stage.steps,
                        });
                    }
                    Err(error) => self.error = Some(error.into()),
                }
            }
        }
        self.load_factor = match self.stages[self.current_stage].kind {
            CompiledStageKind::Static { .. } => self.carried_load_factor,
            _ => 0.0,
        };
        if self.record_initial
            && !after_reset
            && matches!(
                self.stages[self.current_stage].kind,
                CompiledStageKind::Static { .. } | CompiledStageKind::Transient { .. }
            )
        {
            if let Err(error) = self.record_sample() {
                self.error = Some(error.into());
            }
        }
    }

    fn steps_remaining(&self) -> u32 {
        match self.runner.as_ref().expect("stage started above") {
            StageRunner::Static {
                steps_remaining, ..
            }
            | StageRunner::Modal {
                steps_remaining, ..
            }
            | StageRunner::Reset {
                steps_remaining, ..
            }
            | StageRunner::Transient {
                steps_remaining, ..
            }
            | StageRunner::ResponseSpectrum {
                steps_remaining, ..
            } => *steps_remaining,
        }
    }

    /// Advances whichever kind of stage is currently running by one unit —
    /// a Newton step (`Static`), a Newmark step (`Transient`), or (for
    /// `Modal`, whose eigensolve already ran in `start_current_stage`) just
    /// consuming its one always-available "step" — then records a sample
    /// for every recorder this runner kind supports.
    /// `Ok(false)` when a transient step is still under way after one of its recovery attempts (nothing recorded).
    fn step_once(&mut self) -> Result<bool, AnalysisError> {
        let clock = self.diagnostics;
        match self.runner.as_mut().expect("stage started above") {
            StageRunner::Static {
                analysis,
                steps_remaining,
            } => {
                let t0 = clock.now();
                let result = analysis.step()?;
                let seconds = clock.now() - t0;
                self.load_factor = result.load_factor;
                self.current_steps.push(StepDiagnostic {
                    progress: result.load_factor,
                    iterations: result.iterations as u32,
                    factorizations: result.factorizations as u32,
                    cutback: result.cutbacks.map(|info| CutbackDetail {
                        nominal_increment: info.nominal_increment,
                        accepted_increment: info.accepted_increment,
                        retries: info.retries,
                    }),
                    recovery: None,
                    seconds,
                });
                // Under `loadControlCutbacks` a call accepts one substep; the nominal increment
                // only counts as done once its uncovered remainder has been taken too.
                let nominal_done = result
                    .cutbacks
                    .is_none_or(|info| info.accepted_increment >= info.nominal_increment);
                if nominal_done {
                    *steps_remaining -= 1;
                }
                if let Some(info) = result.arc {
                    self.continuation = Some(info.into());
                    // A met stop criterion ends the stage early.
                    if info.stop.is_some() {
                        *steps_remaining = 0;
                    }
                }
            }
            StageRunner::Transient {
                analysis,
                steps_remaining,
            } => {
                let outcome = analysis.advance_attempt();
                let first_attempt = self.current_attempts.len();
                for report in analysis.take_reports() {
                    self.current_attempts.push(attempt_detail(
                        &report,
                        &self.locations,
                        &self.equation_nodes,
                    ));
                }
                let Some(result) = outcome? else {
                    return Ok(false);
                };
                self.load_factor = result.time;
                self.current_steps.push(StepDiagnostic {
                    progress: result.time,
                    iterations: result.iterations as u32,
                    factorizations: result.factorizations as u32,
                    cutback: None,
                    recovery: result.recovery.map(|info| RecoveryDetail {
                        failed_attempts: info.failed_attempts,
                        pieces: info.pieces,
                        smallest_dt: info.smallest_dt,
                        deepest_halving: info.deepest_halving,
                        end_halving: info.end_halving,
                        converged_rung: info.converged_rung,
                        carried: info.carried,
                        verdict: info.verdict.map(Into::into),
                    }),
                    seconds: result.seconds,
                });
                *steps_remaining -= 1;
                if clock.high() {
                    // Attempts of this step made in earlier calls carried their cost then; the step's events count
                    // the cost of the attempts reported with its last one.
                    let mut cost = CostDetail::default();
                    for a in &self.current_attempts[first_attempt..] {
                        if let Some(c) = &a.cost {
                            cost.add(c);
                        }
                    }
                    let ids: Vec<E::Id> = self.regimes.iter().map(|(id, _)| *id).collect();
                    let probes = analysis.domain().probe_elements(&ids);
                    let mut event = StepEventDetail {
                        stage_step: result.step as u32,
                        cost,
                        ..Default::default()
                    };
                    for ((_, last), probe) in self.regimes.iter_mut().zip(probes) {
                        let now = probe.map(|p| p.regime);
                        let before = last.unwrap_or(Regime::Elastic);
                        if let Some(now) = now {
                            if now != before {
                                match now {
                                    Regime::Elastic => event.unloaded += 1,
                                    Regime::Hardening if before == Regime::Elastic => {
                                        event.yielded += 1
                                    }
                                    Regime::Flat => event.flat += 1,
                                    Regime::Softening => event.softening += 1,
                                    Regime::Hardening => {}
                                }
                                if before == Regime::Elastic
                                    && now != Regime::Hardening
                                    && now != Regime::Elastic
                                {
                                    event.yielded += 1;
                                }
                            }
                        }
                        *last = now;
                    }
                    self.current_events.push(event);
                }
            }
            StageRunner::Modal {
                steps_remaining, ..
            } => {
                *steps_remaining -= 1;
            }
            StageRunner::ResponseSpectrum {
                modes,
                amplitudes,
                state,
                next,
                steps_remaining,
                ..
            } => {
                // Each mode on a fresh as-built copy: no load, no history, only the mode's displacement. The last
                // mode's copy goes first, so two are never held at once.
                *state = None;
                let mut copy = self
                    .pristine
                    .clone()
                    .expect("kept for response spectrum stages");
                copy.impose_displacement(&(&modes[*next].shape * amplitudes[*next]))?;
                *state = Some(copy);
                *next += 1;
                self.load_factor = *next as f64;
                *steps_remaining -= 1;
            }
            StageRunner::Reset { .. } => {}
        }
        self.record_sample()?;
        Ok(true)
    }

    /// `Analysis::into_domain`/fresh-`AnalysisBuilder` multi-phase pattern
    /// (as in the two-phase tests in
    /// `core/tests/elements/force_beam.rs`): freeze this stage's held patterns (a `Static`-only concept —
    /// `Modal`/`Transient` stages hold none) at its final load factor, then
    /// hand the same `Domain` (committed material state and all) to the
    /// next stage's fresh `Analysis`/`TransientAnalysis`/`modal_analysis`
    /// call.
    fn finish_current_stage(&mut self) {
        let hold_patterns_after = match &self.stages[self.current_stage].kind {
            CompiledStageKind::Static {
                hold_patterns_after,
                ..
            } => hold_patterns_after.clone(),
            CompiledStageKind::Modal { .. }
            | CompiledStageKind::ResponseSpectrum { .. }
            | CompiledStageKind::Transient { .. }
            | CompiledStageKind::Reset
            | CompiledStageKind::InstallSheathing
            | CompiledStageKind::InstallStaged => Vec::new(),
        };
        let load_factor = self.load_factor;

        let mut domain = match self.runner.take().expect("stage running") {
            StageRunner::Static { analysis, .. } => analysis.into_domain(),
            StageRunner::Modal {
                mut domain,
                modes,
                shapes_from,
                ..
            } => {
                let result = self.modal_stage_result(&mut domain, &modes, shapes_from);
                self.modal_results.push(result);
                domain
            }
            StageRunner::ResponseSpectrum {
                mut domain,
                modes,
                shapes_from,
                ..
            } => {
                let result = self.modal_stage_result(&mut domain, &modes, shapes_from);
                self.modal_results.push(result);
                domain
            }
            StageRunner::Transient { analysis, .. } => analysis.into_domain(),
            StageRunner::Reset { domain, .. } => domain,
        };
        self.carried_load_factor = match &self.stages[self.current_stage].kind {
            CompiledStageKind::Static { .. } if hold_patterns_after.is_empty() => load_factor,
            CompiledStageKind::Modal { .. }
            | CompiledStageKind::ResponseSpectrum { .. }
            | CompiledStageKind::InstallSheathing
            | CompiledStageKind::InstallStaged => self.carried_load_factor,
            _ => 0.0,
        };
        for pattern in hold_patterns_after {
            domain.hold_pattern_constant(pattern, load_factor);
            self.holds.push((pattern, load_factor));
        }
        self.domain = Some(domain);
        self.current_stage += 1;
    }

    fn modal_stage_result(
        &self,
        domain: &mut Domain<NDIM, NDOF, NId, E>,
        modes: &[Mode],
        shapes_from: Option<usize>,
    ) -> ModalStageResult {
        let mass = domain.assemble_mass_diagonal();
        // Influence vector per global translation direction: a rigid translation of the whole
        // model in reduced coordinates (1 on every free unknown of that direction), which every
        // rigid-body constraint (diaphragm, rigid link) satisfies exactly.
        let influence: Vec<Vec<f64>> = (0..NDIM)
            .map(|direction| {
                domain
                    .direction_incidence(direction)
                    .iter()
                    .copied()
                    .collect()
            })
            .collect();
        let total_mass: Vec<f64> = influence
            .iter()
            .map(|r| r.iter().zip(mass.iter()).map(|(r, m)| r * r * m).sum())
            .collect();
        let modes = modes
            .iter()
            .map(|mode| {
                let sign = mode
                    .shape
                    .iter()
                    .copied()
                    .fold(
                        0.0_f64,
                        |best, v| if v.abs() > best.abs() { v } else { best },
                    )
                    .signum();
                let sign = if sign == 0.0 { 1.0 } else { sign };
                let mut shape = Vec::new();
                if shapes_from.is_none() {
                    shape.reserve_exact(self.node_ids.len() * NDOF);
                    for &node in &self.node_ids {
                        for dof in 0..NDOF {
                            shape.push(sign * domain.value_at(&mode.shape, node, dof));
                        }
                    }
                }
                let participation: Vec<f64> = influence
                    .iter()
                    .map(|r| {
                        sign * (0..mass.len())
                            .map(|i| mode.shape[i] * mass[i] * r[i])
                            .sum::<f64>()
                    })
                    .collect();
                let mass_ratio = participation
                    .iter()
                    .zip(&total_mass)
                    .map(|(g, total)| if *total > 0.0 { g * g / total } else { 0.0 })
                    .collect();
                ModeResult {
                    frequency: mode.frequency,
                    shape,
                    participation,
                    mass_ratio,
                }
            })
            .collect();
        ModalStageResult {
            stage_index: self.current_stage,
            stage_id: self.stages[self.current_stage].id.clone(),
            ndf: NDOF,
            shapes_from,
            modes,
            total_mass,
        }
    }

    /// `Err` only if an element cannot determine its state while a reaction
    /// is evaluated (never expected at the committed state recorders read).
    fn record_sample(&mut self) -> Result<(), AnalysisError> {
        let Some(runner) = &self.runner else {
            return Ok(());
        };
        match runner {
            StageRunner::Static { analysis, .. } => {
                let progress = self.load_factor;
                sample_domain(
                    analysis.domain(),
                    progress,
                    false,
                    &|| analysis.domain().reactions_all(progress),
                    &self.recorders,
                    &mut self.current_batch,
                    &self.bulks,
                    &mut self.current_bulk,
                )?;
                if let Some((element, utilization, kind)) = analysis
                    .domain()
                    .controlling_limit_utilization(&LimitStateConfig::default())
                {
                    if let Some(&(element_kind, element_index)) = self.locations.get(&element) {
                        self.current_limits.push(LimitSample {
                            progress,
                            utilization,
                            kind: kind.into(),
                            element_kind,
                            element_index,
                        });
                    }
                }
            }
            StageRunner::Transient { analysis, .. } => {
                sample_domain(
                    analysis.domain(),
                    self.load_factor, // == analysis.time(), set by step_once
                    true,
                    &|| analysis.reactions_all(),
                    &self.recorders,
                    &mut self.current_batch,
                    &self.bulks,
                    &mut self.current_bulk,
                )?;
            }
            StageRunner::Reset { .. } => {}
            StageRunner::ResponseSpectrum { state, .. } => {
                if let Some(state) = state {
                    let progress = self.load_factor;
                    sample_domain(
                        state,
                        progress,
                        false,
                        &|| state.reactions_all(progress),
                        &self.recorders,
                        &mut self.current_batch,
                        &self.bulks,
                        &mut self.current_bulk,
                    )?;
                }
            }
            StageRunner::Modal { domain, modes, .. } => {
                for (recorder, batch) in self.recorders.iter().zip(self.current_batch.iter_mut()) {
                    let ResolvedRecorder::ModeShape { mode, node, dof } = *recorder else {
                        continue;
                    };
                    let Some(computed) = modes.get(mode as usize) else {
                        continue;
                    };
                    // `value_at` reads a constrained DOF (a diaphragm or
                    // rigid-link slave) through its constraint and is zero
                    // for a fixed or inactive DOF, which can't participate
                    // in any mode.
                    let value = domain.value_at(&computed.shape, node, dof as usize);
                    batch.push((computed.frequency, value));
                }
            }
        }
        Ok(())
    }
}

/// A decoded domain with its loads registered, the node handles in table order and the element handles by
/// `(kind, row)` (`ModelSession::into_loaded`).
pub(crate) type LoadedModel<const NDIM: usize, const NDOF: usize, NId, E> = (
    Domain<NDIM, NDOF, NId, E>,
    Vec<NId>,
    HashMap<<E as ElementOps<NDIM, NDOF, NId>>::Id, (ElementKind, u32)>,
);

/// The `joists` recorder's columns for a floor: per joist piece `[maxMoment, minMoment, maxShear, maxDeflection]`, then
/// `[moment, shear, q]` per segment.
pub(crate) fn joist_columns(r: &carapace_core::model::JoistFloorResponse) -> usize {
    r.joists.iter().map(|j| 4 + 3 * j.segments.len()).sum()
}
