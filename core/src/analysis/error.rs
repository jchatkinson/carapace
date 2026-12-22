/// Real error enum, not sentinel integers. Carries the context an
/// OpenSees-style `-1`..`-5` return code would otherwise leave to
/// out-of-band documentation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AnalysisError {
    FailedToConverge {
        step: usize,
    },
    SingularSystem,
    /// An `Integrator::DisplacementControl`'s controlled DOF is fixed (not
    /// part of the free-DOF system), so there's no equation to control.
    InvalidConstraint,
    /// `modal_analysis` was asked for zero modes or more modes than the
    /// model has. `free_dofs` is the number of free DOFs, or, when there are
    /// enough of those, the number of free DOFs that carry mass (each
    /// finite-frequency mode needs one).
    InvalidModeCount {
        requested: usize,
        free_dofs: usize,
    },
    /// A configuration value is out of range, nonfinite, or not supported
    /// in combination with the rest of the analysis. `field` names the
    /// option in its wire-format spelling (e.g. `"integrator.minRadius"`).
    InvalidOption {
        field: &'static str,
    },
    /// Arc-length continuation found an unfrozen `LoadSeries::Path` pattern
    /// (its slope isn't valid across a load reversal or breakpoint).
    UnsupportedLoadSeries,
    /// Arc-length continuation's combined reference-load sensitivity is
    /// zero on every free equation: there is no load to continue. Also
    /// `DisplacementControl` when the reference load gives its controlled
    /// DOF zero (or non-finite) response, so no load factor reaches the
    /// target.
    ZeroLoadSensitivity,
    /// Arc-length continuation must start from equilibrium. `measure` is the
    /// force-test measure at entry (`||r||` for `NormUnbalance`, the largest
    /// scaled component for `Combined`).
    InitialStateNotInEquilibrium {
        measure: f64,
    },
    /// The first arc-length tangent is singular and no `seed` direction was
    /// configured to orient it.
    MissingSeedDirection,
    /// Every arc-length attempt for this step failed and the radius can't
    /// be reduced further (or the retry budget is spent). `last_failure`
    /// says why the final attempt failed.
    CutbacksExhausted {
        step: usize,
        attempts: usize,
        radius: f64,
        last_failure: ArcFailure,
    },
    /// An arc-length stop criterion was already met; the phase is over and
    /// further steps are refused without changing any state.
    ContinuationComplete,
    /// The model failed `Domain::validate` (for example a nodal load on a
    /// DOF no element stiffens).
    InvalidModel(crate::model::ModelError),
    /// `Integrator::LoadControlCutbacks` halved its attempted increment
    /// down to (and including) `min_increment` and still failed to
    /// converge. The last *committed* state (from a previous successful
    /// call, if any) is untouched — this call accepted nothing — and
    /// `accepted_load_factor` reports that committed pseudo-time, matching
    /// TS's aborted `solveLoadPath` runs, which still report their last
    /// accepted fraction.
    LoadControlExhausted {
        step: usize,
        accepted_load_factor: f64,
    },
    /// Element `element` (insertion order) could not determine its own
    /// state at a trial nodal state: a force-based beam's internal
    /// iteration did not converge. The step is rejected exactly like
    /// `FailedToConverge` (domain restored, nothing committed), and
    /// `Integrator::LoadControlCutbacks` retries it with a smaller increment.
    ElementFailed {
        element: usize,
        failure: crate::model::ElementFailure,
    },
}

impl From<crate::model::ElementError> for AnalysisError {
    fn from(error: crate::model::ElementError) -> Self {
        AnalysisError::ElementFailed {
            element: error.element,
            failure: error.failure,
        }
    }
}

impl AnalysisError {
    /// Whether a smaller increment could succeed where this step failed
    /// (the failures `LoadControlCutbacks` retries).
    pub fn is_retryable(&self) -> bool {
        matches!(
            self,
            AnalysisError::FailedToConverge { .. } | AnalysisError::ElementFailed { .. }
        )
    }
}

/// Why one arc-length attempt was rejected. Attempts are retried with a
/// smaller radius; this only surfaces through
/// `AnalysisError::CutbacksExhausted`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArcFailure {
    /// The iteration budget ran out before every criterion passed.
    NotConverged,
    /// Several iterations made no meaningful progress on the merit function.
    Stagnated,
    /// Coupled backtracking found no step length that decreases the merit
    /// function.
    NoDescent,
    /// A trial state, residual or correction was not finite.
    NonFinite,
    /// The bordered system was singular.
    SingularSystem,
    /// The bordered solve's scaled backward error stayed above target after
    /// refinement.
    InaccurateSolve,
    /// The converged increment pointed backward along the path.
    BranchOrientation,
    /// The iterate returned to the committed point, where the constraint
    /// row vanishes.
    DegenerateConstraint,
    /// An element could not determine its state at a trial point
    /// (`AnalysisError::ElementFailed`).
    ElementState,
}

impl From<crate::model::ElementError> for ArcFailure {
    fn from(_: crate::model::ElementError) -> Self {
        ArcFailure::ElementState
    }
}
