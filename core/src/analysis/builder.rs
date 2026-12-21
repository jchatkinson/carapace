use crate::model::NodeKey;

use crate::model::{Domain, ElementOps, ModelError, NodeId};

use super::bordered::BorderedSolver;
use super::{Algorithm, Analysis, ConstraintHandler, ConvergenceTest, Integrator, SparseSolver};

/// Typestate analysis composition: each stage exposes only the next
/// piece that must be wired, and only `AnalysisBuilder<Ready>` exposes
/// `.build()`. Illegal sequencing (e.g. calling `.build()` before an
/// algorithm is set) is a compile error, not a runtime `setLinks` ordering
/// bug like Xara's `BasicAnalysisBuilder`.
///
/// `AnalysisBuilder<S>` itself isn't generic over the kinematic profile —
/// only its state markers are (`WithIntegrator<NId>` etc., defaulted to the
/// planar profile), since an `Integrator<NId>` only commits to which node ID
/// type it controls. The rest of the profile (`NDIM`/`NDOF`/`ELEMENT_DOF`/
/// `E::Id`/`E`) is inferred at `.build(domain)` time from `domain` itself.
pub struct AnalysisBuilder<S = Unwired> {
    state: S,
}

pub struct Unwired;

pub struct WithConstraintHandler {
    constraint_handler: ConstraintHandler,
}

pub struct WithIntegrator<NId = NodeId> {
    constraint_handler: ConstraintHandler,
    integrator: Integrator<NId>,
}

pub struct WithAlgorithm<NId = NodeId> {
    constraint_handler: ConstraintHandler,
    integrator: Integrator<NId>,
    algorithm: Algorithm,
}

pub struct Ready<NId = NodeId> {
    constraint_handler: ConstraintHandler,
    integrator: Integrator<NId>,
    algorithm: Algorithm,
    test: ConvergenceTest,
}

impl Default for AnalysisBuilder<Unwired> {
    fn default() -> Self {
        Self::new()
    }
}

impl AnalysisBuilder<Unwired> {
    pub fn new() -> Self {
        AnalysisBuilder { state: Unwired }
    }

    pub fn constraint_handler(
        self,
        constraint_handler: ConstraintHandler,
    ) -> AnalysisBuilder<WithConstraintHandler> {
        AnalysisBuilder {
            state: WithConstraintHandler { constraint_handler },
        }
    }
}

impl AnalysisBuilder<WithConstraintHandler> {
    pub fn integrator<NId>(
        self,
        integrator: Integrator<NId>,
    ) -> AnalysisBuilder<WithIntegrator<NId>> {
        AnalysisBuilder {
            state: WithIntegrator {
                constraint_handler: self.state.constraint_handler,
                integrator,
            },
        }
    }
}

impl<NId> AnalysisBuilder<WithIntegrator<NId>> {
    pub fn algorithm(self, algorithm: Algorithm) -> AnalysisBuilder<WithAlgorithm<NId>> {
        AnalysisBuilder {
            state: WithAlgorithm {
                constraint_handler: self.state.constraint_handler,
                integrator: self.state.integrator,
                algorithm,
            },
        }
    }
}

impl<NId> AnalysisBuilder<WithAlgorithm<NId>> {
    pub fn test(self, test: ConvergenceTest) -> AnalysisBuilder<Ready<NId>> {
        AnalysisBuilder {
            state: Ready {
                constraint_handler: self.state.constraint_handler,
                integrator: self.state.integrator,
                algorithm: self.state.algorithm,
                test,
            },
        }
    }
}

impl<NId: Copy> AnalysisBuilder<Ready<NId>> {
    /// Numbers DOFs and builds the sparsity/solver setup once, here — not
    /// re-checked every step. Generic
    /// over the rest of the profile (`NDIM`/`NDOF`/`E::Id`/`E`), inferred
    /// from `domain`'s type — this is what lets one `.build()` serve both
    /// `Domain`/`Analysis` and `Domain3`/`Analysis3`.
    ///
    /// # Panics
    /// If `domain` has any `equal_dof`/`rigid_diaphragm` constraint but
    /// `ConstraintHandler::Plain` was selected — `Plain` can't resolve
    /// multi-point constraints (see its doc comment); use `Transformation`.
    /// Also if the model fails `Domain::validate` (use [`try_build`] to
    /// receive that as an error instead). Both are model-construction
    /// errors, not runtime conditions, so `build` reports them by panicking
    /// (runtime failures are reported as errors; misuse of the builder is not).
    ///
    /// [`try_build`]: AnalysisBuilder::try_build
    pub fn build<const NDIM: usize, const NDOF: usize, E>(
        self,
        domain: Domain<NDIM, NDOF, NId, E>,
    ) -> Analysis<NDIM, NDOF, NId, E>
    where
        NId: NodeKey,
        E: ElementOps<NDIM, NDOF, NId>,
    {
        self.try_build(domain)
            .unwrap_or_else(|error| panic!("invalid model: {error}"))
    }

    /// `build`, but a model that fails `Domain::validate` is returned as a
    /// `ModelError` — what a caller that must not panic (the wasm session)
    /// uses. Still panics on a `ConstraintHandler::Plain` / constraint
    /// mismatch, which is a programming error rather than a model problem.
    pub fn try_build<const NDIM: usize, const NDOF: usize, E>(
        self,
        mut domain: Domain<NDIM, NDOF, NId, E>,
    ) -> Result<Analysis<NDIM, NDOF, NId, E>, ModelError>
    where
        NId: NodeKey,
        E: ElementOps<NDIM, NDOF, NId>,
    {
        assert!(
            !(matches!(self.state.constraint_handler, ConstraintHandler::Plain) && domain.has_mp_constraints()),
            "ConstraintHandler::Plain can't resolve multi-point constraints (equal_dof/rigid_diaphragm) — use ConstraintHandler::Transformation"
        );
        domain.validate()?;
        Ok(Analysis {
            domain,
            constraint_handler: self.state.constraint_handler,
            integrator: self.state.integrator,
            algorithm: self.state.algorithm,
            test: self.state.test,
            solver: SparseSolver::new(),
            step_count: 0,
            load_factor: 0.0,
            cached_factorization: None,
            log: super::IterationLog::new(super::Diagnostics::default()),
            arc: None,
            bordered: BorderedSolver::default(),
            load_control_remainder: 0.0,
        })
    }
}
