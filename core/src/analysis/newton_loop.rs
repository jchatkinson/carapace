use crate::model::NodeKey;
use nalgebra::DVector;

use crate::model::{Domain, ElementOps, SparseMatrix};

use super::convergence::{ForceTolerance, IterationContext};
use super::diagnostics::{IterationLog, IterationRecord};
use super::{
    Algorithm, AnalysisError, ConvergenceTest, KrylovAccelerator, SparseFactorization,
    SparseSolver, TangentStrategy,
};

/// How many Newton iterations ran, and how many times the tangent was
/// actually factored — `docs/algorithms.md` §8's verification hook for
/// `TangentStrategy`/`KrylovNewton` (proving reuse/acceleration actually
/// saves factorizations, not just "also converges").
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct IterationOutcome {
    pub(crate) iterations: usize,
    pub(crate) factorizations: usize,
}

/// The shared Newton-family driver (`docs/algorithms.md` §0): both static
/// `Analysis` and `TransientAnalysis` reduce to "solve `Op(u)*du = r(u)`,
/// apply `du`, check convergence, repeat" against some *effective
/// operator* `Op` — `TangentStrategy`/`LineSearch`/`KrylovAccelerator`
/// only ever look at `Op`/`r`/`du`, never at what physically produced them
/// (bare static tangent `K`, or transient's `c1*K + c2*C + c3*M`). Only
/// `Algorithm::Newton`/`KrylovNewton` — `Algorithm::Linear`'s one-shot,
/// no-iteration case stays a trivial inline arm in each caller, not routed
/// through here.
///
/// `scalar` is a caller-owned auxiliary value threaded through
/// `form_system`/`correct_du` and updated by `correct_du`'s returned delta
/// — `Analysis` uses it for the load factor (`Integrator::
/// DisplacementControl`'s corrector adjusts it every iteration, per its
/// own doc comment); `TransientAnalysis` has no analogous
/// solved-for scalar (`time` is fixed for the whole step by `dt`), so it
/// passes `0.0` and a `correct_du` that always returns `(du, 0.0)`
/// unchanged. This is what keeps `Integrator::DisplacementControl` working
/// without smuggling `Analysis`-specific concepts into this otherwise
/// fully shared loop — `form_system`/`correct_du` are the only two hooks
/// that see `scalar`, and the driver itself never interprets it.
///
/// Convergence is checked at the accepted state of each iteration — after
/// the correction (and any line-search rescaling) is applied and the
/// system reassembled — and that assembly doubles as the next iteration's
/// system. Force-based tests also check the predictor before any solve.
/// `force_tolerance` must be supplied for `ConvergenceTest::Combined`
/// (built once per step by the caller, see `ForceTolerance::for_test`).
///
/// `form_system` reforms `(Op, r)` at the domain's *current* trial state —
/// called every iteration regardless of `TangentStrategy` (assembly cost
/// isn't saved by tangent reuse, only factorization cost is; `docs/
/// algorithms.md` §3.1's "ship the factorization split alone first"
/// decision). `after_increment` runs after every applied displacement
/// increment (including line-search trial evaluations, so a transient
/// caller's velocity/acceleration stay consistent with whatever
/// displacement is actually on the domain at every point `form_system`
/// might read it back — not just at the end of each outer iteration).
///
/// `cached_factorization` is owned by the caller (a field on `Analysis`/
/// `TransientAnalysis`, persisting across `step()` calls) so
/// `TangentStrategy::Initial` can actually skip re-factoring across every
/// step of an analysis's lifetime, not just within one step.
/// `correct_du` receives a factorization only when it was formed from
/// this iteration's operator, allowing additional right-hand sides to
/// reuse it without accidentally using an older tangent.
/// `krylov_tests_raw`: under `KrylovNewton`, test the raw correction `J^-1 R` (`TransientAnalysis`, as
/// OpenSees' `Newmark`) instead of the applied increment (`Analysis`, as OpenSees' `LoadControl` and
/// `DisplacementControl`, whose `update` stores the increment it applied for the test).
/// `log` receives one `IterationRecord` per iteration (and at `High`, the last corrections and residuals, element probes
/// and the time split); it is cleared by the caller.
#[allow(clippy::too_many_arguments)]
pub(crate) fn iterate_to_equilibrium<const NDIM: usize, const NDOF: usize, NId, E>(
    step: usize,
    algorithm: &Algorithm,
    test: &ConvergenceTest,
    solver: &SparseSolver,
    cached_factorization: &mut Option<SparseFactorization>,
    domain: &mut Domain<NDIM, NDOF, NId, E>,
    scalar0: f64,
    mut form_system: impl FnMut(
        &Domain<NDIM, NDOF, NId, E>,
        f64,
    ) -> Result<(SparseMatrix, DVector<f64>), AnalysisError>,
    mut correct_du: impl FnMut(
        &Domain<NDIM, NDOF, NId, E>,
        &SparseMatrix,
        Option<&SparseFactorization>,
        DVector<f64>,
        f64,
        usize,
    ) -> Result<(DVector<f64>, f64), AnalysisError>,
    mut after_increment: impl FnMut(&mut Domain<NDIM, NDOF, NId, E>),
    force_tolerance: Option<&ForceTolerance>,
    krylov_tests_raw: bool,
    log: &mut IterationLog<E::Id>,
) -> Result<(IterationOutcome, f64), AnalysisError>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    test.validate()?;
    let (tangent, line_search, krylov_max_dimension) = match algorithm {
        Algorithm::Newton {
            tangent,
            line_search,
        } => (*tangent, *line_search, None),
        Algorithm::KrylovNewton {
            tangent,
            max_dimension,
        } => (*tangent, None, Some(*max_dimension)),
        Algorithm::Linear => {
            unreachable!("Algorithm::Linear never routes through iterate_to_equilibrium")
        }
    };

    // `ReuseAtStepStart` means "once per this step" — whatever was cached
    // from a *previous* step is stale for this one, so force iteration 0
    // to factor fresh. `Initial` leaves the cache as-is: only factor if
    // genuinely never factored before (this step or any previous one).
    if tangent == TangentStrategy::ReuseAtStepStart {
        *cached_factorization = None;
    }

    let mut krylov = krylov_max_dimension.map(KrylovAccelerator::new);
    let mut outcome = IterationOutcome::default();
    let mut scalar = scalar0;
    let mut converged = false;

    // Every convergence check below sees the residual reassembled at the
    // state the iteration actually accepted (after its correction and any
    // line-search rescaling), and that same assembly is reused as the
    // next iteration's system. The predictor itself is checked first by
    // the force-based tests, so an already-balanced state costs no solve.
    let high = log.high();
    let clock = log.diagnostics;
    let mut timed_form =
        |domain: &Domain<NDIM, NDOF, NId, E>, scalar: f64, log: &mut IterationLog<E::Id>| {
            let t0 = if high { clock.now() } else { 0.0 };
            let system = form_system(domain, scalar);
            if high {
                log.cost.assembly += clock.now() - t0;
                if !log.probes.is_empty() {
                    let ids: Vec<E::Id> = log.probes.iter().map(|p| p.element).collect();
                    let probes = domain.probe_elements(&ids);
                    log.observe_probes(&probes);
                }
            }
            system
        };
    after_increment(domain);
    let (mut k, mut residual) = timed_form(domain, scalar, log)?;
    if test.accepts_predictor() {
        let zero = DVector::zeros(residual.len());
        converged = test.check(&IterationContext {
            residual: &residual,
            du: &zero,
            force_tolerance,
        });
    }

    let mut iteration = 0;
    while !converged && iteration < test.max_iter() {
        let force_refactor = tangent == TangentStrategy::Current
            || cached_factorization.is_none()
            || krylov
                .as_ref()
                .is_some_and(KrylovAccelerator::should_refactor);
        if force_refactor {
            let t0 = if high { clock.now() } else { 0.0 };
            let factored = solver.factor(&k).inspect_err(|_| log.singular = true)?;
            if high {
                log.cost.factorization += clock.now() - t0;
            }
            *cached_factorization = Some(factored);
            outcome.factorizations += 1;
            if let Some(dim) = krylov_max_dimension {
                krylov = Some(KrylovAccelerator::new(dim));
            }
        }
        let factorization = cached_factorization
            .as_ref()
            .expect("just factored or already cached above");
        let t0 = if high { clock.now() } else { 0.0 };
        let du_raw = factorization.solve(&residual);
        if high {
            log.cost.solve += clock.now() - t0;
        }

        // KrylovNewton applies the accelerated update. Which increment the test sees follows OpenSees: its
        // static integrators write the applied (accelerated, corrected) increment back as the system's
        // solution before the test, Newmark does not, so a transient step tests the raw correction.
        let (du_pre_correct, raw_for_test) = match &mut krylov {
            Some(accelerator) => {
                let accelerated = accelerator.accelerate(&du_raw);
                (accelerated, krylov_tests_raw.then_some(du_raw))
            }
            None => (du_raw, None),
        };
        let (du, delta_scalar) = correct_du(
            domain,
            &k,
            force_refactor.then_some(factorization),
            du_pre_correct,
            scalar,
            iteration,
        )?;
        // A singular or near-singular tangent can factor "successfully" yet solve to NaN/inf. Applying that
        // would hand a non-finite strain to the material laws (which assume a finite one), so it is a
        // failed step here, before the state is touched, and `test.check` never gets to see it.
        if !delta_scalar.is_finite() || !du.iter().all(|value| value.is_finite()) {
            log.singular = true;
            return Err(AnalysisError::FailedToConverge { step });
        }
        scalar += delta_scalar;
        let residual_before = residual;

        domain.apply_displacement_increment(&du);
        after_increment(domain);
        outcome.iterations += 1;
        iteration += 1;
        // A test on the increment alone needs no residual: stop before reassembling (the caller commits
        // from the node state, which recomputes every element's state anyway).
        let tested = raw_for_test.as_ref().unwrap_or(&du);
        if line_search.is_none() && test.passes_on_increment(tested) {
            log.records.push(IterationRecord {
                du: tested.norm(),
                residual: f64::NAN,
                eta: 1.0,
                factored: force_refactor,
            });
            converged = true;
            break;
        }
        (k, residual) = timed_form(domain, scalar, log)?;

        let passed = test.check(&IterationContext {
            residual: &residual,
            du: tested,
            force_tolerance,
        });
        if line_search.is_none() {
            log.records.push(IterationRecord {
                du: tested.norm(),
                residual: residual.norm(),
                eta: 1.0,
                factored: force_refactor,
            });
            if high && !passed {
                let scaled = force_tolerance.map_or_else(|| residual.abs(), |t| t.scale(&residual));
                log.keep_vectors(tested, &scaled);
            }
        }
        if passed {
            if line_search.is_some() {
                log.records.push(IterationRecord {
                    du: tested.norm(),
                    residual: residual.norm(),
                    eta: 1.0,
                    factored: force_refactor,
                });
            }
            converged = true;
            break;
        }

        if let Some(ls) = line_search {
            let s0 = du.dot(&residual_before);
            let s1 = du.dot(&residual);
            let mut applied_eta = 1.0_f64;
            let mut last = None;
            let mut failure = None;
            let eta = ls.resolve(s0, s1, |eta| {
                if failure.is_some() {
                    return f64::NAN;
                }
                let delta = (eta - applied_eta) * &du;
                domain.apply_displacement_increment(&delta);
                after_increment(domain);
                applied_eta = eta;
                match timed_form(domain, scalar, log) {
                    Ok(system) => {
                        let s = du.dot(&system.1);
                        last = Some(system);
                        s
                    }
                    // An element that cannot determine its state at a trial step length fails the step, as it
                    // would outside the line search.
                    Err(error) => {
                        failure = Some(error);
                        f64::NAN
                    }
                }
            });
            if let Some(error) = failure {
                return Err(error);
            }
            if let Some(system) = last {
                (k, residual) = system;
            }
            // `resolve` returns to `eta = 1` after an expansion that found no
            // bracket (as OpenSees does); move the domain there so the accepted
            // state, its residual and the next iteration's system all agree.
            if eta != applied_eta {
                let delta = (eta - applied_eta) * &du;
                domain.apply_displacement_increment(&delta);
                after_increment(domain);
                (k, residual) = timed_form(domain, scalar, log)?;
            }
            let final_du = eta * &du;
            log.records.push(IterationRecord {
                du: final_du.norm(),
                residual: residual.norm(),
                eta,
                factored: force_refactor,
            });
            if test.check(&IterationContext {
                residual: &residual,
                du: &final_du,
                force_tolerance,
            }) {
                converged = true;
                break;
            }
            if high {
                let scaled = force_tolerance.map_or_else(|| residual.abs(), |t| t.scale(&residual));
                log.keep_vectors(&final_du, &scaled);
            }
        }
    }

    if !converged {
        return Err(AnalysisError::FailedToConverge { step });
    }
    Ok((outcome, scalar))
}
