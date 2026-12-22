use crate::model::NodeKey;
use nalgebra::DVector;

use crate::model::{
    multiply_sparse, Domain, Element, Element3, ElementError, ElementOps, Node3Id, NodeId, NDF,
    PLANAR_NDIM, SPATIAL_NDF, SPATIAL_NDIM,
};

use super::{
    classify, convergence::ForceTolerance, iterate_to_equilibrium, Algorithm, AnalysisError,
    AttemptReport, ConvergenceTest, Diagnostics, ElementBlame, GroundMotion, HotEquation,
    IterationLog, ProbeTrack, RayleighDamping, Regime, SparseFactorization, SparseSolver, Verdict,
    BLAMED_ELEMENTS,
};

#[derive(Debug, Clone, Copy)]
pub struct TransientStepResult {
    pub step: usize,
    pub time: f64,
    /// `1` for `Algorithm::Linear` (never iterates — today's original,
    /// only behavior before `docs/algorithms.md` §6.1's corrector existed).
    pub iterations: usize,
    /// How many times the effective operator was actually factored this
    /// step — see `StepResult::factorizations`' doc comment for what this
    /// proves about `TangentStrategy`.
    pub factorizations: usize,
    /// Present when `Recovery` took the step: its first attempt failed, or it went on in the pieces the step
    /// before ended with.
    pub recovery: Option<RecoveryInfo>,
    /// Seconds the step took on the diagnostics clock (0 without one).
    pub seconds: f64,
}

/// What `TransientAnalysis` does when a step fails to converge (`with_recovery`), as an OpenSees script's
/// recovery loop would: restore the step and retry it at the same size with each of `attempts` in turn
/// (each algorithm with its own iteration limit, same test type and tolerance). If all of them fail, the
/// step is taken in pieces, each committed when it converges (as `analyze(1, h)` would be) after the same
/// ladder: a piece that fails halves the piece size (down to `dt / 2^max_halvings`), and two converged
/// pieces in a row double it again (up to `dt / 2`), so the rest of the step goes on at the size that
/// worked instead of starting over at `dt / 2`. The next steps start at the size the last one ended with (and
/// grow from there the same way, back to whole steps), so a hard stretch of the record does not pay for the
/// full-size failures again on every step. Only the full step is reported; its time lands on the grid.
#[derive(Debug, Clone)]
pub struct Recovery {
    /// Each fallback algorithm and its iteration limit, in the order they are tried.
    pub attempts: Vec<(Algorithm, usize)>,
    pub max_halvings: u32,
    /// Failed attempts a step may spend (its first one included) before it fails; `None` for no limit.
    pub max_failed_attempts: Option<u32>,
}

/// Converged pieces in a row after which a recovering step doubles its piece size again.
const GROW_AFTER: u32 = 2;

/// How `Recovery` took a step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RecoveryInfo {
    /// Attempts that failed (the first one included; `0` when the step went on in pieces and none failed).
    pub failed_attempts: u32,
    /// Converged pieces the step was taken in: `1` when a fallback algorithm took it whole.
    pub pieces: u32,
    /// The smallest piece's size.
    pub smallest_dt: f64,
    /// The deepest halving the step reached (pieces of `dt / 2^deepest_halving`; 0 when it was taken whole).
    pub deepest_halving: u32,
    /// The halving the step ended at, carried into the next step (0: back to whole steps).
    pub end_halving: u32,
    /// The ladder rung of the attempt that converged last: 0 for the stage's own algorithm, `k` for the `k`-th
    /// fallback.
    pub converged_rung: u32,
    /// The step went on in the pieces the step before ended with, without a whole-step attempt.
    pub carried: bool,
    /// The verdict on the step's last failed attempt (`None` when none failed).
    pub verdict: Option<Verdict>,
}

/// Where a step under way stands (`TransientAnalysis::in_step`).
#[derive(Debug, Clone, Copy)]
pub struct InStep {
    pub step: usize,
    /// Attempts made so far, and how many failed.
    pub attempts: u32,
    pub failed_attempts: u32,
    /// The piece size being tried: `dt / 2^halvings` (0 for the whole step).
    pub halvings: u32,
    /// The share of the step already converged.
    pub fraction: f64,
    /// The algorithm of the next attempt.
    pub next_algorithm: Algorithm,
    /// When the step began, on the diagnostics clock.
    pub started: f64,
}

/// A step under way: everything `advance_attempt` needs to take its next attempt.
#[derive(Debug, Clone)]
struct Pending {
    step: usize,
    start: f64,
    started: f64,
    info: RecoveryInfo,
    work: (usize, usize),
    attempts: u32,
    phase: Phase,
}

#[derive(Debug, Clone, Copy)]
enum Phase {
    /// The whole step, at ladder rung `rung`.
    Whole { rung: usize },
    /// Pieces of `dt / 2^halvings`, `done` of `total` units converged, `streak` converged in a row.
    Pieces {
        done: u64,
        total: u64,
        halvings: u32,
        streak: u32,
        rung: usize,
    },
}

/// Time-history (transient) analysis via Newmark-beta integration — a
/// distinct type from `Analysis`, not a third `Integrator`/`Algorithm`
/// variant squeezed into it: static analysis is about a scalar load factor
/// and (optionally) Newton-iterating displacement at a fixed time, dynamic
/// analysis is about propagating a very different state (displacement,
/// velocity, acceleration) forward through *actual* time. Trying to unify
/// them into one `Analysis`/`AnalysisBuilder` would blur two genuinely
/// different physical processes for no real benefit — same reasoning as
/// `modal_analysis` being a free function rather than an `Analysis` mode.
///
/// Fixed at the "average acceleration" Newmark parameters
/// (`beta = 1/4, gamma = 1/2`) — unconditionally stable, the standard
/// default (matches OpenSees' own `Newmark` integrator default). Exact for
/// genuinely linear elastic response (`Truss`/
/// `ZeroLength`/`ElasticBeamColumn` with linear materials) since the
/// tangent stiffness formed once per step doesn't change with displacement
/// — one linear solve per step, no Newton iteration, mirroring `Algorithm::
/// Linear`'s same caveat for the static case. A Newton-iterated corrector
/// (needed once nonlinear materials are driven dynamically) is a natural
/// extension, not built until something needs it.
///
/// Generic over the same kinematic profile as `Domain`/`Analysis` (see
/// `Domain`'s doc comment) — Newmark stepping, the initial-acceleration
/// solve, and ground-motion excitation only ever touch `domain` through its
/// generic free-DOF interface (mass diagonal, gather/scatter, tangent
/// assembly, `direction_incidence`), never anything DOF-count-specific, so
/// one implementation covers both `Domain`/`Domain3`. Defaults to the
/// planar profile, so bare `TransientAnalysis` keeps working unchanged;
/// `TransientAnalysis3` (spatial) is a type alias below. A spatial
/// `GroundMotion::direction` of `0..3` selects `ux`/`uy`/`uz`, unchanged
/// from planar beyond the extra valid index.
pub struct TransientAnalysis<
    const NDIM: usize = PLANAR_NDIM,
    const NDOF: usize = NDF,
    NId = NodeId,
    E = Element,
> where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId>,
{
    domain: Domain<NDIM, NDOF, NId, E>,
    mass: DVector<f64>,
    damping: RayleighDamping,
    dt: f64,
    solver: SparseSolver,
    time: f64,
    step_count: usize,
    /// Each active `GroundMotion` paired with its precomputed `mass ⊙
    /// direction_incidence` (`Domain::direction_incidence`) — computed once
    /// (here, and again whenever `with_ground_motion` adds one), not every
    /// step, mirroring how `mass` itself is precomputed once.
    ground_motions: Vec<(GroundMotion, DVector<f64>)>,
    /// `Algorithm::Linear` (today's original, only behavior) unless
    /// `with_algorithm` opts into a real Newton corrector — see
    /// `docs/algorithms.md` §6.1 and `with_algorithm`'s doc comment.
    algorithm: Algorithm,
    test: ConvergenceTest,
    /// Only ever populated/read when `algorithm` is `Newton`/`KrylovNewton`
    /// — see `Analysis::cached_factorization`'s doc comment for what this
    /// caches and why it persists across `step()` calls.
    cached_factorization: Option<SparseFactorization>,
    /// `Domain::lumped_masses_all`, for the ground-motion inertia in `reaction`: element and nodal
    /// masses never change during the analysis, so one pass at construction replaces a sweep over
    /// every element per recorded reaction.
    lumped_mass: slotmap::SecondaryMap<NId, [f64; NDOF]>,
    initial_acceleration: InitialAcceleration,
    recovery: Option<Recovery>,
    /// The piece size (as halvings of `dt`) and converged pieces in a row the last recovered step ended with, so
    /// the next step goes on from there (`Recovery`). `None` once steps are whole again.
    carry: Option<(u32, u32)>,
    /// The step under way, between `advance_attempt` calls.
    pending: Option<Pending>,
    /// Attempt reports not yet taken (`take_reports`).
    reports: Vec<AttemptReport<E::Id>>,
    log: IterationLog<E::Id>,
    /// The node accelerations the domain arrived with, for `InitialAcceleration::Committed`.
    committed_acceleration: DVector<f64>,
}

/// Where a transient analysis's initial acceleration comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InitialAcceleration {
    /// From equilibrium at `t = 0`: `M a0 = F0 - R(u0) - C v0 - M ι ag(0)`. Consistent initial conditions
    /// for a run that starts from rest or from given displacements and velocities.
    #[default]
    Equilibrium,
    /// The domain's committed node accelerations, as OpenSees' `Newmark::domainChanged` does: zero after a
    /// static stage, the last step's after a transient one. A load applied as a step at `t = 0` or a record
    /// with `ag(0) != 0` then enters through the first step instead of through `a0`.
    Committed,
}

/// `TransientAnalysis`'s spatial instantiation — see `Domain3`'s doc
/// comment for why this is a type alias rather than a hand-duplicated
/// struct.
pub type TransientAnalysis3 = TransientAnalysis<SPATIAL_NDIM, SPATIAL_NDF, Node3Id, Element3>;

impl<const NDIM: usize, const NDOF: usize, NId, E> TransientAnalysis<NDIM, NDOF, NId, E>
where
    NId: NodeKey,
    E: ElementOps<NDIM, NDOF, NId> + Clone,
    E::Load: Clone,
{
    /// Builds a transient analysis from a domain whose nodes may already
    /// carry initial conditions (`Node::with_initial_displacement`/
    /// `with_initial_velocity`). Computes the one thing Newmark needs that
    /// isn't a direct initial condition: a consistent initial acceleration
    /// from equilibrium at t=0, `M*a0 = F0 - K*u0 - C*v0 - M*ι*ag(0)` (the
    /// last term only present once `with_ground_motion` adds one — see
    /// `recompute_initial_acceleration`). `M` is diagonal, so this is a
    /// single elementwise division, no solve needed.
    pub fn new(
        mut domain: Domain<NDIM, NDOF, NId, E>,
        damping: RayleighDamping,
        dt: f64,
    ) -> Result<Self, AnalysisError> {
        assert!(dt > 0.0, "Newmark dt must be positive");

        domain.validate().map_err(AnalysisError::InvalidModel)?;
        let mass = domain.assemble_mass_diagonal();
        let n = domain.num_free_dofs();
        for i in 0..n {
            if !mass[i].is_finite() || mass[i] < 0.0 {
                return Err(AnalysisError::SingularSystem);
            }
        }

        let lumped_mass = domain.lumped_masses_all();
        let mut analysis = TransientAnalysis {
            lumped_mass,
            domain,
            mass,
            damping,
            dt,
            solver: SparseSolver::new(),
            time: 0.0,
            step_count: 0,
            ground_motions: Vec::new(),
            algorithm: Algorithm::Linear,
            // Never read while `algorithm` is `Linear` — a placeholder
            // that would be an obviously-wrong choice if `with_algorithm`
            // were accidentally skipped, rather than a plausible-looking
            // default silently doing the wrong thing.
            test: ConvergenceTest::NormUnbalance {
                tol: f64::NAN,
                max_iter: 0,
            },
            cached_factorization: None,
            initial_acceleration: InitialAcceleration::Equilibrium,
            committed_acceleration: DVector::zeros(0),
            recovery: None,
            carry: None,
            pending: None,
            reports: Vec::new(),
            log: IterationLog::new(Diagnostics::default()),
        };
        analysis.committed_acceleration = analysis.domain.gather_acceleration();
        analysis.recompute_initial_acceleration()?;
        Ok(analysis)
    }

    /// Chooses where the initial acceleration comes from (`Equilibrium` unless this is called). Must be
    /// called before any `step()`. Fails only as `new` can.
    pub fn with_initial_acceleration(
        mut self,
        initial: InitialAcceleration,
    ) -> Result<Self, AnalysisError> {
        self.initial_acceleration = initial;
        self.recompute_initial_acceleration()?;
        Ok(self)
    }

    /// Opts into a real Newton corrector (`docs/algorithms.md` §6.1)
    /// instead of the default `Algorithm::Linear` (today's original
    /// behavior: one effective-system solve per step, no iteration, exact
    /// only for linear-material response). Mirrors `with_ground_motion`'s
    /// consuming-builder style; unlike it, doesn't need to re-derive
    /// anything (the initial acceleration doesn't depend on `algorithm`).
    pub fn with_algorithm(mut self, algorithm: Algorithm, test: ConvergenceTest) -> Self {
        self.algorithm = algorithm;
        self.test = test;
        self
    }

    /// Retries failed steps as `Recovery` describes instead of failing at once.
    pub fn with_recovery(mut self, recovery: Recovery) -> Self {
        self.recovery = Some(recovery);
        self
    }

    /// Adds a `GroundMotion` and re-derives the initial acceleration to
    /// include its contribution at `t=0` (usually zero — accelerograms
    /// conventionally start at `ag(0) = 0` — but not assumed). Must be
    /// called before any `step()`; re-scatters/re-commits the domain's
    /// state exactly as `new` did, so it's equivalent to having passed this
    /// motion to `new` directly. Fails only as `new` can (an element that
    /// cannot determine its state at the initial condition).
    pub fn with_ground_motion(mut self, motion: GroundMotion) -> Result<Self, AnalysisError> {
        let incidence = self.domain.direction_incidence(motion.direction);
        let mass_incidence = self.mass.component_mul(&incidence);
        self.ground_motions.push((motion, mass_incidence));
        self.recompute_initial_acceleration()?;
        Ok(self)
    }

    fn recompute_initial_acceleration(&mut self) -> Result<(), AnalysisError> {
        let n = self.domain.num_free_dofs();
        let u0 = self.domain.gather_displacement();
        let v0 = self.domain.gather_velocity();
        if self.initial_acceleration == InitialAcceleration::Committed {
            self.domain
                .scatter_state(&u0, &v0, &self.committed_acceleration);
            self.domain.commit(self.time)?;
            return Ok(());
        }
        let (_k, resistance0) = self.domain.assemble_tangent_and_resistance(self.time)?;
        let load0 = self.domain.assemble_reference_load(self.time);
        // At the initial (committed) state `K_c = K_t`, so both stiffness terms share one product,
        // skipped (a whole assembly) when neither is used.
        let beta_k = self.damping.beta_k + self.damping.beta_k_comm;
        let k_v0 = (beta_k != 0.0)
            .then(|| self.domain.multiply_stiffness(&v0, self.time))
            .transpose()?;
        let ground_force0 = self.ground_force(self.time);

        let mut a0 = DVector::<f64>::zeros(n);
        for i in 0..n {
            let mut c_v0_i = self.damping.alpha_m * self.mass[i] * v0[i];
            if let Some(k_v0) = &k_v0 {
                c_v0_i += beta_k * k_v0[i];
            }
            // Massless equilibrium rows (e.g. beam rotations) are solved through
            // K + a1 M + a4 C on the first step; they carry no inertial force.
            // Keep their initial acceleration at zero instead of dividing by zero.
            if self.mass[i] > 0.0 {
                a0[i] = (load0[i] - resistance0[i] - c_v0_i + ground_force0[i]) / self.mass[i];
            }
        }
        self.domain.scatter_state(&u0, &v0, &a0);
        // Align committed material state with the given initial condition
        // (matters if `with_initial_displacement` was used) before any
        // stepping begins — see `Material`'s doc comment.
        self.domain.commit(self.time)?;
        Ok(())
    }

    /// `-M·ι·ag(t)`, summed over every active `GroundMotion` — the
    /// effective inertial force contribution to `f_eff` (`try_step`) and to
    /// the initial-acceleration equilibrium (`recompute_initial_acceleration`).
    fn ground_force(&self, time: f64) -> DVector<f64> {
        let mut force = DVector::<f64>::zeros(self.domain.num_free_dofs());
        for (motion, mass_incidence) in &self.ground_motions {
            let ag = motion.acceleration(time);
            if ag != 0.0 {
                force -= mass_incidence * ag;
            }
        }
        force
    }

    /// The linear solver, for its diagnostic counters (`SparseSolver::numeric_factorizations`).
    pub fn solver(&self) -> &SparseSolver {
        &self.solver
    }

    pub fn domain(&self) -> &Domain<NDIM, NDOF, NId, E> {
        &self.domain
    }

    /// Support reaction including the uniform-excitation inertial load at that
    /// restrained DOF. Like OpenSees' plain reaction recorder, excludes damping
    /// and relative inertial forces (use relative acceleration separately).
    /// `Err` as `Domain::reaction`.
    pub fn reaction(&self, node: NId, dof: usize) -> Result<f64, ElementError> {
        let acceleration: f64 = self
            .ground_motions
            .iter()
            .filter(|(motion, _)| motion.direction == dof)
            .map(|(motion, _)| motion.acceleration(self.time))
            .sum();
        Ok(
            self.domain.reaction(node, dof, self.time)?
                + self.lumped_mass[node][dof] * acceleration,
        )
    }

    /// `reaction` at every node and DOF: one pass over the elements (`Domain::reactions_all`)
    /// instead of one per DOF. Agrees with `reaction` bit for bit.
    pub fn reactions_all(&self) -> Result<slotmap::SecondaryMap<NId, [f64; NDOF]>, ElementError> {
        let mut all = self.domain.reactions_all(self.time)?;
        let mut acceleration = [0.0; NDOF];
        for (dof, a) in acceleration.iter_mut().enumerate() {
            *a = self
                .ground_motions
                .iter()
                .filter(|(motion, _)| motion.direction == dof)
                .map(|(motion, _)| motion.acceleration(self.time))
                .sum();
        }
        for (node, total) in all.iter_mut() {
            for dof in 0..NDOF {
                total[dof] += self.lumped_mass[node][dof] * acceleration[dof];
            }
        }
        Ok(all)
    }

    /// `reaction` at every DOF of `nodes`, node-major (`reactions_all`).
    pub fn reactions_at(&self, nodes: &[NId]) -> Result<Vec<f64>, ElementError> {
        let all = self.reactions_all()?;
        Ok(nodes.iter().flat_map(|&node| all[node]).collect())
    }

    /// Ends this (dynamic) phase and hands back the `Domain` — symmetric
    /// with `Analysis::into_domain`, so a dynamic phase can itself be
    /// followed by another phase (static or dynamic).
    pub fn into_domain(self) -> Domain<NDIM, NDOF, NId, E> {
        self.domain
    }

    pub fn time(&self) -> f64 {
        self.time
    }

    /// Advance one Newmark step of size `dt`. External load each step is
    /// `Domain::assemble_reference_load(time)` (every `LoadPattern`'s
    /// current/frozen contribution — see its doc comment) plus each active
    /// `GroundMotion`'s effective inertial force at `time` (`ground_force`).
    ///
    /// On failure, the domain and `time`/`step_count` are restored to their
    /// state before this call — same reasoning as `Analysis::step`. Element and material state only
    /// changes on `commit`, so the node kinematics are the whole rollback point: no domain clone. (Under `Recovery`,
    /// a step that fails after some pieces converged leaves the domain at the last converged piece.)
    pub fn step(&mut self) -> Result<TransientStepResult, AnalysisError> {
        loop {
            if let Some(result) = self.advance_attempt()? {
                return Ok(result);
            }
        }
    }

    /// Runs one attempt of the current step (starting one if none is under way): `Some` when the step is done,
    /// `None` when it goes on (`in_step` says where). A step without recovery, or whose first attempt converges, is
    /// done in one call. Running a step attempt by attempt gives exactly what `step` gives.
    pub fn advance_attempt(&mut self) -> Result<Option<TransientStepResult>, AnalysisError> {
        if self.pending.is_none() {
            self.begin_step();
        }
        let result = self.run_attempt();
        if result.is_err() {
            self.pending = None;
            self.carry = None;
        }
        result
    }

    /// Where the step under way stands (`None` between steps).
    pub fn in_step(&self) -> Option<InStep> {
        let p = self.pending.as_ref()?;
        let (halvings, done, total, rung) = match p.phase {
            Phase::Whole { rung } => (0, 0, 1, rung),
            Phase::Pieces {
                done,
                total,
                halvings,
                rung,
                ..
            } => (halvings, done, total, rung),
        };
        Some(InStep {
            step: p.step,
            attempts: p.attempts,
            failed_attempts: p.info.failed_attempts,
            halvings,
            fraction: done as f64 / total as f64,
            next_algorithm: self.rung_algorithm(rung).0,
            started: p.started,
        })
    }

    /// The reports of the attempts made since the last call (`AttemptReport`), in order.
    pub fn take_reports(&mut self) -> Vec<AttemptReport<E::Id>> {
        std::mem::take(&mut self.reports)
    }

    /// Sets what the analysis records about convergence. At `High` the nonlinear elements (those `ElementOps::probe`
    /// reports on) are probed every iteration.
    pub fn with_diagnostics(mut self, diagnostics: Diagnostics) -> Self {
        self.log = IterationLog::new(diagnostics);
        if diagnostics.high() {
            self.log.probes = self
                .domain
                .probed_elements()
                .into_iter()
                .map(|element| ProbeTrack {
                    element,
                    history: [None, None],
                    flips: 0,
                    last: None,
                })
                .collect();
        }
        self
    }

    pub fn diagnostics(&self) -> Diagnostics {
        self.log.diagnostics
    }

    fn begin_step(&mut self) {
        let step = self.step_count + 1;
        // A step starts on every piece grid, so a carried size may grow here (back to whole steps after two
        // converged pieces at dt / 2).
        let carried = match self.carry.take() {
            Some((halvings, streak)) if streak >= GROW_AFTER => Some((halvings - 1, 0)),
            carried => carried,
        }
        .filter(|&(halvings, _)| halvings > 0)
        .filter(|_| self.recovery.is_some());
        let max_halvings = self.recovery.as_ref().map_or(0, |r| r.max_halvings.max(1));
        let phase = match carried {
            Some((halvings, streak)) => Phase::Pieces {
                done: 0,
                total: 1u64 << max_halvings,
                halvings: halvings.clamp(1, max_halvings),
                streak,
                rung: 0,
            },
            None => Phase::Whole { rung: 0 },
        };
        let deepest = match phase {
            Phase::Pieces { halvings, .. } => halvings,
            Phase::Whole { .. } => 0,
        };
        self.pending = Some(Pending {
            step,
            start: self.time,
            started: self.log.diagnostics.now(),
            info: RecoveryInfo {
                failed_attempts: 0,
                pieces: 0,
                smallest_dt: self.dt,
                deepest_halving: deepest,
                end_halving: 0,
                converged_rung: 0,
                carried: carried.is_some(),
                verdict: None,
            },
            work: (0, 0),
            attempts: 0,
            phase,
        });
    }

    /// The algorithm and test of rung `rung` of the ladder: 0 is the stage's own, `k` the `k`-th fallback.
    fn rung_algorithm(&self, rung: usize) -> (Algorithm, ConvergenceTest) {
        match rung.checked_sub(1) {
            None => (self.algorithm, self.test),
            Some(k) => {
                let (algorithm, max_iter) = self
                    .recovery
                    .as_ref()
                    .expect("a fallback rung needs recovery")
                    .attempts[k];
                (algorithm, self.test.with_max_iter(max_iter))
            }
        }
    }

    fn run_attempt(&mut self) -> Result<Option<TransientStepResult>, AnalysisError> {
        let p = self.pending.as_ref().expect("begun above");
        let (step, index) = (p.step, p.attempts);
        let (h, rung, halvings) = match p.phase {
            Phase::Whole { rung } => (self.dt, rung, 0),
            Phase::Pieces { halvings, rung, .. } => {
                (self.dt / f64::from(1u32 << halvings), rung, halvings)
            }
        };
        let alternative = (rung > 0).then(|| self.rung_algorithm(rung));
        let (algorithm, test) = alternative.unwrap_or((self.algorithm, self.test));
        self.log.clear();
        let t0 = self.log.diagnostics.now();
        let result = self.attempt(h, alternative, step);
        let seconds = self.log.diagnostics.now() - t0;
        let report = self.report(
            step, index, halvings, rung, algorithm, test, &result, seconds,
        );
        let verdict = report.verdict;
        self.reports.push(report);
        let recovery = self.recovery.clone();
        let p = self.pending.as_mut().expect("begun above");
        p.attempts += 1;
        match result {
            Ok((iterations, factorizations)) => {
                p.work.0 += iterations;
                p.work.1 += factorizations;
                p.info.pieces += 1;
                p.info.smallest_dt = p.info.smallest_dt.min(h);
                p.info.converged_rung = rung as u32;
                let finish = match &mut p.phase {
                    Phase::Whole { .. } => Some(None),
                    Phase::Pieces {
                        done,
                        total,
                        halvings,
                        streak,
                        rung,
                    } => {
                        let units = *total >> *halvings;
                        *done += units;
                        *streak += 1;
                        *rung = 0;
                        if *streak >= GROW_AFTER && *halvings > 1 && done.is_multiple_of(2 * units)
                        {
                            *halvings -= 1;
                            *streak = 0;
                        }
                        (*done >= *total).then_some(Some((*halvings, *streak)))
                    }
                };
                Ok(finish.map(|carry| self.finish_step(carry)))
            }
            Err(error) => {
                let Some(recovery) = recovery.filter(|_| retryable(&error)) else {
                    return Err(error);
                };
                p.info.failed_attempts += 1;
                p.info.verdict = verdict;
                // The whole step's first attempt counts towards the cap but never ends the step by itself.
                let first = matches!(p.phase, Phase::Whole { rung: 0 });
                if !first
                    && recovery
                        .max_failed_attempts
                        .is_some_and(|max| p.info.failed_attempts >= max)
                {
                    return Err(AnalysisError::FailedToConverge { step });
                }
                let rungs = 1 + recovery.attempts.len();
                match &mut p.phase {
                    Phase::Whole { rung } => {
                        if *rung + 1 < rungs {
                            *rung += 1;
                        } else if recovery.max_halvings == 0 {
                            return Err(AnalysisError::FailedToConverge { step });
                        } else {
                            p.phase = Phase::Pieces {
                                done: 0,
                                total: 1u64 << recovery.max_halvings,
                                halvings: 1,
                                streak: 0,
                                rung: 0,
                            };
                            p.info.deepest_halving = p.info.deepest_halving.max(1);
                        }
                    }
                    Phase::Pieces {
                        halvings,
                        streak,
                        rung,
                        ..
                    } => {
                        if *rung + 1 < rungs {
                            *rung += 1;
                        } else if *halvings >= recovery.max_halvings {
                            return Err(AnalysisError::FailedToConverge { step });
                        } else {
                            *halvings += 1;
                            *streak = 0;
                            *rung = 0;
                            p.info.deepest_halving = p.info.deepest_halving.max(*halvings);
                        }
                    }
                }
                Ok(None)
            }
        }
    }

    /// Ends the step under way: lands its time on the grid and hands on the piece size to carry.
    fn finish_step(&mut self, carry: Option<(u32, u32)>) -> TransientStepResult {
        let mut p = self.pending.take().expect("a step under way");
        let recovered = p.info.failed_attempts > 0 || p.info.carried;
        self.carry = carry;
        if carry.is_some() {
            // The pieces add up to `dt` up to rounding; land on the grid the unbroken steps use.
            self.time = p.start + self.dt;
        }
        p.info.end_halving = carry.map_or(0, |(halvings, _)| halvings);
        self.step_count = p.step;
        TransientStepResult {
            step: p.step,
            time: self.time,
            iterations: p.work.0,
            factorizations: p.work.1,
            recovery: recovered.then_some(p.info),
            seconds: self.log.diagnostics.now() - p.started,
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn report(
        &self,
        step: usize,
        index: u32,
        halvings: u32,
        rung: usize,
        algorithm: Algorithm,
        test: ConvergenceTest,
        result: &Result<(usize, usize), AnalysisError>,
        seconds: f64,
    ) -> AttemptReport<E::Id> {
        let converged = result.is_ok();
        let log = &self.log;
        let iterations = match result {
            Ok((iterations, _)) => *iterations,
            Err(_) => log.records.len(),
        };
        let mut report = AttemptReport {
            step,
            index,
            halvings,
            rung: rung as u32,
            algorithm,
            max_iter: test.max_iter(),
            iterations,
            converged,
            verdict: None,
            record: Vec::new(),
            seconds,
            hot: Vec::new(),
            blame: Vec::new(),
            cost: None,
        };
        if converged {
            return report;
        }
        // `Linear` keeps no record; a singular factorization fails it.
        let singular = log.singular || matches!(result, Err(AnalysisError::SingularSystem));
        // The record says nothing about an element that failed inside its own iteration; what helps is a smaller step.
        report.verdict = Some(match result {
            Err(AnalysisError::ElementFailed { .. }) => Verdict::Diverging,
            _ => classify(&log.records, singular),
        });
        report.record = log.records.clone();
        if log.high() {
            report.hot = log.hot_equations();
            report.cost = Some(log.cost);
            report.blame = self.blame(&report.hot);
        }
        report
    }

    /// The elements to blame for a failed attempt: those that flipped regime, then those touching the most hot
    /// equations, then the least stiff (`High`).
    fn blame(&self, hot: &[HotEquation]) -> Vec<ElementBlame<E::Id>> {
        let hot_eqs: std::collections::HashSet<usize> = hot.iter().map(|h| h.equation).collect();
        let mut blamed: Vec<ElementBlame<E::Id>> = self
            .log
            .probes
            .iter()
            .filter_map(|track| {
                let probe = track.last?;
                let element = self.domain.element(track.element);
                let touches = element
                    .nodes()
                    .iter()
                    .flat_map(|&node| (0..NDOF).map(move |dof| (node, dof)))
                    .filter_map(|(node, dof)| self.domain.equation_of(node, dof))
                    .filter(|eq| hot_eqs.contains(eq))
                    .count() as u32;
                (track.flips > 0 || touches > 0 || probe.regime != Regime::Elastic).then_some(
                    ElementBlame {
                        element: track.element,
                        flips: track.flips,
                        hot: touches,
                        tangent_ratio: probe.tangent_ratio,
                        regime: probe.regime,
                    },
                )
            })
            .collect();
        blamed.sort_by(|a, b| {
            b.flips
                .cmp(&a.flips)
                .then(b.hot.cmp(&a.hot))
                .then(a.tangent_ratio.total_cmp(&b.tangent_ratio))
        });
        blamed.truncate(BLAMED_ELEMENTS);
        blamed
    }

    /// One Newmark step of size `h` from the committed state, with the stage's algorithm and test or
    /// `alternative`'s. Committed when it converges; otherwise the domain and `time` are restored. Element
    /// and material state only changes on `commit`, so the node kinematics are the whole rollback point.
    fn attempt(
        &mut self,
        h: f64,
        alternative: Option<(Algorithm, ConvergenceTest)>,
        step: usize,
    ) -> Result<(usize, usize), AnalysisError> {
        let snapshot = self.domain.kinematics();
        let time = self.time;
        // A commit that fails (an element cannot determine its state at the accepted point, which a test on the
        // increment alone accepts without reassembling) commits nothing and fails the attempt.
        let result = self
            .try_step(h, alternative, step)
            .and_then(|work| self.timed_commit().map(|()| work));
        if result.is_err() {
            self.domain.restore_kinematics(&snapshot);
            self.time = time;
        }
        result
    }

    fn timed_commit(&mut self) -> Result<(), AnalysisError> {
        let high = self.log.high();
        let t0 = if high {
            self.log.diagnostics.now()
        } else {
            0.0
        };
        self.domain.commit(self.time)?;
        if high {
            self.log.cost.commit += self.log.diagnostics.now() - t0;
        }
        Ok(())
    }

    /// Forms and solves one Newmark step of size `h`. The stage's own cached factorization serves only its
    /// own algorithm at its own `dt` (an `initial` tangent's factorization holds that `dt`'s mass and
    /// damping coefficients); fallback algorithms and smaller pieces factor for themselves.
    fn try_step(
        &mut self,
        h: f64,
        alternative: Option<(Algorithm, ConvergenceTest)>,
        step: usize,
    ) -> Result<(usize, usize), AnalysisError> {
        let (algorithm, test) = alternative.unwrap_or((self.algorithm, self.test));
        let own_cache = alternative.is_none() && h == self.dt;
        let mut scratch = None;
        let time_n = self.time;
        self.time += h;

        let (beta, gamma, dt) = (0.25, 0.5, h);
        let a1 = 1.0 / (beta * dt * dt);
        let a2 = 1.0 / (beta * dt);
        let a3 = 1.0 / (2.0 * beta) - 1.0;
        let a4 = gamma / (beta * dt);
        let a5 = gamma / beta - 1.0;
        let a6 = dt * (gamma / (2.0 * beta) - 1.0);

        let u_n = self.domain.gather_displacement();
        let v_n = self.domain.gather_velocity();
        let a_n = self.domain.gather_acceleration();

        let mass_coeff = a1 + a4 * self.damping.alpha_m;
        let stiffness_coeff = 1.0 + a4 * self.damping.beta_k;
        // OpenSees' `Kc`: the tangent at the last committed state (`u_n`, at `time_n`), fixed for the whole
        // step; `None` when `beta_k_comm` is zero. Every step's first assembly is at `u_n` with the trial
        // state equal to the committed one, so it is that tangent whenever element loads (which load-dependent
        // elements fold into their tangent) are the same at `time_n` and `time`: then it is taken from there
        // (`take_first`) instead of assembled separately.
        let beta_k_comm = self.damping.beta_k_comm;
        let time = self.time;
        let take_first = beta_k_comm != 0.0 && self.domain.element_loads_equal(time_n, time);
        let mut committed_k = (beta_k_comm != 0.0 && !take_first)
            .then(|| self.domain.assemble_tangent_and_resistance(time_n))
            .transpose()?
            .map(|(k, _)| k);
        let external = self.domain.assemble_reference_load(time) + self.ground_force(time);

        let (iterations, factorizations) = match algorithm {
            // OpenSees' `Linear`: one Newton iteration from the Newmark predictor (displacement held,
            // velocity and acceleration predicted) against the true residual, accepted without a test.
            // For a linear model this is the classic total-displacement solve `K_eff u = f_eff`; unlike that
            // form it does not assume `F_int = K u`, so it stays right once an element is nonlinear or
            // carries state (it is then a one-iteration Newton step, as in OpenSees).
            Algorithm::Linear => {
                let v_p = &v_n * (-a5) - &a_n * a6;
                let a_p = &v_n * (-a2) - &a_n * a3;
                self.domain.scatter_state(&u_n, &v_p, &a_p);
                // One assembly at `u_n` serves the operator and both stiffness-damping forces.
                let (k, resistance) = self.domain.assemble_tangent_and_resistance(time)?;
                if take_first {
                    committed_k = Some(k.clone());
                }
                let k_v = (self.damping.beta_k != 0.0).then(|| multiply_sparse(&k, &v_p));
                let kc_v = committed_k.as_ref().map(|kc| multiply_sparse(kc, &v_p));
                let k_eff = self.domain.newmark_operator(
                    k,
                    &self.mass,
                    mass_coeff,
                    stiffness_coeff,
                    committed_k.as_ref().map(|kc| (kc, a4 * beta_k_comm)),
                );
                let n = self.domain.num_free_dofs();
                let mut residual = external;
                for i in 0..n {
                    let mut f = resistance[i] + self.damping.alpha_m * self.mass[i] * v_p[i];
                    if let Some(k_v) = &k_v {
                        f += self.damping.beta_k * k_v[i];
                    }
                    if let Some(kc_v) = &kc_v {
                        f += beta_k_comm * kc_v[i];
                    }
                    residual[i] -= f + self.mass[i] * a_p[i];
                }
                let du = self.solver.solve(&k_eff, &residual)?;
                let u_new = &u_n + &du;
                let a_new = &du * a1 - &v_n * a2 - &a_n * a3;
                let v_new = &du * a4 - &v_n * a5 - &a_n * a6;
                self.domain.scatter_state(&u_new, &v_new, &a_new);
                (1, 1)
            }
            // Newton corrector (`docs/algorithms.md` §6.1): iterate the
            // *effective* operator `Op = stiffness_coeff*K(u_trial) +
            // mass_coeff*M` against the residual `external - F_int(u_trial)
            // - C*v_trial - M*a_trial`, `v_trial`/`a_trial` recomputed each
            // iteration from the *cumulative* displacement change since
            // step start (`u_trial - u_n`), via the same Newmark relations
            // the `Linear` arm above uses only once, at the end.
            Algorithm::Newton { .. } | Algorithm::KrylovNewton { .. } => {
                let solver = &self.solver;
                let mass = &self.mass;
                let (alpha_m, beta_k) = (self.damping.alpha_m, self.damping.beta_k);

                // `v_trial`/`a_trial` at the domain's current cumulative
                // displacement change since step start — shared by
                // `form_system` (needs them for the residual) and
                // `after_increment` (needs them to update the domain's
                // velocity/acceleration state), so it's a closure of its
                // own rather than duplicated inline in both places.
                let newmark_state = |u_trial: &DVector<f64>| {
                    let delta_u = u_trial - &u_n;
                    let v_trial = &delta_u * a4 - &v_n * a5 - &a_n * a6;
                    let a_trial = &delta_u * a1 - &v_n * a2 - &a_n * a3;
                    (v_trial, a_trial)
                };

                // `Combined`'s per-equation reference: this step's external
                // force and the committed internal force.
                let force_tolerance = matches!(test, ConvergenceTest::Combined { .. })
                    .then(|| {
                        let (_k, resistance) =
                            self.domain.assemble_tangent_and_resistance(self.time)?;
                        Ok::<_, AnalysisError>(ForceTolerance::for_test(
                            &test,
                            &self.domain.rotational_equations(),
                            &[&external, &resistance],
                        ))
                    })
                    .transpose()?
                    .flatten();

                let (outcome, _) = iterate_to_equilibrium(
                    step,
                    &algorithm,
                    &test,
                    solver,
                    if own_cache {
                        &mut self.cached_factorization
                    } else {
                        &mut scratch
                    },
                    &mut self.domain,
                    0.0,
                    |domain, _scalar| {
                        let u_trial = domain.gather_displacement();
                        let (v_trial, a_trial) = newmark_state(&u_trial);
                        let (k, resistance) = domain.assemble_tangent_and_resistance(time)?;
                        // The step's first assembly (at `u_n`) is `Kc` when `take_first`.
                        if take_first && committed_k.is_none() {
                            committed_k = Some(k.clone());
                        }
                        // Both stiffness-damping forces reuse this assembly's tangent.
                        let k_v = (beta_k != 0.0).then(|| multiply_sparse(&k, &v_trial));
                        let kc_v = committed_k.as_ref().map(|kc| multiply_sparse(kc, &v_trial));
                        let k_eff = domain.newmark_operator(
                            k,
                            mass,
                            mass_coeff,
                            stiffness_coeff,
                            committed_k.as_ref().map(|kc| (kc, a4 * beta_k_comm)),
                        );

                        let n = resistance.len();
                        let mut residual = external.clone();
                        for i in 0..n {
                            let mut f = resistance[i] + alpha_m * mass[i] * v_trial[i];
                            if let Some(k_v) = &k_v {
                                f += beta_k * k_v[i];
                            }
                            if let Some(kc_v) = &kc_v {
                                f += beta_k_comm * kc_v[i];
                            }
                            residual[i] -= f + mass[i] * a_trial[i];
                        }
                        Ok((k_eff, residual))
                    },
                    // No `Integrator::DisplacementControl`-style corrector
                    // here — `TransientAnalysis` has no solved-for pseudo-
                    // time/load-factor scalar at all (`time` is fixed for
                    // the whole step by `dt`), so this hook is unused.
                    |_domain, _k, _current_factorization, du, _scalar, _iteration| Ok((du, 0.0)),
                    |domain| {
                        let u_trial = domain.gather_displacement();
                        let (v_trial, a_trial) = newmark_state(&u_trial);
                        domain.scatter_state(&u_trial, &v_trial, &a_trial);
                    },
                    force_tolerance.as_ref(),
                    true,
                    &mut self.log,
                )?;
                (outcome.iterations, outcome.factorizations)
            }
        };
        Ok((iterations, factorizations))
    }
}

/// Failures `Recovery` retries: those a different algorithm or a smaller step can get past.
fn retryable(error: &AnalysisError) -> bool {
    error.is_retryable() || matches!(error, AnalysisError::SingularSystem)
}
