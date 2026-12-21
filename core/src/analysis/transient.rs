use crate::model::NodeKey;
use nalgebra::DVector;

use crate::model::{
    multiply_sparse, Domain, Element, Element3, ElementOps, Node3Id, NodeId, NDF, PLANAR_NDIM,
    SPATIAL_NDF, SPATIAL_NDIM,
};

use super::{
    convergence::ForceTolerance, iterate_to_equilibrium, Algorithm, AnalysisError, ConvergenceTest,
    GroundMotion, RayleighDamping, SparseFactorization, SparseSolver,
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
        };
        analysis.committed_acceleration = analysis.domain.gather_acceleration();
        analysis.recompute_initial_acceleration();
        Ok(analysis)
    }

    /// Chooses where the initial acceleration comes from (`Equilibrium` unless this is called). Must be
    /// called before any `step()`.
    pub fn with_initial_acceleration(mut self, initial: InitialAcceleration) -> Self {
        self.initial_acceleration = initial;
        self.recompute_initial_acceleration();
        self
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
    /// motion to `new` directly.
    pub fn with_ground_motion(mut self, motion: GroundMotion) -> Self {
        let incidence = self.domain.direction_incidence(motion.direction);
        let mass_incidence = self.mass.component_mul(&incidence);
        self.ground_motions.push((motion, mass_incidence));
        self.recompute_initial_acceleration();
        self
    }

    fn recompute_initial_acceleration(&mut self) {
        let n = self.domain.num_free_dofs();
        let u0 = self.domain.gather_displacement();
        let v0 = self.domain.gather_velocity();
        if self.initial_acceleration == InitialAcceleration::Committed {
            self.domain
                .scatter_state(&u0, &v0, &self.committed_acceleration);
            self.domain.commit(self.time);
            return;
        }
        let (_k, resistance0) = self.domain.assemble_tangent_and_resistance(self.time);
        let load0 = self.domain.assemble_reference_load(self.time);
        // At the initial (committed) state `K_c = K_t`, so both stiffness terms share one product,
        // skipped (a whole assembly) when neither is used.
        let beta_k = self.damping.beta_k + self.damping.beta_k_comm;
        let k_v0 = (beta_k != 0.0).then(|| self.domain.multiply_stiffness(&v0, self.time));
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
        self.domain.commit(self.time);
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
    pub fn reaction(&self, node: NId, dof: usize) -> f64 {
        let acceleration: f64 = self
            .ground_motions
            .iter()
            .filter(|(motion, _)| motion.direction == dof)
            .map(|(motion, _)| motion.acceleration(self.time))
            .sum();
        self.domain.reaction(node, dof, self.time) + self.lumped_mass[node][dof] * acceleration
    }

    /// `reaction` at every node and DOF: one pass over the elements (`Domain::reactions_all`)
    /// instead of one per DOF. Agrees with `reaction` bit for bit.
    pub fn reactions_all(&self) -> slotmap::SecondaryMap<NId, [f64; NDOF]> {
        let mut all = self.domain.reactions_all(self.time);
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
        all
    }

    /// `reaction` at every DOF of `nodes`, node-major (`reactions_all`).
    pub fn reactions_at(&self, nodes: &[NId]) -> Vec<f64> {
        let all = self.reactions_all();
        nodes.iter().flat_map(|&node| all[node]).collect()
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
    /// changes on `commit`, so the node kinematics are the whole rollback point: no domain clone.
    pub fn step(&mut self) -> Result<TransientStepResult, AnalysisError> {
        let step = self.step_count + 1;
        let start = self.time;
        // A step starts on every piece grid, so a carried size may grow here (back to whole steps after two
        // converged pieces at dt / 2).
        let carried = match self.carry.take() {
            Some((halvings, streak)) if streak >= GROW_AFTER => Some((halvings - 1, 0)),
            carried => carried,
        }
        .filter(|&(halvings, _)| halvings > 0);
        let recovery = self.recovery.clone();
        let (iterations, factorizations, info) = match (carried, recovery) {
            (Some(from), Some(recovery)) => {
                let mut info = RecoveryInfo {
                    failed_attempts: 0,
                    pieces: 0,
                    smallest_dt: self.dt,
                };
                let mut work = (0, 0);
                self.carry = Some(self.pieces(from, &recovery, step, &mut info, &mut work)?);
                self.time = start + self.dt;
                (work.0, work.1, Some(info))
            }
            (_, recovery) => {
                match self.attempt(self.dt, None, step) {
                    Ok((iterations, factorizations)) => (iterations, factorizations, None),
                    Err(error) => {
                        let Some(recovery) = recovery.filter(|_| retryable(&error)) else {
                            return Err(error);
                        };
                        let mut info = RecoveryInfo {
                            failed_attempts: 1,
                            pieces: 0,
                            smallest_dt: self.dt,
                        };
                        let mut work = (0, 0);
                        self.carry = self.recover(&recovery, step, &mut info, &mut work)?;
                        // The pieces add up to `dt` up to rounding; land on the grid the unbroken steps use.
                        self.time = start + self.dt;
                        (work.0, work.1, Some(info))
                    }
                }
            }
        };
        self.step_count = step;
        Ok(TransientStepResult {
            step,
            time: self.time,
            iterations,
            factorizations,
            recovery: info,
        })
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
        let result = self.try_step(h, alternative, step);
        match result {
            Ok(_) => self.domain.commit(self.time),
            Err(_) => {
                self.domain.restore_kinematics(&snapshot);
                self.time = time;
            }
        }
        result
    }

    /// `Recovery` for a step whose first attempt failed: the fallbacks at `dt`, then adaptive pieces (see
    /// `Recovery`). Returns the piece size to carry into the next step (`None` when a fallback took the step
    /// whole). On failure the domain is left at the last converged piece.
    fn recover(
        &mut self,
        recovery: &Recovery,
        step: usize,
        info: &mut RecoveryInfo,
        work: &mut (usize, usize),
    ) -> Result<Option<(u32, u32)>, AnalysisError> {
        if self.ladder(self.dt, true, recovery, step, info, work)? {
            return Ok(None);
        }
        if recovery.max_halvings == 0 {
            return Err(AnalysisError::FailedToConverge { step });
        }
        self.pieces((1, 0), recovery, step, info, work).map(Some)
    }

    /// Takes the step in adaptive pieces starting at `dt / 2^halvings` with `streak` converged pieces in a row
    /// behind it, and returns the size and streak it ended with.
    fn pieces(
        &mut self,
        (mut halvings, mut streak): (u32, u32),
        recovery: &Recovery,
        step: usize,
        info: &mut RecoveryInfo,
        work: &mut (usize, usize),
    ) -> Result<(u32, u32), AnalysisError> {
        // Positions count units of the smallest piece, so every piece is `dt / 2^halvings` exactly (a power-of-two
        // division) and pieces tile the step without rounding. A piece grows only where twice its size starts.
        let halvings_max = recovery.max_halvings.max(1);
        halvings = halvings.clamp(1, halvings_max);
        let total = 1u64 << halvings_max;
        let mut done = 0u64;
        while done < total {
            let units = total >> halvings;
            let piece = self.dt / f64::from(1u32 << halvings);
            if self.ladder(piece, false, recovery, step, info, work)? {
                done += units;
                streak += 1;
                if streak >= GROW_AFTER && halvings > 1 && done.is_multiple_of(2 * units) {
                    halvings -= 1;
                    streak = 0;
                }
            } else {
                if halvings >= recovery.max_halvings {
                    return Err(AnalysisError::FailedToConverge { step });
                }
                halvings += 1;
                streak = 0;
            }
        }
        Ok((halvings, streak))
    }

    /// One piece of size `h` from the committed state: the stage's own attempt (unless already `tried`), then each
    /// fallback. `Ok(true)` when one converged (committed), `Ok(false)` when all failed (state restored), and
    /// `FailedToConverge` once the step has spent `max_failed_attempts`.
    #[allow(clippy::too_many_arguments)]
    fn ladder(
        &mut self,
        h: f64,
        tried: bool,
        recovery: &Recovery,
        step: usize,
        info: &mut RecoveryInfo,
        work: &mut (usize, usize),
    ) -> Result<bool, AnalysisError> {
        let test = self.test;
        let attempts = (!tried)
            .then_some(None)
            .into_iter()
            .chain(
                recovery
                    .attempts
                    .iter()
                    .map(|&(algorithm, max_iter)| Some((algorithm, test.with_max_iter(max_iter)))),
            )
            .collect::<Vec<_>>();
        for alternative in attempts {
            match self.attempt(h, alternative, step) {
                Ok((iterations, factorizations)) => {
                    work.0 += iterations;
                    work.1 += factorizations;
                    info.pieces += 1;
                    info.smallest_dt = info.smallest_dt.min(h);
                    return Ok(true);
                }
                Err(error) if retryable(&error) => {
                    info.failed_attempts += 1;
                    if recovery
                        .max_failed_attempts
                        .is_some_and(|max| info.failed_attempts >= max)
                    {
                        return Err(AnalysisError::FailedToConverge { step });
                    }
                }
                Err(error) => return Err(error),
            }
        }
        Ok(false)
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
            .then(|| self.domain.assemble_tangent_and_resistance(time_n).0);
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
                let (k, resistance) = self.domain.assemble_tangent_and_resistance(time);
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
                            self.domain.assemble_tangent_and_resistance(self.time);
                        ForceTolerance::for_test(
                            &test,
                            &self.domain.rotational_equations(),
                            &[&external, &resistance],
                        )
                    })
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
                        let (k, resistance) = domain.assemble_tangent_and_resistance(time);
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
                        (k_eff, residual)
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
                )?;
                (outcome.iterations, outcome.factorizations)
            }
        };
        Ok((iterations, factorizations))
    }
}

/// Failures `Recovery` retries: those a different algorithm or a smaller step can get past.
fn retryable(error: &AnalysisError) -> bool {
    matches!(
        error,
        AnalysisError::FailedToConverge { .. } | AnalysisError::SingularSystem
    )
}
