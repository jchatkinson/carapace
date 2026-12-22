use nalgebra::{Matrix3, SMatrix, SVector, Vector3};

use super::super::transform::Corotational2d;
use super::super::{
    BeamIntegration, ElementFailure, ElementLoad, ElementLoad3, Fiber, Fiber3, FiberSection,
    FiberSection3, GeomTransf, GeomTransf3, Node, Node3, Node3Id, NodeId,
};
use super::truss::{SpatialElementMatrix, SpatialElementVector};

/// A 2-node, force-based (flexibility-method) 2D beam-column:
/// unlike every other element in the catalog, its section forces are
/// determined directly from the element's basic (reduced, rigid-body-mode-
/// free) end forces via statics-exact force-interpolation functions —
/// always in equilibrium, regardless of material state — while *section*
/// deformations (and hence the element's tangent) come from inverting each
/// section's nonlinear force-deformation response. That inversion is why
/// this element needs its own internal Newton iteration
/// (`state_determination`) every time `form_tangent_and_resistance` is
/// called, instead of a single direct evaluation like `DispBeamColumn`.
///
/// **Basic system.** 3 dof, rigid-body-mode-free: `v = [v1, v2, v3]` where
/// `v1` is axial elongation and `v2`/`v3` are the end rotations *relative to
/// the chord* (`θ_i - ψ`, `θ_j - ψ`, `ψ = (v2_local - v1_local)/L` the
/// chord's rigid-rotation) — the same objective quantity `GeomTransf`
/// implicitly builds into `ElasticBeamColumn`'s closed-form stiffness, made
/// explicit here because the flexibility method needs an isolated,
/// statically-determinate reduced system to define force-interpolation
/// functions on. Basic forces `q = [q1, q2, q3]` are q1 = axial force, and
/// `q2`/`q3` are *not* simply the local nodal moments — the force
/// interpolation `b(x)` below (and the `a_matrix`/`a_matrix_transpose` map
/// between basic and local systems) were derived to be consistent with
/// `DispBeamColumn`'s already-verified curvature-displacement convention
/// (`FiberSection`'s `M = -sum(stress*area*y)`, `ElasticBeamColumn`'s
/// closed-form `4EI/L`/`2EI/L` pattern) and checked against
/// `ElasticBeamColumn`'s exact elastic stiffness in
/// `core/tests/elements/force_beam.rs` — that test is the actual source of
/// truth for these signs, not a textbook convention taken on faith.
///
/// **State determination algorithm** — ported directly from
/// `xara/SRC/element/Frame/Other/Force/ForceBeamColumn2d.cpp`'s
/// `update()` (the Neuenhofer-Filippou/Spacone-Ciampi-Filippou algorithm
/// that file's header cites), not re-derived by hand; see
/// `state_determination` and
/// `try_state_determination`'s
/// own doc comments for the mechanics (a two-stage per-section correction
/// each outer iteration, an energy-based convergence check, and a
/// bisection fallback when a single jump from `v_commit` to the target
/// `v` doesn't converge directly) — done fresh on every call from
/// `q_commit`/`e_commit`/`v_commit` (see those fields' doc comments for
/// why there's no mutable trial cache). At convergence, the basic tangent
/// stiffness is `F^-1` (`F` the element flexibility `integral(b^T * f_s *
/// b) dx`) — the standard result for force-based elements, from
/// differentiating the equilibrium `r(q, v) = 0` implicit relation.
///
/// Small-displacement by default, with an opt-in `GeomTransf::Corotational`
/// transformation that supplies objective chord-relative basic
/// deformations and the consistent geometric tangent.
/// `BeamIntegration::Lobatto` is the usual choice (endpoints included —
/// plastic hinges concentrate at member ends).
///
/// **Element loads.** A uniform local-axis load enters the section forces
/// exactly, which is the point of a force-based element: `s(x) = b(x)·q +
/// s_p(x)`, where `s_p` is the load's own section force on the statically
/// determinate basic system (axial restrained at node i, simply supported in
/// bending: `N_p = wx·(L−x)`, `M_p = wy·x(x−L)/2`). The load therefore
/// reaches `state_determination`, and the element's nodal resistance is
/// `Aᵀq` — the load's statically equivalent nodal forces (`wx·L` axial at
/// node i, `w·L/2` shear at each end; `form_load_vector`) are the *applied*
/// side. This mirrors OpenSees's `ForceBeamColumn2d` (`sp` and `p0`).
#[derive(Debug, Clone)]
pub struct ForceBeamColumn {
    pub node_i: NodeId,
    pub node_j: NodeId,
    integration: BeamIntegration,
    sections: Vec<FiberSection>,
    transform: GeomTransf,
    /// Mass per unit volume, applied uniformly over the section's total
    /// fiber area, same convention as `DispBeamColumn`. Zero (the default)
    /// means massless.
    pub density: f64,
    /// Last-committed basic force `[q1, q2, q3]` — the state-determination
    /// Newton iteration's starting guess for `q`, refreshed by `commit`.
    q_commit: SVector<f64, 3>,
    /// Last-committed per-section deformation `(eps0, kappa)` — the
    /// starting guess for each section's `e_s`, refreshed by `commit`.
    /// Needed because `FiberSection` has no "given force, find deformation"
    /// operation of its own (only the reverse); the element itself must
    /// track the deformation iterate that state determination corrects.
    e_commit: Vec<(f64, f64)>,
    /// Last-committed basic deformation — the endpoint `q_commit`/
    /// `e_commit` are consistent with, needed so `state_determination` can
    /// subdivide a too-large jump to `v` into smaller intermediate targets
    /// (see its doc comment) rather than only its own start and end point.
    v_commit: SVector<f64, NBD>,
    /// Effective element load `q_commit`/`e_commit` are consistent with —
    /// the starting point for interpolating the load across subdivided
    /// state-determination sub-steps.
    load_commit: ElementLoad,
    max_iters: usize,
    /// Energy tolerance (`dv·dq`) of the state-determination loop. Tight on
    /// purpose (OpenSees's own default): a loose value leaves a freshly
    /// committed state re-evaluating slightly off equilibrium at the same
    /// displacement, which `DisplacementControl`'s first-iteration exactness
    /// relies on never happening.
    tolerance: f64,
    /// Last-committed local nodal force (`a.transpose() * q_commit`, or its
    /// corotational-frame equivalent) — cached at `commit` time rather than
    /// recomputed on demand like every other element's `local_force`,
    /// because recomputing it here would mean re-running `state_
    /// determination`'s Newton iteration, not a cheap closed-form
    /// evaluation. `commit` already produces `q`/`a` as part of finding
    /// `q_commit` itself, so this is free to capture there.
    local_force: SVector<f64, 6>,
    /// The converged state `stage_commit` found, waiting for `commit` to
    /// accept it. `None` outside `Domain::commit`.
    staged: Option<Staged<NBD, (f64, f64), 6>>,
}

/// A force-based element's next committed state, computed by `stage_commit`
/// and accepted by `commit`; `E` is a per-section deformation tuple.
#[derive(Debug, Clone)]
struct Staged<const NB: usize, E, const NL: usize> {
    q: SVector<f64, NB>,
    e: Vec<E>,
    v: SVector<f64, NB>,
    local_force: SVector<f64, NL>,
}

/// Each sub-step's jump shrinks by this factor per subdivision round
/// (`state_determination`).
const SUBDIVISION_FACTOR: usize = 4;
/// The most sub-steps `state_determination` splits one increment into before
/// it reports `ElementFailure::StateDetermination`.
const MAX_SUBDIVISIONS: usize = 256;

/// `2` — number of section force/deformation components (`N`, `M`; 2D, no
/// shear/torsion).
const NSD: usize = 2;
/// `3` — number of basic (reduced) element dof.
const NBD: usize = 3;

/// `(basic force, per-section (eps0, kappa), basic tangent stiffness)` —
/// [`ForceBeamColumn::state_determination`] and
/// [`ForceBeamColumn::try_state_determination`]'s common result shape.
type StateDeterminationResult = (SVector<f64, NBD>, Vec<(f64, f64)>, SMatrix<f64, NBD, NBD>);

impl ForceBeamColumn {
    pub fn new(
        node_i: NodeId,
        node_j: NodeId,
        fibers: Vec<Fiber>,
        integration: BeamIntegration,
    ) -> Self {
        let n_points = integration.points().len();
        let sections = (0..n_points)
            .map(|_| FiberSection::new(fibers.clone()))
            .collect();
        ForceBeamColumn {
            node_i,
            node_j,
            integration,
            sections,
            transform: GeomTransf::Linear,
            density: 0.0,
            q_commit: SVector::<f64, NBD>::zeros(),
            e_commit: vec![(0.0, 0.0); n_points],
            v_commit: SVector::<f64, NBD>::zeros(),
            load_commit: ElementLoad::default(),
            max_iters: 50,
            tolerance: 1e-12,
            local_force: SVector::<f64, 6>::zeros(),
            staged: None,
        }
    }

    /// The state-determination loop's iteration budget per (sub-)step and
    /// its energy tolerance (`dv·dq`); OpenSees's `-iter maxIters tol`.
    /// Defaults: 50 and `1e-12`.
    pub fn with_iterations(mut self, max_iters: usize, tolerance: f64) -> Self {
        self.max_iters = max_iters;
        self.tolerance = tolerance;
        self
    }

    pub fn with_density(mut self, density: f64) -> Self {
        self.density = density;
        self
    }

    /// Use finite-rotation, chord-following kinematics for this member.
    pub fn with_corotational(mut self) -> Self {
        self.transform = GeomTransf::Corotational;
        self
    }

    fn geometry(&self, node_i: &Node, node_j: &Node) -> (f64, f64, f64) {
        let dx = node_j.coords[0] - node_i.coords[0];
        let dy = node_j.coords[1] - node_i.coords[1];
        let length = (dx * dx + dy * dy).sqrt();
        (length, dx / length, dy / length)
    }

    fn transformation(&self, cx: f64, cy: f64) -> SMatrix<f64, 6, 6> {
        #[rustfmt::skip]
        let block = SMatrix::<f64, 3, 3>::new(
             cx,  cy, 0.0,
            -cy,  cx, 0.0,
            0.0, 0.0, 1.0,
        );
        let mut t = SMatrix::<f64, 6, 6>::zeros();
        t.fixed_view_mut::<3, 3>(0, 0).copy_from(&block);
        t.fixed_view_mut::<3, 3>(3, 3).copy_from(&block);
        t
    }

    fn local_displacement(
        &self,
        node_i: &Node,
        node_j: &Node,
    ) -> (f64, SMatrix<f64, 6, 6>, SVector<f64, 6>) {
        let (length, cx, cy) = self.geometry(node_i, node_j);
        let t = self.transformation(cx, cy);
        let d_global = SVector::<f64, 6>::from_row_slice(&[
            node_i.displacement[0],
            node_i.displacement[1],
            node_i.displacement[2],
            node_j.displacement[0],
            node_j.displacement[1],
            node_j.displacement[2],
        ]);
        (length, t, t * d_global)
    }

    /// Basic (rigid-body-mode-free) deformation `v = A * d_local` — see the
    /// type doc comment for `A`'s definition (chord-relative end rotations).
    fn basic_deformation_matrix(length: f64) -> SMatrix<f64, NBD, 6> {
        let l_inv = 1.0 / length;
        #[rustfmt::skip]
        let a = SMatrix::<f64, NBD, 6>::from_row_slice(&[
            -1.0,    0.0, 0.0, 1.0,    0.0, 0.0,
             0.0, l_inv, 1.0, 0.0, -l_inv, 0.0,
             0.0, l_inv, 0.0, 0.0, -l_inv, 1.0,
        ]);
        a
    }

    /// Force interpolation `s(x) = b(xi) * q`, `s = [N, M]`, `xi` in
    /// `[0,1]` along the length — see the type doc comment for the sign
    /// convention (`M(0) = -q2`, `M(1) = q3`, matched to `DispBeamColumn`'s
    /// curvature convention and verified by
    /// `core/tests/elements/force_beam.rs`).
    fn b_matrix(xi: f64) -> SMatrix<f64, NSD, NBD> {
        #[rustfmt::skip]
        let b = SMatrix::<f64, NSD, NBD>::from_row_slice(&[
            1.0,      0.0,  0.0,
            0.0, xi - 1.0,   xi,
        ]);
        b
    }

    /// The load's own section force `s_p = [N_p, M_p]` at `xi` on the basic
    /// system (see the type doc comment) — sagging-positive `M`, matching
    /// `b_matrix`.
    fn section_load(xi: f64, length: f64, load: &ElementLoad) -> SVector<f64, NSD> {
        let [wx, wy] = load.beam_uniform;
        SVector::<f64, NSD>::new(
            wx * length * (1.0 - xi),
            wy * length * length * xi * (xi - 1.0) / 2.0,
        )
    }

    fn invert_2x2(m: [[f64; 2]; 2]) -> SMatrix<f64, NSD, NSD> {
        let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        SMatrix::<f64, NSD, NSD>::new(m[1][1] / det, -m[0][1] / det, -m[1][0] / det, m[0][0] / det)
    }

    /// Outer driver: try [`try_state_determination`]'s single-shot Newton
    /// solve straight from `v_commit` to `v`; if it doesn't converge,
    /// subdivide the gap into progressively more, smaller intermediate
    /// targets (each sub-step starting from the previous one's *converged*
    /// state) — the source's own `numSubdivide` fallback (`update()`'s
    /// outer `while` loop), simplified to bisection alone (the source also
    /// tries an initial-tangent iteration variant before subdividing; not
    /// needed here since bisection alone is enough to keep every
    /// sub-step's jump small). A too-large jump in one shot can walk a
    /// section briefly through an unreachable, exactly-singular
    /// fully-plastic state on the way to a perfectly reasonable final
    /// answer — subdividing keeps each step's target close enough to its
    /// start that this doesn't happen.
    ///
    /// If even `MAX_SUBDIVISIONS` sub-steps do not all converge, the state
    /// at `v` is unknown: `Err(ElementFailure::StateDetermination)`, never
    /// the last unconverged iterate, so the analysis step fails and can be
    /// retried with a smaller increment.
    fn state_determination(
        &self,
        v: SVector<f64, NBD>,
        load: &ElementLoad,
        length: f64,
    ) -> Result<StateDeterminationResult, ElementFailure> {
        let mut divisions = 1;
        loop {
            let mut q = self.q_commit;
            let mut e = self.e_commit.clone();
            let mut k_basic = SMatrix::<f64, NBD, NBD>::identity();
            let mut all_converged = true;

            for step in 1..=divisions {
                let fraction = step as f64 / divisions as f64;
                let v_step = self.v_commit + (v - self.v_commit) * fraction;
                // The load moves from its committed to its current level in
                // step with `v`, so each sub-step's target stays close to its
                // start in both.
                let load_step = self.load_commit * (1.0 - fraction) + *load * fraction;
                let ((q2, e2, k2), converged) =
                    self.try_state_determination(v_step, &load_step, length, q, e);
                q = q2;
                e = e2;
                k_basic = k2;
                if !converged {
                    all_converged = false;
                    break;
                }
            }

            if all_converged {
                return Ok((q, e, k_basic));
            }
            if divisions >= MAX_SUBDIVISIONS {
                return Err(ElementFailure::StateDetermination {
                    subdivisions: divisions,
                });
            }
            divisions *= SUBDIVISION_FACTOR;
        }
    }

    /// Single-shot Newton solve from `(q0, e0)` to the target `v` —
    /// ported directly from
    /// `xara/SRC/element/Frame/Other/Force/ForceBeamColumn2d.cpp`'s
    /// `update()` (the Neuenhofer-Filippou/Spacone-Ciampi-Filippou
    /// algorithm that file's header cites), not re-derived by hand.
    /// Simplified from the source: no initial-tangent iteration variant (the source's
    /// `Newton`/`InitialFirst`/`Initial` algorithm ladder — an additional
    /// robustness measure on top of subdivision, not needed for
    /// correctness, addable later if a model actually demands it).
    ///
    /// Each outer iteration corrects every section's deformation `e_s`
    /// *twice* against the target section force `b(xi_s) * q`, both using
    /// `FiberSection::trial` (never mutating): once to advance `e_s`
    /// itself (`vsSubdivide[i] += dvs` in the source), and again — after
    /// re-evaluating the section at that advanced `e_s` — to get the
    /// "leftover" unbalance folded into the compatibility integral (`vr`)
    /// and flexibility (`f`) without being written back into `e_s`. This
    /// distinction is the actual fix for a bug an earlier, hand-derived
    /// version of this function had: correcting `e_s` only *once* per
    /// outer iteration and checking convergence via the bare compatibility
    /// residual `v - integral(b^T * e)` is a trap — that residual is
    /// driven to *exactly* zero after a single outer iteration by the
    /// linear algebra of the update alone, regardless of whether any
    /// section is actually in equilibrium with `q`, so the loop
    /// "converges" immediately every time and silently freezes `q`/`e` at
    /// a materially wrong, too-stiff answer once any section is nonlinear
    /// (caught by `core/tests/elements/force_beam.rs`'s past-yield test).
    /// The source's two-stage correction plus its energy-based convergence
    /// check (`dv . dSe`, not the raw residual norm) avoid that trap;
    /// match its structure, not a simplification of it.
    ///
    /// Returns whether it actually converged within `self.max_iters`;
    /// [`state_determination`] is what decides what to do if not.
    fn try_state_determination(
        &self,
        v: SVector<f64, NBD>,
        load: &ElementLoad,
        length: f64,
        q0: SVector<f64, NBD>,
        e0: Vec<(f64, f64)>,
    ) -> (StateDeterminationResult, bool) {
        let points = self.integration.points();
        let mut q = q0;
        let mut e = e0;
        let mut k_basic = SMatrix::<f64, NBD, NBD>::identity();
        let mut converged = false;

        for _ in 0..self.max_iters {
            let mut flexibility = SMatrix::<f64, NBD, NBD>::zeros();
            let mut vr = SVector::<f64, NBD>::zeros();

            for (i, (xi, w)) in points.iter().enumerate() {
                let b = Self::b_matrix(*xi);
                let target = b * q + Self::section_load(*xi, length, load);
                let scale = w * length;

                // First correction: advance this section's own stored
                // deformation estimate toward the target, using its
                // tangent from *before* this correction (matches the
                // source's first `dvs.addMatrixVector(..fsSubdivide[i]..)`
                // before `setTrialSectionDeformation`).
                let (n0, m0, k_sec0) = self.sections[i].trial(e[i].0, e[i].1);
                let f_sec0 = Self::invert_2x2(k_sec0);
                let d0 = f_sec0 * (target - SVector::<f64, NSD>::new(n0, m0));
                e[i].0 += d0[0];
                e[i].1 += d0[1];

                // Re-evaluate at the advanced deformation (the source's
                // `setTrialSectionDeformation` + `getStressResultant`/
                // `getSectionFlexibility`) — this is the section's
                // genuine nonlinear response, generally still not
                // exactly matching `target`.
                let (n1, m1, k_sec1) = self.sections[i].trial(e[i].0, e[i].1);
                let f_sec1 = Self::invert_2x2(k_sec1);

                // Second correction, using the *fresh* tangent against
                // the *fresh* response — folded into `vr`/`flexibility`
                // only, never written back into `e[i]` (matches the
                // source computing this into a fresh local `dvs`, added
                // to `vsSubdivide[i]` only for the `vr` integration).
                let d1 = f_sec1 * (target - SVector::<f64, NSD>::new(n1, m1));
                let e_star = SVector::<f64, NSD>::new(e[i].0 + d1[0], e[i].1 + d1[1]);

                flexibility += scale * (b.transpose() * f_sec1 * b);
                vr += scale * (b.transpose() * e_star);
            }

            k_basic = match flexibility.try_inverse() {
                Some(k) if k.iter().all(|x| x.is_finite()) => k,
                _ => break,
            };
            let dv = v - vr;
            let dq = k_basic * dv;
            if !dq.iter().all(|x| x.is_finite()) {
                break;
            }
            q += dq;

            if dv.dot(&dq).abs() < self.tolerance {
                converged = true;
                break;
            }
        }

        ((q, e, k_basic), converged)
    }

    pub(super) fn form_tangent_and_resistance(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> Result<(SMatrix<f64, 6, 6>, SVector<f64, 6>), ElementFailure> {
        let load = load.copied().unwrap_or(ElementLoad::default());
        let corotational = (self.transform == GeomTransf::Corotational)
            .then(|| Corotational2d::new(node_i, node_j));
        let (length, t, d_local) = if let Some(state) = &corotational {
            (
                state.initial_length(),
                SMatrix::<f64, 6, 6>::identity(),
                SVector::<f64, 6>::zeros(),
            )
        } else {
            self.local_displacement(node_i, node_j)
        };
        let a = Self::basic_deformation_matrix(length);
        let v = corotational
            .as_ref()
            .map_or_else(|| a * d_local, Corotational2d::basic_deformation);

        let (q, _e, k_basic) = self.state_determination(v, &load, length)?;

        if let Some(state) = &corotational {
            return Ok((
                state.global_tangent(&k_basic, &q),
                state.global_resistance(&q),
            ));
        }

        let k_local = a.transpose() * k_basic * a;
        let r_local = a.transpose() * q;

        Ok((t.transpose() * k_local * t, t.transpose() * r_local))
    }

    /// Runs state determination at the converged nodal state and keeps the
    /// result for `commit`, leaving the committed state untouched (see
    /// `ElementOps::stage_commit`).
    pub(super) fn stage_commit(
        &mut self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> Result<(), ElementFailure> {
        self.staged = None;
        let load = load.copied().unwrap_or(ElementLoad::default());
        let (length, d_local, corotational) = if self.transform == GeomTransf::Corotational {
            let state = Corotational2d::new(node_i, node_j);
            (
                state.initial_length(),
                SVector::<f64, 6>::zeros(),
                Some(state),
            )
        } else {
            let (length, _t, d_local) = self.local_displacement(node_i, node_j);
            (length, d_local, None)
        };
        let a = Self::basic_deformation_matrix(length);
        let v = corotational
            .as_ref()
            .map_or_else(|| a * d_local, Corotational2d::basic_deformation);

        let (q, e, _k_basic) = self.state_determination(v, &load, length)?;
        let local_force = match &corotational {
            Some(state) => state.local_resistance(&q),
            None => a.transpose() * q,
        };
        self.staged = Some(Staged {
            q,
            e,
            v,
            local_force,
        });
        Ok(())
    }

    /// Accepts the state `stage_commit` found at this nodal state and load.
    /// Staging first if the caller did not (a direct `commit` outside
    /// `Domain::commit`), which then panics if state determination fails.
    pub(super) fn commit(&mut self, node_i: &Node, node_j: &Node, load: Option<&ElementLoad>) {
        if self.staged.is_none() {
            self.stage_commit(node_i, node_j, load)
                .expect("ForceBeamColumn::commit at a state whose state determination fails");
        }
        let staged = self.staged.take().expect("staged above");
        for (section, (eps0, kappa)) in self.sections.iter_mut().zip(&staged.e) {
            section.commit(*eps0, *kappa);
        }
        self.local_force = staged.local_force;
        self.q_commit = staged.q;
        self.e_commit = staged.e;
        self.v_commit = staged.v;
        self.load_commit = load.copied().unwrap_or(ElementLoad::default());
    }

    /// Equivalent nodal load (global coordinates) from a uniform local-axis
    /// load — the *statically* equivalent forces on the basic system
    /// (`wx·L` axial at node i, `wy·L/2` shear at each end, no moments), not
    /// the consistent Hermite vector the displacement-based and elastic
    /// beams use: this element's section forces carry the rest of the load's
    /// effect (see the type doc comment). A corotational member treats it as
    /// a follower load over the undeformed length.
    pub(super) fn form_load_vector(
        &self,
        node_i: &Node,
        node_j: &Node,
        wx: f64,
        wy: f64,
    ) -> SVector<f64, 6> {
        if wx == 0.0 && wy == 0.0 {
            return SVector::<f64, 6>::zeros();
        }
        if self.transform == GeomTransf::Corotational {
            let state = Corotational2d::new(node_i, node_j);
            return state.global_to_local().transpose()
                * Self::static_load_local(state.initial_length(), wx, wy);
        }
        let (length, cx, cy) = self.geometry(node_i, node_j);
        self.transformation(cx, cy).transpose() * Self::static_load_local(length, wx, wy)
    }

    /// `form_load_vector` in the element-local frame `local_force` reports in.
    pub(super) fn form_local_load_vector(
        &self,
        node_i: &Node,
        node_j: &Node,
        wx: f64,
        wy: f64,
    ) -> SVector<f64, 6> {
        let length = if self.transform == GeomTransf::Corotational {
            Corotational2d::new(node_i, node_j).initial_length()
        } else {
            self.geometry(node_i, node_j).0
        };
        Self::static_load_local(length, wx, wy)
    }

    fn static_load_local(l: f64, wx: f64, wy: f64) -> SVector<f64, 6> {
        SVector::<f64, 6>::from_row_slice(&[wx * l, wy * l / 2.0, 0.0, 0.0, wy * l / 2.0, 0.0])
    }

    /// Reads the local nodal force cached by `commit` — see this element's
    /// `local_force` field doc comment for why it's cached, not recomputed.
    pub(super) fn local_force(&self) -> SVector<f64, 6> {
        self.local_force
    }

    /// Every integration point's per-fiber `(strain, stress)`, read
    /// directly from `e_commit` — unlike `DispBeamColumn::fiber_responses`,
    /// no recomputation from nodal displacement is needed: `e_commit`
    /// already *is* each section's last-committed `(eps0, kappa)` (this
    /// element's own state-determination target, refreshed by `commit` —
    /// see `e_commit`'s field doc comment), the same reason `local_force`
    /// above is a plain cached read rather than a recomputation. Outer
    /// `Vec` is one entry per integration point, inner `Vec` one entry per
    /// fiber (the order originally passed to `new`).
    pub fn fiber_responses(&self) -> Vec<Vec<(f64, f64)>> {
        self.e_commit
            .iter()
            .zip(&self.sections)
            .map(|(&(eps0, kappa), section)| section.fiber_responses(eps0, kappa))
            .collect()
    }

    /// The smallest fiber tangent ratio at the committed section deformations (diagnostics: the element's own
    /// iterations are internal, so its trial state is not kept between them).
    pub fn min_tangent_ratio(&self) -> Option<f64> {
        self.e_commit
            .iter()
            .zip(&self.sections)
            .filter_map(|(&(eps0, kappa), section)| section.min_tangent_ratio(eps0, kappa))
            .reduce(f64::min)
    }

    pub(super) fn form_mass(&self, node_i: &Node, node_j: &Node) -> SVector<f64, 6> {
        let (length, _cx, _cy) = self.geometry(node_i, node_j);
        let total_area = self.sections[0].total_area();
        let half = self.density * total_area * length / 2.0;
        SVector::<f64, 6>::from_column_slice(&[half, half, 0.0, half, half, 0.0])
    }
}

/// Sign of the `wz`-driven `My` section force relative to `Mz`'s `wy`-driven
/// form (the `ry = -dw/dx` convention flips it).
const NO_LOAD3: ElementLoad3 = ElementLoad3::uniform(0.0, 0.0, 0.0);

/// `3` — number of section force/deformation components for
/// `ForceBeamColumn3` (`N`, `Mz`, `My` — biaxial bending, no torsion; see
/// `FiberSection3`'s doc comment for why).
const NSD3: usize = 3;
/// `5` — number of basic (reduced) dof for `ForceBeamColumn3`: axial
/// elongation plus two chord-relative end rotations in *each* bending
/// plane. Torsion is excluded from the basic system entirely (unlike
/// `NSD3`'s `N`/`Mz`/`My`, there's no `q6`/`v6` pair) — it's a decoupled
/// elastic term folded onto the local tangent/resistance directly, the
/// same treatment `DispBeamColumn3` uses.
const NBD3: usize = 5;

/// `(basic force, per-section (eps0, kappa_z, kappa_y), basic tangent
/// stiffness)` — `ForceBeamColumn3`'s counterpart to `StateDeterminationResult`.
type StateDeterminationResult3 = (
    SVector<f64, NBD3>,
    Vec<(f64, f64, f64)>,
    SMatrix<f64, NBD3, NBD3>,
);

/// `ForceBeamColumn`'s spatial (biaxial) counterpart: a 2-node, force-based
/// 3D beam-column. Basic system, force interpolation, and state-
/// determination algorithm are the direct biaxial generalization of
/// `ForceBeamColumn`'s (see that type's doc comment for the algorithm
/// itself, ported unchanged in structure — only `NSD`/`NBD` and the
/// matrices below grow); torsion is excluded from the basic system and
/// handled as a decoupled elastic `G*J/L` term, same as `DispBeamColumn3`.
///
/// **Basic system**, `v = [v1..v5]`: `v1` axial elongation (same as
/// `ForceBeamColumn`'s `v1`); `v2`/`v3` the z-bending chord-relative end
/// rotations, numerically identical in form to `ForceBeamColumn`'s
/// `v2`/`v3` since local z-bending uses the same `[v, rz]` convention;
/// `v4`/`v5` the y-bending chord-relative end rotations, built by
/// substituting `theta_equiv = -ry` into the same construction (matching
/// `DispBeamColumn3::strain_displacement`'s `b_kappa_y` substitution) —
/// this flips the sign of `v4`/`v5`'s *rotation* coefficient relative to
/// `v2`/`v3`'s (their translation coefficients are unchanged, since the
/// chord slope `psi` is purely geometric and doesn't depend on the
/// rotation sign convention). Basic forces `q = [q1..q5]` are then
/// automatically work-conjugate to `v` by construction (`A`/`A^T` share the
/// same matrix — the standard force-method contragredience), with `q1=N`,
/// `(q2,q3)` conjugate to `(Mz`'s end values`)`, `(q4,q5)` conjugate to
/// `My`'s. This whole construction — not just guessed by analogy — is
/// verified against `ElasticBeamColumn3`'s exact biaxial-bending elastic
/// stiffness in `core/tests/elements/force_beam.rs`, the same role
/// `core/tests/elements/force_beam.rs` plays for the planar element.
#[derive(Debug, Clone)]
pub struct ForceBeamColumn3 {
    pub node_i: Node3Id,
    pub node_j: Node3Id,
    pub g: f64,
    pub j: f64,
    vec_xz: [f64; 3],
    integration: BeamIntegration,
    sections: Vec<FiberSection3>,
    /// Mass per unit volume, same convention as `ForceBeamColumn::density`.
    pub density: f64,
    q_commit: SVector<f64, NBD3>,
    e_commit: Vec<(f64, f64, f64)>,
    v_commit: SVector<f64, NBD3>,
    /// See `ForceBeamColumn::load_commit`.
    load_commit: ElementLoad3,
    max_iters: usize,
    tolerance: f64,
    /// See `ForceBeamColumn::local_force`'s doc comment — same reasoning,
    /// cached at `commit` time. Includes the decoupled torsion term, same
    /// as `form_tangent_and_resistance`'s `r_local`.
    local_force: SpatialElementVector,
    /// See `ForceBeamColumn::staged`.
    staged: Option<Staged<NBD3, (f64, f64, f64), 12>>,
}

impl ForceBeamColumn3 {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        node_i: Node3Id,
        node_j: Node3Id,
        g: f64,
        j: f64,
        vec_xz: [f64; 3],
        fibers: Vec<Fiber3>,
        integration: BeamIntegration,
    ) -> Self {
        let n_points = integration.points().len();
        let sections = (0..n_points)
            .map(|_| FiberSection3::new(fibers.clone()))
            .collect();
        ForceBeamColumn3 {
            node_i,
            node_j,
            g,
            j,
            vec_xz,
            integration,
            sections,
            density: 0.0,
            q_commit: SVector::<f64, NBD3>::zeros(),
            e_commit: vec![(0.0, 0.0, 0.0); n_points],
            v_commit: SVector::<f64, NBD3>::zeros(),
            load_commit: ElementLoad3::uniform(0.0, 0.0, 0.0),
            max_iters: 50,
            tolerance: 1e-12,
            local_force: SpatialElementVector::zeros(),
            staged: None,
        }
    }

    /// See `ForceBeamColumn::with_iterations`.
    pub fn with_iterations(mut self, max_iters: usize, tolerance: f64) -> Self {
        self.max_iters = max_iters;
        self.tolerance = tolerance;
        self
    }

    pub fn with_density(mut self, density: f64) -> Self {
        self.density = density;
        self
    }

    fn local_displacement(
        &self,
        node_i: &Node3,
        node_j: &Node3,
    ) -> (f64, SpatialElementMatrix, SpatialElementVector) {
        let transform = GeomTransf3::linear(self.vec_xz);
        let (length, r) = transform.local_axes(node_i, node_j);
        let t = GeomTransf3::rotation_matrix(&r);
        let d_global = SpatialElementVector::from_iterator(
            node_i
                .displacement
                .iter()
                .chain(node_j.displacement.iter())
                .copied(),
        );
        (length, t, t * d_global)
    }

    fn torsion_stiffness(&self, length: f64) -> SpatialElementMatrix {
        let gj_l = self.g * self.j / length;
        let mut k = SpatialElementMatrix::zeros();
        k[(3, 3)] = gj_l;
        k[(9, 9)] = gj_l;
        k[(3, 9)] = -gj_l;
        k[(9, 3)] = -gj_l;
        k
    }

    /// Basic deformation `v = A * d_local` — see the type doc comment for
    /// `A`'s rows. `d_local` is `[u,v,w,rx,ry,rz]` per node; rows here skip
    /// the torsion columns (`3`, `9`) entirely, since torsion isn't part of
    /// the basic system.
    fn basic_deformation_matrix(length: f64) -> SMatrix<f64, NBD3, 12> {
        let l_inv = 1.0 / length;
        let mut a = SMatrix::<f64, NBD3, 12>::zeros();
        // v1: axial.
        a[(0, 0)] = -1.0;
        a[(0, 6)] = 1.0;
        // v2, v3: z-bending ([v, rz] at indices 1,5,7,11).
        a[(1, 1)] = l_inv;
        a[(1, 5)] = 1.0;
        a[(1, 7)] = -l_inv;
        a[(2, 1)] = l_inv;
        a[(2, 7)] = -l_inv;
        a[(2, 11)] = 1.0;
        // v4, v5: y-bending ([w, ry] at indices 2,4,8,10), rotation
        // coefficient sign-flipped relative to z-bending (see doc comment).
        a[(3, 2)] = l_inv;
        a[(3, 4)] = -1.0;
        a[(3, 8)] = -l_inv;
        a[(4, 2)] = l_inv;
        a[(4, 8)] = -l_inv;
        a[(4, 10)] = -1.0;
        a
    }

    /// Force interpolation `s(x) = b(xi) * q`, `s = [N, Mz, My]` — `Mz`'s
    /// row is `ForceBeamColumn::b_matrix`'s unchanged (same `[v, rz]`
    /// convention); `My`'s row has the identical `[xi-1, xi]` form against
    /// `q4`/`q5`, with no further sign change needed — the rotation-sign
    /// flip is already fully absorbed into `v4`/`v5`'s definition, and
    /// work-conjugacy (`q` conjugate to `v`, `My` conjugate to `kappa_y`,
    /// both by the same construction) carries it through consistently.
    fn b_matrix(xi: f64) -> SMatrix<f64, NSD3, NBD3> {
        let mut b = SMatrix::<f64, NSD3, NBD3>::zeros();
        b[(0, 0)] = 1.0;
        b[(1, 1)] = xi - 1.0;
        b[(1, 2)] = xi;
        b[(2, 3)] = xi - 1.0;
        b[(2, 4)] = xi;
        b
    }

    /// The load's own section force `s_p = [N_p, Mz_p, My_p]` at `xi` on the
    /// basic system — see `ForceBeamColumn::section_load`. `My_p` is `Mz_p`'s
    /// form driven by `wz`, with no sign change: the `ry = -dw/dx` flip is
    /// already absorbed into `b_matrix`'s conjugate `q4`/`q5` (verified
    /// against `ElasticBeamColumn3` in `core/tests/elements/force_beam_loads.rs`).
    fn section_load(xi: f64, length: f64, load: &ElementLoad3) -> SVector<f64, NSD3> {
        let [wx, wy, wz] = load.uniform;
        let bending = length * length * xi * (xi - 1.0) / 2.0;
        SVector::<f64, NSD3>::new(wx * length * (1.0 - xi), wy * bending, wz * bending)
    }

    /// See `ForceBeamColumn::state_determination`'s doc comment — identical
    /// bisection-subdivision structure, `NSD3`/`NBD3` in place of `NSD`/`NBD`.
    fn state_determination(
        &self,
        v: SVector<f64, NBD3>,
        load: &ElementLoad3,
        length: f64,
    ) -> Result<StateDeterminationResult3, ElementFailure> {
        let mut divisions = 1;
        loop {
            let mut q = self.q_commit;
            let mut e = self.e_commit.clone();
            let mut k_basic = SMatrix::<f64, NBD3, NBD3>::identity();
            let mut all_converged = true;

            for step in 1..=divisions {
                let fraction = step as f64 / divisions as f64;
                let v_step = self.v_commit + (v - self.v_commit) * fraction;
                let load_step = self.load_commit * (1.0 - fraction) + *load * fraction;
                let ((q2, e2, k2), converged) =
                    self.try_state_determination(v_step, &load_step, length, q, e);
                q = q2;
                e = e2;
                k_basic = k2;
                if !converged {
                    all_converged = false;
                    break;
                }
            }

            if all_converged {
                return Ok((q, e, k_basic));
            }
            if divisions >= MAX_SUBDIVISIONS {
                return Err(ElementFailure::StateDetermination {
                    subdivisions: divisions,
                });
            }
            divisions *= SUBDIVISION_FACTOR;
        }
    }

    /// See `ForceBeamColumn::try_state_determination`'s doc comment —
    /// identical two-stage-per-section-correction, energy-based-convergence
    /// algorithm, `NSD3`/`NBD3` in place of `NSD`/`NBD` and a 3x3 section
    /// flexibility (`nalgebra`'s `try_inverse`) in place of the hand-rolled
    /// `invert_2x2`.
    fn try_state_determination(
        &self,
        v: SVector<f64, NBD3>,
        load: &ElementLoad3,
        length: f64,
        q0: SVector<f64, NBD3>,
        e0: Vec<(f64, f64, f64)>,
    ) -> (StateDeterminationResult3, bool) {
        let points = self.integration.points();
        let mut q = q0;
        let mut e = e0;
        let mut k_basic = SMatrix::<f64, NBD3, NBD3>::identity();
        let mut converged = false;

        for _ in 0..self.max_iters {
            let mut flexibility = SMatrix::<f64, NBD3, NBD3>::zeros();
            let mut vr = SVector::<f64, NBD3>::zeros();

            for (i, (xi, w)) in points.iter().enumerate() {
                let b = Self::b_matrix(*xi);
                let target = b * q + Self::section_load(*xi, length, load);
                let scale = w * length;

                let (n0, mz0, my0, k_sec0) = self.sections[i].trial(e[i].0, e[i].1, e[i].2);
                let f_sec0 = Matrix3::from_row_slice(&[
                    k_sec0[0][0],
                    k_sec0[0][1],
                    k_sec0[0][2],
                    k_sec0[1][0],
                    k_sec0[1][1],
                    k_sec0[1][2],
                    k_sec0[2][0],
                    k_sec0[2][1],
                    k_sec0[2][2],
                ])
                .try_inverse()
                .expect("fiber section tangent should be nonsingular for a real cross-section");
                let d0 = f_sec0 * (target - Vector3::new(n0, mz0, my0));
                e[i].0 += d0[0];
                e[i].1 += d0[1];
                e[i].2 += d0[2];

                let (n1, mz1, my1, k_sec1) = self.sections[i].trial(e[i].0, e[i].1, e[i].2);
                let f_sec1 = Matrix3::from_row_slice(&[
                    k_sec1[0][0],
                    k_sec1[0][1],
                    k_sec1[0][2],
                    k_sec1[1][0],
                    k_sec1[1][1],
                    k_sec1[1][2],
                    k_sec1[2][0],
                    k_sec1[2][1],
                    k_sec1[2][2],
                ])
                .try_inverse()
                .expect("fiber section tangent should be nonsingular for a real cross-section");

                let d1 = f_sec1 * (target - Vector3::new(n1, mz1, my1));
                let e_star = Vector3::new(e[i].0 + d1[0], e[i].1 + d1[1], e[i].2 + d1[2]);

                flexibility += scale * (b.transpose() * f_sec1 * b);
                vr += scale * (b.transpose() * e_star);
            }

            k_basic = match flexibility.try_inverse() {
                Some(k) if k.iter().all(|x| x.is_finite()) => k,
                _ => break,
            };
            let dv = v - vr;
            let dq = k_basic * dv;
            if !dq.iter().all(|x| x.is_finite()) {
                break;
            }
            q += dq;

            if dv.dot(&dq).abs() < self.tolerance {
                converged = true;
                break;
            }
        }

        ((q, e, k_basic), converged)
    }

    pub(super) fn form_tangent_and_resistance(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> Result<(SpatialElementMatrix, SpatialElementVector), ElementFailure> {
        let load = load.copied().unwrap_or(NO_LOAD3);
        let (length, t, d_local) = self.local_displacement(node_i, node_j);
        let a = Self::basic_deformation_matrix(length);
        let v = a * d_local;

        let (q, _e, k_basic) = self.state_determination(v, &load, length)?;

        let k_torsion = self.torsion_stiffness(length);
        let k_local = a.transpose() * k_basic * a + k_torsion;
        let r_local = a.transpose() * q + k_torsion * d_local;

        Ok((t.transpose() * k_local * t, t.transpose() * r_local))
    }

    /// See `ForceBeamColumn::stage_commit`.
    pub(super) fn stage_commit(
        &mut self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> Result<(), ElementFailure> {
        self.staged = None;
        let load = load.copied().unwrap_or(NO_LOAD3);
        let (length, _t, d_local) = self.local_displacement(node_i, node_j);
        let a = Self::basic_deformation_matrix(length);
        let v = a * d_local;

        let (q, e, _k_basic) = self.state_determination(v, &load, length)?;
        let local_force = a.transpose() * q + self.torsion_stiffness(length) * d_local;
        self.staged = Some(Staged {
            q,
            e,
            v,
            local_force,
        });
        Ok(())
    }

    /// See `ForceBeamColumn::commit`.
    pub(super) fn commit(&mut self, node_i: &Node3, node_j: &Node3, load: Option<&ElementLoad3>) {
        if self.staged.is_none() {
            self.stage_commit(node_i, node_j, load)
                .expect("ForceBeamColumn3::commit at a state whose state determination fails");
        }
        let staged = self.staged.take().expect("staged above");
        for (section, (eps0, kappa_z, kappa_y)) in self.sections.iter_mut().zip(&staged.e) {
            section.commit(*eps0, *kappa_z, *kappa_y);
        }
        self.local_force = staged.local_force;
        self.q_commit = staged.q;
        self.e_commit = staged.e;
        self.v_commit = staged.v;
        self.load_commit = load.copied().unwrap_or(NO_LOAD3);
    }

    /// Spatial counterpart of `ForceBeamColumn::form_load_vector`: the
    /// load's statically equivalent nodal forces (`wx·L` axial at node i,
    /// `wy·L/2`/`wz·L/2` shear at each end), global coordinates.
    pub(super) fn form_load_vector(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        wx: f64,
        wy: f64,
        wz: f64,
    ) -> SpatialElementVector {
        if wx == 0.0 && wy == 0.0 && wz == 0.0 {
            return SpatialElementVector::zeros();
        }
        let (length, r) = GeomTransf3::linear(self.vec_xz).local_axes(node_i, node_j);
        let t = GeomTransf3::rotation_matrix(&r);
        t.transpose() * Self::static_load_local(length, wx, wy, wz)
    }

    /// `form_load_vector` in the element-local frame `local_force` reports in.
    pub(super) fn form_local_load_vector(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        wx: f64,
        wy: f64,
        wz: f64,
    ) -> SpatialElementVector {
        let (length, _r) = GeomTransf3::linear(self.vec_xz).local_axes(node_i, node_j);
        Self::static_load_local(length, wx, wy, wz)
    }

    fn static_load_local(l: f64, wx: f64, wy: f64, wz: f64) -> SpatialElementVector {
        let mut local = SpatialElementVector::zeros();
        local[0] = wx * l;
        local[1] = wy * l / 2.0;
        local[7] = wy * l / 2.0;
        local[2] = wz * l / 2.0;
        local[8] = wz * l / 2.0;
        local
    }

    /// See `ForceBeamColumn::local_force`'s doc comment.
    pub(super) fn local_force(&self) -> SpatialElementVector {
        self.local_force
    }

    /// See `ForceBeamColumn::fiber_responses`'s doc comment — same
    /// contract, biaxial `e_commit`.
    pub fn fiber_responses(&self) -> Vec<Vec<(f64, f64)>> {
        self.e_commit
            .iter()
            .zip(&self.sections)
            .map(|(&(eps0, kappa_z, kappa_y), section)| {
                section.fiber_responses(eps0, kappa_z, kappa_y)
            })
            .collect()
    }

    /// See `ForceBeamColumn::min_tangent_ratio`.
    pub fn min_tangent_ratio(&self) -> Option<f64> {
        self.e_commit
            .iter()
            .zip(&self.sections)
            .filter_map(|(&(eps0, kappa_z, kappa_y), section)| {
                section.min_tangent_ratio(eps0, kappa_z, kappa_y)
            })
            .reduce(f64::min)
    }

    pub(super) fn form_mass(&self, node_i: &Node3, node_j: &Node3) -> SpatialElementVector {
        let transform = GeomTransf3::linear(self.vec_xz);
        let (length, _r) = transform.local_axes(node_i, node_j);
        let total_area = self.sections[0].total_area();
        let half = self.density * total_area * length / 2.0;
        let mut mass = SpatialElementVector::zeros();
        for dof in [0, 1, 2, 6, 7, 8] {
            mass[dof] = half;
        }
        mass
    }
}
