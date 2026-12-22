//! The interface between `Domain` and an element catalog.
//!
//! An element reports which nodes it connects and which node DOF slots it
//! stiffens, and *pushes* its own contributions (tangent and resistance,
//! equivalent loads, lumped mass) through a sink that is generic over the
//! element's matrix size. `Domain` therefore never assumes a node count or
//! an element DOF count: a 6x6 truss and an 8x8 quadrilateral can live in
//! one catalog with no padding, and every element keeps fixed-size
//! (`SMatrix`) math and a closed-enum dispatch (no `dyn`, no heap in the
//! assembly loop for existing fixed-size elements; variable-connectivity
//! elements own their runtime storage and use the slice sink entry points.

use crate::model::NodeKey;
use arrayvec::ArrayVec;
use nalgebra::{SMatrix, SVector};
use slotmap::{Key, SlotMap};

use crate::model::DiaphragmResponse;
use crate::model::StudWallResponse;
use crate::model::WallCaseLoad;
use crate::model::{ElementFailure, LimitKind, LimitStateConfig, Node};

/// Inline node-list capacity used by the existing fixed-connectivity catalog.
pub const MAX_ELEMENT_NODES: usize = 4;

/// The nodes an element connects, in its own local order. Existing elements
/// return `Inline` without allocation; variable-connectivity elements return
/// a borrowed slice into their own storage.
#[derive(Debug, Clone)]
pub enum NodeList<'a, NId> {
    Inline(ArrayVec<NId, MAX_ELEMENT_NODES>),
    Borrowed(&'a [NId]),
}

impl<NId> NodeList<'_, NId> {
    pub fn as_slice(&self) -> &[NId] {
        match self {
            Self::Inline(nodes) => nodes.as_slice(),
            Self::Borrowed(nodes) => nodes,
        }
    }
}

impl<NId> std::ops::Deref for NodeList<'_, NId> {
    type Target = [NId];
    fn deref(&self) -> &[NId] {
        self.as_slice()
    }
}

impl<NId, const N: usize> From<[NId; N]> for NodeList<'_, NId> {
    fn from(nodes: [NId; N]) -> Self {
        Self::Inline(nodes.into_iter().collect())
    }
}

impl<NId> FromIterator<NId> for NodeList<'_, NId> {
    fn from_iter<T: IntoIterator<Item = NId>>(iter: T) -> Self {
        Self::Inline(iter.into_iter().collect())
    }
}

/// One element DOF: `(node, slot)`, where `slot` indexes the node's
/// profile DOFs (`ux, uy, rz` in 2D; `ux..rz` in 3D).
pub type DofRef<NId> = (NId, u8);

/// Which node DOF slots an element touches, one bit per slot. One mask per
/// element, applied to every node the element connects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DofMask(u8);

impl DofMask {
    /// Every one of a node's first `ndof` slots.
    pub const fn all(ndof: usize) -> Self {
        assert!(ndof <= 8);
        DofMask(((1u16 << ndof) - 1) as u8)
    }

    /// No slots.
    pub const fn none() -> Self {
        DofMask(0)
    }

    /// This mask plus `slot`.
    pub const fn with(self, slot: usize) -> Self {
        assert!(slot < 8);
        DofMask(self.0 | (1 << slot))
    }

    /// Every slot in either mask.
    pub const fn union(self, other: DofMask) -> Self {
        DofMask(self.0 | other.0)
    }

    pub const fn contains(self, slot: usize) -> bool {
        slot < 8 && (self.0 >> slot) & 1 == 1
    }
}

/// Read access to the domain's nodes, handed to every element method that
/// needs node coordinates or state. A thin wrapper so the element interface
/// does not expose how `Domain` stores nodes.
pub struct NodeView<'a, const NDIM: usize, const NDOF: usize, NId: NodeKey> {
    nodes: &'a SlotMap<NId, Node<NDIM, NDOF>>,
    /// Nodes seen in another state by one element (a staged element measures its displacements from where its nodes were
    /// when it was installed); looked up before `nodes`.
    overlay: &'a [(NId, Node<NDIM, NDOF>)],
}

impl<'a, const NDIM: usize, const NDOF: usize, NId: NodeKey> NodeView<'a, NDIM, NDOF, NId> {
    pub(crate) fn new(nodes: &'a SlotMap<NId, Node<NDIM, NDOF>>) -> Self {
        NodeView {
            nodes,
            overlay: &[],
        }
    }

    pub fn get(&self, id: NId) -> &'a Node<NDIM, NDOF> {
        match self.overlay.iter().find(|(k, _)| *k == id) {
            Some((_, node)) => node,
            None => &self.nodes[id],
        }
    }

    /// `ids`' nodes with `offset(k)` taken off the k-th one's displacement, for `with_overlay`.
    pub(crate) fn shifted(
        &self,
        ids: &[NId],
        offset: impl Fn(usize) -> [f64; NDOF],
    ) -> Vec<(NId, Node<NDIM, NDOF>)> {
        ids.iter()
            .enumerate()
            .map(|(k, &id)| {
                let mut node = self.get(id).clone();
                let off = offset(k);
                for (d, o) in node.displacement.iter_mut().zip(off) {
                    *d -= o;
                }
                (id, node)
            })
            .collect()
    }

    /// This view with `overlay` in front of its nodes.
    pub(crate) fn with_overlay<'b>(
        &self,
        overlay: &'b [(NId, Node<NDIM, NDOF>)],
    ) -> NodeView<'b, NDIM, NDOF, NId>
    where
        'a: 'b,
    {
        NodeView {
            nodes: self.nodes,
            overlay,
        }
    }
}

/// Receives an element's tangent stiffness `k` and internal resisting force
/// `r`, indexed by the element's DOFs `dofs` (row `a` of `k` and entry `a`
/// of `r` belong to `dofs[a]`).
pub trait TangentSink<NId> {
    /// Whether this sink reads `k`. A sink that only wants the resistance (reactions) sets it to `false`, and an element whose
    /// stiffness is costly to form (shells) may then pass a zero `k`; `r` must be the same either way.
    const TANGENT: bool = true;

    fn add<const N: usize>(
        &mut self,
        dofs: &[DofRef<NId>; N],
        k: &SMatrix<f64, N, N>,
        r: &SVector<f64, N>,
    );

    /// Runtime-sized tangent and resistance contribution. `k_row_major` has
    /// `dofs.len()²` entries in row-major order.
    fn add_dyn(&mut self, dofs: &[DofRef<NId>], k_row_major: &[f64], r: &[f64]);
}

/// Receives a vector indexed by an element's DOFs: an equivalent nodal load
/// or a lumped mass.
pub trait VectorSink<NId> {
    fn add<const N: usize>(&mut self, dofs: &[DofRef<NId>; N], v: &SVector<f64, N>);

    /// Runtime-sized vector contribution.
    fn add_dyn(&mut self, dofs: &[DofRef<NId>], v: &[f64]);
}

/// DOFs of a two-node element laid out as `[all of node i's slots, all of
/// node j's slots]`; `N` must equal `2 * ndof`.
pub fn two_node_dofs<NId: Copy, const N: usize>(i: NId, j: NId, ndof: usize) -> [DofRef<NId>; N] {
    debug_assert_eq!(N, 2 * ndof);
    std::array::from_fn(|a| {
        if a < ndof {
            (i, a as u8)
        } else {
            (j, (a - ndof) as u8)
        }
    })
}

/// An element's local nodal force (or equivalent-load) vector, for results
/// recording. Its length is `ElementOps::local_force_width`. Heap-backed:
/// this is only ever used on recorder paths, never in assembly.
#[derive(Debug, Clone, PartialEq)]
pub struct ElementForce(Vec<f64>);

impl ElementForce {
    pub fn from_vec(v: Vec<f64>) -> Self {
        ElementForce(v)
    }

    pub fn from_svector<const N: usize>(v: &SVector<f64, N>) -> Self {
        ElementForce(v.iter().copied().collect())
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, f64> {
        self.0.iter()
    }

    pub fn as_slice(&self) -> &[f64] {
        &self.0
    }

    /// `self -= factor * other`, component by component.
    pub fn subtract_scaled(&mut self, factor: f64, other: &ElementForce) {
        assert_eq!(self.0.len(), other.0.len());
        for (a, b) in self.0.iter_mut().zip(&other.0) {
            *a -= factor * b;
        }
    }
}

impl<const N: usize> From<SVector<f64, N>> for ElementForce {
    fn from(v: SVector<f64, N>) -> Self {
        ElementForce::from_svector(&v)
    }
}

impl std::ops::Index<usize> for ElementForce {
    type Output = f64;
    fn index(&self, index: usize) -> &f64 {
        &self.0[index]
    }
}

/// One integration point's committed strain and stress, for continuum
/// elements. Plane elements report `[x, y, xy]` with engineering shear
/// (`PlaneMaterial`'s convention).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GaussResponse {
    pub strain: [f64; 3],
    pub stress: [f64; 3],
}

/// One shell integration point's committed generalized strain and stress resultants in the
/// element's local axes, in `ShellSection`'s ordering and sign convention:
/// `[eps_x, eps_y, gamma_xy, kappa_x, kappa_y, 2 kappa_xy, gamma_xz, gamma_yz]` and
/// `[Nx, Ny, Nxy, Mx, My, Mxy, Qx, Qy]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShellResponse {
    pub strain: [f64; 8],
    pub resultant: [f64; 8],
}

/// What `Domain`'s generic assembly/state plumbing needs from an element
/// catalog. A trait rather than a shared enum because `Element` (2D) and
/// `Element3` (3D) hold different variant sets, and a single enum would
/// either duplicate every variant or need `Box<dyn Trait>` in the assembly
/// loop. `NDIM`/`NDOF` are separate const generics (not computed from each
/// other) because stable Rust cannot evaluate `2 * NDOF` in a generic item.
pub trait ElementOps<const NDIM: usize, const NDOF: usize, NId: NodeKey>: Send + Sync {
    /// An element-load kind this catalog supports. `Add` so several loads on
    /// one element in one pattern accumulate.
    type Load: Copy
        + Send
        + Sync
        + crate::model::ElementLoadComponents
        + std::ops::Add<Output = Self::Load>
        + std::ops::Mul<f64, Output = Self::Load>;

    /// This catalog's own `Domain` element-store key. An associated type
    /// rather than a further generic parameter of `Domain`, so it is always
    /// determined by `E` and never an independently unconstrained type
    /// variable (which broke inference at every `Domain::new()`).
    type Id: Key + Send + Sync;

    /// The nodes this element connects, in local order.
    fn nodes(&self) -> NodeList<'_, NId>;

    /// Recovered local stud-wall pier response, when this catalog element is a wall.
    fn stud_wall_response(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
        _cases: &[WallCaseLoad],
    ) -> Option<StudWallResponse> {
        None
    }

    /// Leaves this element out until `install_staged` (`Element3::Staged`); `false` when this catalog cannot stage it or it
    /// already is.
    fn stage(&mut self) -> bool {
        false
    }

    /// Installs an element staged to join the model later (`Element3::Staged`), stress-free at the current state; `true` when this
    /// element was waiting.
    fn install_staged(&mut self, _nodes: &NodeView<'_, NDIM, NDOF, NId>) -> bool {
        false
    }

    /// Installs a staged stud wall's shear fields at the committed state (`StudWall::install_sheathing`); `true` when this
    /// element had any waiting.
    fn install_sheathing(
        &mut self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
        _cases: &[WallCaseLoad],
    ) -> bool {
        false
    }

    fn diaphragm_response(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
    ) -> Option<DiaphragmResponse> {
        None
    }

    /// A joist floor's response under its effective (pattern-summed) load.
    fn joist_floor_response(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
        _load: Option<&Self::Load>,
    ) -> Option<super::JoistFloorResponse> {
        None
    }

    /// The node DOF slots this element stiffens (the same for each node).
    /// Must cover every slot on which `assemble_tangent` can produce a
    /// nonzero stiffness or resistance: a slot outside the mask that no
    /// other element, constraint or boundary condition uses is not an
    /// equation at all, so such a contribution would be silently dropped
    /// (debug builds assert against it).
    fn dof_mask(&self, nodes: &NodeView<'_, NDIM, NDOF, NId>) -> DofMask;

    /// The slots this element stiffens at its `k`-th node (`nodes()` order), for an element whose nodes differ (a bearing stud
    /// wall ties only its bottom nodes and their base out of plane). Must lie within `dof_mask`; the default is `dof_mask` itself.
    fn node_dof_mask(&self, k: usize, nodes: &NodeView<'_, NDIM, NDOF, NId>) -> DofMask {
        let _ = k;
        self.dof_mask(nodes)
    }

    /// Slots at the `k`-th node this element couples to only when something else makes them equations (a bearing stud wall's
    /// base nodes along its normal); otherwise they stay at zero and the element's contribution there is dropped. Within
    /// `dof_mask`; none by default.
    fn conditional_dof_mask(&self, k: usize, nodes: &NodeView<'_, NDIM, NDOF, NId>) -> DofMask {
        let _ = (k, nodes);
        DofMask::none()
    }

    /// Rejects an element whose geometry or parameters make it unusable
    /// (coincident nodes, inverted orientation, ...); called by
    /// `Domain::validate`. The default accepts everything.
    fn validate(&self, _nodes: &NodeView<'_, NDIM, NDOF, NId>) -> Result<(), &'static str> {
        Ok(())
    }

    /// Whether this element can carry every kind of load present in `load`.
    /// Checked by `Domain::validate` on each pattern's load, before anything is
    /// accumulated; the default accepts everything.
    fn accepts_load(&self, _load: &Self::Load) -> bool {
        true
    }

    /// Caches geometry-only quantities (shape-function derivatives, areas)
    /// once the model is final; called by `Domain::validate` after `validate`
    /// succeeds. Must be idempotent, and every method must give the same
    /// answer whether or not it has been called (the default does nothing).
    fn prepare(&mut self, _nodes: &NodeView<'_, NDIM, NDOF, NId>) {}

    /// Tangent and internal resisting force at the current nodal state.
    /// `load` is the effective element load at the pseudo-time being
    /// assembled (every pattern's load on this element, scaled by its
    /// factor). Only elements whose internal state depends on the load
    /// itself (`ForceBeamColumn`) read it; for every other element loads
    /// enter only through `assemble_load`.
    ///
    /// `Err` when the element cannot determine its own state at this nodal
    /// state (a force-based element's internal iteration did not converge).
    /// It then pushes nothing into `sink`, and `Domain` reports the failure
    /// instead of assembling a partial system, so the analysis step fails and
    /// can be retried (`Integrator::LoadControlCutbacks`). Elements with a
    /// closed-form state always return `Ok`.
    fn assemble_tangent<S: TangentSink<NId>>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
        load: Option<&Self::Load>,
        sink: &mut S,
    ) -> Result<(), ElementFailure>;

    /// `assemble_tangent` with the stud-wall cases the active patterns select (`effective_load`); only a stud wall
    /// reads `cases`, since a single `Load` cannot add loads of different cases.
    fn assemble_tangent_cases<S: TangentSink<NId>>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
        load: Option<&Self::Load>,
        _cases: &[WallCaseLoad],
        sink: &mut S,
    ) -> Result<(), ElementFailure> {
        self.assemble_tangent(nodes, load, sink)
    }

    /// The equivalent nodal load vector of `load` (zero if `load` is
    /// `None` or of a kind this element does not carry).
    fn assemble_load<S: VectorSink<NId>>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
        load: Option<&Self::Load>,
        sink: &mut S,
    );

    /// Lumped (diagonal) mass, per element DOF.
    fn assemble_mass<S: VectorSink<NId>>(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
        sink: &mut S,
    );

    /// Phase one of `Domain::commit`: evaluate the state `commit` will accept
    /// at the converged nodal state, without changing the committed state, so
    /// that one element failing cannot leave the domain half committed.
    /// `Domain` stages every element before it commits any. On `Err` nothing
    /// committed has changed. The default (every element whose state is a
    /// closed-form function of its nodes) has nothing to stage.
    fn stage_commit(
        &mut self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
        _load: Option<&Self::Load>,
    ) -> Result<(), ElementFailure> {
        Ok(())
    }

    /// Commit this element's state at the converged nodal state. `load` is
    /// the effective element load at the committed pseudo-time. Infallible:
    /// an element whose state determination can fail does that work in
    /// `stage_commit`, and `commit` only accepts the staged state.
    fn commit(&mut self, nodes: &NodeView<'_, NDIM, NDOF, NId>, load: Option<&Self::Load>);

    /// `commit` with the stud-wall cases the active patterns select (see `assemble_tangent_cases`).
    fn commit_cases(
        &mut self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
        load: Option<&Self::Load>,
        _cases: &[WallCaseLoad],
    ) {
        self.commit(nodes, load)
    }

    /// Length of `local_force`/`local_load_force`; the bound a recorder's
    /// `component` index is checked against.
    fn local_force_width(&self) -> usize;

    /// This element's local nodal force at its current committed state,
    /// in the element's own axis frame (the original fixed orientation for
    /// `Linear`/`PDelta`, the current chord for `Corotational`). Never
    /// mutates state.
    fn local_force(&self, nodes: &NodeView<'_, NDIM, NDOF, NId>) -> ElementForce;

    /// `assemble_load`'s equivalent nodal load in the same local frame as
    /// `local_force`; what `Domain::element_end_force` subtracts so a
    /// loaded member's end forces include the load's fixed-end effect.
    fn local_load_force(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
        load: Option<&Self::Load>,
    ) -> ElementForce;

    /// How many Gauss points `gauss_responses` reports (zero for elements that
    /// are not continuum elements); the bound a Gauss-point recorder's `point`
    /// is checked against.
    fn gauss_point_count(&self) -> usize {
        0
    }

    /// Kaufmann's `kc2` at Gauss point `point`, for a `CsfmConcrete` point only (`None` for every
    /// other element, material or out-of-range point).
    fn gauss_kc2(&self, _nodes: &NodeView<'_, NDIM, NDOF, NId>, _point: usize) -> Option<f64> {
        None
    }

    /// An embedded bar's `(axial force, strain, stress, ruptured)` (`None` for every other element).
    fn embedded_bar_response(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
    ) -> Option<(f64, f64, f64, bool)> {
        None
    }

    /// Whether the element is staged and still waiting for its `install_staged` (it stiffens nothing yet).
    fn is_waiting(&self) -> bool {
        false
    }

    /// The element's nonlinear state at the trial displacements (convergence diagnostics, `High`): the smallest
    /// tangent ratio over its materials or fibers and its regime. `None` for an element with nothing nonlinear to
    /// report (the default).
    fn probe(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
    ) -> Option<crate::analysis::ElementProbe> {
        None
    }

    /// A zero-length element's `(deformation, force)` along its first material direction (`None` for every other
    /// element, and for a zero-length with no material).
    fn zero_length_response(&self, _nodes: &NodeView<'_, NDIM, NDOF, NId>) -> Option<(f64, f64)> {
        None
    }

    /// Components per Gauss-point strain or stress vector (3 for plane elements, 8 for shells);
    /// the bound a Gauss-point recorder's `component` is checked against.
    fn gauss_component_count(&self) -> usize {
        3
    }

    /// Every Gauss point's committed strain and stress; `None` for every
    /// element that is not a continuum element.
    fn gauss_responses(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
    ) -> Option<Vec<GaussResponse>> {
        None
    }

    /// Every Gauss point's committed generalized strain and resultants; `None` for every
    /// element that is not a shell.
    fn shell_responses(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
    ) -> Option<Vec<ShellResponse>> {
        None
    }

    /// Every integration point's per-fiber `(strain, stress)`; `None` for
    /// every element that is not fiber-discretized.
    fn fiber_responses(
        &self,
        nodes: &NodeView<'_, NDIM, NDOF, NId>,
    ) -> Option<Vec<Vec<(f64, f64)>>>;

    /// The worst (highest) material-limit utilization among this element's
    /// integration points, and which kind it is (plan
    /// `docs/csfm-plan.md` §2.5 point 3) — `None` for every element kind
    /// with no limit state to report (every element but a CSFM continuum
    /// element or an `EmbeddedBar` over a `CsfmRebar`). Evaluated at the
    /// *trial* state (no commit needed: CSFM's laws are stateless, exactly
    /// like `gauss_responses`/`local_force`). The default accepts every
    /// element kind and reports nothing, matching
    /// `gauss_responses`/`shell_responses`/`fiber_responses`'s own default.
    fn limit_utilization(
        &self,
        _nodes: &NodeView<'_, NDIM, NDOF, NId>,
        _limits: &LimitStateConfig,
    ) -> Option<(f64, LimitKind)> {
        None
    }
}
