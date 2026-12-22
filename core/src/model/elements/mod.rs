use crate::analysis::ElementProbe;
use nalgebra::{SMatrix, SVector};
use slotmap::new_key_type;

use super::{
    ElementFailure, ElementLoad, ElementLoad3, LimitKind, LimitStateConfig, Node, Node3, Node3Id,
    NodeId, WallCaseLoad, ELEMENT_DOF, NDF, PLANAR_NDIM, SPATIAL_ELEMENT_DOF, SPATIAL_NDF,
    SPATIAL_NDIM,
};

mod ops;
pub use ops::{
    two_node_dofs, DofMask, DofRef, ElementForce, ElementOps, GaussResponse, NodeList, NodeView,
    ShellResponse, TangentSink, VectorSink, MAX_ELEMENT_NODES,
};

mod diaphragm;
mod disp_beam_column;
mod elastic_beam_column;
mod embedded_bar;
mod fiber_wall;
mod floor_zone;
mod force_beam_column;
mod joint_offset;
mod joist_floor;
mod plane_common;
mod quad4;
mod shear_law;
mod shell3;
mod shell4;
mod shell_t3;
mod staged;
mod stud_wall;
mod tri3;
mod truss;
mod uniform_load;
mod wall_plane;
mod zero_length;

pub use diaphragm::{Diaphragm, DiaphragmBayResponse, DiaphragmLayout, DiaphragmResponse};
pub use disp_beam_column::{DispBeamColumn, DispBeamColumn3};
pub use elastic_beam_column::{ElasticBeamColumn, ElasticBeamColumn3, ShearDeformation};
pub use embedded_bar::{EmbeddedBar, EmbeddedBarHost};
pub use fiber_wall::{FiberWall, WallOutOfPlane};
pub use force_beam_column::{ForceBeamColumn, ForceBeamColumn3};
pub use joint_offset::JointOffsets;
pub use joist_floor::{
    joist_lines, FloorJoists, FloorNode, JoistChainFraming, JoistContinuity, JoistFloor,
    JoistFloorError, JoistFloorLayout, JoistFloorResponse, JoistLine, JoistPieceFraming,
    JoistResponse, JoistSegment, JoistStation,
};
pub use quad4::{Quad4, Quad4Formulation};
pub use shear_law::WallShearLaw;
pub use shell3::Shell3;
pub use shell4::Shell4;
pub use shell_t3::{ShellT3, ShellT3Integration};
pub use staged::Staged3;
pub use stud_wall::{
    ChordDistribution, FloorZone, StudWall, StudWallError, StudWallLayout, StudWallResponse,
    WallAxialResponse, WallBaseResponse, WallBearing, WallChord, WallChordResponse, WallFloorBay,
    WallHeaderResponse, WallHoldDownResponse, WallLoad, WallMemberResponse, WallOpening,
    WallPierResponse, WallSheathing, WallStation, WallStud, STAGED_SCALE,
};
pub use tri3::Tri3;
pub use truss::{SpatialElementMatrix, SpatialElementVector, Truss, Truss3};
pub use zero_length::{
    Friction, Friction3, Orientation, OrientationError, ZeroLength, ZeroLength3, ZeroLengthSection,
    ZeroLengthSection3,
};

new_key_type! {
    /// Generational index into `Domain`'s element store.
    pub struct ElementId;

    /// Generational index into `Domain3`'s element store. Distinct from
    /// `ElementId` for the same reason `Node3Id` is distinct from `NodeId`
    /// (see its doc comment).
    pub struct Element3Id;
}

/// Element catalog. Closed enum, `match`-based dispatch, no `Box<dyn Trait>`
///.
// The size gap is `Quad4` (its per-point caches are inline, about 2.4 KB against about 0.6 KB for the next). Boxing it
// would put an allocation and an indirection on every element visit in the assembly hot loop, so the lint is
// suppressed deliberately, as for `Integrator`.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone)]
pub enum Element {
    Truss(Truss),
    ZeroLength(ZeroLength),
    ZeroLengthSection(ZeroLengthSection),
    ElasticBeamColumn(ElasticBeamColumn),
    DispBeamColumn(DispBeamColumn),
    ForceBeamColumn(ForceBeamColumn),
    Tri3(Tri3),
    Quad4(Quad4),
    EmbeddedBar(EmbeddedBar),
    StudWall(StudWall),
}

const CONTINUUM: &str =
    "continuum and embedded-bar elements assemble through ElementOps, not the two-node path";

impl Element {
    /// A beam-column's rigid end offsets, if it has any.
    fn joint_offsets(&self) -> Option<JointOffsets<2>> {
        match self {
            Element::ElasticBeamColumn(b) => b.joint_offsets,
            Element::DispBeamColumn(b) => b.joint_offsets,
            _ => None,
        }
    }

    /// The virtual nodes at the ends of an offset member's deformable part (see `JointOffsets`).
    fn offset_nodes(&self, node_i: &Node, node_j: &Node) -> Option<(Node, Node)> {
        self.joint_offsets()
            .map(|o| (o.node(node_i, 0), o.node(node_j, 1)))
    }
    /// The nodes this element connects, in local order.
    pub fn nodes(&self) -> NodeList<'_, NodeId> {
        match self {
            Element::Tri3(t) => t.nodes.into_iter().collect(),
            Element::Quad4(q) => q.nodes.into_iter().collect(),
            Element::EmbeddedBar(bar) => match bar.host() {
                EmbeddedBarHost::Tri3 { nodes, .. } => nodes.iter().copied().collect(),
                EmbeddedBarHost::Quad4 { nodes, .. } => nodes.iter().copied().collect(),
                EmbeddedBarHost::Rod { nodes, .. } => nodes.iter().copied().collect(),
            },
            Element::StudWall(wall) => NodeList::Borrowed(wall.nodes()),
            _ => self.pair().into_iter().collect(),
        }
    }

    /// The two end nodes of a two-node element.
    fn pair(&self) -> [NodeId; 2] {
        match self {
            Element::Tri3(_)
            | Element::Quad4(_)
            | Element::EmbeddedBar(_)
            | Element::StudWall(_) => {
                unreachable!("{CONTINUUM}")
            }
            Element::Truss(t) => [t.node_i, t.node_j],
            Element::ZeroLength(z) => [z.node_i, z.node_j],
            Element::ZeroLengthSection(z) => [z.node_i, z.node_j],
            Element::ElasticBeamColumn(b) => [b.node_i, b.node_j],
            Element::DispBeamColumn(b) => [b.node_i, b.node_j],
            Element::ForceBeamColumn(b) => [b.node_i, b.node_j],
        }
    }

    /// Form this element's contribution to the global tangent stiffness and
    /// internal resisting force, given its two nodes' current state.
    /// Returned in element-local DOF order
    /// `[ux_i, uy_i, rz_i, ux_j, uy_j, rz_j]`; the caller
    /// (`Domain::form_tangent_and_residual`) scatters these into the global
    /// system using each node's equation numbers.
    fn form_tangent_and_resistance(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> Result<
        (
            SMatrix<f64, ELEMENT_DOF, ELEMENT_DOF>,
            SVector<f64, ELEMENT_DOF>,
        ),
        ElementFailure,
    > {
        match self.joint_offsets() {
            Some(o) => Ok(o.tangent(self.form_tangent_and_resistance_on(
                &o.node(node_i, 0),
                &o.node(node_j, 1),
                load,
            )?)),
            None => self.form_tangent_and_resistance_on(node_i, node_j, load),
        }
    }

    fn form_tangent_and_resistance_on(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> Result<
        (
            SMatrix<f64, ELEMENT_DOF, ELEMENT_DOF>,
            SVector<f64, ELEMENT_DOF>,
        ),
        ElementFailure,
    > {
        Ok(match self {
            Element::Truss(t) => t.form_tangent_and_resistance(node_i, node_j),
            Element::ZeroLength(z) => z.form_tangent_and_resistance(node_i, node_j),
            Element::ZeroLengthSection(z) => z.form_tangent_and_resistance(node_i, node_j),
            Element::ElasticBeamColumn(b) => b.form_tangent_and_resistance(node_i, node_j),
            Element::DispBeamColumn(b) => b.form_tangent_and_resistance(node_i, node_j),
            Element::ForceBeamColumn(b) => b.form_tangent_and_resistance(node_i, node_j, load)?,
            Element::Tri3(_)
            | Element::Quad4(_)
            | Element::EmbeddedBar(_)
            | Element::StudWall(_) => {
                unreachable!("{CONTINUUM}")
            }
        })
    }

    /// This element's equivalent nodal load vector (global coordinates,
    /// same DOF order as above) from `load` — the `ElementLoad` (if any)
    /// that whichever `LoadPattern` is currently being assembled has on
    /// this element — e.g. a beam-column's distributed transverse
    /// load. Zero when `load` is `None`, and for elements with no
    /// element-load support at all (`Truss`, `ZeroLength`).
    fn form_load_vector(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> SVector<f64, ELEMENT_DOF> {
        match self.joint_offsets() {
            Some(o) => {
                o.force(self.form_load_vector_on(&o.node(node_i, 0), &o.node(node_j, 1), load))
            }
            None => self.form_load_vector_on(node_i, node_j, load),
        }
    }

    fn form_load_vector_on(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> SVector<f64, ELEMENT_DOF> {
        match (self, load) {
            (Element::ElasticBeamColumn(b), Some(load)) => b.form_load_vector(node_i, node_j, load),
            (Element::DispBeamColumn(b), Some(load)) => {
                b.form_load_vector(node_i, node_j, load.beam_uniform[0], load.beam_uniform[1])
            }
            (Element::ForceBeamColumn(b), Some(load)) => {
                b.form_load_vector(node_i, node_j, load.beam_uniform[0], load.beam_uniform[1])
            }
            _ => SVector::<f64, ELEMENT_DOF>::zeros(),
        }
    }

    /// See `ElementOps::form_local_load_vector`'s doc comment.
    fn form_local_load_vector(
        &self,
        node_i: &Node,
        node_j: &Node,
        load: Option<&ElementLoad>,
    ) -> SVector<f64, ELEMENT_DOF> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match (self, load) {
            (Element::ElasticBeamColumn(b), Some(load)) => {
                b.form_local_load_vector(node_i, node_j, load)
            }
            (Element::DispBeamColumn(b), Some(load)) => {
                b.form_local_load_vector(node_i, node_j, load.beam_uniform[0], load.beam_uniform[1])
            }
            (Element::ForceBeamColumn(b), Some(load)) => {
                b.form_local_load_vector(node_i, node_j, load.beam_uniform[0], load.beam_uniform[1])
            }
            _ => SVector::<f64, ELEMENT_DOF>::zeros(),
        }
    }

    /// This element's lumped-mass contribution (diagonal only, lumped) in the same local DOF
    /// order, geometry-dependent (`length`) so it needs both nodes. Zero for `ZeroLength` (a spring/
    /// connector, not a mass-bearing member) and for any element with the
    /// default `density = 0.0`.
    fn form_mass(&self, node_i: &Node, node_j: &Node) -> SVector<f64, ELEMENT_DOF> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element::Truss(t) => t.form_mass(node_i, node_j),
            Element::ZeroLength(_) => SVector::<f64, ELEMENT_DOF>::zeros(),
            Element::ZeroLengthSection(_) => SVector::<f64, ELEMENT_DOF>::zeros(),
            Element::ElasticBeamColumn(b) => b.form_mass(node_i, node_j),
            Element::DispBeamColumn(b) => b.form_mass(node_i, node_j),
            Element::ForceBeamColumn(b) => b.form_mass(node_i, node_j),
            Element::Tri3(_)
            | Element::Quad4(_)
            | Element::EmbeddedBar(_)
            | Element::StudWall(_) => {
                unreachable!("{CONTINUUM}")
            }
        }
    }

    /// Commit this element's material(s) at the given (final, converged)
    /// node state — see `Material`'s doc comment for why this is the only
    /// place a `Material` ever mutates. A no-op for `ElasticBeamColumn`
    /// (no `Material` — its response is closed-form) and for any
    /// `ZeroLength` direction with no material assigned.
    fn commit(&mut self, node_i: &Node, node_j: &Node, load: Option<&ElementLoad>) {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element::Truss(t) => t.commit(node_i, node_j),
            Element::ZeroLength(z) => z.commit(node_i, node_j),
            Element::ZeroLengthSection(z) => z.commit(node_i, node_j),
            Element::ElasticBeamColumn(_) => {}
            Element::DispBeamColumn(b) => b.commit(node_i, node_j),
            Element::ForceBeamColumn(b) => b.commit(node_i, node_j, load),
            Element::Tri3(_)
            | Element::Quad4(_)
            | Element::EmbeddedBar(_)
            | Element::StudWall(_) => {
                unreachable!("{CONTINUUM}")
            }
        }
    }

    /// See `ElementOps::local_force`'s doc comment. `ForceBeamColumn`'s
    /// local force is cached at `commit` time (its own `local_force()`
    /// takes no node arguments — reading the cache, not recomputing);
    /// every other variant recomputes fresh from `node_i`/`node_j`.
    fn local_force(&self, node_i: &Node, node_j: &Node) -> SVector<f64, ELEMENT_DOF> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element::Truss(t) => t.local_force(node_i, node_j),
            Element::ZeroLength(z) => z.local_force(node_i, node_j),
            Element::ZeroLengthSection(z) => z.local_force(node_i, node_j),
            Element::ElasticBeamColumn(b) => b.local_force(node_i, node_j),
            Element::DispBeamColumn(b) => b.local_force(node_i, node_j),
            Element::ForceBeamColumn(b) => b.local_force(),
            Element::Tri3(_)
            | Element::Quad4(_)
            | Element::EmbeddedBar(_)
            | Element::StudWall(_) => {
                unreachable!("{CONTINUUM}")
            }
        }
    }

    /// The smallest tangent ratio of the element's nonlinear materials or fibers at the trial state (diagnostics).
    fn min_tangent_ratio(&self, node_i: &Node, node_j: &Node) -> Option<f64> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element::DispBeamColumn(b) => b.min_tangent_ratio(node_i, node_j),
            Element::ForceBeamColumn(b) => b.min_tangent_ratio(),
            Element::ZeroLength(z) => z.min_tangent_ratio(node_i, node_j),
            Element::ZeroLengthSection(z) => z.min_tangent_ratio(node_i, node_j),
            Element::Truss(t) => t.min_tangent_ratio(node_i, node_j),
            _ => None,
        }
    }

    /// See `ElementOps::fiber_responses`'s doc comment.
    fn fiber_responses(&self, node_i: &Node, node_j: &Node) -> Option<Vec<Vec<(f64, f64)>>> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element::DispBeamColumn(b) => Some(b.fiber_responses(node_i, node_j)),
            Element::ForceBeamColumn(b) => Some(b.fiber_responses()),
            Element::Truss(_)
            | Element::ZeroLength(_)
            | Element::ZeroLengthSection(_)
            | Element::ElasticBeamColumn(_)
            | Element::Tri3(_)
            | Element::Quad4(_)
            | Element::EmbeddedBar(_)
            | Element::StudWall(_) => None,
        }
    }
}

impl ElementOps<PLANAR_NDIM, NDF, NodeId> for Element {
    type Load = ElementLoad;
    type Id = ElementId;

    fn nodes(&self) -> NodeList<'_, NodeId> {
        Element::nodes(self)
    }

    fn stud_wall_response(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        cases: &[WallCaseLoad],
    ) -> Option<StudWallResponse> {
        match self {
            Element::StudWall(w) => Some(w.response(nodes, cases)),
            _ => None,
        }
    }

    fn install_sheathing(
        &mut self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        cases: &[WallCaseLoad],
    ) -> bool {
        match self {
            Element::StudWall(w) => w.install_sheathing(nodes, cases),
            _ => false,
        }
    }

    fn dof_mask(&self, nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>) -> DofMask {
        match self {
            // A truss carries no moment: translations only.
            Element::Truss(_) => DofMask::none().with(0).with(1),
            Element::ZeroLength(z) => z.dof_mask(),
            Element::ZeroLengthSection(z) => z.dof_mask(),
            Element::ElasticBeamColumn(_)
            | Element::DispBeamColumn(_)
            | Element::ForceBeamColumn(_) => DofMask::all(NDF),
            Element::Tri3(t) => t.dof_mask(),
            Element::Quad4(q) => q.dof_mask(),
            Element::EmbeddedBar(bar) => bar.dof_mask(),
            Element::StudWall(wall) => wall.dof_mask(nodes),
        }
    }

    fn node_dof_mask(&self, k: usize, nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>) -> DofMask {
        match self {
            Element::StudWall(wall) => wall.node_dof_mask(k, nodes),
            _ => self.dof_mask(nodes),
        }
    }

    fn conditional_dof_mask(
        &self,
        k: usize,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
    ) -> DofMask {
        match self {
            Element::StudWall(wall) => wall.conditional_dof_mask(k, nodes),
            _ => DofMask::none(),
        }
    }

    fn validate(&self, nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>) -> Result<(), &'static str> {
        match self {
            Element::Tri3(t) => t.validate(nodes),
            Element::Quad4(q) => q.validate(nodes),
            Element::StudWall(wall) => wall.validate(nodes),
            _ => Ok(()),
        }
    }

    fn accepts_load(&self, load: &ElementLoad) -> bool {
        match self {
            // Only the elastic beam integrates a linearly varying load; the others take uniform loads.
            Element::ElasticBeamColumn(_) => {
                !load.has_body() && !load.has_edge() && !load.has_wall()
            }
            Element::DispBeamColumn(_) | Element::ForceBeamColumn(_) => {
                !load.has_body() && !load.has_edge() && !load.has_taper() && !load.has_wall()
            }
            Element::Tri3(_) => !load.has_beam() && !load.has_edge_from(3) && !load.has_wall(),
            Element::Quad4(_) => !load.has_beam() && !load.has_wall(),
            Element::Truss(_) | Element::ZeroLength(_) | Element::ZeroLengthSection(_) => {
                !load.has_beam() && !load.has_body() && !load.has_edge() && !load.has_wall()
            }
            // A bar's axial state depends only on its host's nodal
            // displacements; it carries no element load of its own.
            Element::EmbeddedBar(_) => false,
            Element::StudWall(wall) => wall.accepts_load(load),
        }
    }

    fn prepare(&mut self, nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>) {
        match self {
            Element::Tri3(t) => t.prepare(nodes),
            Element::Quad4(q) => q.prepare(nodes),
            Element::StudWall(wall) => wall.prepare(nodes),
            _ => {}
        }
    }

    fn gauss_point_count(&self) -> usize {
        match self {
            Element::Tri3(_) => 1,
            Element::Quad4(_) => 4,
            Element::EmbeddedBar(_) => 1,
            _ => 0,
        }
    }

    fn gauss_kc2(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        point: usize,
    ) -> Option<f64> {
        match self {
            Element::Tri3(t) => t.gauss_kc2(nodes, point),
            Element::Quad4(q) => q.gauss_kc2(nodes, point),
            _ => None,
        }
    }

    fn embedded_bar_response(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
    ) -> Option<(f64, f64, f64, bool)> {
        match self {
            Element::EmbeddedBar(bar) => Some(bar.local_response(nodes)),
            _ => None,
        }
    }

    fn probe(&self, nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>) -> Option<ElementProbe> {
        match self {
            Element::DispBeamColumn(_)
            | Element::ForceBeamColumn(_)
            | Element::ZeroLength(_)
            | Element::ZeroLengthSection(_)
            | Element::Truss(_) => {
                let [i, j] = Element::pair(self);
                ElementProbe::of_ratios(Element::min_tangent_ratio(
                    self,
                    nodes.get(i),
                    nodes.get(j),
                ))
            }
            _ => None,
        }
    }

    fn zero_length_response(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
    ) -> Option<(f64, f64)> {
        match self {
            Element::ZeroLength(z) => {
                let [i, j] = Element::pair(self);
                z.response(nodes.get(i), nodes.get(j))
            }
            _ => None,
        }
    }

    fn gauss_responses(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
    ) -> Option<Vec<GaussResponse>> {
        match self {
            Element::Tri3(t) => Some(t.gauss_responses(nodes)),
            Element::Quad4(q) => Some(q.gauss_responses(nodes)),
            // One point: axial strain/stress in the first component, the
            // rest zero (a bar has no shear or transverse component).
            // `local_response`'s axial force and rupture flag are not
            // reported here - the dedicated embedded-bar recorder (plan
            // phase 5) will carry those.
            Element::EmbeddedBar(bar) => {
                let (_, strain, stress, _) = bar.local_response(nodes);
                Some(vec![GaussResponse {
                    strain: [strain, 0.0, 0.0],
                    stress: [stress, 0.0, 0.0],
                }])
            }
            _ => None,
        }
    }

    fn assemble_tangent<S: TangentSink<NodeId>>(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
        sink: &mut S,
    ) -> Result<(), ElementFailure> {
        match self {
            Element::Tri3(t) => t.assemble_tangent(nodes, sink),
            Element::Quad4(q) => q.assemble_tangent(nodes, sink),
            Element::EmbeddedBar(bar) => bar.assemble_tangent(nodes, sink),
            Element::StudWall(wall) => {
                wall.assemble_tangent(nodes, load.map_or(&[], |l| l.wall.as_slice()), sink)
            }
            _ => {
                let [i, j] = Element::pair(self);
                let (k, r) =
                    Element::form_tangent_and_resistance(self, nodes.get(i), nodes.get(j), load)?;
                sink.add(&two_node_dofs::<_, ELEMENT_DOF>(i, j, NDF), &k, &r);
            }
        }
        Ok(())
    }

    fn assemble_load<S: VectorSink<NodeId>>(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
        sink: &mut S,
    ) {
        match (self, load) {
            (Element::Tri3(t), load) => {
                return load.map_or((), |load| t.assemble_load(nodes, load, sink))
            }
            (Element::Quad4(q), load) => {
                return load.map_or((), |load| q.assemble_load(nodes, load, sink))
            }
            (Element::EmbeddedBar(_), _) => return,
            (Element::StudWall(wall), load) => {
                return wall.assemble_load(nodes, load.map_or(&[], |l| l.wall.as_slice()), sink)
            }
            _ => {}
        }
        let [i, j] = Element::pair(self);
        let v = Element::form_load_vector(self, nodes.get(i), nodes.get(j), load);
        sink.add(&two_node_dofs::<_, ELEMENT_DOF>(i, j, NDF), &v);
    }

    fn assemble_mass<S: VectorSink<NodeId>>(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        sink: &mut S,
    ) {
        match self {
            Element::Tri3(t) => return t.assemble_mass(nodes, sink),
            Element::Quad4(q) => return q.assemble_mass(nodes, sink),
            Element::EmbeddedBar(_) => return,
            Element::StudWall(_) => return,
            _ => {}
        }
        let [i, j] = Element::pair(self);
        let v = Element::form_mass(self, nodes.get(i), nodes.get(j));
        sink.add(&two_node_dofs::<_, ELEMENT_DOF>(i, j, NDF), &v);
    }

    fn stage_commit(
        &mut self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
    ) -> Result<(), ElementFailure> {
        match self {
            Element::ForceBeamColumn(b) => {
                b.stage_commit(nodes.get(b.node_i), nodes.get(b.node_j), load)
            }
            _ => Ok(()),
        }
    }

    fn commit(
        &mut self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
    ) {
        match self {
            Element::Tri3(t) => return t.commit(nodes),
            Element::Quad4(q) => return q.commit(nodes),
            Element::EmbeddedBar(bar) => return bar.commit(nodes),
            Element::StudWall(wall) => {
                return wall.commit(nodes, load.map_or(&[], |l| l.wall.as_slice()))
            }
            _ => {}
        }
        let [i, j] = Element::pair(self);
        Element::commit(self, nodes.get(i), nodes.get(j), load)
    }

    fn assemble_tangent_cases<S: TangentSink<NodeId>>(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
        cases: &[WallCaseLoad],
        sink: &mut S,
    ) -> Result<(), ElementFailure> {
        match self {
            Element::StudWall(wall) => wall.assemble_tangent(nodes, cases, sink),
            _ => return ElementOps::assemble_tangent(self, nodes, load, sink),
        }
        Ok(())
    }

    fn commit_cases(
        &mut self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
        cases: &[WallCaseLoad],
    ) {
        match self {
            Element::StudWall(wall) => wall.commit(nodes, cases),
            _ => ElementOps::commit(self, nodes, load),
        }
    }

    fn local_force_width(&self) -> usize {
        match self {
            Element::Tri3(_) => 6,
            Element::Quad4(_) => 8,
            Element::EmbeddedBar(bar) => bar.local_force_width(),
            Element::StudWall(wall) => wall.local_force_width(),
            _ => ELEMENT_DOF,
        }
    }

    fn local_force(&self, nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>) -> ElementForce {
        match self {
            Element::Tri3(t) => return t.local_force(nodes),
            Element::Quad4(q) => return q.local_force(nodes),
            Element::EmbeddedBar(bar) => return bar.local_force(nodes),
            Element::StudWall(wall) => return wall.local_force(nodes),
            _ => {}
        }
        let [i, j] = Element::pair(self);
        Element::local_force(self, nodes.get(i), nodes.get(j)).into()
    }

    fn local_load_force(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        load: Option<&ElementLoad>,
    ) -> ElementForce {
        match self {
            Element::Tri3(t) => {
                return load
                    .map_or(SVector::<f64, 6>::zeros(), |l| t.load_vector(nodes, l))
                    .into()
            }
            Element::Quad4(q) => {
                return load
                    .map_or(SVector::<f64, 8>::zeros(), |l| q.load_vector(nodes, l))
                    .into()
            }
            Element::EmbeddedBar(bar) => {
                return match bar.local_force_width() {
                    6 => SVector::<f64, 6>::zeros().into(),
                    _ => SVector::<f64, 8>::zeros().into(),
                }
            }
            Element::StudWall(wall) => {
                return wall.local_load_force(nodes, load.map_or(&[], |l| l.wall.as_slice()))
            }
            _ => {}
        }
        let [i, j] = Element::pair(self);
        Element::form_local_load_vector(self, nodes.get(i), nodes.get(j), load).into()
    }

    fn fiber_responses(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
    ) -> Option<Vec<Vec<(f64, f64)>>> {
        if let Element::Tri3(_) | Element::Quad4(_) | Element::EmbeddedBar(_) = self {
            return None;
        }
        let [i, j] = Element::pair(self);
        Element::fiber_responses(self, nodes.get(i), nodes.get(j))
    }

    fn limit_utilization(
        &self,
        nodes: &NodeView<'_, PLANAR_NDIM, NDF, NodeId>,
        limits: &LimitStateConfig,
    ) -> Option<(f64, LimitKind)> {
        match self {
            Element::Tri3(t) => t.limit_utilization(nodes, limits),
            Element::Quad4(q) => q.limit_utilization(nodes, limits),
            Element::EmbeddedBar(bar) => bar.limit_utilization(nodes, limits),
            Element::ZeroLength(z) => {
                let [i, j] = Element::pair(self);
                z.limit_utilization(nodes.get(i), nodes.get(j))
            }
            _ => None,
        }
    }
}
/// 3D element catalog — `Domain3`'s counterpart to `Element`. Closed
/// enum, `match`-based dispatch, same reasoning as `Element`.
// Same reasoning as `Element`: the gap is `Shell4` (about 13 KB against about 9.6 KB for `Shell3`).
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone)]
pub enum Element3 {
    Truss3(Truss3),
    ZeroLength3(ZeroLength3),
    ZeroLengthSection3(ZeroLengthSection3),
    ElasticBeamColumn3(ElasticBeamColumn3),
    DispBeamColumn3(DispBeamColumn3),
    ForceBeamColumn3(ForceBeamColumn3),
    Shell3(Shell3),
    /// The shear-deformable triangle (OpenSees `ASDShellT3`).
    ShellT3(ShellT3),
    Shell4(Shell4),
    /// A stud wall standing in a vertical plane.
    StudWall(StudWall<Node3Id>),
    /// Semi-rigid horizontal shear-panel diaphragm.
    Diaphragm(Diaphragm<Node3Id>),
    /// One-way joist floor bearing on support lines.
    JoistFloor(JoistFloor<Node3Id>),
    /// A Perform-3D style shear-wall panel: fibers in plane, elastic shear and out of plane.
    FiberWall(FiberWall),
    /// An element that joins the model at an `install` (`Staged3`).
    Staged(Box<Staged3>),
}

const SHELL: &str = "shell elements assemble through ElementOps, not the two-node path";

impl Element3 {
    /// This element left out of the model until `Domain::install_staged_elements` (`Staged3`).
    pub fn staged(self) -> Self {
        Element3::Staged(Box::new(Staged3::new(self)))
    }

    /// A beam-column's rigid end offsets, if it has any.
    fn joint_offsets(&self) -> Option<JointOffsets<3>> {
        match self {
            Element3::ElasticBeamColumn3(b) => b.joint_offsets,
            Element3::DispBeamColumn3(b) => b.joint_offsets,
            _ => None,
        }
    }

    /// The virtual nodes at the ends of an offset member's deformable part (see `JointOffsets`).
    fn offset_nodes(&self, node_i: &Node3, node_j: &Node3) -> Option<(Node3, Node3)> {
        self.joint_offsets()
            .map(|o| (o.node(node_i, 0), o.node(node_j, 1)))
    }
    /// The nodes this element connects, in local order.
    pub fn nodes(&self) -> NodeList<'_, Node3Id> {
        match self {
            Element3::Shell3(s) => s.nodes.into_iter().collect(),
            Element3::ShellT3(s) => s.nodes.into_iter().collect(),
            Element3::Shell4(s) => s.nodes.into_iter().collect(),
            Element3::StudWall(w) => NodeList::Borrowed(w.nodes()),
            Element3::Diaphragm(d) => NodeList::Borrowed(d.nodes()),
            Element3::JoistFloor(f) => NodeList::Borrowed(f.nodes()),
            Element3::FiberWall(w) => w.nodes.into_iter().collect(),
            Element3::Staged(s) => s.element.nodes(),
            _ => self.pair().into_iter().collect(),
        }
    }

    /// The two end nodes of a two-node element.
    fn pair(&self) -> [Node3Id; 2] {
        match self {
            Element3::Shell3(_)
            | Element3::ShellT3(_)
            | Element3::Shell4(_)
            | Element3::StudWall(_)
            | Element3::Diaphragm(_)
            | Element3::JoistFloor(_)
            | Element3::FiberWall(_)
            | Element3::Staged(_) => unreachable!("{SHELL}"),
            Element3::Truss3(t) => [t.node_i, t.node_j],
            Element3::ZeroLength3(z) => [z.node_i, z.node_j],
            Element3::ZeroLengthSection3(z) => [z.node_i, z.node_j],
            Element3::ElasticBeamColumn3(b) => [b.node_i, b.node_j],
            Element3::DispBeamColumn3(b) => [b.node_i, b.node_j],
            Element3::ForceBeamColumn3(b) => [b.node_i, b.node_j],
        }
    }

    fn form_tangent_and_resistance(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> Result<
        (
            SMatrix<f64, SPATIAL_ELEMENT_DOF, SPATIAL_ELEMENT_DOF>,
            SVector<f64, SPATIAL_ELEMENT_DOF>,
        ),
        ElementFailure,
    > {
        match self.joint_offsets() {
            Some(o) => Ok(o.tangent(self.form_tangent_and_resistance_on(
                &o.node(node_i, 0),
                &o.node(node_j, 1),
                load,
            )?)),
            None => self.form_tangent_and_resistance_on(node_i, node_j, load),
        }
    }

    fn form_tangent_and_resistance_on(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> Result<
        (
            SMatrix<f64, SPATIAL_ELEMENT_DOF, SPATIAL_ELEMENT_DOF>,
            SVector<f64, SPATIAL_ELEMENT_DOF>,
        ),
        ElementFailure,
    > {
        Ok(match self {
            Element3::Truss3(t) => t.form_tangent_and_resistance(node_i, node_j),
            Element3::ZeroLength3(z) => z.form_tangent_and_resistance(node_i, node_j),
            Element3::ZeroLengthSection3(z) => z.form_tangent_and_resistance(node_i, node_j),
            Element3::ElasticBeamColumn3(b) => b.form_tangent_and_resistance(node_i, node_j),
            Element3::DispBeamColumn3(b) => b.form_tangent_and_resistance(node_i, node_j),
            Element3::ForceBeamColumn3(b) => b.form_tangent_and_resistance(node_i, node_j, load)?,
            Element3::Shell3(_)
            | Element3::ShellT3(_)
            | Element3::Shell4(_)
            | Element3::StudWall(_)
            | Element3::Diaphragm(_)
            | Element3::JoistFloor(_)
            | Element3::FiberWall(_)
            | Element3::Staged(_) => unreachable!("{SHELL}"),
        })
    }

    /// This element's equivalent nodal load vector from `load` — the
    /// 3D counterpart of `Element::form_load_vector`. Zero when
    /// `load` is `None`, and for elements with no element-load support
    /// (`Truss3`, `ZeroLength3`).
    fn form_load_vector(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> SVector<f64, SPATIAL_ELEMENT_DOF> {
        match self.joint_offsets() {
            Some(o) => {
                o.force(self.form_load_vector_on(&o.node(node_i, 0), &o.node(node_j, 1), load))
            }
            None => self.form_load_vector_on(node_i, node_j, load),
        }
    }

    fn form_load_vector_on(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> SVector<f64, SPATIAL_ELEMENT_DOF> {
        match (self, load) {
            (Element3::ElasticBeamColumn3(b), Some(l)) => {
                let [wx, wy, wz] = l.uniform;
                b.form_load_vector(node_i, node_j, wx, wy, wz)
            }
            (Element3::DispBeamColumn3(b), Some(l)) => {
                let [wx, wy, wz] = l.uniform;
                b.form_load_vector(node_i, node_j, wx, wy, wz)
            }
            (Element3::ForceBeamColumn3(b), Some(l)) => {
                let [wx, wy, wz] = l.uniform;
                b.form_load_vector(node_i, node_j, wx, wy, wz)
            }
            _ => SVector::<f64, SPATIAL_ELEMENT_DOF>::zeros(),
        }
    }

    /// See `ElementOps::form_local_load_vector`'s doc comment.
    fn form_local_load_vector(
        &self,
        node_i: &Node3,
        node_j: &Node3,
        load: Option<&ElementLoad3>,
    ) -> SVector<f64, SPATIAL_ELEMENT_DOF> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match (self, load) {
            (Element3::ElasticBeamColumn3(b), Some(l)) => {
                let [wx, wy, wz] = l.uniform;
                b.form_local_load_vector(node_i, node_j, wx, wy, wz)
            }
            (Element3::DispBeamColumn3(b), Some(l)) => {
                let [wx, wy, wz] = l.uniform;
                b.form_local_load_vector(node_i, node_j, wx, wy, wz)
            }
            (Element3::ForceBeamColumn3(b), Some(l)) => {
                let [wx, wy, wz] = l.uniform;
                b.form_local_load_vector(node_i, node_j, wx, wy, wz)
            }
            _ => SVector::<f64, SPATIAL_ELEMENT_DOF>::zeros(),
        }
    }

    /// This element's lumped-mass contribution — see `Element::form_mass`.
    fn form_mass(&self, node_i: &Node3, node_j: &Node3) -> SVector<f64, SPATIAL_ELEMENT_DOF> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element3::Truss3(t) => t.form_mass(node_i, node_j),
            Element3::ZeroLength3(_) => SVector::<f64, SPATIAL_ELEMENT_DOF>::zeros(),
            Element3::ZeroLengthSection3(_) => SVector::<f64, SPATIAL_ELEMENT_DOF>::zeros(),
            Element3::ElasticBeamColumn3(b) => b.form_mass(node_i, node_j),
            Element3::DispBeamColumn3(b) => b.form_mass(node_i, node_j),
            Element3::ForceBeamColumn3(b) => b.form_mass(node_i, node_j),
            Element3::Shell3(_)
            | Element3::ShellT3(_)
            | Element3::Shell4(_)
            | Element3::StudWall(_)
            | Element3::Diaphragm(_)
            | Element3::JoistFloor(_)
            | Element3::FiberWall(_)
            | Element3::Staged(_) => unreachable!("{SHELL}"),
        }
    }

    fn commit(&mut self, node_i: &Node3, node_j: &Node3, load: Option<&ElementLoad3>) {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element3::Truss3(t) => t.commit(node_i, node_j),
            Element3::ZeroLength3(z) => z.commit(node_i, node_j),
            Element3::ZeroLengthSection3(z) => z.commit(node_i, node_j),
            Element3::ElasticBeamColumn3(_) => {}
            Element3::DispBeamColumn3(b) => b.commit(node_i, node_j),
            Element3::ForceBeamColumn3(b) => b.commit(node_i, node_j, load),
            Element3::Shell3(_)
            | Element3::ShellT3(_)
            | Element3::Shell4(_)
            | Element3::StudWall(_)
            | Element3::Diaphragm(_)
            | Element3::JoistFloor(_)
            | Element3::FiberWall(_)
            | Element3::Staged(_) => unreachable!("{SHELL}"),
        }
    }

    /// See `Element::local_force`'s doc comment.
    fn local_force(&self, node_i: &Node3, node_j: &Node3) -> SVector<f64, SPATIAL_ELEMENT_DOF> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element3::Truss3(t) => t.local_force(node_i, node_j),
            Element3::ZeroLength3(z) => z.local_force(node_i, node_j),
            Element3::ZeroLengthSection3(z) => z.local_force(node_i, node_j),
            Element3::ElasticBeamColumn3(b) => b.local_force(node_i, node_j),
            Element3::DispBeamColumn3(b) => b.local_force(node_i, node_j),
            Element3::ForceBeamColumn3(b) => b.local_force(),
            Element3::Shell3(_)
            | Element3::ShellT3(_)
            | Element3::Shell4(_)
            | Element3::StudWall(_)
            | Element3::Diaphragm(_)
            | Element3::JoistFloor(_)
            | Element3::FiberWall(_)
            | Element3::Staged(_) => unreachable!("{SHELL}"),
        }
    }

    /// See `Element::min_tangent_ratio`.
    fn min_tangent_ratio(&self, node_i: &Node3, node_j: &Node3) -> Option<f64> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element3::DispBeamColumn3(b) => b.min_tangent_ratio(node_i, node_j),
            Element3::ForceBeamColumn3(b) => b.min_tangent_ratio(),
            Element3::ZeroLength3(z) => z.min_tangent_ratio(node_i, node_j),
            Element3::ZeroLengthSection3(z) => z.min_tangent_ratio(node_i, node_j),
            Element3::Truss3(t) => t.min_tangent_ratio(node_i, node_j),
            _ => None,
        }
    }

    /// See `ElementOps::fiber_responses`'s doc comment.
    fn fiber_responses(&self, node_i: &Node3, node_j: &Node3) -> Option<Vec<Vec<(f64, f64)>>> {
        let offset = self.offset_nodes(node_i, node_j);
        let (node_i, node_j) = offset.as_ref().map_or((node_i, node_j), |(a, b)| (a, b));
        match self {
            Element3::DispBeamColumn3(b) => Some(b.fiber_responses(node_i, node_j)),
            Element3::ForceBeamColumn3(b) => Some(b.fiber_responses()),
            Element3::Truss3(_)
            | Element3::ZeroLength3(_)
            | Element3::ZeroLengthSection3(_)
            | Element3::ElasticBeamColumn3(_)
            | Element3::Shell3(_)
            | Element3::ShellT3(_)
            | Element3::Shell4(_)
            | Element3::StudWall(_)
            | Element3::Diaphragm(_)
            | Element3::JoistFloor(_)
            | Element3::FiberWall(_)
            | Element3::Staged(_) => None,
        }
    }
}

impl ElementOps<SPATIAL_NDIM, SPATIAL_NDF, Node3Id> for Element3 {
    type Load = ElementLoad3;
    type Id = Element3Id;

    fn nodes(&self) -> NodeList<'_, Node3Id> {
        Element3::nodes(self)
    }

    fn stud_wall_response(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        cases: &[WallCaseLoad],
    ) -> Option<StudWallResponse> {
        match self {
            Element3::StudWall(w) => Some(w.response(nodes, cases)),
            _ => None,
        }
    }

    fn install_sheathing(
        &mut self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        cases: &[WallCaseLoad],
    ) -> bool {
        match self {
            Element3::StudWall(w) => w.install_sheathing(nodes, cases),
            _ => false,
        }
    }

    fn stage(&mut self) -> bool {
        if matches!(self, Element3::Staged(_)) {
            return false;
        }
        *self = self.clone().staged();
        true
    }

    fn is_waiting(&self) -> bool {
        matches!(self, Element3::Staged(s) if !s.is_installed())
    }

    fn install_staged(&mut self, nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>) -> bool {
        match self {
            Element3::Staged(s) => s.install(nodes),
            _ => false,
        }
    }

    fn diaphragm_response(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> Option<DiaphragmResponse> {
        match self {
            Element3::Diaphragm(d) => Some(d.response(nodes)),
            _ => None,
        }
    }

    fn joist_floor_response(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
    ) -> Option<JoistFloorResponse> {
        match self {
            Element3::JoistFloor(f) => Some(f.response(nodes, load.map_or(0., |l| l.pressure))),
            _ => None,
        }
    }

    fn dof_mask(&self, nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>) -> DofMask {
        match self {
            Element3::Staged(s) => s
                .active(nodes, |e, v| e.dof_mask(v))
                .unwrap_or(DofMask::none()),
            Element3::Truss3(_) => DofMask::none().with(0).with(1).with(2),
            Element3::ZeroLength3(z) => z.dof_mask(),
            Element3::ZeroLengthSection3(z) => z.dof_mask(),
            Element3::ElasticBeamColumn3(_)
            | Element3::DispBeamColumn3(_)
            | Element3::ForceBeamColumn3(_) => DofMask::all(SPATIAL_NDF),
            Element3::Shell3(s) => s.dof_mask(),
            Element3::ShellT3(s) => s.dof_mask(),
            Element3::Shell4(s) => s.dof_mask(),
            Element3::StudWall(w) => w.dof_mask(nodes),
            Element3::Diaphragm(d) => d.dof_mask(nodes),
            Element3::JoistFloor(f) => f.dof_mask(nodes),
            Element3::FiberWall(w) => w.dof_mask(),
        }
    }

    fn node_dof_mask(
        &self,
        k: usize,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> DofMask {
        match self {
            Element3::StudWall(w) => w.node_dof_mask(k, nodes),
            Element3::Staged(s) => s
                .active(nodes, |e, v| e.node_dof_mask(k, v))
                .unwrap_or(DofMask::none()),
            _ => self.dof_mask(nodes),
        }
    }

    fn conditional_dof_mask(
        &self,
        k: usize,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> DofMask {
        match self {
            Element3::StudWall(w) => w.conditional_dof_mask(k, nodes),
            Element3::Staged(s) => s
                .active(nodes, |e, v| e.conditional_dof_mask(k, v))
                .unwrap_or(DofMask::none()),
            _ => DofMask::none(),
        }
    }

    fn validate(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> Result<(), &'static str> {
        match self {
            Element3::Shell3(s) => s.validate(nodes),
            Element3::ShellT3(s) => s.validate(nodes),
            Element3::Shell4(s) => s.validate(nodes),
            Element3::StudWall(w) => w.validate(nodes),
            Element3::Diaphragm(d) => d.validate(nodes),
            Element3::JoistFloor(f) => f.validate(nodes),
            Element3::FiberWall(w) => w.validate(nodes),
            Element3::Staged(s) => s.element.validate(nodes),
            _ => Ok(()),
        }
    }

    fn accepts_load(&self, load: &ElementLoad3) -> bool {
        match self {
            Element3::Shell3(_) | Element3::ShellT3(_) | Element3::Shell4(_) => {
                !load.has_uniform() && !load.has_wall()
            }
            Element3::StudWall(w) => {
                !load.has_uniform()
                    && !load.has_body()
                    && !load.has_pressure()
                    && w.has_case(load.wall)
            }
            Element3::Diaphragm(_) => {
                !load.has_uniform() && !load.has_body() && !load.has_pressure() && !load.has_wall()
            }
            Element3::JoistFloor(f) => f.accepts_load(load),
            Element3::FiberWall(_) => {
                !load.has_uniform() && !load.has_body() && !load.has_pressure() && !load.has_wall()
            }
            Element3::Staged(s) => s.element.accepts_load(load),
            _ => !load.has_body() && !load.has_pressure() && !load.has_wall(),
        }
    }

    fn prepare(&mut self, nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>) {
        match self {
            Element3::Shell3(s) => s.prepare(nodes),
            Element3::ShellT3(s) => s.prepare(nodes),
            Element3::Shell4(s) => s.prepare(nodes),
            Element3::StudWall(w) => w.prepare(nodes),
            Element3::Diaphragm(d) => d.prepare(nodes),
            Element3::FiberWall(w) => w.prepare(nodes),
            Element3::Staged(s) => s.element.prepare(nodes),
            _ => {}
        }
    }

    fn gauss_point_count(&self) -> usize {
        match self {
            Element3::Shell3(_) | Element3::Shell4(_) => 4,
            Element3::ShellT3(_) => 3,
            Element3::Staged(s) => s.element.gauss_point_count(),
            _ => 0,
        }
    }

    fn gauss_component_count(&self) -> usize {
        match self {
            Element3::Shell3(_) | Element3::ShellT3(_) | Element3::Shell4(_) => 8,
            Element3::Staged(s) => s.element.gauss_component_count(),
            _ => 3,
        }
    }

    fn shell_responses(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> Option<Vec<ShellResponse>> {
        match self {
            Element3::Shell3(s) => Some(s.shell_responses(nodes)),
            Element3::ShellT3(s) => Some(s.shell_responses(nodes)),
            Element3::Shell4(s) => Some(s.shell_responses(nodes)),
            Element3::Staged(s) => s.seen(nodes, |e, v| e.shell_responses(v)),
            _ => None,
        }
    }

    fn assemble_tangent<S: TangentSink<Node3Id>>(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
        sink: &mut S,
    ) -> Result<(), ElementFailure> {
        match self {
            Element3::Shell3(s) => s.assemble_tangent(nodes, sink),
            Element3::ShellT3(s) => s.assemble_tangent(nodes, sink),
            Element3::Shell4(s) => s.assemble_tangent(nodes, sink),
            Element3::StudWall(w) => {
                w.assemble_tangent(nodes, load.map_or(&[], |l| l.wall.as_slice()), sink)
            }
            Element3::Diaphragm(d) => d.assemble_tangent(nodes, sink),
            Element3::JoistFloor(f) => f.assemble_tangent(nodes, sink),
            Element3::FiberWall(w) => w.assemble_tangent(nodes, sink),
            Element3::Staged(s) => {
                return s
                    .active(nodes, |e, v| e.assemble_tangent(v, load, sink))
                    .unwrap_or(Ok(()))
            }
            _ => {
                let [i, j] = Element3::pair(self);
                let (k, r) =
                    Element3::form_tangent_and_resistance(self, nodes.get(i), nodes.get(j), load)?;
                sink.add(
                    &two_node_dofs::<_, SPATIAL_ELEMENT_DOF>(i, j, SPATIAL_NDF),
                    &k,
                    &r,
                );
            }
        }
        Ok(())
    }

    fn assemble_load<S: VectorSink<Node3Id>>(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
        sink: &mut S,
    ) {
        match self {
            Element3::Shell3(s) => {
                return load.map_or((), |load| s.assemble_load(nodes, load, sink))
            }
            Element3::ShellT3(s) => {
                return load.map_or((), |load| s.assemble_load(nodes, load, sink))
            }
            Element3::Shell4(s) => {
                return load.map_or((), |load| s.assemble_load(nodes, load, sink))
            }
            Element3::StudWall(w) => {
                return w.assemble_load(nodes, load.map_or(&[], |l| l.wall.as_slice()), sink)
            }
            Element3::Diaphragm(d) => return d.assemble_load(nodes, load, sink),
            Element3::JoistFloor(f) => return f.assemble_load(nodes, load, sink),
            Element3::FiberWall(_) => return,
            Element3::Staged(s) => {
                return s
                    .active(nodes, |e, v| e.assemble_load(v, load, sink))
                    .unwrap_or(())
            }
            _ => {}
        }
        let [i, j] = Element3::pair(self);
        let v = Element3::form_load_vector(self, nodes.get(i), nodes.get(j), load);
        sink.add(
            &two_node_dofs::<_, SPATIAL_ELEMENT_DOF>(i, j, SPATIAL_NDF),
            &v,
        );
    }

    fn assemble_mass<S: VectorSink<Node3Id>>(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        sink: &mut S,
    ) {
        match self {
            Element3::Shell3(s) => return s.assemble_mass(nodes, sink),
            Element3::ShellT3(s) => return s.assemble_mass(nodes, sink),
            Element3::Shell4(s) => return s.assemble_mass(nodes, sink),
            Element3::StudWall(_) | Element3::Diaphragm(_) | Element3::JoistFloor(_) => return,
            Element3::FiberWall(w) => return w.assemble_mass(nodes, sink),
            Element3::Staged(s) => {
                return s
                    .active(nodes, |e, v| e.assemble_mass(v, sink))
                    .unwrap_or(())
            }
            _ => {}
        }
        let [i, j] = Element3::pair(self);
        let v = Element3::form_mass(self, nodes.get(i), nodes.get(j));
        sink.add(
            &two_node_dofs::<_, SPATIAL_ELEMENT_DOF>(i, j, SPATIAL_NDF),
            &v,
        );
    }

    fn stage_commit(
        &mut self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
    ) -> Result<(), ElementFailure> {
        match self {
            Element3::ForceBeamColumn3(b) => {
                b.stage_commit(nodes.get(b.node_i), nodes.get(b.node_j), load)
            }
            Element3::Staged(s) => s
                .active_mut(nodes, |e, v| e.stage_commit(v, load))
                .unwrap_or(Ok(())),
            _ => Ok(()),
        }
    }

    fn commit(
        &mut self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
    ) {
        match self {
            Element3::Shell3(s) => return s.commit(nodes),
            Element3::ShellT3(s) => return s.commit(nodes),
            Element3::Shell4(s) => return s.commit(nodes),
            Element3::StudWall(w) => {
                return w.commit(nodes, load.map_or(&[], |l| l.wall.as_slice()))
            }
            Element3::Diaphragm(d) => return d.commit(nodes, load),
            Element3::JoistFloor(_) => return,
            Element3::FiberWall(w) => return w.commit(nodes),
            Element3::Staged(s) => {
                return s
                    .active_mut(nodes, |e, v| ElementOps::commit(e, v, load))
                    .unwrap_or(())
            }
            _ => {}
        }
        let [i, j] = Element3::pair(self);
        Element3::commit(self, nodes.get(i), nodes.get(j), load)
    }

    fn assemble_tangent_cases<S: TangentSink<Node3Id>>(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
        cases: &[WallCaseLoad],
        sink: &mut S,
    ) -> Result<(), ElementFailure> {
        match self {
            Element3::StudWall(w) => w.assemble_tangent(nodes, cases, sink),
            Element3::Staged(s) => {
                return s
                    .active(nodes, |e, v| e.assemble_tangent_cases(v, load, cases, sink))
                    .unwrap_or(Ok(()))
            }
            _ => return ElementOps::assemble_tangent(self, nodes, load, sink),
        }
        Ok(())
    }

    fn commit_cases(
        &mut self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
        cases: &[WallCaseLoad],
    ) {
        match self {
            Element3::StudWall(w) => w.commit(nodes, cases),
            Element3::Staged(s) => s
                .active_mut(nodes, |e, v| e.commit_cases(v, load, cases))
                .unwrap_or(()),
            _ => ElementOps::commit(self, nodes, load),
        }
    }

    fn local_force_width(&self) -> usize {
        match self {
            Element3::Shell3(_) | Element3::ShellT3(_) => 18,
            Element3::Shell4(_) => 24,
            Element3::StudWall(w) => w.local_force_width(),
            Element3::Diaphragm(d) => d.local_force_width(),
            Element3::JoistFloor(f) => f.local_force_width(),
            Element3::FiberWall(_) => FiberWall::LOCAL_FORCE_WIDTH,
            Element3::Staged(s) => s.element.local_force_width(),
            _ => SPATIAL_ELEMENT_DOF,
        }
    }

    fn local_force(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> ElementForce {
        match self {
            Element3::Shell3(s) => return s.local_force(nodes),
            Element3::ShellT3(s) => return s.local_force(nodes),
            Element3::Shell4(s) => return s.local_force(nodes),
            Element3::StudWall(w) => return w.local_force(nodes),
            Element3::Diaphragm(d) => return d.local_force(nodes),
            Element3::JoistFloor(f) => return f.local_force(nodes),
            Element3::FiberWall(w) => return w.local_force(nodes),
            Element3::Staged(s) => return s.seen(nodes, |e, v| ElementOps::local_force(e, v)),
            _ => {}
        }
        let [i, j] = Element3::pair(self);
        Element3::local_force(self, nodes.get(i), nodes.get(j)).into()
    }

    fn local_load_force(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
        load: Option<&ElementLoad3>,
    ) -> ElementForce {
        match self {
            Element3::Shell3(s) => {
                return load
                    .map_or(SVector::<f64, 18>::zeros(), |l| s.load_vector(nodes, l))
                    .into()
            }
            Element3::ShellT3(s) => {
                return load
                    .map_or(SVector::<f64, 18>::zeros(), |l| s.load_vector(nodes, l))
                    .into()
            }
            Element3::Shell4(s) => {
                return load
                    .map_or(SVector::<f64, 24>::zeros(), |l| s.load_vector(nodes, l))
                    .into()
            }
            Element3::StudWall(w) => {
                return w.local_load_force(nodes, load.map_or(&[], |l| l.wall.as_slice()))
            }
            Element3::Diaphragm(d) => return d.local_load_force(nodes, load),
            Element3::JoistFloor(f) => return f.local_load_force(nodes, load),
            Element3::FiberWall(_) => {
                return ElementForce::from_vec(vec![0.0; FiberWall::LOCAL_FORCE_WIDTH])
            }
            Element3::Staged(s) => {
                return match s.is_installed() {
                    true => s.seen(nodes, |e, v| e.local_load_force(v, load)),
                    false => ElementForce::from_vec(vec![0.0; s.element.local_force_width()]),
                }
            }
            _ => {}
        }
        let [i, j] = Element3::pair(self);
        Element3::form_local_load_vector(self, nodes.get(i), nodes.get(j), load).into()
    }

    fn probe(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> Option<ElementProbe> {
        match self {
            Element3::Staged(s) => s.active(nodes, ElementOps::probe).flatten(),
            Element3::DispBeamColumn3(_)
            | Element3::ForceBeamColumn3(_)
            | Element3::ZeroLength3(_)
            | Element3::ZeroLengthSection3(_)
            | Element3::Truss3(_) => {
                let [i, j] = Element3::pair(self);
                ElementProbe::of_ratios(Element3::min_tangent_ratio(
                    self,
                    nodes.get(i),
                    nodes.get(j),
                ))
            }
            _ => None,
        }
    }

    fn fiber_responses(
        &self,
        nodes: &NodeView<'_, SPATIAL_NDIM, SPATIAL_NDF, Node3Id>,
    ) -> Option<Vec<Vec<(f64, f64)>>> {
        if let Element3::FiberWall(w) = self {
            return Some(w.fiber_responses(nodes));
        }
        if let Element3::Staged(s) = self {
            return s.seen(nodes, |e, v| ElementOps::fiber_responses(e, v));
        }
        if let Element3::Shell3(_)
        | Element3::ShellT3(_)
        | Element3::Shell4(_)
        | Element3::StudWall(_)
        | Element3::Diaphragm(_)
        | Element3::JoistFloor(_) = self
        {
            return None;
        }
        let [i, j] = Element3::pair(self);
        Element3::fiber_responses(self, nodes.get(i), nodes.get(j))
    }
}

/// `ElementOps::dof_mask` must cover every node DOF slot on which an element
/// produces stiffness or resistance: a slot outside the mask that nothing
/// else uses is not an equation, so the contribution would be silently
/// dropped. This drives every element kind at a generic nonzero state and
/// compares the slots it actually stiffens with its declared mask. Any new
/// element kind needs an entry here.
#[cfg(test)]
mod mask_conformance {
    use std::collections::BTreeSet;

    use slotmap::SlotMap;

    use super::*;
    use crate::model::NodeKey;
    use crate::model::{
        BeamIntegration, ElasticBeamColumn, ElasticBeamColumn3, Fiber, Fiber3, FiberSection,
        FiberSection3, ForceBeamColumn, ForceBeamColumn3, Friction, Friction3, GeomTransf,
        GeomTransf3, Material, Orientation, Truss, Truss3, ZeroLength, ZeroLength3,
        ZeroLengthSection, ZeroLengthSection3,
    };

    /// Records which `(node, slot)` an element's tangent or resistance is
    /// nonzero on, relative to the element's own largest entry.
    struct Touched<NId> {
        slots: BTreeSet<u8>,
        _marker: std::marker::PhantomData<NId>,
    }

    impl<NId: NodeKey> TangentSink<NId> for Touched<NId> {
        fn add<const N: usize>(
            &mut self,
            dofs: &[DofRef<NId>; N],
            k: &SMatrix<f64, N, N>,
            r: &SVector<f64, N>,
        ) {
            let k_scale = (0..N).map(|i| k[(i, i)].abs()).fold(0.0, f64::max);
            let r_scale = r.iter().map(|v| v.abs()).fold(0.0, f64::max);
            for (a, &(_, slot)) in dofs.iter().enumerate() {
                if k[(a, a)].abs() > 1e-10 * k_scale || r[a].abs() > 1e-10 * r_scale {
                    self.slots.insert(slot);
                }
            }
        }

        fn add_dyn(&mut self, dofs: &[DofRef<NId>], k: &[f64], r: &[f64]) {
            let n = dofs.len();
            assert_eq!(k.len(), n * n);
            assert_eq!(r.len(), n);
            let k_scale = (0..n).map(|i| k[i * n + i].abs()).fold(0.0, f64::max);
            let r_scale = r.iter().map(|v| v.abs()).fold(0.0, f64::max);
            for (a, &(_, slot)) in dofs.iter().enumerate() {
                if k[a * n + a].abs() > 1e-10 * k_scale || r[a].abs() > 1e-10 * r_scale {
                    self.slots.insert(slot);
                }
            }
        }
    }

    fn touched<
        const NDIM: usize,
        const NDOF: usize,
        NId: NodeKey,
        E: ElementOps<NDIM, NDOF, NId>,
    >(
        element: &E,
        nodes: &SlotMap<NId, Node<NDIM, NDOF>>,
    ) -> BTreeSet<u8> {
        let mut sink = Touched::<NId> {
            slots: BTreeSet::new(),
            _marker: std::marker::PhantomData,
        };
        element
            .assemble_tangent(&NodeView::new(nodes), None, &mut sink)
            .expect("unloaded elements at rest always determine their state");
        sink.slots
    }

    fn mask_slots<const NDOF: usize>(mask: DofMask) -> BTreeSet<u8> {
        (0..NDOF)
            .filter(|&s| mask.contains(s))
            .map(|s| s as u8)
            .collect()
    }

    /// `exact`: the mask must equal the touched slots (no needless
    /// activation); otherwise it only has to cover them.
    fn check<const NDIM: usize, const NDOF: usize, NId: NodeKey, E: ElementOps<NDIM, NDOF, NId>>(
        name: &str,
        element: &E,
        nodes: &SlotMap<NId, Node<NDIM, NDOF>>,
        exact: bool,
    ) {
        let touched = touched::<NDIM, NDOF, NId, E>(element, nodes);
        let mask = mask_slots::<NDOF>(element.dof_mask(&NodeView::new(nodes)));
        assert!(
            touched.is_subset(&mask),
            "{name}: stiffens slots {touched:?} but declares only {mask:?}"
        );
        if exact {
            assert_eq!(
                touched, mask,
                "{name}: declared mask is wider than what it stiffens"
            );
        }
    }

    /// Two 2D nodes with a generic nonzero state on every DOF, skew to the axes
    /// (so a truss uses both translations).
    fn nodes_2d() -> (SlotMap<NodeId, Node>, NodeId, NodeId) {
        let mut nodes = SlotMap::with_key();
        let a = nodes.insert(Node::new([0.0, 0.0]));
        let mut j = Node::new([300.0, 200.0]);
        j.displacement = [0.4, -0.7, 0.003];
        let b = nodes.insert(j);
        (nodes, a, b)
    }

    fn nodes_3d() -> (SlotMap<Node3Id, Node3>, Node3Id, Node3Id) {
        let mut nodes = SlotMap::with_key();
        let a = nodes.insert(Node3::new([0.0, 0.0, 0.0]));
        let mut j = Node3::new([300.0, 200.0, 150.0]);
        j.displacement = [0.4, -0.7, 0.3, 0.002, -0.003, 0.004];
        let b = nodes.insert(j);
        (nodes, a, b)
    }

    fn steel() -> Material {
        Material::Elastic { e: 200_000.0 }
    }

    /// A skew four-node patch with a generic nonzero displacement, for the continuum elements.
    fn nodes_plane() -> (SlotMap<NodeId, Node>, [NodeId; 4]) {
        let mut nodes = SlotMap::with_key();
        let coords = [[0.0, 0.0], [2.0, 0.2], [2.3, 1.7], [-0.1, 1.4]];
        let ids = coords.map(|c| {
            let mut node = Node::new(c);
            node.displacement = [0.01 * (c[1] + 1.0), -0.02 * (c[0] + 0.5), 0.003];
            nodes.insert(node)
        });
        (nodes, ids)
    }

    #[test]
    fn continuum_elements_declare_exactly_the_translations_they_stiffen() {
        let (nodes, [a, b, c, d]) = nodes_plane();
        let material = || crate::model::PlaneMaterial::plane_stress(30e3, 0.2).unwrap();
        check(
            "Tri3",
            &Element::Tri3(Tri3::new(a, b, c, 0.5, material())),
            &nodes,
            true,
        );
        check(
            "Quad4",
            &Element::Quad4(Quad4::new([a, b, c, d], 0.5, material())),
            &nodes,
            true,
        );
        check(
            "Quad4 enhanced",
            &Element::Quad4(
                Quad4::new([a, b, c, d], 0.5, material())
                    .with_formulation(crate::model::Quad4Formulation::Enhanced),
            ),
            &nodes,
            true,
        );
    }

    #[test]
    fn shell_declares_all_six_slots_it_stiffens() {
        let mut nodes = SlotMap::with_key();
        let coords = [
            [0.0, 0.0, 0.0],
            [2.0, 0.2, 0.3],
            [2.3, 1.7, 0.9],
            [-0.1, 1.4, 0.2],
        ];
        let ids = coords.map(|c| {
            let mut node = Node3::new(c);
            node.displacement = [0.01, -0.02, 0.03, 0.002, -0.003, 0.004];
            nodes.insert(node)
        });
        let section =
            crate::model::ShellSection::elastic_membrane_plate(3e4, 0.25, 0.4, 0.0).unwrap();
        check(
            "Shell4",
            &Element3::Shell4(Shell4::new(ids, section.clone())),
            &nodes,
            true,
        );
        check(
            "Shell3",
            &Element3::Shell3(Shell3::new([ids[0], ids[1], ids[2]], section.clone())),
            &nodes,
            true,
        );
        check(
            "ShellT3",
            &Element3::ShellT3(ShellT3::new([ids[0], ids[1], ids[2]], section)),
            &nodes,
            true,
        );
    }

    #[test]
    fn fiber_wall_declares_all_six_slots_it_stiffens() {
        let mut nodes = SlotMap::with_key();
        let ids = [
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 0.0, 3.0],
            [2.0, 0.0, 3.0],
        ]
        .map(|c| {
            let mut node = Node3::new(c);
            node.displacement = [0.01, -0.02, 0.03, 0.002, -0.003, 0.004];
            nodes.insert(node)
        });
        let section = crate::model::FiberSection::new(vec![
            crate::model::Fiber::new(-0.5, 0.2, Material::Elastic { e: 3e4 }),
            crate::model::Fiber::new(0.5, 0.2, Material::Elastic { e: 3e4 }),
        ]);
        let oop = WallOutOfPlane {
            bending_thickness: 0.2,
            e: 3e4,
            torsion_thickness: 0.2,
            nu: 0.2,
        };
        let mut wall = FiberWall::new(ids, section, 1e4, 1e4, oop).with_p_delta(true);
        let view = NodeView::new(&nodes);
        wall.prepare(&view);
        check("FiberWall", &Element3::FiberWall(wall), &nodes, true);
    }

    #[test]
    fn joist_floor_declares_only_the_vertical_slot() {
        let mut nodes = SlotMap::with_key();
        let mut floor_nodes = Vec::new();
        for (x, y) in [(0.0, 0.0), (0.0, 1.0), (4.0, 0.0), (4.0, 1.0)] {
            let mut node = Node3::new([x, y, 0.0]);
            node.displacement = [
                0.01,
                -0.02,
                0.03 + x * 0.01 + y * 0.02,
                0.002,
                -0.003,
                0.004,
            ];
            floor_nodes.push(FloorNode {
                node: nodes.insert(node),
                coords: [x, y, 0.0],
            });
        }
        let layout = JoistFloorLayout {
            up: 2,
            outline: vec![[0., 0.], [4., 0.], [4., 1.], [0., 1.]],
            level: 0.,
            angle: 0.,
            spacing: 0.4,
            ei: 100.,
            continuity: JoistContinuity::Continuous,
            joists: FloorJoists::Elements,
        };
        let lines = vec![floor_nodes[..2].to_vec(), floor_nodes[2..].to_vec()];
        let floor = JoistFloor::new(layout, lines, vec![]).unwrap();
        check("JoistFloor", &Element3::JoistFloor(floor), &nodes, true);
    }

    #[test]
    fn planar_elements_declare_the_slots_they_stiffen() {
        let (nodes, a, b) = nodes_2d();
        let fibers = || {
            vec![
                Fiber::new(10.0, 100.0, steel()),
                Fiber::new(-10.0, 100.0, steel()),
            ]
        };
        let rot = 30.0_f64.to_radians();
        let oriented =
            || Orientation::new([rot.cos(), rot.sin(), 0.0], [-rot.sin(), rot.cos(), 0.0]).unwrap();

        check(
            "Truss",
            &Element::Truss(Truss::new(a, b, 10.0, steel())),
            &nodes,
            true,
        );
        check(
            "ZeroLength ux only",
            &Element::ZeroLength(ZeroLength::new(a, b).with_material(0, steel())),
            &nodes,
            true,
        );
        check(
            "ZeroLength rz only",
            &Element::ZeroLength(ZeroLength::new(a, b).with_material(2, steel())),
            &nodes,
            true,
        );
        check(
            "ZeroLength oriented",
            &Element::ZeroLength(
                ZeroLength::new(a, b)
                    .with_material(0, steel())
                    .with_material(1, steel())
                    .with_orientation(oriented())
                    .unwrap(),
            ),
            &nodes,
            true,
        );
        check(
            "ZeroLength friction",
            &Element::ZeroLength(
                ZeroLength::new(a, b)
                    .with_material(0, steel())
                    .with_friction(Friction::new(0, 1, 0.3, 500.0, 0.01)),
            ),
            &nodes,
            true,
        );
        check(
            "ZeroLengthSection",
            &Element::ZeroLengthSection(ZeroLengthSection::new(a, b, FiberSection::new(fibers()))),
            &nodes,
            true,
        );
        check(
            "ZeroLengthSection + shear spring",
            &Element::ZeroLengthSection(
                ZeroLengthSection::new(a, b, FiberSection::new(fibers())).with_material(1, steel()),
            ),
            &nodes,
            true,
        );
        check(
            "ElasticBeamColumn",
            &Element::ElasticBeamColumn(ElasticBeamColumn::new(
                a,
                b,
                200_000.0,
                1e4,
                1e8,
                GeomTransf::PDelta,
            )),
            &nodes,
            true,
        );
        check(
            "DispBeamColumn",
            &Element::DispBeamColumn(DispBeamColumn::new(
                a,
                b,
                fibers(),
                BeamIntegration::Lobatto { points: 3 },
            )),
            &nodes,
            true,
        );
        check(
            "ForceBeamColumn",
            &Element::ForceBeamColumn(ForceBeamColumn::new(
                a,
                b,
                fibers(),
                BeamIntegration::Lobatto { points: 3 },
            )),
            &nodes,
            true,
        );
    }

    #[test]
    fn spatial_elements_declare_the_slots_they_stiffen() {
        let (nodes, a, b) = nodes_3d();
        let fibers = || {
            vec![
                Fiber3::new(10.0, 10.0, 50.0, steel()),
                Fiber3::new(10.0, -10.0, 50.0, steel()),
                Fiber3::new(-10.0, 10.0, 50.0, steel()),
                Fiber3::new(-10.0, -10.0, 50.0, steel()),
            ]
        };
        let tilt = Orientation::new([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).unwrap();

        check(
            "Truss3",
            &Element3::Truss3(Truss3::new(a, b, 10.0, steel())),
            &nodes,
            true,
        );
        check(
            "ZeroLength3 translations",
            &Element3::ZeroLength3(
                ZeroLength3::new(a, b)
                    .with_material(0, steel())
                    .with_material(1, steel())
                    .with_material(2, steel()),
            ),
            &nodes,
            true,
        );
        check(
            "ZeroLength3 torsion only",
            &Element3::ZeroLength3(ZeroLength3::new(a, b).with_material(3, steel())),
            &nodes,
            true,
        );
        check(
            "ZeroLength3 oriented",
            &Element3::ZeroLength3(
                ZeroLength3::new(a, b)
                    .with_material(0, steel())
                    .with_orientation(tilt),
            ),
            &nodes,
            false,
        );
        check(
            "ZeroLength3 friction",
            &Element3::ZeroLength3(
                ZeroLength3::new(a, b)
                    .with_material(0, steel())
                    .with_friction(Friction3::new(0, [1, 2], 0.3, 500.0, 0.01)),
            ),
            &nodes,
            true,
        );
        check(
            "ZeroLengthSection3",
            &Element3::ZeroLengthSection3(ZeroLengthSection3::new(
                a,
                b,
                FiberSection3::new(fibers()),
            )),
            &nodes,
            true,
        );
        check(
            "ZeroLengthSection3 + torsion spring",
            &Element3::ZeroLengthSection3(
                ZeroLengthSection3::new(a, b, FiberSection3::new(fibers()))
                    .with_material(3, steel()),
            ),
            &nodes,
            true,
        );
        check(
            "ElasticBeamColumn3",
            &Element3::ElasticBeamColumn3(ElasticBeamColumn3::new(
                a,
                b,
                200_000.0,
                80_000.0,
                1e4,
                1e7,
                5e7,
                1e8,
                GeomTransf3::Linear3 {
                    vec_xz: [0.0, 0.0, 1.0],
                },
            )),
            &nodes,
            true,
        );
        check(
            "DispBeamColumn3",
            &Element3::DispBeamColumn3(DispBeamColumn3::new(
                a,
                b,
                80_000.0,
                1e7,
                [0.0, 0.0, 1.0],
                fibers(),
                BeamIntegration::Lobatto { points: 3 },
            )),
            &nodes,
            true,
        );
        check(
            "ForceBeamColumn3",
            &Element3::ForceBeamColumn3(ForceBeamColumn3::new(
                a,
                b,
                80_000.0,
                1e7,
                [0.0, 0.0, 1.0],
                fibers(),
                BeamIntegration::Lobatto { points: 3 },
            )),
            &nodes,
            true,
        );
    }
}
