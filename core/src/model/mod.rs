mod constraint;
pub mod continuum;
mod dof_table;
mod domain;
mod elements;
mod error;
mod fiber_kernels;
mod fiber_section;
mod floor_transfer;
mod integration;
mod load_pattern;
mod materials;
mod node;
mod transform;

pub(crate) use domain::multiply_sparse;
pub use domain::{Domain, Domain3};
pub use elements::{
    joist_lines, two_node_dofs, ChordDistribution, Diaphragm, DiaphragmBayResponse,
    DiaphragmLayout, DiaphragmResponse, DispBeamColumn, DispBeamColumn3, DofMask, DofRef,
    ElasticBeamColumn, ElasticBeamColumn3, Element, Element3, Element3Id, ElementForce, ElementId,
    ElementOps, EmbeddedBar, EmbeddedBarHost, FiberWall, FloorJoists, FloorNode, FloorZone,
    ForceBeamColumn, ForceBeamColumn3, Friction, Friction3, GaussResponse, JointOffsets,
    JoistChainFraming, JoistContinuity, JoistFloor, JoistFloorError, JoistFloorLayout,
    JoistFloorResponse, JoistLine, JoistPieceFraming, JoistResponse, JoistSegment, JoistStation,
    NodeList, NodeView, Orientation, OrientationError, Quad4, Quad4Formulation, ShearDeformation,
    Shell3, Shell4, ShellResponse, ShellT3, ShellT3Integration, SpatialElementMatrix,
    SpatialElementVector, Staged3, StudWall, StudWallError, StudWallLayout, StudWallResponse,
    TangentSink, Tri3, Truss, Truss3, VectorSink, WallAxialResponse, WallBaseResponse, WallBearing,
    WallChord, WallChordResponse, WallFloorBay, WallHeaderResponse, WallHoldDownResponse, WallLoad,
    WallMemberResponse, WallOpening, WallOutOfPlane, WallPierResponse, WallShearLaw, WallSheathing,
    WallStation, WallStud, ZeroLength, ZeroLength3, ZeroLengthSection, ZeroLengthSection3,
    MAX_ELEMENT_NODES, STAGED_SCALE,
};
pub use error::{ElementError, ElementFailure, ModelError};
pub use fiber_section::{Fiber, Fiber3, FiberSection, FiberSection3};
pub use floor_transfer::{
    flexible_diaphragm_loads, lump_line_reaction, transfer_floor, FloorBounds, FloorContinuity,
    FloorError, FloorLoad, FloorReactions, FloorSupport, ReactionLine, ReactionPoint,
    SupportReaction,
};
pub use integration::BeamIntegration;
pub use load_pattern::{
    ElementLoad, ElementLoad3, ElementLoadComponents, LoadPatternId, LoadSeries, WallCaseLoad,
};
pub use materials::{
    expand_points, AnchorageBearing, CsfmConcreteFields, CsfmConcreteLaw, CsfmRebarFields,
    CsfmRebarRouting, HystereticSmFields, HystereticSmParams, LimitKind, LimitStateConfig,
    Material, MaterialError, Pinching4DmgCyc, Pinching4State, PlaneMaterial, PlaneMaterialError,
    PlaneMatrix, PlaneVector, ShellMatrix, ShellModifiers, ShellSection, ShellSectionError,
    ShellVector, SmEnvelope, SmLoad,
};
pub use node::{
    Axis3, Node, Node2, Node3, Node3Id, NodeId, SpatialDof, PLANAR_NDIM, SPATIAL_ELEMENT_DOF,
    SPATIAL_NDF, SPATIAL_NDIM,
};
pub use transform::{GeomTransf, GeomTransf3};

/// Degrees of freedom per node: 2D translation (x, y) plus in-plane
/// rotation (z). The third DOF carries `ElasticBeamColumn`'s
/// bending. A node's DOF becomes an equation only if something uses it
/// (an element stiffens it, a constraint ties to it, it carries a mass, or
/// it is fixed), so a node connected only to trusses has no rotation
/// unknown and needs none fixed by hand (see `Domain::is_active`).
pub const NDF: usize = 3;

/// `2 * NDF` — the size of a 2-node element's local/global stiffness and
/// force vectors. A named constant instead of a `const` expression because
/// stable Rust's const generics can't yet compute `2 * NDF` inline at each
/// `SMatrix`/`SVector` use site.
pub const ELEMENT_DOF: usize = 2 * NDF;

/// The global tangent stiffness matrix's representation: sparse, not a
/// dense `nalgebra::DMatrix`. `faer` over `nalgebra-sparse`: a built-in sparse LU with
/// COLAMD/AMD fill-reducing ordering (so no separate `DOF_Numberer`
/// abstraction is needed), pure Rust (no C
/// dependency to fight through `wasm32-unknown-unknown`), and confirmed to
/// build and solve correctly under wasm32 + Node with a minimal feature set
/// (`std` + `sparse-linalg`, dropping `rand`/`rayon`/`npy`, which otherwise
/// pull in a `getrandom` wasm build failure).
pub(crate) type SparseMatrix = faer::sparse::SparseColMat<usize, f64>;

/// A node-id key type. `slotmap::Key` plus the thread-safety every key has anyway (they are plain data),
/// stated so the threaded assembly (`parallel` feature) can share a `Domain` generic over its node id.
pub trait NodeKey: slotmap::Key + Send + Sync {}
impl<T: slotmap::Key + Send + Sync> NodeKey for T {}
