//! Bulk per-(entity-kind) tables of the wire format (`docs/input-format.md`), one
//! set for both profiles (`header.ndm` 2 or 3). Dimension-agnostic entities
//! (nodes, trusses, zero-lengths, fibers, constraints, loads) have one table;
//! formulations that differ between 2D and 3D (beam-columns) have one table
//! each, suffixed `2d`/`3d`, and the table of the other profile must be empty
//! (`DecodeError::TableNotInProfile`).
//!
//! Node/element/pattern references inside these tables are already
//! resolved to dense 0-based row indices by the (not-yet-written)
//! `pysees` compiler — the "duplicate/missing tags and every reference
//! between entities" validation the compiler is responsible for
//! happens upstream of decode, so decode only ever sees plain array
//! indices, never sparse OpenSees-style tags.
//!
//! Each field is a plain `Vec`, not yet the transferable `Float64Array`/
//! `Uint8Array` values the wire format ultimately specifies for
//! `postMessage`: `boundary.rs`'s `serde-wasm-bindgen` decoding today
//! accepts an ordinary JS array for each of these (or a typed array,
//! copied element-by-element) rather than transferring one. Once real
//! transferable-array support lands, each `Vec<f64>`/`Vec<u32>` here is
//! exactly the shape a `Float64Array`/`Uint32Array` copies into. Every table
//! of [`super::CarapaceInputV1`] may be omitted, which is the same as empty.
//!
//! `#[serde(rename_all = "camelCase")]` throughout so the JS/TS shape
//! matches the PySees naming (`nodeI`, not `node_i`).

use super::walls::{
    FloorContinuitySpec, WallChordSpec, WallLayoutSpec, WallLoadSpec, WallShearLawSpec,
};
use serde::{Deserialize, Serialize};

/// Node table: `coords` stride `ndm` (x, y[, z]); `fixed` one bitmask byte per
/// node (bit `k` = DOF `k`: ux, uy, rz in 2D; ux, uy, uz, rx, ry, rz in 3D);
/// mass is sparse, addressed via a parallel node-index array since most nodes
/// carry none.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct NodeTable {
    pub coords: Vec<f64>,
    pub fixed: Vec<u8>,
    pub mass_node_index: Vec<u32>,
    /// Stride `ndf` (3 in 2D, 6 in 3D), parallel to `mass_node_index`.
    pub mass: Vec<f64>,
}

impl NodeTable {
    pub fn node_count(&self, ndm: usize) -> usize {
        self.coords.len() / ndm
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum TransformSpec {
    Linear,
    PDelta,
    Corotational,
}

/// `GeomTransf3`'s wire mirror. No `Corotational3` — spatial corotational
/// geometry doesn't exist in `core` yet (`GeomTransf3`'s own doc comment).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum TransformSpec3 {
    Linear3 { vec_xz: [f64; 3] },
    PDelta3 { vec_xz: [f64; 3] },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum IntegrationSpec {
    Legendre { points: u32 },
    Lobatto { points: u32 },
}

/// Same fields in 2D and 3D.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct TrussTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    pub area: Vec<f64>,
    /// Index into the material arena.
    pub material: Vec<u32>,
    pub density: Vec<f64>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ElasticBeamColumn2dTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    pub e: Vec<f64>,
    pub a: Vec<f64>,
    pub iz: Vec<f64>,
    pub transform: Vec<TransformSpec>,
    pub density: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub releases: Vec<ReleaseRow>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub joint_offsets: Vec<JointOffsetRow>,
    /// Timoshenko shear deformation per row (OpenSees `ElasticTimoshenkoBeam`). Sparse: rows without one are Euler-Bernoulli.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub shear: Vec<ShearRow>,
}

/// A beam-column's rigid end offsets (OpenSees `geomTransf ... -jntOffset dI dJ`): global vectors from node i and node
/// j to the ends of the member's deformable part, `ndm` components each. Sparse: rows without an entry have none.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JointOffsetRow {
    pub row: u32,
    pub i: Vec<f64>,
    pub j: Vec<f64>,
}

/// Timoshenko shear deformation on an elastic beam-column row, as OpenSees' `ElasticTimoshenkoBeam2d` / `3d`: the
/// shear areas `avy` (along local y) and, in 3D, `avz` (along local z); the shear modulus `g` in 2D (the 3D table has
/// its own `g` column); `geomNonlinear` adds OpenSees' shear-flexible geometric stiffness (its `-geomNonlinear`). The
/// element then ignores whether its transformation is `PDelta` or `Corotational`, as OpenSees' does.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ShearRow {
    pub row: u32,
    pub avy: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub avz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub g: Option<f64>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub geom_nonlinear: bool,
}

/// An elastic beam-column's end moment releases, as OpenSees release codes (`0` none, `1` end i, `2` end j, `3` both):
/// `z` is the moment about local z (2D `-release`, 3D `-releasez`), `y` about local y (3D `-releasey`, absent in 2D).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ReleaseRow {
    pub row: u32,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub z: u8,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub y: u8,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ElasticBeamColumn3dTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    pub e: Vec<f64>,
    pub g: Vec<f64>,
    pub a: Vec<f64>,
    /// Torsional constant.
    pub j: Vec<f64>,
    pub iy: Vec<f64>,
    pub iz: Vec<f64>,
    pub transform: Vec<TransformSpec3>,
    pub density: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub releases: Vec<ReleaseRow>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub joint_offsets: Vec<JointOffsetRow>,
    /// Timoshenko shear deformation per row (OpenSees `ElasticTimoshenkoBeam`). Sparse: rows without one are Euler-Bernoulli.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub shear: Vec<ShearRow>,
}

/// Shared shape for 2D `DispBeamColumn` and `ForceBeamColumn` — both are one
/// prismatic fiber section (see [`FiberTable`]) replicated across
/// integration points by `core`'s own element constructors.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FiberBeamColumn2dTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    /// Index into `FiberTable::section_offsets`.
    pub fiber_section: Vec<u32>,
    pub integration: Vec<IntegrationSpec>,
    pub corotational: Vec<bool>,
    pub density: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    /// Rigid end offsets (2D: not with `corotational`).
    pub joint_offsets: Vec<JointOffsetRow>,
}

/// Shared shape for `DispBeamColumn3` and `ForceBeamColumn3` — both are one
/// prismatic biaxial fiber section (see [`FiberTable`]) replicated across
/// integration points by `core`'s own element constructors. Unlike
/// [`FiberBeamColumn2dTable`], there is no `corotational` field: neither
/// spatial fiber element supports it yet, and no separate `transform` field —
/// `g`/`j`/`vec_xz` are passed directly to the constructor, since these
/// elements only ever use `Linear`-type geometry.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FiberBeamColumn3dTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    pub g: Vec<f64>,
    /// Torsional constant — fiber sections don't carry torsion (see
    /// [`FiberTable`]'s doc comment), so it's supplied here as a decoupled
    /// elastic `G*J` term, same as `core::DispBeamColumn3`/`ForceBeamColumn3`.
    pub j: Vec<f64>,
    /// A vector not parallel to the member axis, fixing the local y/z
    /// orientation — see `core::GeomTransf3::Linear3`'s doc comment.
    pub vec_xz: Vec<[f64; 3]>,
    /// Index into `FiberTable::section_offsets`.
    pub fiber_section: Vec<u32>,
    pub integration: Vec<IntegrationSpec>,
    pub density: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    /// Rigid end offsets (2D: not with `corotational`).
    pub joint_offsets: Vec<JointOffsetRow>,
}

/// One sparse `friction` row of [`ZeroLengthTable`]: the row's one `Friction`
/// (2D) / `Friction3` (3D) — see their doc comments for the field meanings.
/// `normal_dof` must already have a `materials` entry on the same row, and the
/// shear DOFs must not (checked by `core` via `debug_assert`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FrictionRow {
    pub row: u32,
    pub normal_dof: u8,
    /// One shear DOF in 2D, two in 3D (coupled to the same normal force).
    pub shear_dofs: Vec<u8>,
    pub mu: f64,
    pub k0: f64,
    pub b: f64,
}

/// One sparse `orient` row — OpenSees' `-orient x1 x2 x3 [yp1 yp2 yp3]`: local
/// x is `x`; in 3D local z is `x × yp` and local y completes the frame; in 2D
/// `yp` is absent, `x[2]` must be 0 and local y is local x turned 90 degrees
/// counter-clockwise. Every DOF of the row is evaluated along those axes.
/// Rows without an entry use the global axes; at most one entry per row.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct OrientRow {
    pub row: u32,
    pub x: [f64; 3],
    /// Required in 3D, must be absent in 2D.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub yp: Option<[f64; 3]>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ZeroLengthTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    /// Sparse `(zero_length row index, dof, material arena index)` — most
    /// DOFs on a given `ZeroLength` carry no material at all.
    pub materials: Vec<(u32, u8, u32)>,
    /// At most one entry per row (`core::ZeroLength` allows only one friction).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub friction: Vec<FrictionRow>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub orient: Vec<OrientRow>,
}

/// A `ZeroLength` driven by a coupled `FiberSection` (axial + moment
/// response, `[ux, rz]` in 2D; axial + biaxial moment, `[ux, ry, rz]` in 3D)
/// instead of `ZeroLength`'s independent per-DOF materials — see
/// `core::ZeroLengthSection`'s doc comment.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ZeroLengthSectionTable {
    pub node_i: Vec<u32>,
    pub node_j: Vec<u32>,
    /// Index into `FiberTable::section_offsets`.
    pub fiber_section: Vec<u32>,
    /// Sparse `(zero_length_section row index, dof, material arena index)` —
    /// an independent spring for a DOF the section has no resultant for: `uy`
    /// in 2D; `uy`/`uz` (shear) or `rx` (torsion) in 3D.
    pub materials: Vec<(u32, u8, u32)>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub orient: Vec<OrientRow>,
}

/// Fibers for every `DispBeamColumn`/`ForceBeamColumn` section, flattened
/// and offset-indexed: section `k` occupies
/// `section_offsets[k]..section_offsets[k + 1]` in `y`/`z`/`area`/`material`.
/// `section_offsets` therefore has `num_sections + 1` entries. `z` is empty in
/// a 2D model and parallel to `y` in a 3D model (biaxial bending) — torsion is
/// deliberately excluded from the fiber loop in `core` (`FiberSection3`'s doc
/// comment) and supplied instead as each owning table's own `g`/`j` fields.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FiberTable {
    pub section_offsets: Vec<u32>,
    pub y: Vec<f64>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub z: Vec<f64>,
    pub area: Vec<f64>,
    /// Index into the material arena, parallel to `y`/`area`.
    pub material: Vec<u32>,
}

impl FiberTable {
    pub fn section_count(&self) -> usize {
        self.section_offsets.len().saturating_sub(1)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum TimeSeriesSpec {
    Constant,
    Linear {
        slope: f64,
    },
    Path {
        times: Vec<f64>,
        factors: Vec<f64>,
    },
    /// Zero before the first sample; zero after the last unless use_last is true.
    BoundedPath {
        times: Vec<f64>,
        factors: Vec<f64>,
        use_last: bool,
    },
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct LoadPatternTable {
    pub series: Vec<TimeSeriesSpec>,
    pub scale_factor: Vec<f64>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct NodalLoadTable {
    /// Index into `LoadPatternTable`.
    pub pattern: Vec<u32>,
    /// Index into `NodeTable`.
    pub node: Vec<u32>,
    pub dof: Vec<u8>,
    pub value: Vec<f64>,
    /// Index into `SequenceSpec::stages`: this load is only registered on
    /// the `Domain` when that stage starts, not at decode time. This
    /// matters whenever an earlier stage's `LoadControl` shares one
    /// pseudo-time with every unfrozen pattern (core/src/analysis/
    /// integrator.rs) — a pattern's reference load must not exist yet if
    /// an earlier stage isn't meant to ramp it too (the same reason
    /// core/tests/elements/force_beam.rs's native two-phase test adds its
    /// lateral pattern's load only between phases, not upfront).
    pub stage: Vec<u32>,
}

/// A plane (2D continuum) material, referenced by `triangles`/`quads` rows
/// through the `planeMaterials` arena. Strain is `[eps_x, eps_y, gamma_xy]`
/// with engineering shear.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum PlaneMaterialSpec {
    /// Isotropic linear elastic.
    Isotropic {
        e: f64,
        nu: f64,
        state: PlaneStateSpec,
    },
    /// Orthotropic plane stress; `angle` is the counter-clockwise angle in
    /// radians from global x to material axis 1.
    Orthotropic {
        ex: f64,
        ey: f64,
        nu_xy: f64,
        g_xy: f64,
        angle: f64,
    },
    /// A symmetric positive-definite `D`, packed upper triangle row by row:
    /// `[d11, d12, d13, d22, d23, d33]`.
    ElasticMatrix { d: [f64; 6] },
    /// The CSFM rotating principal-strain concrete (units N, mm, MPa; `nu = 0`). `fck` must
    /// satisfy `0 < fck <= 65` (EN 1992-1-1 Table 3.1 strength constants above 50); `ecm` overrides the derived `Ecm`; `tensile_regularization` is
    /// the numerical regularization factor `gamma` (`0 < gamma < 1`), not a material property.
    CsfmConcrete {
        fck: f64,
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        ecm: Option<f64>,
        law: CsfmConcreteLawSpec,
        softening: bool,
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        tensile_regularization: Option<f64>,
    },
}

/// Compression envelope of a `csfmConcrete` plane material.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum CsfmConcreteLawSpec {
    ParabolaRectangle,
    ElasticIdeallyPlastic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum PlaneStateSpec {
    PlaneStress,
    PlaneStrain,
}

/// One embedded rebar (2D models only): a polyline `[x0, y0, x1, y1, ...]` (mm) discretized
/// against the `triangles`/`quads` it runs through, one `embeddedBar` element per piece. `area`
/// is the bar's cross-section (mm^2) and `material` indexes `materials` (a `csfmRebar` for CSFM).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct EmbeddedBarSpec {
    pub polyline: Vec<f64>,
    pub area: f64,
    pub material: u32,
    /// The continuum elements the bar may embed in; omitted is `"all"`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub hosts: Option<EmbeddedBarHostsSpec>,
    /// Bond-slip model (ULS): the bar slips against the concrete through bond springs at its discretization
    /// points. Omitted: perfect bond (the bar strain is the host displacement field projected on it).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub bond: Option<BondSpecWire>,
    /// The first point of the polyline is anchored beyond the mesh: the bar is held along its tangent there (its force goes to
    /// that restraint, not into the concrete) and follows the concrete normal to it. No bond or anchorage spring acts at that end.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub anchored_start: Option<bool>,
    /// The last point of the polyline is anchored beyond the mesh, as `anchoredStart`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub anchored_end: Option<bool>,
    /// A force on the first end of the bar (a rod node: needs a `bond` spec or an anchored other end), pulling it outward along the bar.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub start_load: Option<BarEndLoadSpec>,
    /// A force on the last end of the bar, as `startLoad`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub end_load: Option<BarEndLoadSpec>,
}

/// A force applied to a bar end through a load pattern: `force` (N) is the tension it puts in the bar (outward along the bar's tangent).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct BarEndLoadSpec {
    /// Index into `LoadPatternTable`.
    pub pattern: u32,
    /// Index into `SequenceSpec::stages`, as `NodalLoadTable::stage`; omitted is the first stage.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub stage: Option<u32>,
    pub force: f64,
}

/// `embeddedBars[i].bond` (N, mm, MPa). See `core::model::continuum::bond`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct BondSpecWire {
    /// Total bar perimeter `n pi D` (mm).
    pub perimeter: f64,
    /// Design bond strength `fbd` (MPa).
    pub fbd: f64,
    /// Elastic bond stiffness `kG Ec / D` (MPa per mm of slip).
    pub gb: f64,
    /// Plastic slope as a fraction of `gb`; omitted is the book's `1e-5`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub rf: Option<f64>,
    /// Stop slip `alpha delta_u_max` (mm) of the bond and anchorage springs.
    pub slip_limit: f64,
    /// Turn angle (degrees) above which a vertex is slip-locked; omitted is 15.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub lock_angle: Option<f64>,
    /// Anchorage spring at the first point of the polyline (omitted: a straight end).
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub start: Option<AnchorageSpringWire>,
    /// Anchorage spring at the last point.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub end: Option<AnchorageSpringWire>,
}

/// An anchorage end spring: yield force `fau` (N), elastic stiffness `ka` (N/mm), hardening `ksn * ka`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct AnchorageSpringWire {
    pub fau: f64,
    pub ka: f64,
    /// Omitted is the book's `1e-2`.
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub ksn: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(untagged)]
pub enum EmbeddedBarHostsSpec {
    All(AllHosts),
    List(Vec<HostElementSpec>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum AllHosts {
    All,
}

/// A host element: `kind` is `tri3` or `quad4`, `index` its row in that kind's table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct HostElementSpec {
    pub kind: ElementKind,
    pub index: u32,
}

/// 3-node constant-strain triangles (2D models only). `nodeIds` has stride 3
/// (counter-clockwise); `material` indexes `planeMaterials`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct TriangleTable {
    pub node_ids: Vec<u32>,
    pub thickness: Vec<f64>,
    pub material: Vec<u32>,
    pub density: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum Quad4FormulationSpec {
    Full,
    /// Wilson-Taylor incompatible modes; linear materials only.
    Enhanced,
}

/// 4-node bilinear quadrilaterals (2D models only). `nodeIds` has stride 4
/// (counter-clockwise); `material` indexes `planeMaterials`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct QuadTable {
    pub node_ids: Vec<u32>,
    pub thickness: Vec<f64>,
    pub material: Vec<u32>,
    pub density: Vec<f64>,
    pub formulation: Vec<Quad4FormulationSpec>,
}

/// ETABS-style stiffness modifiers on a shell section; each omitted factor is `1`. `f11 f22 f12` scale the
/// membrane terms, `m11 m22 m12` the bending terms and `v13 v23` the transverse shear (no effect on `shell3s`, which has none).
/// Every factor must be finite and positive.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", default)]
pub struct ShellModifiersSpec {
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub f11: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub f22: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub f12: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub m11: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub m22: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub m12: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub v13: Option<f64>,
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub v23: Option<f64>,
}

/// A shell section, referenced by `shell3s`, `shellT3s` and `shell4s` rows through the `shellSections` arena. Generalized
/// strain and resultants follow OpenSees' `ElasticMembranePlateSection` ordering.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum ShellSectionSpec {
    /// Isotropic elastic membrane + plate bending + transverse shear: modulus, Poisson ratio,
    /// thickness and mass density (per unit volume), with optional stiffness modifiers.
    ElasticMembranePlate {
        e: f64,
        nu: f64,
        h: f64,
        rho: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        modifiers: Option<ShellModifiersSpec>,
        /// Mass density for the mass matrix when it differs from `rho`, which then sets only the self-weight
        /// load (0 leaves the shell's mass out, e.g. when a mass source puts it on the nodes instead).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        mass_rho: Option<f64>,
    },
}

/// 3-node DKT/Allman shells (3D models only). `nodeIds` has stride 3 (the node order sets the local normal by the
/// right-hand rule); `section` indexes `shellSections`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct Shell3Table {
    pub node_ids: Vec<u32>,
    pub section: Vec<u32>,
}

/// 3-node shear-deformable shells (OpenSees `ASDShellT3`: ANDeS membrane, MITC3 bending and transverse shear; 3D
/// models only). `nodeIds` has stride 3 (the node order sets the local normal by the right-hand rule); `section`
/// indexes `shellSections`. `integration` (optional; empty, or one entry per row) picks the rule: `full` (the
/// default, and the one to use) or `reduced` (OpenSees `-reducedIntegration`, for compatibility only). `localX`
/// (optional; empty, or one entry per row) is a user local x axis per row
/// (OpenSees `-local`), projected onto the element's plane: it sets the axes of the recorded strains and resultants
/// and of the section's stiffness modifiers.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ShellT3Table {
    pub node_ids: Vec<u32>,
    pub section: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub integration: Vec<ShellT3IntegrationSpec>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub local_x: Vec<[f64; 3]>,
}

/// Integration rule of a `shellT3s` row.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum ShellT3IntegrationSpec {
    /// Three points (OpenSees' default).
    Full,
    /// One point with drilling stabilization (OpenSees `-reducedIntegration`).
    Reduced,
}

/// 4-node MITC4 shells (3D models only). `nodeIds` has stride 4 (the node order fixes the
/// local normal by the right-hand rule); `section` indexes `shellSections`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct Shell4Table {
    pub node_ids: Vec<u32>,
    pub section: Vec<u32>,
}

/// Perform-3D style shear-wall panels (`core::FiberWall`, 3D models only). `nodeIds` has stride 4 in Perform's order: `I`,
/// `J` along the bottom edge, `K` above `I`, `L` above `J` (a rectangle). `fiberSection` indexes `fibers` (`y` across the
/// panel from its centre toward `J`, `z` zero). `shearStiffness` is G times the shear thickness, `transverseStiffness` the
/// horizontal modulus times the transverse thickness; `outOfPlane` is `[bending thickness, modulus, torsion thickness,
/// Poisson ratio]`. `pDelta` (optional, default false) adds the panel's leaning-column geometric stiffness.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FiberWallTable {
    pub node_ids: Vec<u32>,
    pub fiber_section: Vec<u32>,
    pub shear_stiffness: Vec<f64>,
    pub transverse_stiffness: Vec<f64>,
    pub out_of_plane: Vec<[f64; 4]>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub p_delta: Vec<bool>,
}

/// Elements left out of the model until an `installStaged` stage (3D only): each row names one element by kind and row.
/// Until then a staged element stiffens, loads and weighs nothing; installed, it is stress-free at the state it joins
/// (Perform-3D's `*BUILD`, a construction sequence).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct StagedElementTable {
    pub element_kind: Vec<ElementKind>,
    pub element_index: Vec<u32>,
}

/// One macro wall row. `corners` and stations index `nodes`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct StudWallSpec {
    pub corners: [u32; 4],
    pub stations: Vec<WallStationSpec>,
    pub layout: WallLayoutSpec,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct WallStationSpec {
    pub chord: WallChordSpec,
    pub x: f64,
    pub node: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct DiaphragmSpec {
    pub nodes: Vec<u32>,
    pub layout: DiaphragmLayoutSpec,
}

/// A one-way joist floor (`core::JoistFloor`, 3D): a plan outline framed by joists at `angle` (degrees from the first plan
/// axis) and `spacing`, bearing on `supports` (each a list of node rows in order along a straight line at `level`) and, with
/// `joists: elements`, carrying the `standing` nodes (each on a joist line). `up` is the vertical axis (0, 1, 2); the plan
/// axes are the next two, cyclically. Loads: `floorPressure` element loads (force per area, downward positive).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistFloorSpec {
    pub up: u8,
    pub outline: Vec<[f64; 2]>,
    pub level: f64,
    pub angle: f64,
    pub spacing: f64,
    /// Joist EI per joist; required for `elements`, optional (deflections only) for `static`.
    pub ei: f64,
    pub continuity: FloorContinuitySpec,
    pub joists: FloorJoistsSpec,
    pub supports: Vec<Vec<u32>>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub standing: Vec<u32>,
}

/// A joist line of a floor (`joist_lines`): its offset `t` across the joists and its pieces' end points in plan.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistLineSpec {
    pub t: f64,
    pub pieces: Vec<[[f64; 2]; 2]>,
}

/// `JoistFloorSpec::joist_lines`' result as one object (for wasm).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistLinesSpec {
    pub lines: Vec<JoistLineSpec>,
}

/// A joist floor to check before a run (`JoistFloorSpec::check`): the row, with `supports` and `standing` indexing `coords`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistFloorCheck {
    pub floor: JoistFloorSpec,
    pub coords: Vec<[f64; 3]>,
}

impl JoistFloorCheck {
    /// Builds the element as decoding would, with `coords` for the node rows: `Err` with the reason a decode would give.
    pub fn check(&self) -> Result<(), String> {
        let f = &self.floor;
        carapace_core::model::JoistFloor::check(f.layout(), &self.coords, &f.supports, &f.standing)
            .map_err(|e| e.0)
    }
    /// Each support line's share of the floor's load on rigid supports, per unit pressure (`JoistFloor::takedown`): the downward force
    /// at each node of each `supports` line.
    pub fn takedown(&self) -> Result<Vec<Vec<f64>>, String> {
        let f = &self.floor;
        carapace_core::model::JoistFloor::takedown(f.layout(), &self.coords, &f.supports)
            .map_err(|e| e.0)
    }
    /// The joists as the element frames them (`JoistFloor::framing_of`), for writing them out as beams.
    pub fn framing(&self) -> Result<JoistFraming, String> {
        let f = &self.floor;
        let pieces = carapace_core::model::JoistFloor::framing_of(
            f.layout(),
            &self.coords,
            &f.supports,
            &f.standing,
        )
        .map_err(|e| e.0)?;
        Ok(JoistFraming {
            pieces: pieces
                .into_iter()
                .map(|p| JoistPieceFramingSpec {
                    t: p.t,
                    s0: p.s0,
                    s1: p.s1,
                    chains: p
                        .chains
                        .into_iter()
                        .map(|c| JoistChainFramingSpec {
                            s: c.s,
                            xy: c.xy,
                            bears: c
                                .bears
                                .into_iter()
                                .map(|b| b.into_iter().map(|i| i as u32).collect())
                                .collect(),
                            standing: c
                                .standing
                                .into_iter()
                                .map(|i| i.map(|i| i as u32))
                                .collect(),
                            q: c.q,
                        })
                        .collect(),
                })
                .collect(),
        })
    }
}

/// [`JoistFloorCheck::framing`] for the wasm boundary: the joist pieces in the order the element reports them.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistFraming {
    pub pieces: Vec<JoistPieceFramingSpec>,
}

/// A joist piece: its line `t`, extent `[s0, s1]` along the joists and its chains (split at hinges, each sharing its end station with
/// the next).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistPieceFramingSpec {
    pub t: f64,
    pub s0: f64,
    pub s1: f64,
    pub chains: Vec<JoistChainFramingSpec>,
}

/// A chain's stations (`s` along the joist, `xy` in plan; `bears`: the `supports` lines it bears on there, `standing`: the
/// `standing` node there) and each segment's downward load per unit pressure `q` (force per length).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistChainFramingSpec {
    pub s: Vec<f64>,
    pub xy: Vec<[f64; 2]>,
    pub bears: Vec<Vec<u32>>,
    pub standing: Vec<Option<u32>>,
    pub q: Vec<f64>,
}

/// [`JoistFloorCheck::takedown`] for the wasm boundary: per support line, per node.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct JoistTakedown {
    pub lines: Vec<Vec<f64>>,
}

impl JoistFloorSpec {
    pub fn layout(&self) -> carapace_core::model::JoistFloorLayout {
        carapace_core::model::JoistFloorLayout {
            up: self.up as usize,
            outline: self.outline.clone(),
            level: self.level,
            angle: self.angle,
            spacing: self.spacing,
            ei: self.ei,
            continuity: self.continuity.to_core_joists(),
            joists: match self.joists {
                FloorJoistsSpec::Static => carapace_core::model::FloorJoists::Static,
                FloorJoistsSpec::Elements => carapace_core::model::FloorJoists::Elements,
            },
        }
    }
    /// The floor's joist lines, as the element lays them out (supports and standing nodes are not needed). Place walls
    /// standing on the floor, and split beams it bears on, at these lines.
    pub fn joist_lines(&self) -> Result<Vec<JoistLineSpec>, String> {
        let layout = carapace_core::model::JoistFloorLayout {
            ei: self.ei.max(0.),
            joists: carapace_core::model::FloorJoists::Static,
            ..self.layout()
        };
        carapace_core::model::joist_lines(&layout)
            .map(|lines| {
                lines
                    .into_iter()
                    .map(|l| JoistLineSpec {
                        t: l.t,
                        pieces: l.pieces,
                    })
                    .collect()
            })
            .map_err(|e| e.0)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum FloorJoistsSpec {
    /// Supports treated as rigid: reactions as loads, no stiffness.
    Static,
    /// The joists' condensed stiffness joins the model.
    Elements,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct DiaphragmLayoutSpec {
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub level: f64,
    pub bays: Vec<Option<WallShearLawSpec>>,
    pub ea_u: Vec<f64>,
    pub ea_v: Vec<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FloorTransferSpec {
    pub bounds: [f64; 4],
    pub continuity: FloorContinuitySpec,
    pub supports: Vec<FloorTransferSupportSpec>,
    /// The load pattern the reactions load (an index into `loadPatterns`): each support wall gets them as
    /// `wallLoad`s of this pattern.
    pub pattern: u32,
    pub loads: Vec<FloorTransferLoadSpec>,
}

/// A floor load in span-aligned coordinates, positive down (`building::FloorLoadSpec` without the building's
/// load slot: the pattern of the `floorLoads` row says which pattern it belongs to).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    tag = "kind"
)]
pub enum FloorTransferLoadSpec {
    Area { w: f64, region: Option<[f64; 4]> },
    Line { w: f64, s: f64, t0: f64, t1: f64 },
    LineAlong { w: f64, t: f64, s0: f64, s1: f64 },
    Point { p: f64, s: f64, t: f64 },
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct FloorTransferSupportSpec {
    pub s: f64,
    pub t0: f64,
    pub t1: f64,
    pub wall: WallTargetSpec,
    pub x_at_t0: f64,
    pub reversed: bool,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase", tag = "kind")]
pub enum WallTargetSpec {
    StudWall { index: u32 },
}

/// Every element formulation, 2D and 3D. A kind that does not belong to the
/// model's `ndm` is `DecodeError::ElementKindNotInProfile`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum ElementKind {
    Truss,
    ElasticBeamColumn2d,
    ElasticBeamColumn3d,
    DispBeamColumn2d,
    DispBeamColumn3d,
    ForceBeamColumn2d,
    ForceBeamColumn3d,
    ZeroLength,
    ZeroLengthSection,
    Tri3,
    Quad4,
    Shell3,
    ShellT3,
    Shell4,
    EmbeddedBar,
    StudWall,
    Diaphragm,
    JoistFloor,
    FiberWall,
}

impl ElementKind {
    pub const ALL: [ElementKind; 19] = [
        ElementKind::Truss,
        ElementKind::ElasticBeamColumn2d,
        ElementKind::ElasticBeamColumn3d,
        ElementKind::DispBeamColumn2d,
        ElementKind::DispBeamColumn3d,
        ElementKind::ForceBeamColumn2d,
        ElementKind::ForceBeamColumn3d,
        ElementKind::ZeroLength,
        ElementKind::ZeroLengthSection,
        ElementKind::Tri3,
        ElementKind::Quad4,
        ElementKind::Shell3,
        ElementKind::ShellT3,
        ElementKind::Shell4,
        ElementKind::EmbeddedBar,
        ElementKind::StudWall,
        ElementKind::Diaphragm,
        ElementKind::JoistFloor,
        ElementKind::FiberWall,
    ];

    /// The kind's table name as `DecodeError`s report it (snake_case).
    pub fn table(self) -> &'static str {
        match self {
            ElementKind::Truss => "trusses",
            ElementKind::ElasticBeamColumn2d => "elastic_beam_columns_2d",
            ElementKind::ElasticBeamColumn3d => "elastic_beam_columns_3d",
            ElementKind::DispBeamColumn2d => "disp_beam_columns_2d",
            ElementKind::DispBeamColumn3d => "disp_beam_columns_3d",
            ElementKind::ForceBeamColumn2d => "force_beam_columns_2d",
            ElementKind::ForceBeamColumn3d => "force_beam_columns_3d",
            ElementKind::ZeroLength => "zero_lengths",
            ElementKind::ZeroLengthSection => "zero_length_sections",
            ElementKind::Tri3 => "triangles",
            ElementKind::Quad4 => "quads",
            ElementKind::Shell3 => "shell3s",
            ElementKind::ShellT3 => "shell_t3s",
            ElementKind::Shell4 => "shell4s",
            ElementKind::EmbeddedBar => "embedded_bars",
            ElementKind::StudWall => "stud_walls",
            ElementKind::Diaphragm => "diaphragms",
            ElementKind::JoistFloor => "joist_floors",
            ElementKind::FiberWall => "fiber_walls",
        }
    }

    /// `Some(2)`/`Some(3)` for a formulation that exists only in that profile,
    /// `None` for one shared by both.
    pub fn only_ndm(self) -> Option<u8> {
        match self {
            ElementKind::Truss | ElementKind::ZeroLength | ElementKind::ZeroLengthSection => None,
            ElementKind::ElasticBeamColumn2d
            | ElementKind::DispBeamColumn2d
            | ElementKind::ForceBeamColumn2d
            | ElementKind::Tri3
            | ElementKind::Quad4
            | ElementKind::EmbeddedBar => Some(2),
            ElementKind::ElasticBeamColumn3d
            | ElementKind::DispBeamColumn3d
            | ElementKind::ForceBeamColumn3d
            | ElementKind::Shell3
            | ElementKind::ShellT3
            | ElementKind::Shell4 => Some(3),
            ElementKind::StudWall => None,
            ElementKind::Diaphragm | ElementKind::JoistFloor | ElementKind::FiberWall => Some(3),
        }
    }

    pub fn in_profile(self, ndm: u8) -> bool {
        self.only_ndm().is_none_or(|only| only == ndm)
    }

    /// The 2D continuum elements (they take body and edge loads).
    pub fn is_continuum(self) -> bool {
        matches!(self, ElementKind::Tri3 | ElementKind::Quad4)
    }

    /// The 3D shell elements (they take self-weight and pressure loads).
    pub fn is_shell(self) -> bool {
        matches!(
            self,
            ElementKind::Shell3 | ElementKind::ShellT3 | ElementKind::Shell4
        )
    }

    /// Number of edges of a continuum element (zero for every other kind).
    pub fn edge_count(self) -> u8 {
        match self {
            ElementKind::Tri3 => 3,
            ElementKind::Quad4 => 4,
            _ => 0,
        }
    }

    /// Whether `core` applies a `Trapezoid` load to this kind (the 2D elastic beam-column only).
    pub fn accepts_trapezoid_load(self) -> bool {
        matches!(self, ElementKind::ElasticBeamColumn2d)
    }

    /// Whether `core` applies a beam `Uniform` load to this kind (the beam-columns).
    pub fn accepts_uniform_load(self) -> bool {
        matches!(
            self,
            ElementKind::ElasticBeamColumn2d
                | ElementKind::ElasticBeamColumn3d
                | ElementKind::DispBeamColumn2d
                | ElementKind::DispBeamColumn3d
                | ElementKind::ForceBeamColumn2d
                | ElementKind::ForceBeamColumn3d
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum ElementLoadSpec {
    /// Uniform load (force/length) in the element's *local* axes: `wx`
    /// along the member axis, `wy` transverse in local +y, and in 3D `wz`
    /// transverse in local +z (`vec_xz` defines `y`/`z`). `wz` is absent in a
    /// 2D model and defaults to 0 in a 3D one.
    ///
    /// Only the beam-column kinds currently honor this (`core`'s
    /// `Element::form_load_vector` falls through to zero for every other
    /// kind) — decode rejects any other `element_kind` explicitly rather
    /// than silently accepting a load that will never apply. Several loads
    /// on one element in one pattern sum.
    Uniform {
        wx: f64,
        wy: f64,
        #[serde(default)]
        #[cfg_attr(feature = "tsify", tsify(optional))]
        wz: Option<f64>,
    },
    /// Linearly varying (trapezoidal) load in the element's *local* axes, 2D `elasticBeamColumn2d` only:
    /// intensity `(wxI, wyI)` at node i varying linearly to `(wxJ, wyJ)` at node j (force/length). It adds to
    /// any `Uniform` rows on the element. The other beam-column kinds and the 3D profile reject it.
    Trapezoid {
        wx_i: f64,
        wy_i: f64,
        wx_j: f64,
        wy_j: f64,
    },
    /// Body force per unit volume in global axes (continuum elements, 2D).
    Body { bx: f64, by: f64 },
    /// Traction per unit length of edge `edge` in global axes; edge `k` joins
    /// local node `k` to `k + 1` (continuum elements, 2D).
    EdgeTraction { edge: u8, tx: f64, ty: f64 },
    /// Pressure on edge `edge`, positive into the element along the inward
    /// normal (continuum elements, 2D).
    EdgePressure { edge: u8, pressure: f64 },
    /// Pressure per unit area on a shell, positive along its local normal `e3` (right-hand rule
    /// from the node order). Applied as consistent nodal forces.
    ShellPressure { pressure: f64 },
    /// Body acceleration on a shell in global axes (a gravity vector `g` points down); the force
    /// per unit area is `rho h b`. Note OpenSees' `ShellMITC4` `-selfWeight` has the opposite sign.
    ShellBody { bx: f64, by: f64, bz: f64 },
    /// A top-plate load on a stud wall, in the wall's local axes (stud-wall rows only). All `wallLoad` rows of one
    /// pattern on one wall form one load case of that wall, scaled by the pattern's factor; they must share a
    /// `stage`.
    WallLoad { load: WallLoadSpec },
    /// A floor load on a joist floor: force per plan area, downward positive (`joistFloors` rows only).
    FloorPressure { pressure: f64 },
}

/// Identity multi-point constraints (`core::Domain::equal_dof`'s doc
/// comment): row `i` ties `constrained[i]`'s dofs listed in `dofs` exactly
/// to the same dofs of `retained[i]`. `dofs` is sparse per row — `(row,
/// dof)` pairs, mirroring `ZeroLengthTable::materials`'s own sparse
/// convention — since most ties only ever list one or two dofs, not every
/// dof a node has.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct EqualDofTable {
    pub retained: Vec<u32>,
    pub constrained: Vec<u32>,
    pub dofs: Vec<(u32, u8)>,
}

/// `core::Axis3`'s wire mirror — core's own type carries no `serde` derive
/// (`Axis3`'s doc comment: it's a plain `repr(usize)` enum for internal
/// indexing, not wire-facing), so this is decode's own translation, the
/// same reason `TransformSpec`/`TransformSpec3` mirror `GeomTransf`/
/// `GeomTransf3` rather than deriving on the `core` type directly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub enum Axis3Spec {
    X,
    Y,
    Z,
}

/// Rigid diaphragm: row `i` ties every node listed against it in
/// `constrained` to `retained[i]` — in 2D the `ux` dof (`core::Domain::
/// rigid_diaphragm`'s doc comment); in 3D the two in-plane translational dofs
/// (perpendicular to `normal[i]`) with the lever-arm term, and the rotation
/// about `normal[i]`, as OpenSees' `rigidDiaphragm perpDirn`
/// (`core::Domain3::rigid_diaphragm_about`). `constrained` is sparse per row —
/// `(row, node index)` pairs — since a diaphragm's node count varies.
/// `normal` is 3D only: omitted or empty means every row's normal is Y; a
/// 2D model must leave it empty.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct RigidDiaphragmTable {
    pub retained: Vec<u32>,
    #[serde(default)]
    #[cfg_attr(feature = "tsify", tsify(optional))]
    pub normal: Vec<Axis3Spec>,
    pub constrained: Vec<(u32, u32)>,
}

/// Rigid links (`core::Domain::rigid_link`'s doc comment): `slave` moves with
/// `master` as a rigid body, small-rotation lever arm taken from the node
/// coordinates.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct RigidLinkTable {
    pub master: Vec<u32>,
    pub slave: Vec<u32>,
}

/// General linear multi-point constraints (`core::Domain::add_constraint`):
/// row `i` defines `u[slaveNode[i], slaveDof[i]] = sum coeff * u[node, dof]`
/// over the terms `termOffsets[i]..termOffsets[i + 1]` of the flattened sparse
/// `termNode`/`termDof`/`termCoeff` arrays. `termOffsets` has `rows + 1`
/// entries (or none at all for an empty table).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct LinearConstraintTable {
    pub slave_node: Vec<u32>,
    pub slave_dof: Vec<u8>,
    pub term_offsets: Vec<u32>,
    pub term_node: Vec<u32>,
    pub term_dof: Vec<u8>,
    pub term_coeff: Vec<f64>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(tsify::Tsify))]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "camelCase")]
pub struct ElementLoadTable {
    pub pattern: Vec<u32>,
    pub element_kind: Vec<ElementKind>,
    /// Row index into the table named by the parallel `element_kind` entry.
    pub element_index: Vec<u32>,
    pub load: Vec<ElementLoadSpec>,
    /// See [`NodalLoadTable::stage`] — same per-stage registration timing.
    pub stage: Vec<u32>,
}
