//! `carapace-mesh2d`: 2D constrained Delaunay triangulation and quality meshing.
//!
//! [`triangulate`] takes a planar straight-line graph ([`Pslg`]: points, segments, hole and region seeds) and
//! [`MeshOptions`], and returns a [`Mesh`] of 3- or 6-node triangles whose edges include every segment, with region
//! attributes, neighbours, boundary segments and the mesh nodes along each input segment. It covers the subset of
//! Shewchuk's Triangle that CalcsApp uses (`p`, `q`, `a`, `A`, `Y`, `YY`, `c`, `o2`, `n`) and adds a size field
//! with grading, frontal point placement and smoothing. No Triangle source was used; see `docs/mesh2d-plan.md`.
//!
//! Plain Rust with no wasm dependency; `carapace-wasm` exposes it to JavaScript with typed arrays.

mod geom;
mod output;
mod pre;
mod refine;
mod tri;

use serde::{Deserialize, Serialize};
#[cfg(feature = "tsify")]
use tsify::Tsify;

/// The input: a planar straight-line graph.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify), tsify(from_wasm_abi))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Pslg {
    /// Vertices. Every one becomes a mesh node (see [`Mesh::point_nodes`]).
    pub points: Vec<[f64; 2]>,
    /// Optional markers, one per point (Triangle's `pointmarkerlist`).
    #[serde(default)]
    pub point_markers: Vec<i32>,
    /// Segments as point index pairs. Each becomes a chain of element edges.
    #[serde(default)]
    pub segments: Vec<[u32; 2]>,
    /// Optional markers, one per segment.
    #[serde(default)]
    pub segment_markers: Vec<i32>,
    /// Segments kept whole whatever `segment_splitting` says (Triangle's `YY` for these only): points of the input
    /// on them still split them, refinement adds none. Empty by default.
    #[serde(default)]
    pub fixed_segments: Vec<u32>,
    /// Hole seed points: the area around each, bounded by segments, is not meshed.
    #[serde(default)]
    pub holes: Vec<[f64; 2]>,
    /// Region seed points with an attribute and optional size bounds.
    #[serde(default)]
    pub regions: Vec<Region>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Region {
    pub seed: [f64; 2],
    #[serde(default)]
    pub attribute: i32,
    /// Target edge length in this region (replaces the global `size` here).
    #[serde(default)]
    pub size: Option<f64>,
    /// Triangle's regional area bound (applied together with the global `maxArea`).
    #[serde(default)]
    pub max_area: Option<f64>,
}

/// A local size: `size` at a point, or along the segment `at`–`to`, growing with distance by `gradation`.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct SizeSource {
    pub at: [f64; 2],
    #[serde(default)]
    pub to: Option<[f64; 2]>,
    pub size: f64,
}

/// Which segments may receive added points.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum SegmentSplitting {
    /// Any segment may be split (Triangle's default).
    #[default]
    Split,
    /// Segments on the boundary of the domain are kept whole (Triangle's `Y`).
    KeepBoundary,
    /// No segment is split (Triangle's `YY`).
    KeepAll,
}

/// What refinement does with a point that encroaches a segment it may not split (see
/// [`MeshOptions::segment_splitting`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum FixedEncroachment {
    /// Reject the point only if it lies beyond the segment or within a quarter of its length of it (a sliver
    /// against it); other encroaching points are inserted.
    #[default]
    Near,
    /// Reject any point inside the segment's diametral circle and leave the bad triangle as it is (Triangle's rule).
    /// With `KeepAll` this is the exact equivalent of Triangle's `YY`: a lattice of fixed segments gets no points
    /// inside its cells.
    Reject,
}

/// How refinement places new points.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum Placement {
    /// Off-centres (Üngör) for poorly shaped triangles, circumcentres for large ones: classic Delaunay refinement.
    OffCentre,
    /// Frontal Delaunay: refine from the boundary inwards, placing each point to form a near-equilateral triangle of
    /// the local size on the front. Gives rows of regular triangles following the boundary.
    #[default]
    Frontal,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum Order {
    #[default]
    Tri3,
    /// Straight midside nodes, ordered after the corners as edges 0–1, 1–2, 2–0.
    Tri6,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify), tsify(from_wasm_abi))]
#[serde(rename_all = "camelCase", default, deny_unknown_fields)]
pub struct MeshOptions {
    /// Minimum angle in degrees (Triangle's `q`); 0 turns quality refinement off. At most 34.
    pub min_angle: f64,
    /// Global target edge length.
    pub size: Option<f64>,
    /// Global triangle area bound (Triangle's `a<area>`).
    pub max_area: Option<f64>,
    /// Local sizes.
    pub sources: Vec<SizeSource>,
    /// How fast the size may grow away from a smaller size: `h(x) ≤ h_s + gradation · distance`.
    pub gradation: f64,
    pub segment_splitting: SegmentSplitting,
    pub fixed_encroachment: FixedEncroachment,
    pub placement: Placement,
    /// Smoothing passes over interior added points (0 gives Triangle-like output).
    pub smoothing: u32,
    pub order: Order,
    /// Keep the whole convex hull triangulated instead of removing what lies outside the segments (Triangle's `c`).
    pub convex_hull: bool,
    /// Cap on added points; reaching it is an error.
    pub max_added_points: u32,
    /// Points closer than this times the bounding-box diagonal are merged, and a point this close to a segment
    /// splits it.
    pub merge_tolerance: f64,
}

impl Default for MeshOptions {
    fn default() -> Self {
        Self {
            min_angle: 28.0,
            size: None,
            max_area: None,
            sources: Vec::new(),
            gradation: 0.3,
            segment_splitting: SegmentSplitting::Split,
            fixed_encroachment: FixedEncroachment::Near,
            placement: Placement::Frontal,
            smoothing: 3,
            order: Order::Tri3,
            convex_hull: false,
            max_added_points: 5_000_000,
            merge_tolerance: 1e-10,
        }
    }
}

/// Mesh quality summary.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct Quality {
    pub triangles: u32,
    pub nodes: u32,
    pub added_points: u32,
    /// Smallest and largest corner angle (degrees).
    pub min_angle: f64,
    pub max_angle: f64,
    /// Median over triangles of each triangle's smallest angle.
    pub median_min_angle: f64,
    /// Triangles whose smallest angle is below `minAngle` (forced by small input angles or unsplittable segments).
    pub below_min_angle: u32,
    /// Median edge length divided by the target size there (1 is on target; absent without a size field).
    pub median_edge_ratio: Option<f64>,
}

/// What preprocessing changed in the input (nothing is changed silently).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct Preprocessing {
    /// Input points merged into an earlier point, as `[point, kept]`.
    pub merged_points: Vec<[u32; 2]>,
    /// Segments whose ends merged into one point (they produce no edges).
    pub zero_length_segments: Vec<u32>,
    /// Points added where segments cross.
    pub crossings: u32,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify), tsify(into_wasm_abi))]
#[serde(rename_all = "camelCase")]
pub struct Mesh {
    pub points: Vec<[f64; 2]>,
    pub point_markers: Vec<i32>,
    /// Corner nodes counter-clockwise, then (for `tri6`) the midside nodes; 3 or 6 per triangle.
    pub triangles: Vec<u32>,
    pub nodes_per_triangle: u32,
    pub triangle_attributes: Vec<i32>,
    /// For each triangle, the neighbour across the edge opposite each corner, or -1.
    pub neighbors: Vec<i32>,
    /// Constraint edges of the mesh (each piece once) and their markers.
    pub segments: Vec<[u32; 2]>,
    pub segment_markers: Vec<i32>,
    /// The node of each input point.
    pub point_nodes: Vec<u32>,
    /// For each input segment, its nodes in order from its first point to its second.
    pub segment_nodes: Vec<Vec<u32>>,
    pub quality: Quality,
    pub preprocessing: Preprocessing,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", tag = "kind")]
pub enum MeshError {
    InvalidInput {
        message: String,
    },
    /// All points are collinear (or fewer than 3): nothing to triangulate.
    Degenerate,
    SegmentsCross {
        a: u32,
        b: u32,
    },
    HoleOutsideDomain {
        hole: u32,
    },
    RegionOutsideDomain {
        region: u32,
    },
    /// Two region seeds lie in the same area but disagree.
    ConflictingRegions {
        a: u32,
        b: u32,
    },
    EmptyMesh,
    TooManyPoints {
        limit: u32,
    },
    Numerical {
        at: [f64; 2],
    },
}

impl std::fmt::Display for MeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MeshError::InvalidInput { message } => write!(f, "invalid mesh input: {message}"),
            MeshError::Degenerate => write!(f, "the points are collinear or fewer than 3; there is no area to mesh"),
            MeshError::SegmentsCross { a, b } => write!(f, "segments {a} and {b} cross"),
            MeshError::HoleOutsideDomain { hole } => write!(f, "hole seed {hole} is outside the meshed domain"),
            MeshError::RegionOutsideDomain { region } => {
                write!(f, "region seed {region} is outside the meshed domain or in a hole")
            }
            MeshError::ConflictingRegions { a, b } => {
                write!(f, "region seeds {a} and {b} lie in the same area with different properties")
            }
            MeshError::EmptyMesh => write!(f, "no area is left to mesh (holes or the outline remove everything)"),
            MeshError::TooManyPoints { limit } => write!(
                f,
                "refinement reached the cap of {limit} added points; check sizes, tiny features or small angles"
            ),
            MeshError::Numerical { at } => write!(f, "numerical failure placing a point near ({}, {})", at[0], at[1]),
        }
    }
}

impl std::error::Error for MeshError {}

fn invalid(message: impl Into<String>) -> MeshError {
    MeshError::InvalidInput {
        message: message.into(),
    }
}

fn validate(pslg: &Pslg, opts: &MeshOptions) -> Result<(), MeshError> {
    let finite = |p: &[f64; 2]| p[0].is_finite() && p[1].is_finite();
    if let Some(i) = pslg.points.iter().position(|p| !finite(p)) {
        return Err(invalid(format!("point {i} is not finite")));
    }
    let n = pslg.points.len() as u32;
    if let Some(i) = pslg.segments.iter().position(|s| s[0] >= n || s[1] >= n) {
        return Err(invalid(format!("segment {i} refers to a missing point")));
    }
    if let Some(&s) = pslg
        .fixed_segments
        .iter()
        .find(|&&s| s >= pslg.segments.len() as u32)
    {
        return Err(invalid(format!(
            "fixedSegments refers to segment {s}, which does not exist"
        )));
    }
    if !pslg.point_markers.is_empty() && pslg.point_markers.len() != pslg.points.len() {
        return Err(invalid("pointMarkers must have one entry per point"));
    }
    if !pslg.segment_markers.is_empty() && pslg.segment_markers.len() != pslg.segments.len() {
        return Err(invalid("segmentMarkers must have one entry per segment"));
    }
    let pos = |x: Option<f64>| x.is_none_or(|v| v.is_finite() && v > 0.0);
    if !(0.0..=34.0).contains(&opts.min_angle) {
        return Err(invalid("minAngle must be between 0 and 34 degrees"));
    }
    if !pos(opts.size) || !pos(opts.max_area) {
        return Err(invalid("size and maxArea must be positive"));
    }
    if let Some(i) = pslg
        .regions
        .iter()
        .position(|r| !pos(r.size) || !pos(r.max_area) || !finite(&r.seed))
    {
        return Err(invalid(format!(
            "region {i} has a non-positive size or area, or a non-finite seed"
        )));
    }
    if let Some(i) = opts
        .sources
        .iter()
        .position(|s| !(s.size.is_finite() && s.size > 0.0))
    {
        return Err(invalid(format!("size source {i} has a non-positive size")));
    }
    if !(opts.gradation.is_finite() && opts.gradation > 0.0) {
        return Err(invalid("gradation must be positive"));
    }
    if !(opts.merge_tolerance >= 0.0 && opts.merge_tolerance < 1e-3) {
        return Err(invalid("mergeTolerance must be in [0, 1e-3)"));
    }
    if pslg.holes.iter().any(|h| !finite(h)) {
        return Err(invalid("a hole seed is not finite"));
    }
    Ok(())
}

/// Triangulate `pslg`: constrained Delaunay triangulation, holes and regions, then refinement to `opts`.
pub fn triangulate(pslg: &Pslg, opts: &MeshOptions) -> Result<Mesh, MeshError> {
    validate(pslg, opts)?;
    let pre = pre::preprocess(pslg, opts.merge_tolerance);
    let mut m = refine::Mesher::new(pslg, opts, &pre)?;
    m.refine()?;
    if opts.smoothing > 0 {
        m.smooth(opts.smoothing);
    }
    Ok(output::assemble(&m, pslg, opts, pre))
}
