//! `carapace-areamesh`: meshing of 3D area objects into shells, and division of members into pieces.
//!
//! [`mesh_areas`] takes the client's points, members (2-node lines), area objects (planar polygons with openings)
//! and hand-made shells, and returns the new nodes, the shells each area became, the node chain each divided
//! member became and tagged [`Problem`]s. It is pure geometry: it knows nothing about sections, loads or ids, and
//! works in indices into the client's arrays. PySees maps the result back to its model (ids, `meshOf`, end
//! releases, loads). See `docs/areamesh-plan.md`.
//!
//! [`subdivide_shells`] re-meshes hand-drawn shells (3 or 4 corners) into finer quads or triangles, conforming
//! across shared edges, optionally connecting to the members and nodes that meet them (PySees' Edit › Mesh shells,
//! ported from its `meshShells.ts` and kept identical to it).
//!
//! The `grid` method is a port of PySees' `autoMesh.ts`, kept identical to it (the parity fixtures in
//! `tests/fixtures/` were exported from it): coplanar areas are meshed together on a grid of lines in their
//! plane's (u, v) frame, clipped into convex quads and triangles, and planes that meet exchange the nodes on their
//! shared line.

mod free;
mod geom;
mod grid;
mod shells;

use serde::{Deserialize, Serialize};
#[cfg(feature = "tsify")]
use tsify::Tsify;

/// The input. Indices refer to `points`; new nodes are appended after them in the output.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct AreaMeshInput {
    /// Existing nodes (x, y, z). They are reused, never moved.
    pub points: Vec<[f64; 3]>,
    /// Every 2-node member of the model, in the client's creation order (PySees: by element id). Area meshes
    /// split the members lying in their plane or crossing it; members with `split` are also divided themselves.
    #[serde(default)]
    pub members: Vec<Member>,
    /// Area objects, in creation order. Areas in one plane are meshed together.
    #[serde(default)]
    pub areas: Vec<Area>,
    /// Hand-made shells (corner indices), only to warn where an area mesh leaves nodes hanging on their edges.
    #[serde(default)]
    pub shells: Vec<Vec<u32>>,
    /// Distance within which two points are one node (PySees passes 10 × its merge tolerance).
    pub tolerance: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Member {
    pub i: u32,
    pub j: u32,
    /// How the member itself is divided (PySees' `autoMesh` on a member), or null.
    #[serde(default)]
    pub split: Option<MemberSplit>,
}

/// A member divided where nodes lie on it and where other such members cross it (`atIntersections`, a node made
/// at each crossing), then into equal parts no longer than `maxLength` (0: no limit).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct MemberSplit {
    #[serde(default)]
    pub at_intersections: bool,
    #[serde(default)]
    pub max_length: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Area {
    /// Outline corners. The winding gives the shells' local z by the right-hand rule.
    pub outline: Vec<u32>,
    /// Opening loops, each of at least 3 corners.
    #[serde(default)]
    pub openings: Vec<Vec<u32>>,
    /// Largest side of a mesh cell.
    pub size: f64,
    #[serde(default)]
    pub shape: Shape,
    /// Degrees the mesh lines turn about the plane's normal (`grid`).
    #[serde(default)]
    pub angle: f64,
    /// How the area's plane is meshed. Coplanar areas are meshed together, by the first one's method.
    #[serde(default)]
    pub method: Method,
}

/// `grid`: aligned quads and triangles on lines along the plane's u and v (the port of PySees' `autoMesh.ts`).
/// `free`: triangles by `carapace-mesh2d` at the area's size, following any edge direction (`shape` is ignored).
/// `auto`: `grid` when every outline and opening edge, member in the plane and line where another plane meets it
/// runs along u or v, else `free`; decided per plane.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum Method {
    #[default]
    Grid,
    Free,
    Auto,
}

/// Quads where they can be made (triangles where a piece has three corners), or only triangles.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum Shape {
    #[default]
    Quad,
    Tri,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct AreaMeshOutput {
    /// New nodes, numbered after the input points.
    pub nodes: Vec<[f64; 3]>,
    /// Divided members (`split` set), in input order: the node chain from i to j. Only members that were divided.
    pub frames: Vec<FramePieces>,
    /// Shells in the order they were made: each area's first, then the rest.
    pub shells: Vec<Shell>,
    /// Members (or pieces of divided members) split by an area mesh at its nodes on them: whole members and first
    /// pieces in member order, then later pieces in (member, piece) order. That is the order of PySees' element ids.
    pub splits: Vec<MemberSplitChain>,
    /// The planes the areas were grouped into.
    pub planes: Vec<Plane>,
    pub problems: Vec<Problem>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct FramePieces {
    pub member: u32,
    pub chain: Vec<u32>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct Shell {
    pub area: u32,
    /// 3 or 4 corners, wound by the area's normal.
    pub corners: Vec<u32>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct MemberSplitChain {
    pub member: u32,
    /// Which piece of a divided member (its index in `frames`' chain), 0 for an undivided member.
    pub piece: u32,
    pub chain: Vec<u32>,
}

/// A plane of coplanar areas: unit `normal` (largest component positive), `offset` = normal · x on it, and the
/// mesh frame (`origin`, `u`, `v`, u × v = normal).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct Plane {
    pub normal: [f64; 3],
    pub offset: f64,
    pub origin: [f64; 3],
    pub u: [f64; 3],
    pub v: [f64; 3],
    pub areas: Vec<u32>,
    /// The method the plane was meshed by (`grid` or `free`; `auto` resolved).
    pub method: Method,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum Severity {
    Error,
    Warning,
}

/// Something the mesher could not do, or the client should know, tagged by `kind`. An area with an error makes
/// no shells. Severities are fixed per kind; `severity` is included so clients need not know them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum Problem {
    /// The area has fewer than three corners (error).
    TooFewCorners { severity: Severity, area: u32 },
    /// `size` is not positive (error).
    NoSize { severity: Severity, area: u32 },
    /// The outline encloses no area (error).
    NoArea { severity: Severity, area: u32 },
    /// A corner is `offset` off the area's plane (error).
    NotPlanar {
        severity: Severity,
        area: u32,
        offset: f64,
    },
    /// The area lies in the plane of area `plane` and is meshed along its lines, at `angle` degrees (warning).
    AngleOverridden {
        severity: Severity,
        area: u32,
        plane: u32,
        angle: f64,
    },
    /// The area lies in the plane of area `plane` and is meshed by its method, `method` (warning).
    MethodOverridden {
        severity: Severity,
        area: u32,
        plane: u32,
        method: Method,
    },
    /// The `free` mesher failed on the area's plane (`reason`); the plane's areas make no shells (error).
    MeshFailed {
        severity: Severity,
        area: u32,
        reason: String,
    },
    /// The outline crosses itself near `u` in the plane's frame; the area is meshed only up to there (error).
    SelfIntersecting {
        severity: Severity,
        area: u32,
        u: f64,
    },
    /// The area made no shells (error).
    NoShells { severity: Severity, area: u32 },
    /// A hand-made shell meets an area mesh with `count` nodes inside its edges that it does not connect to
    /// (warning).
    HangingNodes {
        severity: Severity,
        shell: u32,
        count: u32,
    },
}

/// Input that cannot be meshed at all (a bad index or number). Problems with single areas are [`Problem`]s.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InputError(pub String);

impl std::fmt::Display for InputError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for InputError {}

/// Meshes the areas and divides the members (see the crate documentation).
pub fn mesh_areas(input: &AreaMeshInput) -> Result<AreaMeshOutput, InputError> {
    validate(input)?;
    Ok(grid::mesh(input))
}

fn validate(input: &AreaMeshInput) -> Result<(), InputError> {
    let err = |m: String| Err(InputError(m));
    if !(input.tolerance > 0.0 && input.tolerance.is_finite()) {
        return err(format!(
            "tolerance must be positive and finite (got {})",
            input.tolerance
        ));
    }
    if let Some(k) = input
        .points
        .iter()
        .position(|p| p.iter().any(|v| !v.is_finite()))
    {
        return err(format!("point {k} has a non-finite coordinate"));
    }
    let n = input.points.len() as u32;
    let bad = |i: u32| i >= n;
    for (k, m) in input.members.iter().enumerate() {
        if bad(m.i) || bad(m.j) {
            return err(format!("member {k} refers to a point that does not exist"));
        }
        if m.i == m.j {
            return err(format!("member {k} starts and ends at point {}", m.i));
        }
        if let Some(s) = &m.split {
            if !(s.max_length >= 0.0 && s.max_length.is_finite()) {
                return err(format!(
                    "member {k}: maxLength must be zero or positive (got {})",
                    s.max_length
                ));
            }
        }
    }
    for (k, a) in input.areas.iter().enumerate() {
        if a.outline
            .iter()
            .chain(a.openings.iter().flatten())
            .any(|&i| bad(i))
        {
            return err(format!("area {k} refers to a point that does not exist"));
        }
        if a.openings.iter().any(|o| o.len() < 3) {
            return err(format!(
                "area {k} has an opening with fewer than three corners"
            ));
        }
        if !a.size.is_finite() || !a.angle.is_finite() {
            return err(format!("area {k}: size and angle must be finite"));
        }
    }
    for (k, s) in input.shells.iter().enumerate() {
        if s.len() < 3 || s.iter().any(|&i| bad(i)) {
            return err(format!("shell {k} needs at least three existing corners"));
        }
    }
    Ok(())
}

/// Input of [`subdivide_shells`]. Indices refer to `points`; new nodes are appended after them in the output.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ShellMeshInput {
    /// Every node of the model (x, y, z), in the client's order: new points merge with the first one in this order
    /// within `mergeTolerance`.
    pub points: Vec<[f64; 3]>,
    /// The shells to mesh, 3 or 4 corners each.
    pub shells: Vec<Vec<u32>>,
    /// The model's other 2-node elements, in the client's order. With `connect` they add mesh lines where they meet
    /// a shell and are split at the mesh nodes on them.
    #[serde(default)]
    pub members: Vec<[u32; 2]>,
    /// The model's other shells, only to count the mesh nodes left hanging on their edges.
    #[serde(default)]
    pub others: Vec<Vec<u32>>,
    pub mode: ShellMeshMode,
    /// `divide`: each shell into `n` x `n` (a triangle into three quads of `n / 2` x `n / 2` when `n` is even).
    #[serde(default)]
    pub n: f64,
    /// `size`: edges divided so no element side exceeds it.
    #[serde(default)]
    pub size: f64,
    /// `quad`, or `tri`: each quad split along its shorter diagonal.
    #[serde(default)]
    pub shape: Shape,
    /// Put a node wherever another element meets a shell (a node on it, a member crossing or lying in it).
    #[serde(default)]
    pub connect: bool,
    /// 2 or 3: how many coordinates node merging compares (PySees' model dimension).
    #[serde(default = "three")]
    pub ndm: u8,
    /// Distance for geometric tests (PySees passes 10 x its merge tolerance).
    pub tolerance: f64,
    /// Distance, on each coordinate, within which a new point is an existing node.
    pub merge_tolerance: f64,
}

fn three() -> u8 {
    3
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub enum ShellMeshMode {
    #[default]
    Divide,
    Size,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ShellMeshOutput {
    /// New nodes, numbered after the input points, in the order they were made.
    pub nodes: Vec<[f64; 3]>,
    /// The new shells in the order they were made, grouped by the shell they came from (whose id the first keeps).
    pub elements: Vec<ShellPart>,
    /// With `connect`, members split at mesh nodes on them, in member order: the node chain from i to j.
    pub splits: Vec<MemberChain>,
    /// Mesh nodes lying inside an edge of a shell that does not use them (`others`, or a shell that made nothing).
    pub hanging: u32,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct ShellPart {
    /// Index into the input shells.
    pub shell: u32,
    /// 3 or 4 corners, wound as the source shell.
    pub corners: Vec<u32>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "tsify", derive(Tsify))]
#[serde(rename_all = "camelCase")]
pub struct MemberChain {
    pub member: u32,
    pub chain: Vec<u32>,
}

/// Re-meshes shells (see the crate documentation and [`ShellMeshInput`]).
pub fn subdivide_shells(input: &ShellMeshInput) -> Result<ShellMeshOutput, InputError> {
    let err = |m: String| Err(InputError(m));
    for (name, v) in [
        ("tolerance", input.tolerance),
        ("mergeTolerance", input.merge_tolerance),
    ] {
        if !(v > 0.0 && v.is_finite()) {
            return err(format!("{name} must be positive and finite (got {v})"));
        }
    }
    if let Some(k) = input
        .points
        .iter()
        .position(|p| p.iter().any(|v| !v.is_finite()))
    {
        return err(format!("point {k} has a non-finite coordinate"));
    }
    if !(input.ndm == 2 || input.ndm == 3) {
        return err(format!("ndm must be 2 or 3 (got {})", input.ndm));
    }
    if !input.n.is_finite() || !input.size.is_finite() {
        return err("n and size must be finite".into());
    }
    let n = input.points.len() as u32;
    for (k, s) in input.shells.iter().enumerate() {
        if !(s.len() == 3 || s.len() == 4) || s.iter().any(|&i| i >= n) {
            return err(format!("shell {k} needs 3 or 4 existing corners"));
        }
    }
    for (k, s) in input.others.iter().enumerate() {
        if s.len() < 3 || s.iter().any(|&i| i >= n) {
            return err(format!(
                "other shell {k} needs at least three existing corners"
            ));
        }
    }
    for (k, m) in input.members.iter().enumerate() {
        if m[0] >= n || m[1] >= n {
            return err(format!("member {k} refers to a point that does not exist"));
        }
    }
    Ok(shells::subdivide(input))
}
