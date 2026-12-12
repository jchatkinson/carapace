//! `meshAreas` (area objects and member division) and `subdivideShells` (re-meshing shells) from
//! `carapace-areamesh`, for JavaScript. Plain objects and arrays in and out; indices refer to the input points, new
//! nodes follow them.

use carapace_areamesh::{AreaMeshInput, AreaMeshOutput, ShellMeshInput, ShellMeshOutput};
use tsify::{Ts, Tsify};
use wasm_bindgen::prelude::*;

/// Meshes area objects into shells and divides members (see `carapace_areamesh::mesh_areas`). Problems with single
/// areas come back in `problems`; input that cannot be read (a bad index or number) throws
/// `{ kind: "invalidAreaMesh", reason }`.
#[wasm_bindgen(js_name = meshAreas)]
pub fn mesh_areas(input: Ts<AreaMeshInput>) -> Result<Ts<AreaMeshOutput>, JsValue> {
    let invalid = |reason| invalid("invalidAreaMesh", reason);
    let input: AreaMeshInput = input
        .to_rust()
        .map_err(|e| invalid(format!("malformed AreaMeshInput: {e}")))?;
    let out = carapace_areamesh::mesh_areas(&input).map_err(|e| invalid(e.to_string()))?;
    out.into_ts().map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Re-meshes shells (see `carapace_areamesh::subdivide_shells`); input that cannot be read throws
/// `{ kind: "invalidShellMesh", reason }`.
#[wasm_bindgen(js_name = subdivideShells)]
pub fn subdivide_shells(input: Ts<ShellMeshInput>) -> Result<Ts<ShellMeshOutput>, JsValue> {
    let invalid = |reason| invalid("invalidShellMesh", reason);
    let input: ShellMeshInput = input
        .to_rust()
        .map_err(|e| invalid(format!("malformed ShellMeshInput: {e}")))?;
    let out = carapace_areamesh::subdivide_shells(&input).map_err(|e| invalid(e.to_string()))?;
    out.into_ts().map_err(|e| JsValue::from_str(&e.to_string()))
}

fn invalid(kind: &str, reason: String) -> JsValue {
    #[derive(serde::Serialize)]
    struct Detail<'a> {
        kind: &'a str,
        reason: String,
    }
    serde_wasm_bindgen::to_value(&Detail {
        kind,
        reason: reason.clone(),
    })
    .unwrap_or_else(|_| JsValue::from_str(&reason))
}
