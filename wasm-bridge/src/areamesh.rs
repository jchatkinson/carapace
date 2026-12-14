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

/// A joist floor's joist lines (see `JoistFloorSpec::joist_lines`), for placing walls that stand on it; an invalid floor
/// throws `{ kind: "invalidJoistFloor", reason }`.
#[wasm_bindgen(js_name = joistLines)]
pub fn joist_lines(
    spec: Ts<carapace_input::input_v1::tables::JoistFloorSpec>,
) -> Result<Ts<carapace_input::input_v1::tables::JoistLinesSpec>, JsValue> {
    let invalid = |reason| invalid("invalidJoistFloor", reason);
    let spec: carapace_input::input_v1::tables::JoistFloorSpec = spec
        .to_rust()
        .map_err(|e| invalid(format!("malformed JoistFloorSpec: {e}")))?;
    let lines = spec.joist_lines().map_err(invalid)?;
    carapace_input::input_v1::tables::JoistLinesSpec { lines }
        .into_ts()
        .map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Checks a joist floor as decoding would (see `JoistFloorCheck::check`): `undefined` when it builds, else the reason.
#[wasm_bindgen(js_name = checkJoistFloor)]
pub fn check_joist_floor(
    input: Ts<carapace_input::input_v1::tables::JoistFloorCheck>,
) -> Result<Option<String>, JsValue> {
    let input: carapace_input::input_v1::tables::JoistFloorCheck =
        input.to_rust().map_err(|e| {
            invalid(
                "invalidJoistFloor",
                format!("malformed JoistFloorCheck: {e}"),
            )
        })?;
    Ok(input.check().err())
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

/// A joist floor's load on rigid supports per unit pressure, by support line and node (see `JoistFloorCheck::takedown`); the floor's
/// `standing` and `joists` are ignored. Errors as `checkJoistFloor` reports them.
#[wasm_bindgen(js_name = joistFloorTakedown)]
pub fn joist_floor_takedown(
    input: Ts<carapace_input::input_v1::tables::JoistFloorCheck>,
) -> Result<Ts<carapace_input::input_v1::tables::JoistTakedown>, JsValue> {
    let invalid = |reason| invalid("invalidJoistFloor", reason);
    let input: carapace_input::input_v1::tables::JoistFloorCheck = input
        .to_rust()
        .map_err(|e| invalid(format!("malformed JoistFloorCheck: {e}")))?;
    let lines = input.takedown().map_err(invalid)?;
    carapace_input::input_v1::tables::JoistTakedown { lines }
        .into_ts()
        .map_err(|e| JsValue::from_str(&e.to_string()))
}

/// A joist floor's joists as the element frames them (see `JoistFloorCheck::framing`): per piece, its chains' stations, what each
/// bears on and each segment's load per unit pressure, for writing the joists out as beams. Errors as `checkJoistFloor` reports them.
#[wasm_bindgen(js_name = joistFloorFraming)]
pub fn joist_floor_framing(
    input: Ts<carapace_input::input_v1::tables::JoistFloorCheck>,
) -> Result<Ts<carapace_input::input_v1::tables::JoistFraming>, JsValue> {
    let invalid = |reason| invalid("invalidJoistFloor", reason);
    let input: carapace_input::input_v1::tables::JoistFloorCheck = input
        .to_rust()
        .map_err(|e| invalid(format!("malformed JoistFloorCheck: {e}")))?;
    input
        .framing()
        .map_err(invalid)?
        .into_ts()
        .map_err(|e| JsValue::from_str(&e.to_string()))
}
