//! `triangulate`: the 2D mesher (`carapace-mesh2d`) for JavaScript, with Shewchuk's Triangle field names
//! (`pointlist`, `segmentlist`, `holelist`, `regionlist`, ...) and flat typed arrays, so callers of
//! `triangle-wasm` change little. Unlike `triangle-wasm` it keeps no module state: calls are independent and an
//! error throws without leaving the module unusable.

use carapace_mesh2d::{
    FixedEncroachment, MeshOptions, Order, Placement, Pslg, Region, SegmentSplitting, SizeSource,
};
use js_sys::{Float64Array, Int32Array, Object, Reflect, Uint32Array};
use serde::Deserialize;
use wasm_bindgen::prelude::*;

#[wasm_bindgen(typescript_custom_section)]
const TS: &'static str = r#"
export interface TriangulateInput {
  /** Flat x, y pairs. */
  pointlist: Float64Array | number[];
  /** Flat point index pairs. */
  segmentlist?: Uint32Array | number[];
  pointmarkerlist?: Int32Array | number[];
  segmentmarkerlist?: Int32Array | number[];
  /** Flat x, y seed pairs. */
  holelist?: Float64Array | number[];
  /** Flat [x, y, attribute, maxArea] per region (maxArea <= 0: none), as in Triangle. */
  regionlist?: Float64Array | number[];
  /** Optional target size per region (<= 0: none). */
  regionsizelist?: Float64Array | number[];
}
export interface TriangulateOptions {
  minAngle?: number;
  maxArea?: number;
  size?: number;
  sources?: { at: [number, number]; to?: [number, number]; size: number }[];
  gradation?: number;
  /** false (default): split any segment; 'boundary': Triangle's Y; 'all' (or true): Triangle's YY. */
  fixSegments?: boolean | 'boundary' | 'all';
  /** A point inside the diametral circle of a segment fixSegments keeps whole: 'near' (default) rejects it only
   *  within a quarter of the segment's length of it; 'reject' always does (Triangle's rule; with fixSegments 'all'
   *  the exact equivalent of Triangle's YY). */
  fixedEncroachment?: 'near' | 'reject';
  placement?: 'frontal' | 'offCentre';
  smoothing?: number;
  order?: 1 | 2;
  convexHull?: boolean;
  maxAddedPoints?: number;
  mergeTolerance?: number;
}
export interface TriangulateOutput {
  pointlist: Float64Array;
  pointmarkerlist: Int32Array;
  /** 3 or 6 nodes per triangle (corners, then midsides of edges 0-1, 1-2, 2-0). */
  trianglelist: Uint32Array;
  numberofcorners: 3 | 6;
  triangleattributelist: Int32Array;
  /** Neighbour across the edge opposite each corner, -1 on the boundary. */
  neighborlist: Int32Array;
  segmentlist: Uint32Array;
  segmentmarkerlist: Int32Array;
  /** Node of each input point. */
  pointNodes: Uint32Array;
  /** Nodes along input segment s: nodes[offsets[s]] .. nodes[offsets[s+1]], in order from its first point. */
  segmentNodes: { offsets: Uint32Array; nodes: Uint32Array };
  quality: Record<string, number | null>;
  preprocessing: { mergedPoints: [number, number][]; zeroLengthSegments: number[]; crossings: number };
}
export function triangulate(input: TriangulateInput, options?: TriangulateOptions): TriangulateOutput;
"#;

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", deny_unknown_fields, default)]
struct JsOptions {
    min_angle: Option<f64>,
    max_area: Option<f64>,
    size: Option<f64>,
    sources: Vec<SizeSource>,
    gradation: Option<f64>,
    fix_segments: Option<serde_json_like::Fix>,
    fixed_encroachment: Option<FixedEncroachment>,
    placement: Option<Placement>,
    smoothing: Option<u32>,
    order: Option<u32>,
    convex_hull: Option<bool>,
    max_added_points: Option<u32>,
    merge_tolerance: Option<f64>,
}

mod serde_json_like {
    use serde::{Deserialize, Deserializer};

    /// `false`, `true` (= `'all'`), `'boundary'` or `'all'`.
    pub enum Fix {
        None,
        Boundary,
        All,
    }
    impl<'de> Deserialize<'de> for Fix {
        fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
            #[derive(Deserialize)]
            #[serde(untagged)]
            enum Raw {
                B(bool),
                S(String),
            }
            match Raw::deserialize(d)? {
                Raw::B(false) => Ok(Fix::None),
                // What CalcsApp's triangle-wasm wrapper passes for `YY`.
                Raw::B(true) => Ok(Fix::All),
                Raw::S(s) if s == "boundary" => Ok(Fix::Boundary),
                Raw::S(s) if s == "all" => Ok(Fix::All),
                _ => Err(serde::de::Error::custom(
                    "fixSegments must be false, true (= 'all'), 'boundary' or 'all'",
                )),
            }
        }
    }
}

fn error(message: &str) -> JsValue {
    js_sys::Error::new(message).into()
}

fn get(obj: &JsValue, key: &str) -> Result<Option<JsValue>, JsValue> {
    let v = Reflect::get(obj, &key.into())?;
    Ok((!v.is_undefined() && !v.is_null()).then_some(v))
}

fn f64s(obj: &JsValue, key: &str) -> Result<Vec<f64>, JsValue> {
    Ok(get(obj, key)?
        .map(|v| Float64Array::new(&v).to_vec())
        .unwrap_or_default())
}

/// Integers from a number array or typed array; rejects non-integers rather than truncating them.
fn ints(obj: &JsValue, key: &str, lo: f64, hi: f64) -> Result<Vec<f64>, JsValue> {
    let v = f64s(obj, key)?;
    if let Some(x) = v.iter().find(|x| x.fract() != 0.0 || **x < lo || **x > hi) {
        return Err(error(&format!(
            "{key} holds {x}, which is not a valid integer here"
        )));
    }
    Ok(v)
}

fn pairs(v: &[f64], key: &str) -> Result<Vec<[f64; 2]>, JsValue> {
    let (chunks, rest) = v.as_chunks::<2>();
    if !rest.is_empty() {
        return Err(error(&format!("{key} must hold x, y pairs")));
    }
    Ok(chunks.to_vec())
}

fn read_input(input: &JsValue) -> Result<Pslg, JsValue> {
    let points = pairs(&f64s(input, "pointlist")?, "pointlist")?;
    let seg = ints(input, "segmentlist", 0.0, u32::MAX as f64)?;
    let (chunks, rest) = seg.as_chunks::<2>();
    if !rest.is_empty() {
        return Err(error("segmentlist must hold point index pairs"));
    }
    let segments = chunks.iter().map(|c| [c[0] as u32, c[1] as u32]).collect();
    let i32s = |key: &str| -> Result<Vec<i32>, JsValue> {
        Ok(ints(input, key, i32::MIN as f64, i32::MAX as f64)?
            .into_iter()
            .map(|x| x as i32)
            .collect())
    };
    let holes = pairs(&f64s(input, "holelist")?, "holelist")?;
    let rl = f64s(input, "regionlist")?;
    let (rchunks, rest) = rl.as_chunks::<4>();
    if !rest.is_empty() {
        return Err(error(
            "regionlist must hold [x, y, attribute, maxArea] per region",
        ));
    }
    let sizes = f64s(input, "regionsizelist")?;
    if !sizes.is_empty() && sizes.len() * 4 != rl.len() {
        return Err(error("regionsizelist must have one entry per region"));
    }
    let mut regions = Vec::with_capacity(rl.len() / 4);
    for (k, c) in rchunks.iter().enumerate() {
        if c[2].fract() != 0.0 || c[2].abs() > i32::MAX as f64 {
            return Err(error(&format!(
                "region {k}: the attribute {} must be an integer",
                c[2]
            )));
        }
        let size = sizes.get(k).copied().filter(|&s| s > 0.0);
        let max_area = (c[3] > 0.0).then_some(c[3]);
        regions.push(Region {
            seed: [c[0], c[1]],
            attribute: c[2] as i32,
            size,
            max_area,
        });
    }
    Ok(Pslg {
        points,
        point_markers: i32s("pointmarkerlist")?,
        segments,
        segment_markers: i32s("segmentmarkerlist")?,
        fixed_segments: Vec::new(),
        holes,
        regions,
    })
}

const OPTION_KEYS: [&str; 13] = [
    "minAngle",
    "maxArea",
    "size",
    "sources",
    "gradation",
    "fixSegments",
    "fixedEncroachment",
    "placement",
    "smoothing",
    "order",
    "convexHull",
    "maxAddedPoints",
    "mergeTolerance",
];

fn read_options(options: JsValue) -> Result<MeshOptions, JsValue> {
    let js: JsOptions = if options.is_undefined() || options.is_null() {
        JsOptions::default()
    } else {
        // serde-wasm-bindgen reads only the declared fields, so `deny_unknown_fields` never fires: check the keys
        // here, so a misspelt option is an error rather than silently ignored.
        for key in Object::keys(&Object::from(options.clone())).iter() {
            let key = key.as_string().unwrap_or_default();
            if !OPTION_KEYS.contains(&key.as_str()) {
                return Err(error(&format!(
                    "triangulate options: unknown option '{key}' (expected one of {})",
                    OPTION_KEYS.join(", ")
                )));
            }
        }
        serde_wasm_bindgen::from_value(options)
            .map_err(|e| error(&format!("triangulate options: {e}")))?
    };
    let d = MeshOptions::default();
    let order = match js.order {
        None | Some(1) => Order::Tri3,
        Some(2) => Order::Tri6,
        Some(o) => return Err(error(&format!("order must be 1 or 2, not {o}"))),
    };
    let segment_splitting = match js.fix_segments {
        None | Some(serde_json_like::Fix::None) => SegmentSplitting::Split,
        Some(serde_json_like::Fix::Boundary) => SegmentSplitting::KeepBoundary,
        Some(serde_json_like::Fix::All) => SegmentSplitting::KeepAll,
    };
    Ok(MeshOptions {
        min_angle: js.min_angle.unwrap_or(d.min_angle),
        size: js.size,
        max_area: js.max_area,
        sources: js.sources,
        gradation: js.gradation.unwrap_or(d.gradation),
        segment_splitting,
        fixed_encroachment: js.fixed_encroachment.unwrap_or(d.fixed_encroachment),
        placement: js.placement.unwrap_or(d.placement),
        smoothing: js.smoothing.unwrap_or(d.smoothing),
        order,
        convex_hull: js.convex_hull.unwrap_or(d.convex_hull),
        max_added_points: js.max_added_points.unwrap_or(d.max_added_points),
        merge_tolerance: js.merge_tolerance.unwrap_or(d.merge_tolerance),
    })
}

fn set(obj: &Object, key: &str, value: &JsValue) -> Result<(), JsValue> {
    Reflect::set(obj, &key.into(), value).map(|_| ())
}

/// Triangulate a planar straight-line graph. See the `TriangulateInput`/`TriangulateOptions`/`TriangulateOutput`
/// TypeScript definitions. Throws an `Error` whose `detail` is the tagged `MeshError` (`{ kind, ... }`) when the
/// input is invalid or meshing fails.
#[wasm_bindgen(skip_typescript)]
pub fn triangulate(input: JsValue, options: JsValue) -> Result<JsValue, JsValue> {
    let pslg = read_input(&input)?;
    let opts = read_options(options)?;
    let mesh = carapace_mesh2d::triangulate(&pslg, &opts).map_err(|e| {
        let err = js_sys::Error::new(&e.to_string());
        if let Ok(detail) = serde_wasm_bindgen::to_value(&e) {
            let _ = Reflect::set(&err, &"detail".into(), &detail);
        }
        JsValue::from(err)
    })?;
    let out = Object::new();
    let flat: Vec<f64> = mesh.points.iter().flatten().copied().collect();
    set(&out, "pointlist", &Float64Array::from(flat.as_slice()))?;
    set(
        &out,
        "pointmarkerlist",
        &Int32Array::from(mesh.point_markers.as_slice()),
    )?;
    set(
        &out,
        "trianglelist",
        &Uint32Array::from(mesh.triangles.as_slice()),
    )?;
    set(&out, "numberofcorners", &mesh.nodes_per_triangle.into())?;
    set(
        &out,
        "triangleattributelist",
        &Int32Array::from(mesh.triangle_attributes.as_slice()),
    )?;
    set(
        &out,
        "neighborlist",
        &Int32Array::from(mesh.neighbors.as_slice()),
    )?;
    let segs: Vec<u32> = mesh.segments.iter().flatten().copied().collect();
    set(&out, "segmentlist", &Uint32Array::from(segs.as_slice()))?;
    set(
        &out,
        "segmentmarkerlist",
        &Int32Array::from(mesh.segment_markers.as_slice()),
    )?;
    set(
        &out,
        "pointNodes",
        &Uint32Array::from(mesh.point_nodes.as_slice()),
    )?;
    let mut offsets = Vec::with_capacity(mesh.segment_nodes.len() + 1);
    let mut nodes = Vec::new();
    offsets.push(0u32);
    for list in &mesh.segment_nodes {
        nodes.extend_from_slice(list);
        offsets.push(nodes.len() as u32);
    }
    let sn = Object::new();
    set(&sn, "offsets", &Uint32Array::from(offsets.as_slice()))?;
    set(&sn, "nodes", &Uint32Array::from(nodes.as_slice()))?;
    set(&out, "segmentNodes", &sn)?;
    let ser = serde_wasm_bindgen::Serializer::json_compatible();
    use serde::Serialize;
    set(&out, "quality", &mesh.quality.serialize(&ser)?)?;
    set(&out, "preprocessing", &mesh.preprocessing.serialize(&ser)?)?;
    Ok(out.into())
}
