//! The `wasm_bindgen` boundary for `input_v1` (`CarapaceInputV1`
//! decode/`Session`) API. First pass: a real JS object/array, deserialized
//! via `serde-wasm-bindgen`, not yet the transferable-typed-array wire
//! format intended for `postMessage` — see
//! `input_v1`'s module doc comment for why that's deferred. This is
//! enough to drive `decode`/`Session::advance` from real JS (or `pysees`)
//! code end to end; the zero-copy transfer optimization can replace
//! `serde-wasm-bindgen`'s JSON-ish decoding later without changing this
//! module's shape (`decodeInput` in, `WasmSession` methods out).
//! `Ts<T>` connects signatures to generated TypeScript definitions while
//! keeping data conversion fallible inside the function body.

use tsify::{Ts, Tsify};
use wasm_bindgen::prelude::*;

use carapace_input::building::{self, BuildingSpec, ExpandOptions, Expansion, UpAxis};
use carapace_input::input_v1::{self, CarapaceInputV1};
use carapace_input::material_probe::{
    MaterialProbe, MaterialProbeConfig, MaterialProbeError, MaterialProbeResponse,
};
use carapace_input::section_probe::{
    AxialExtremes, Factoring, IsolinePoint, IsolineRequest, IsolineResult, MomentCurvatureRequest,
    MomentCurvatureResult, SectionProbe, SectionProbeConfig, SectionProbeError, SectionResponse,
};

/// Opaque handle to a decoded, steppable analysis session — the `Session`
/// enum itself can't cross the boundary directly, since `wasm_bindgen`
/// requires an exported type to be a plain struct.
#[wasm_bindgen]
pub struct WasmSession(input_v1::Session);

/// Decodes a `CarapaceInputV1`-shaped JS value (see `input_v1`'s table
/// doc comments for the exact field names — `#[serde(rename_all =
/// "camelCase")]` throughout) into a steppable [`WasmSession`]. Rejects
/// with a `{ kind: "...", ... }`-shaped JS error object on any
/// [`input_v1::DecodeError`], the same tagged shape a Rust caller would
/// match on.
#[wasm_bindgen(js_name = decodeInput)]
pub fn decode_input(value: Ts<CarapaceInputV1>) -> Result<WasmSession, JsValue> {
    let input: CarapaceInputV1 = value
        .to_rust()
        .map_err(|error| JsValue::from_str(&format!("malformed CarapaceInputV1: {error}")))?;
    let session = input_v1::decode(input).map_err(to_js_error)?;
    Ok(WasmSession(session))
}

#[wasm_bindgen]
impl WasmSession {
    /// See `input_v1::Session::advance`. Returns a `{ done, stageComplete, stepsTaken,
    /// loadFactor, error, recorderSamples, bulkBatches, ... }` object. `recorderSamples` holds only the
    /// scalar samples this call produced (results-storage-indexeddb.md's `recorderBatch`es, packed into one
    /// object of typed arrays), not the whole run's history. There is no separate "samples so far"
    /// accessor: a caller that needs the full history accumulates them itself. `recorderSamples`' arrays
    /// and each of `bulkBatches`' `progress` and `values` are typed arrays, each on its own buffer, so a
    /// worker can transfer them to the main thread without a copy. One JS object per call, whatever the
    /// recorder count: an object (or array) per recorder or per sample costs more than the analysis with
    /// tens of thousands of recorders.
    pub fn advance(&mut self, step_budget: u32) -> Result<Ts<input_v1::StepOutcome>, JsValue> {
        let mut outcome = self.0.advance(step_budget);
        // Bulk frames are the one large payload: leave them out of the serde pass and attach them
        // as `Float64Array`s, each a fresh buffer the caller can transfer.
        let bulk_batches = std::mem::take(&mut outcome.bulk_batches);
        let samples = std::mem::take(&mut outcome.recorder_samples);
        let js: JsValue = Tsify::into_js(&outcome)
            .map_err(|error| JsValue::from_str(&error.to_string()))?
            .into();
        let packed = js_sys::Object::new();
        js_sys::Reflect::set(
            &packed,
            &"stageIndex".into(),
            &(samples.stage_index as f64).into(),
        )?;
        let indices = [
            ("recorderIndex", &samples.recorder_index),
            ("firstSample", &samples.first_sample),
            ("offsets", &samples.offsets),
        ];
        for (key, data) in indices {
            let array = js_sys::Uint32Array::from(data.as_slice());
            js_sys::Reflect::set(&packed, &key.into(), &array)?;
        }
        for (key, data) in [("progress", &samples.progress), ("values", &samples.values)] {
            let array = js_sys::Float64Array::from(data.as_slice());
            js_sys::Reflect::set(&packed, &key.into(), &array)?;
        }
        js_sys::Reflect::set(&js, &"recorderSamples".into(), &packed)?;
        let batches = js_sys::Array::new();
        for batch in &bulk_batches {
            let object = js_sys::Object::new();
            let numbers = [
                ("recorderIndex", batch.recorder_index as f64),
                ("stageIndex", batch.stage_index as f64),
                ("firstSample", f64::from(batch.first_sample)),
                ("elements", f64::from(batch.elements)),
                ("points", f64::from(batch.points)),
                ("components", f64::from(batch.components)),
            ];
            for (key, value) in numbers {
                js_sys::Reflect::set(&object, &key.into(), &value.into())?;
            }
            let arrays = [("progress", &batch.progress), ("values", &batch.values)];
            for (key, data) in arrays {
                let array = js_sys::Float64Array::from(data.as_slice());
                js_sys::Reflect::set(&object, &key.into(), &array)?;
            }
            batches.push(&object);
        }
        js_sys::Reflect::set(&js, &"bulkBatches".into(), &batches)?;
        Ok(Ts::new_unchecked(js))
    }

    /// Frequencies, mode shapes and participation of every `Modal` stage finished so far
    /// (`{ stages: ModalStageResult[] }`); empty until a modal stage completes. Read it after
    /// `advance` reports `done`, or whenever a stage has completed.
    #[wasm_bindgen(js_name = modalResults)]
    pub fn modal_results(&self) -> Result<Ts<input_v1::ModalResultsReport>, JsValue> {
        self.0
            .modal_results()
            .into_ts()
            .map_err(|error| JsValue::from_str(&error.to_string()))
    }

    /// What decoding resolved: the embedded-bar segment table and each bar group's TCM/POM
    /// routing and crack spacing (`{ embeddedBars: EmbeddedBarGroup[] }`). Available right after
    /// `decodeInput`; empty when the model has no `embeddedBars`.
    #[wasm_bindgen(js_name = modelOutput)]
    pub fn model_output(&self) -> Result<Ts<input_v1::ModelOutput>, JsValue> {
        self.0
            .model_output()
            .clone()
            .into_ts()
            .map_err(|error| JsValue::from_str(&error.to_string()))
    }

    /// The `AnalysisSequence` stage id `advance` is currently in (or, once
    /// done, whichever stage stopped it) — `undefined` once every stage has
    /// completed.
    #[wasm_bindgen(js_name = currentStageId)]
    pub fn current_stage_id(&self) -> Option<String> {
        self.0.current_stage_id().map(str::to_owned)
    }
}

/// Expands a `BuildingSpec` into an ordinary `CarapaceInputV1` (without a sequence) and the index map of what was
/// generated (`{ input, map }`, see `building::expand` and `docs/building.md`). `up` is `"y"` (plan x-z, the
/// default convention) or `"z"` (plan x-y, elevations along +Z). Rejects with `{ kind: "invalidBuilding", reason }`.
#[wasm_bindgen(js_name = expandBuilding)]
pub fn expand_building(spec: Ts<BuildingSpec>, up: Ts<UpAxis>) -> Result<Ts<Expansion>, JsValue> {
    let spec: BuildingSpec = spec
        .to_rust()
        .map_err(|error| JsValue::from_str(&format!("malformed BuildingSpec: {error}")))?;
    let up: UpAxis = up.to_rust().map_err(|error| {
        JsValue::from_str(&format!("malformed up axis (\"y\" or \"z\"): {error}"))
    })?;
    let expansion = building::expand(&spec, &ExpandOptions { up }).map_err(|error| {
        #[derive(serde::Serialize)]
        struct Detail<'a> {
            kind: &'a str,
            reason: String,
        }
        serde_wasm_bindgen::to_value(&Detail {
            kind: "invalidBuilding",
            reason: error.to_string(),
        })
        .unwrap_or_else(|_| JsValue::from_str(&error.to_string()))
    })?;
    expansion
        .into_ts()
        .map_err(|error| JsValue::from_str(&error.to_string()))
}

fn to_js_error(error: input_v1::DecodeError) -> JsValue {
    serde_wasm_bindgen::to_value(&error).unwrap_or_else(|_| {
        JsValue::from_str("decode error (failed to serialize DecodeError itself)")
    })
}

/// Opaque handle to a persistent uniaxial material probe (`material_probe`).
/// Material state persists across `applyStrain` calls; cancel between points
/// by simply not calling it again.
#[wasm_bindgen]
pub struct WasmMaterialProbe(MaterialProbe);

#[wasm_bindgen(js_name = createMaterialProbe)]
pub fn create_material_probe(
    config: Ts<MaterialProbeConfig>,
) -> Result<WasmMaterialProbe, JsValue> {
    let config: MaterialProbeConfig = config
        .to_rust()
        .map_err(|error| JsValue::from_str(&format!("malformed MaterialProbeConfig: {error}")))?;
    MaterialProbe::new(&config)
        .map(WasmMaterialProbe)
        .map_err(probe_error)
}

#[wasm_bindgen]
impl WasmMaterialProbe {
    /// Imposes the strain and returns `{ strain, stress }`; rejects with a
    /// `{ kind, ... }` `MaterialProbeError`.
    #[wasm_bindgen(js_name = applyStrain)]
    pub fn apply_strain(&mut self, target: f64) -> Result<Ts<MaterialProbeResponse>, JsValue> {
        let response = self.0.apply_strain(target).map_err(probe_error)?;
        response
            .into_ts()
            .map_err(|error| JsValue::from_str(&error.to_string()))
    }

    pub fn reset(&mut self) -> Result<(), JsValue> {
        self.0.reset().map_err(probe_error)
    }
}

fn probe_error(error: MaterialProbeError) -> JsValue {
    serde_wasm_bindgen::to_value(&error)
        .unwrap_or_else(|_| JsValue::from_str("material probe error"))
}

/// Opaque handle to a fiber-section probe (`section_probe`). Evaluation is stateless: nothing here commits
/// material history, so the same strain state always returns the same resultants.
#[wasm_bindgen]
pub struct WasmSectionProbe(SectionProbe);

#[wasm_bindgen(js_name = createSectionProbe)]
pub fn create_section_probe(config: Ts<SectionProbeConfig>) -> Result<WasmSectionProbe, JsValue> {
    let config: SectionProbeConfig = config
        .to_rust()
        .map_err(|error| JsValue::from_str(&format!("malformed SectionProbeConfig: {error}")))?;
    SectionProbe::new(&config)
        .map(WasmSectionProbe)
        .map_err(section_error)
}

fn section_error(error: SectionProbeError) -> JsValue {
    serde_wasm_bindgen::to_value(&error)
        .unwrap_or_else(|_| JsValue::from_str("section probe error"))
}

fn read_factoring(factoring: Option<Ts<Factoring>>) -> Result<Option<Factoring>, JsValue> {
    factoring
        .map(|f| {
            f.to_rust()
                .map_err(|error| JsValue::from_str(&format!("malformed Factoring: {error}")))
        })
        .transpose()
}

fn ts_error(error: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&error.to_string())
}

#[wasm_bindgen]
impl WasmSectionProbe {
    /// `{ n, mz, my, m2, m3 }` at `(eps0, kz, ky)`; strain is `eps0 - y kz + z ky`.
    pub fn evaluate(&self, eps0: f64, kz: f64, ky: f64) -> Result<Ts<SectionResponse>, JsValue> {
        self.0.evaluate(eps0, kz, ky).into_ts().map_err(ts_error)
    }

    /// `(eps0, kz, ky)` triples in, `(n, mz, my)` triples out; with `withGroups` each state also returns the
    /// per-group `(n, mz, my)` after the total.
    #[wasm_bindgen(js_name = evaluateBatch)]
    pub fn evaluate_batch(&self, states: &[f64], with_groups: bool) -> Vec<f64> {
        self.0.evaluate_batch(states, with_groups)
    }

    /// Stress of probe material `index` at each strain.
    #[wasm_bindgen(js_name = materialStress)]
    pub fn material_stress(&self, index: usize, strains: &[f64]) -> Vec<f64> {
        self.0.material_stress(index, strains)
    }

    /// `[strain, stress]` for every fiber, flattened.
    #[wasm_bindgen(js_name = fiberResponses)]
    pub fn fiber_responses(&self, eps0: f64, kz: f64, ky: f64) -> Vec<f64> {
        self.0.fiber_responses(eps0, kz, ky)
    }

    #[wasm_bindgen(js_name = fiberCount)]
    pub fn fiber_count(&self) -> usize {
        self.0.fiber_count()
    }

    #[wasm_bindgen(js_name = groupCount)]
    pub fn group_count(&self) -> usize {
        self.0.group_count()
    }

    /// `(eps0, kz, ky)` for every (angle, profile) pair, angles outermost; `profiles` is `(et, eb)` pairs.
    #[wasm_bindgen(js_name = profileStates)]
    pub fn profile_states(&self, angles: &[f64], profiles: &[f64]) -> Result<Vec<f64>, JsValue> {
        self.0
            .profile_states(angles, profiles)
            .map_err(section_error)
    }

    /// Maximum compressive and tensile axial force over uniform strain in `[-maxStrain, maxStrain]`.
    #[wasm_bindgen(js_name = axialExtremes)]
    pub fn axial_extremes(&self, max_strain: f64) -> Result<Ts<AxialExtremes>, JsValue> {
        self.0
            .axial_extremes(max_strain)
            .map_err(section_error)?
            .into_ts()
            .map_err(ts_error)
    }

    /// Samples the PMM boundary for `solveIsolines`; returns the number of sampled states.
    #[wasm_bindgen(js_name = buildGrid)]
    pub fn build_grid(
        &mut self,
        angles: &[f64],
        profiles: &[f64],
        factoring: Option<Ts<Factoring>>,
    ) -> Result<usize, JsValue> {
        let factoring = read_factoring(factoring)?;
        self.0
            .build_grid(angles, profiles, factoring)
            .map_err(section_error)
    }

    /// `buildGrid` that also returns the `sampleStates` rows of the same states, from one sweep over the fibers.
    #[wasm_bindgen(js_name = buildGridSampled)]
    pub fn build_grid_sampled(
        &mut self,
        angles: &[f64],
        profiles: &[f64],
        factoring: Option<Ts<Factoring>>,
    ) -> Result<Vec<f64>, JsValue> {
        let factoring = read_factoring(factoring)?;
        self.0
            .build_grid_rows(angles, profiles, factoring, true)
            .map(|(_, rows)| rows)
            .map_err(section_error)
    }

    /// Every (angle, profile) state, angles outermost, as rows of `STATE_STRIDE` (11) numbers: nominal
    /// `n, m2, m3`, factored `n, m2, m3`, `phi`, `epsT`, `c` (NaN where undefined), and the profile's `et, eb`.
    #[wasm_bindgen(js_name = sampleStates)]
    pub fn sample_states(
        &self,
        angles: &[f64],
        profiles: &[f64],
        factoring: Option<Ts<Factoring>>,
    ) -> Result<Vec<f64>, JsValue> {
        let factoring = read_factoring(factoring)?;
        self.0
            .sample_states(angles, profiles, factoring.as_ref())
            .map_err(section_error)
    }

    /// `[min, max]` axial force over the sampled grid, or empty before `buildGrid`.
    #[wasm_bindgen(js_name = gridAxialRange)]
    pub fn grid_axial_range(&self, factored: bool) -> Vec<f64> {
        self.0
            .grid_axial_range(factored)
            .map(|(lo, hi)| vec![lo, hi])
            .unwrap_or_default()
    }

    /// The state of strain profile `(et, eb)` whose moment lies along `alpha`, or null if none does. The point's
    /// indices are zero.
    #[wasm_bindgen(js_name = solveProfile)]
    pub fn solve_profile(
        &self,
        et: f64,
        eb: f64,
        alpha: f64,
        factoring: Option<Ts<Factoring>>,
    ) -> Result<Option<Ts<IsolinePoint>>, JsValue> {
        let factoring = read_factoring(factoring)?;
        self.0
            .solve_profile_at_moment_angle(et, eb, alpha, factoring.as_ref())
            .map_err(section_error)?
            .map(|point| point.into_ts().map_err(ts_error))
            .transpose()
    }

    #[wasm_bindgen(js_name = solveIsolines)]
    pub fn solve_isolines(
        &self,
        request: Ts<IsolineRequest>,
    ) -> Result<Ts<IsolineResult>, JsValue> {
        let request: IsolineRequest = request
            .to_rust()
            .map_err(|error| JsValue::from_str(&format!("malformed IsolineRequest: {error}")))?;
        IsolineResult {
            points: self.0.solve_isolines(&request).map_err(section_error)?,
        }
        .into_ts()
        .map_err(ts_error)
    }

    #[wasm_bindgen(js_name = momentCurvature)]
    pub fn moment_curvature(
        &self,
        request: Ts<MomentCurvatureRequest>,
    ) -> Result<Ts<MomentCurvatureResult>, JsValue> {
        let request: MomentCurvatureRequest = request.to_rust().map_err(|error| {
            JsValue::from_str(&format!("malformed MomentCurvatureRequest: {error}"))
        })?;
        self.0
            .moment_curvature(&request)
            .map_err(section_error)?
            .into_ts()
            .map_err(ts_error)
    }
}
