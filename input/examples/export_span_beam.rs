//! Writes the CSFM span-beam wire input and its native run to `comparison/out/` for
//! `comparison/wasm_span_beam.mjs`, which replays the input through the built `pkg/` under Node.
//! The model is the one `tests/wire/span_beam.rs` checks native vs wire, bit for bit.
//!
//! Run: `cargo run -p carapace-input --example export_span_beam`.

#[path = "../tests/wire/span_beam/model.rs"]
mod model;

use serde_json::{json, Value};

fn main() {
    let fx = model::fixture();
    let out = format!("{}/../comparison/out", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&out).unwrap();
    let frames: Vec<Value> = model::run_native(&fx)
        .iter()
        .map(|frame| {
            json!({
                "displacements": frame.displacements, "strain": frame.strain,
                "stress": frame.stress, "kc2": frame.kc2, "barForce": frame.bar_force,
                "barStrain": frame.bar_strain, "barStress": frame.bar_stress,
                "barRuptured": frame.bar_ruptured,
                "limit": frame.limit.map(|(utilization, kind, element_kind, element_index)| json!({
                    "utilization": utilization, "kind": kind, "elementKind": element_kind,
                    "elementIndex": element_index,
                })),
            })
        })
        .collect();
    let write = |name: &str, value: &Value| {
        let path = format!("{out}/{name}");
        std::fs::write(&path, serde_json::to_string(value).unwrap()).unwrap();
        println!("wrote {path}");
    };
    write(
        "span_beam_wire.json",
        &serde_json::to_value(model::wire_input(&fx)).unwrap(),
    );
    write("span_beam_native.json", &Value::Array(frames));
}
