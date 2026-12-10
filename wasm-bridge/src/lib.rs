//! JavaScript interface to the Carapace engine.
//! Binding glue and TypeScript definitions are generated during the wasm build.
//! The model layer itself (wire format, decode, sessions, probes) lives in `carapace-input`; the 2D mesher in
//! `carapace-mesh2d` (`mesh.rs`).

mod boundary;
mod mesh;
pub use boundary::{
    create_material_probe, create_section_probe, decode_input, WasmMaterialProbe, WasmSectionProbe,
    WasmSession,
};
pub use mesh::triangulate;
