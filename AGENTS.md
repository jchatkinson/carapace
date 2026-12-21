# Carapace

A from-scratch Rust finite-element engine compiled to WebAssembly, covering the subset of OpenSees/Xara
features that its frontend, [PySees](../pysees), needs. Runs in a browser Web Worker. Not a port of OpenSees.
Feature list: `README.md`.

## Layout

Cargo workspace of six crates (plus `py/`):

- `core/` (`carapace-core`): the native engine. `model/` (domain, nodes, elements, materials, sections,
  constraints, load patterns) and `analysis/` (solvers, integrators, algorithms, arc-length, modal, transient).
  Plain Rust, no wasm dependencies. Tests in `core/tests/`, benchmarks in `core/examples/`.
- `input/` (`carapace-input`): the model-from-data layer, native-first with no wasm dependencies. `input_v1/`
  decodes the JSON wire format (`CarapaceInputV1`) into a core `Domain` and analysis sequence and runs it as a
  steppable `Session`; also `material_probe.rs` (unit zero-length spring for PySees' Material Preview),
  `section_probe/` and result/recorder streaming. The `tsify` feature adds TypeScript derives (only
  `carapace-wasm` enables it). Tests in `input/tests/`.
- `mesh2d/` (`carapace-mesh2d`): the 2D mesher (constrained Delaunay triangulation, refinement to a minimum angle
  and a size field, regions and holes, node maps). Plain Rust, independent of `carapace-core`. Plan, measurements and
  open items: `docs/mesh2d-plan.md`. Tests in `mesh2d/tests/`, benchmark in `mesh2d/examples/bench.rs`.
- `areamesh/` (`carapace-areamesh`): meshing of 3D area objects into shells and division of members (`mesh_areas`,
  methods `grid`, `free` by mesh2d, `auto`), and re-meshing of shells (`subdivide_shells`). Pure geometry in indices;
  no `carapace-core` dependency. `grid` and `subdivide_shells` are ports of PySees' `autoMesh.ts` and `meshShells.ts`
  kept identical to them: `areamesh/tests/fixtures/` and `tests/shell_fixtures/` were exported from PySees
  (`areamesh/tests/export/README.md`). Plan: `docs/areamesh-plan.md`.
- `wasm-bridge/` (`carapace-wasm`): only the wasm-bindgen boundary (`boundary.rs`) over `carapace-input` and
  `mesh.rs` (`triangulate`, Triangle-style field names) over `carapace-mesh2d`, `areamesh.rs` (`meshAreas`, `subdivideShells`) over
  `carapace-areamesh`, plus the TypeScript smoke tests in
  `wasm-bridge/tests/`. Plan for native frontends:
  `docs/native-api-plan.md`.
- `cli/` (`carapace-cli`): the `carapace` binary (`validate`, `run`, `schema`, `expand`, `mesh`, `mesh-areas`, `subdivide-shells`; JSON in, JSON out). See
  `docs/native-api.md`. Example models in `examples/models/`.
- `py/` (`carapace-fe`): the Python package (PyO3 + maturin, its own Cargo workspace, excluded from `cargo test`). Its API follows OpenSeesPy; every deviation is listed in `docs/python-api.md` and must stay listed.
  Tests: `cd py && maturin develop && pytest tests`.

Other directories: `docs/` (design and wire-format docs), `comparison/` (Python harness vs real OpenSeesPy,
uses `comparison/.venv`), `pkg/` and `pkg-web/` (generated wasm-bindgen output, gitignored).

## Docs to read first

- `docs/architecture.md`: Domain, element interface, DOF activation, constraints, how to add an element or a
  wire table. Follow its checklists.
- `docs/input-format.md`: the wire format. Keep it in sync with any change to `input_v1`.
- `docs/algorithms.md`, `docs/arclength.md`: solution algorithms.
- `docs/wasm-performance.md`: wasm build flags and the measurements behind them. Read before touching the build;
  `wasm-opt` was measured slower, so do not add it back.

## Rules

- 2D (ndm=2, 3 DOF) and 3D (ndm=3, 6 DOF) share one const-generic implementation (`Domain` / `Domain3`).
  Share assembly, numbering, constraints and the analysis layer; split leaf elements whose kinematics differ.
  See "When to share and when to split" in `architecture.md`.
- Element catalogs are closed enums: no `dyn`, no heap allocation in the assembly loop. Generic code bounds node ids
  with `NodeKey` (`slotmap::Key + Send + Sync`), not bare `Key`, so the threaded assembly can share a `Domain`.
- `parallel` is a native-only feature of `carapace-core`/`carapace-input`; never enable it for wasm. Threaded results must
  stay bit-identical to serial (scatter in element order).
- `dof_mask` must declare exactly the slots an element stiffens. Never read state through `equation_of`; use
  `Domain::dof_terms` / `Domain::value_at`.
- Unsupported or invalid input must surface as an error (`ModelError`, `DecodeError`), never be silently
  dropped or degraded. PySees turns these into user-facing diagnostics.
- Any change to the wire format (`input_v1`) must be mirrored by PySees: its `CarapaceInputV1` type
  (`../pysees/src/app/types/carapaceInputV1.ts`) and compiler (`src/app/lib/carapace/compileInputV1.ts`).
- Results must agree with OpenSees. Cross-check new elements and materials against OpenSeesPy where one
  exists (a deliberate, documented exception: elastic-beam `PDelta` uses the consistent geometric stiffness,
  see `docs/python-api.md`); PySees also runs `carapaceVsOpenSees.test.ts` against the bundled wasm.
- 2D/3D, not "planar"/"spatial", in prose and docs. (Some existing file names use `spatial`; leave them.)
- Keep code compact and match the surrounding style. Run `cargo fmt` and `cargo clippy`.

## Commands

```
cargo test                                   # all native tests (core + input)
cargo test -- --include-ignored             # plus the slow CSFM runs (as CI does)
cargo test -p carapace-core --test elements   # one integration test binary (elements, analysis, dynamics, constraints, continuum, materials; input: wire)
cargo build -p carapace-wasm --target wasm32-unknown-unknown --release
```

Integration tests are one binary per area (`tests/<area>/main.rs` plus a module per feature):
`core/tests/{elements,analysis,dynamics,constraints,continuum,materials}` and `input/tests/wire`
(shared builders in `wire/common.rs`). Add a test to the module for its feature and give 2D and 3D cases
to the same module. Each file's `//!` header says what it verifies and against which reference.
A test that takes more than a few seconds in a debug build is `#[ignore = "slow …"]` so plain `cargo test` stays
fast; CI runs everything with `--include-ignored`. Today that is the two CSFM deep-beam arc-length runs
(`core/tests/csfm/arclength.rs`) and the CSFM span beam (`input/tests/wire/span_beam.rs`); run them after
touching CSFM, the arc-length integrator or the solver.
The docs site publishes a test report (`docs-site/gen_tests.py`) built from `cargo test` output plus each test's `///` doc comment
and its file's `//!` header, so describe what a test checks, its reference and its tolerance there.
The benchmark page (`docs-site/gen_benchmarks.py`) renders `docs-site/benchmarks/*.json`, which are committed. They depend on
the machine and need OpenSeesPy (and Node, for the Carapace-Wasm row), so CI does not run them: regenerate with
`comparison/.venv/bin/python comparison/run_benchmarks.py [--only ID]` (add new benchmarks to `BENCHMARKS` there) and commit the JSON. Each benchmark's picture (`docs-site/benchmarks/<id>.webp`) is a PySees screenshot of the script
`comparison/benchmark_scripts.py` writes, taken with `../pysees/scripts/screenshot-model.mjs`.

The wasm build is `scripts/build-wasm.sh` (cargo with simd128, `wasm-bindgen --target web`; no `wasm-opt`, which measured slower; see `docs/wasm-performance.md`). CI and PySees both use it. PySees runs it via `../pysees/scripts/build-carapace.sh` (which then copies the output into `src/app/carapace/wasm`). Rebuild and copy it after any
change PySees should see. `comparison/check_refactor.sh` checks numerical output against recorded baselines
(`comparison/baseline/`) and should show no drift after a refactor.
