# Carapace

[![CI](https://github.com/jchatkinson/carapace/actions/workflows/ci.yml/badge.svg)](https://github.com/jchatkinson/carapace/actions/workflows/ci.yml)

A thin, curated, WebAssembly-ready finite element analysis engine, written
in Rust, covering the subset of structural element formulations, material
models, and analysis types actually used in practice by
[pysees](../pysees), Carapace's companion frontend. It's designed from day
one to run efficiently inside a browser Web Worker as a `.wasm` module.

Carapace is heavily inspired by [OpenSees](https://opensees.berkeley.edu/) /
[Xara](https://xara.so) but is not a port of either — it's a from-scratch
reimplementation.

## Features

Both a 2D (`ux, uy, rz`) and 3D (`ux, uy, uz, rx, ry, rz`) execution
profile exist side by side as one generic implementation (const-generic
over `NDIM`/`NDOF`), not a hand-duplicated second engine — see each
element/section entry below for which profile(s) it covers. The structure and
how to extend it are described in [`docs/architecture.md`](docs/architecture.md).

**Elements**
- [x] Truss (2D + 3D)
- [x] ZeroLength — per-DOF materials and Coulomb friction coupling (2D + 3D), with optional
  OpenSees-style `-orient` local axes (default: global axes)
- [x] ElasticBeamColumn — axial, bending, torsion, `Linear`/`PDelta`
  transforms (2D + 3D); `PDelta` uses the consistent geometric stiffness (exact beam-column result,
  about 1% from OpenSees' simplified `PDelta` per element)
- [x] End moment releases on ElasticBeamColumn (OpenSees `-release`, `-releasez`, `-releasey`), by static condensation
- [x] Shear deformation on ElasticBeamColumn (OpenSees `ElasticTimoshenkoBeam2d/3d`): input `shear` rows (`avy`, `avz` in 3D, `g` in 2D, `geomNonlinear`); the transformation geometry is ignored when present, as in OpenSees
- [x] Rigid joint offsets (`-jntOffset`) on elastic and displacement-based fiber beam-columns, `Linear`/`PDelta` (2D + 3D)
- [x] DispBeamColumn — fiber-discretized, displacement-based (2D uniaxial,
  3D biaxial)
- [x] Tri3 (constant strain) and Quad4 (full 2x2 or enhanced incompatible-mode)
  plane-stress/plane-strain continuum elements (2D), with isotropic and orthotropic
  `PlaneMaterial`s, body, edge-traction and edge-pressure loads, and Gauss-point recorders
- [x] Shell4 (MITC4 flat shell), Shell3 (DKT/Allman flat triangle) and ShellT3 (shear-deformable ANDeS/MITC3 triangle),
  `ElasticMembranePlate` section; 3D: nodal, pressure and self-weight loads, static and modal (lumped mass), resultant
  recorders; match OpenSees `ShellMITC4` / `ShellDKGT` / `ASDShellT3`
- [x] Shell stiffness modifiers (ETABS-style `f11 f22 f12 m11 m22 m12 v13 v23`) on `ElasticMembranePlate`, scaling the
  individual terms of the section `D`. Matches OpenSees only in the uniform case (see `docs/input-format.md`)
- [x] ZeroLengthSection — fiber section with optional independent springs (2D + 3D)
- [x] ForceBeamColumn — fiber-discretized, force-based/flexibility method
  (2D uniaxial, 3D biaxial)
- [x] StudWall — 2D and vertical-plane 3D light-frame wall macro-element (studs, plates, openings with headers, jacks and cripples,
  condensed onto corner and station nodes) for gravity takedowns and segmented shear-wall design: per-pier
  sheathing law (linear, CSA O86 nail slip, or any uniaxial material), M/jd chord forces, internal
  foundation bearing. Core Rust API only for now; see [`docs/stud-wall.md`](docs/stud-wall.md)
- [x] Floor zone of the stud wall — the floor or roof depth carried at the wall top (bay shear fields, rim axial
  force, rigid posts), so walls span storey grid to storey grid; bearing and hold-down links between walls are
  external `ZeroLength` elements; see [`docs/stud-wall.md`](docs/stud-wall.md#2a-floor-zone)
- [x] Diaphragm — 3D horizontal semi-rigid floor diaphragm with independent shear-panel bays and axial grid members.
  Core Rust API only; see [`docs/floors.md`](docs/floors.md)
- [x] One-way floor gravity transfer — rectangular area, line and point loads to wall and beam supports by
  simple-span statics or continuous-beam reactions. Core Rust API only; see [`docs/floors.md`](docs/floors.md)
- [x] Native 3D stacked stud-wall building builder — generated stations, anchorage, floor zones, diaphragms, floor
  transfer, and independent load-slot combinations; see [`docs/building.md`](docs/building.md)
- [x] 2D co-rotational transform (large-displacement geometry), valid through any number of turns: unlike OpenSees' `CorotCrdTransf2d`, the
  end rotations relative to the chord are kept in (-π, π], so a member whose chord turns past π (a cantilever rolled into a circle) still solves
- [ ] 3D co-rotational transform — scoped, deliberately shelved: unlike planar
  rotations (a single commuting scalar angle), 3D rotations don't commute, so
  an objective large-rotation formulation needs persistent per-element
  quaternion-tracked nodal state (updated at `commit`, not just a `Corotational2d`
  -style pure function of current position) plus a dense, easy-to-mis-sign
  analytic geometric-stiffness Hessian (Xara/OpenSees's `CorotCrdTransf3d` — its
  `T` matrix and five `ksigma1`–`ksigma5` blocks). More complexity than currently
  justified; revisit only if a real model needs large 3D frame rotations.
- [ ] Nonlinear torsion (3D frame torsion is a decoupled elastic `G*J` term
  today, not fiber-derived)

**Materials**
- [x] Elastic
- [x] ElasticPP (elastic-perfectly-plastic, with permanent set)
- [x] Gap (one-sided gap) / Ent (no-tension)
- [x] Anchorage (pier-end hold-down with slack and linear or O86 crushing bearing; wire material kind `anchorage`)
- [x] Steel01 (bilinear kinematic + isotropic hardening)
- [x] Steel02 (Menegotto-Pinto smooth transition curve)
- [x] Concrete01 (Kent-Scott-Park envelope, no tension)
- [x] Concrete02 (Concrete01 + linear tension softening)
- [x] Hysteretic (multi-linear pinching + damage backbone)
- [x] Pinching4 (four-point pinching + independent cyclic-damage rules)
- [x] Parallel / Series / MinMax (material combinators — composite
  stress/strain coupling and strain-bound failure wrapping over any of the
  above)

**Analysis**
- [x] DOF activation: a node DOF is an equation only if an element stiffens it, a
  constraint uses it as a master, it carries a mass, or it is fixed — truss-only
  nodes need no rotations fixed by hand, and a nodal load on a DOF nothing
  resists is reported as a model error instead of silently dropped
- [x] Static analysis: load control, displacement control; `Linear` and
  `Newton` (full/modified/initial-tangent, optional line search) algorithms
- [x] Arc-length continuation (`Integrator::ArcLength`): scaled spherical
  constraint, coupled displacement/load-factor Newton through load limits,
  softening and snap-back, adaptive radius with transactional cutbacks, stop
  criteria with exact landing, bifurcation diagnostics (design and
  verification in [`docs/arclength.md`](docs/arclength.md))
- [x] `ConvergenceTest::Combined`: per-equation force/moment equilibrium,
  with every Newton convergence check made at the accepted (post-update)
  state
- [x] Multi-phase/staged analysis with frozen (held-constant) load patterns
- [x] Modal analysis (Lanczos eigensolver)
- [x] Response spectrum analysis (each mode's peak response, as OpenSees `responseSpectrumAnalysis`)
- [x] Transient analysis (Newmark-β, Rayleigh damping, ground motion),
  including a Newton corrector (`TransientAnalysis::with_algorithm`) for
  nonlinear response driven dynamically — `Algorithm::Linear` (one
  effective-system solve per step, exact only for linear-material
  response) remains the default
- [x] `TangentStrategy` (current/reuse-at-step-start/initial-tangent),
  optional `LineSearch` (bisection/regula falsi), and `KrylovNewton`
  (stale-tangent + Krylov-subspace acceleration) — one shared iteration
  driver reused by both static and transient analysis (design in
  [`docs/algorithms.md`](docs/algorithms.md) §0–§6.1)
- [x] Sparse direct solver, with tangent-factorization caching
  (`SparseSolver::factor`/`SparseFactorization`) reused across iterations
  by `TangentStrategy::ReuseAtStepStart`/`Initial`
- [ ] Event-to-event stepping (design in
  [the archived algorithm design](docs/obsolete/algorithm-design.md) §9–§17,
  not yet implemented)

**Constraints**
- [x] `equal_dof` (2D + 3D)
- [x] General linear multi-point constraints (`u_slave = sum coeff * u_master`, chains
  resolved) and `rigid_link` (full rigid-body coupling with lever arm), 2D + 3D
- [x] Rigid diaphragm — 2D (identity alias) and 3D (true affine constraint
  with lever-arm coupling, not identity aliasing)

**wasm / browser boundary**
- [x] `CarapaceInputV1` wire format: input decoding plus a stepped
  `Session`/`advance` API, budget-driven for cooperative cancellation
- [x] `wasm_bindgen` boundary exposing `decodeInput`/`advance` as JS objects
  and arrays via `serde-wasm-bindgen`, with generated TypeScript definitions
- [ ] Zero-copy transferable-typed-array wire format for `postMessage` (the
  wasm→JS leg still converts to JS objects; the analysis-worker→storage-worker
  leg, entirely on the `pysees` side, is already a transferred `ArrayBuffer`)
- [x] Configurable `TangentStrategy`/`LineSearch`/`KrylovNewton` through
  `CarapaceInputV1`, for static and transient stages, using tagged algorithm objects.
  Transient stages default to linear analysis when `algorithm` is omitted.
  See [the JS solver configuration guide](docs/algorithms.md).
- [x] Arc-length stages (`integrator: { kind: "arcLength", ... }`) and
  `combined` convergence through `CarapaceInputV1`, with per-step
  continuation diagnostics in `StepOutcome.continuation`

**Meshing** — see [`docs/mesh2d-plan.md`](docs/mesh2d-plan.md)
- [x] 2D quality triangle mesher (`carapace-mesh2d`): constrained Delaunay triangulation of points and segments
  (crossings and points on segments split automatically), holes and region seeds, minimum angle, area bounds and a
  graded size field, frontal or off-centre point placement, smoothing, `tri3`/`tri6`, node maps per input point and
  segment. wasm `triangulate` with Triangle-style field names; `carapace mesh` on the CLI
- [x] Area meshing (`carapace-areamesh`, see [`docs/areamesh-plan.md`](docs/areamesh-plan.md)): 3D area objects
  with openings meshed per plane, conforming across planes that meet: `grid` (quads and triangles on lines along the
  plane's axes, a port of PySees' auto-mesh identical on its test models), `free` (triangles by `carapace-mesh2d` at
  the area's size, any edge direction) or `auto` (`grid` where everything is aligned, else `free`); members divided at
  crossings, at nodes on them, to a maximum length and at the mesh nodes of areas they lie in or cross. Shell
  subdivision (`subdivide_shells`, PySees' Edit › Mesh shells, identical on its test models). wasm `meshAreas` and
  `subdivideShells`; `carapace mesh-areas` and `carapace subdivide-shells` on the CLI
- [ ] All-quad free area meshes; a wire-format meshed-area table

**Results / persistence** — see
[`docs/results-storage-indexeddb.md`](docs/results-storage-indexeddb.md) for
the full design (IndexedDB-based, implemented on the `pysees` side, not
SQLite/OPFS)
- [x] Bounded, per-`advance()`-call recorder batches — the solver never
  retains a whole-run history in memory
- [x] IndexedDB storage worker: dense run-wide row layout, idempotent
  writes, interrupted-run reconciliation on reload
- [x] Analysis-worker ↔ storage-worker `MessageChannel` wiring with
  backpressure (bounded in-flight-byte budget)
- [x] Engine recorders: node displacement, velocity/acceleration, reactions,
  element local forces, and fiber stress/strain (2D + 3D)
- [x] Engine modal frequencies/shape components and transient time histories
  through per-call recorder batches
- [ ] pysees compiler/storage integration for recorders beyond displacement,
  modal/transient stages, and spatial models. The engine supports these;
  the frontend compiler currently emits planar static displacement runs only.
- [ ] Results UI beyond a minimal debug panel — paged queries work, but
  nothing yet consumes them for real plots or deformed-shape scrubbing
- [ ] Saved-run browsing, delete, and export UI (`deleteRun` and `queryResults`
  backend calls exist; export and a run-management UI remain unimplemented)

Superseded planning docs (the original milestone-by-milestone implementation
plan, the 3D-profile architecture rationale, the pysees handoff contract,
algorithm and friction derivations, and a rejected Turso storage alternative) live in
[`docs/obsolete/`](docs/obsolete/) — useful for the reasoning behind past
decisions, no longer maintained as living specs.

## Native use (CLI, Python, threads)

The same engine also runs natively, without a browser: `carapace validate|run|batch|schema|expand` takes the JSON
model and prints JSON; the Python package `carapace-fe` (`py/`) offers OpenSeesPy-style commands
(`ops.node(...)`, `ops.element(...)`, `ops.analyze(n)`, `ops.nodeDisp(...)`) over the same engine, with
numpy results and `run_many` for concurrent models. An optional `parallel` feature threads the element
assembly and large factorizations (never enabled for wasm; results do not depend on the thread count).
See [`docs/native-api.md`](docs/native-api.md) and [`docs/python-api.md`](docs/python-api.md).

## Workspace layout

```
carapace/
├── core/           # carapace-core: all FE logic. No wasm-bindgen dependency —
│                    compiles and tests identically on native and wasm32 targets.
├── input/           # carapace-input: wire format, input decoding, session API, probes (native + wasm)
├── mesh2d/          # carapace-mesh2d: 2D constrained Delaunay mesher (regions, holes, size field, tri3/tri6)
├── areamesh/        # carapace-areamesh: 3D area objects meshed into shells, members divided (PySees' auto-mesh)
├── wasm-bridge/     # carapace-wasm: the wasm-bindgen glue over carapace-input, carapace-mesh2d and carapace-areamesh
├── cli/             # carapace-cli: the `carapace` binary (validate, run, batch, schema, expand, mesh, mesh-areas,
│                    #   subdivide-shells)
├── py/              # carapace-fe: Python package (PyO3), OpenSeesPy-style commands (its own Cargo workspace)
└── docs/
    ├── architecture.md             # domain model, element interface, how to extend
    ├── algorithms.md               # current solver API and JS configuration
    ├── arclength.md                # arc-length continuation design record
    ├── native-api.md               # CLI, Python, threads, `Session::run` (native use)
    ├── python-api.md               # the OpenSeesPy-style Python commands and every deviation
    ├── results-storage-indexeddb.md # current results-persistence design (pysees side)
    ├── stud-wall.md                # stud-wall element user guide (usage, assumptions, limitations)
    ├── stud-wall-v1.md             # stud-wall implementation spec and verification
    ├── stud-wall-panel.md          # stud-wall background design and deferred features
    └── obsolete/                    # superseded planning docs, kept for history
```

## Building

```bash
# native (fast iteration, real debuggers, no browser/Node round-trip)
cargo test --workspace
cargo test --workspace -- --include-ignored   # plus the slow CSFM runs, as CI does

# one-time tool setup (wasm-bindgen must match Cargo.lock)
cargo install wasm-bindgen-cli --version 0.2.128 --locked

# build the shipped wasm: JS glue, TypeScript types and binary in pkg/ (loads under Node and browsers)
scripts/build-wasm.sh

# check the generated package through its application API (Node 22.18+)
node wasm-bridge/tests/boundary-smoke.ts
node wasm-bridge/tests/section-probe-smoke.ts   # section probe, against the CalcsApp-generated fixtures

# check the generated declarations and their use by the smoke test
npm exec --package=typescript -- tsc --strict --noEmit --target es2022 --lib esnext,dom \
  --module nodenext --resolveJsonModule wasm-bridge/tests/boundary-smoke.ts wasm-bridge/tests/section-probe-smoke.ts
```

The build is `--target web` (ES modules). A browser or worker initializes the module with the default
`init()` export before calling `decodeInput`; under Node, `comparison/load_wasm.mjs` loads the same files with
`initSync`.

Always verify a change on the native target first, wasm32 second — it
isolates logic bugs from platform/toolchain bugs faster than debugging
inside a wasm runtime directly.

`scripts/build-wasm.sh` generates everything in `pkg/`, including `carapace_wasm.d.ts`. Do not edit
generated files.
The application interface is `decodeInput(input)` → `WasmSession`, with
`advance(stepBudget)` → `StepOutcome` and `currentStageId()` methods.

Wire-format types in `input/src/input_v1/` derive `tsify::Tsify` alongside
Serde, so fields, camelCase names, and tagged enums generate TypeScript
definitions from the Rust source. The adapter uses `Ts<T>` to connect those
definitions to function signatures, with explicit fallible conversion inside
each call. Malformed inputs still throw an error, and decode errors retain
their structured `{ kind, ... }` shape (also exported as `DecodeError`).
The current payload uses ordinary JS objects and arrays; these declarations
do not describe the planned transferable typed-array format.

The full model/input format (tables, materials, stages, recorders, results,
and errors) is documented in [docs/input-format.md](docs/input-format.md).

When extending the engine, update the Rust input types and decoder as needed,
then rebuild to regenerate the JS types. A new binding is only needed for a
new operation exposed to JavaScript; adding a material or solver behind the
existing session interface does not require one.

## Releasing the wasm

PySees ships a released wasm, not a local build. The compiler is pinned in `rust-toolchain.toml` (and
wasm-bindgen by `Cargo.lock`), so a tag always builds the same binary.

1. Set `version` under `[workspace.package]` in `Cargo.toml`, update the `engineVersion` it stamps into
   `examples/models/two_storey_box_building.json` (the CLI test compares that file with a fresh expansion),
   and commit both on `main`.
2. Tag that commit and push the tag: `git tag v0.2.0 && git push origin v0.2.0`.
3. `.github/workflows/release.yml` checks the tag matches the version, runs `scripts/build-wasm.sh` and the
   smoke tests, and publishes `carapace-wasm-v0.2.0.tar.gz` (glue, typings, wasm and a `build-info.json` with
   the tag, commit, checksum and tool versions) and its `.sha256` as a GitHub release.
4. In PySees: `scripts/fetch-carapace.sh v0.2.0`.

`scripts/package-wasm.sh pkg <tag> dist` makes the same archive locally.

## Read next

Start with the **Features** checklist above for what's implemented today.

For the frontend/worker boundary and results persistence, read
**[`docs/results-storage-indexeddb.md`](docs/results-storage-indexeddb.md)**
— the current run lifecycle, transport, and IndexedDB results-storage design
(implemented on the `pysees` side).

For implemented solver settings, JS examples, and remaining event-to-event
stepping design, read
**[`docs/algorithms.md`](docs/algorithms.md)**.

For historical design rationale — the original milestone plan, the
3D-profile architecture decisions, the pysees handoff contract, friction and algorithm design rationale, and a
rejected Turso-based storage alternative — see
**[`docs/obsolete/`](docs/obsolete/)**. These are no longer maintained as
living specs; treat them as an explanation of *why*, not a current *what*.
