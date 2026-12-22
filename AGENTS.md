# Carapace

A from-scratch Rust finite-element engine compiled to WebAssembly, covering the subset of OpenSees/Xara
features that its frontend, [PySees](../pysees), needs. Runs in a browser Web Worker. Not a port of OpenSees.
Feature list: `README.md`.

## Working here

- Run the tests for what you changed (`cargo test -p <crate> --test <area>`), and `cargo test` once at the end. Add
  `-- --include-ignored` for the slow CSFM runs only after touching CSFM, the arc-length integrator or the solver; CI always runs them.
- Benchmark only when the task is about speed or touches the assembly loop or the solver.
- For a bug that is hard to reproduce, or a change to numerics that many elements share, check as much as you need to.
- Do what was asked; list other work worth doing at the end instead of doing it.
- Run `cargo fmt` (CI checks it) and `cargo clippy` (add no new warnings). Keep code compact and match the surrounding style.
- Write 2D/3D, not "planar"/"spatial", in prose and docs. Some file names use `spatial`; leave them.

## Crates

What the code does not say about each:

- `core/` (`carapace-core`) and `input/` (`carapace-input`, the JSON wire format) are native-first: no wasm dependencies. Only
  `carapace-wasm` enables `input`'s `tsify` feature.
- `mesh2d/` and `areamesh/` are pure geometry and do not depend on `carapace-core`. In `areamesh`, `grid` and `subdivide_shells` are ports
  of PySees' `autoMesh.ts` and `meshShells.ts` and stay identical to them; the fixtures that check this are exported from PySees
  (`areamesh/tests/export/README.md`).
- `wasm-bridge/` (`carapace-wasm`) holds only the wasm-bindgen boundary; logic belongs in the crates it wraps.
- `cli/` is the `carapace` binary (JSON in, JSON out; `docs/native-api.md`).
- `py/` (`carapace-fe`) is its own Cargo workspace, so `cargo test` at the root skips it: `cd py && maturin develop && pytest tests`.
  Its API follows OpenSeesPy, and scripts rely on that, so list every deviation in `docs/python-api.md`.

## Read before changing

| Changing | Read |
|---|---|
| Domain, elements, constraints; adding an element or a wire table | `docs/architecture.md` (has checklists) |
| The wire format (`input/src/input_v1`) | `docs/input-format.md`, and keep it in sync |
| Solution algorithms, arc-length | `docs/algorithms.md`, `docs/arclength.md` |
| The wasm build or its flags | `docs/wasm-performance.md` |
| Mesh generation | `docs/mesh2d-plan.md`, `docs/areamesh-plan.md` |

Claude Code loads these when it opens a matching file. Other agents: read the one for the area you are working on.

| File | Covers |
|---|---|
| `.claude/rules/tests.md` | Where tests go, slow tests, the doc comments the test report publishes |
| `.claude/rules/benchmarks.md` | `comparison/`, `docs-site/`, the committed benchmark results |

## Rules

- 2D (ndm=2, 3 DOF) and 3D (ndm=3, 6 DOF) share one const-generic implementation (`Domain` / `Domain3`): share assembly, numbering,
  constraints and the analysis layer; split leaf elements whose kinematics differ. See "When to share and when to split" in
  `docs/architecture.md`.
- Element catalogs are closed enums, with no `dyn` and no heap allocation in the assembly loop, because that loop visits every element in every iteration.
  Generic code bounds node ids with `NodeKey` (`slotmap::Key + Send + Sync`), not bare `Key`, so the threaded assembly can share a `Domain`.
- `parallel` is a native-only feature of `carapace-core` and `carapace-input`; don't enable it for wasm. Threaded results stay
  bit-identical to serial (scatter in element order).
- `dof_mask` declares exactly the slots an element stiffens. Read state through `Domain::value_at` (`Domain::dof_terms` inside `domain`),
  not `equation_of`: a constrained DOF can have several terms and `equation_of` returns only its own equation.
- Unsupported or invalid input surfaces as an error (`ModelError`, `DecodeError`), not silently dropped or degraded, because PySees turns
  these into user-facing diagnostics.
- A change to the wire format is mirrored in PySees, which compiles to it: `../pysees/src/app/types/carapaceInputV1.ts` and
  `../pysees/src/app/lib/carapace/compileInputV1.ts`.
- Results agree with OpenSees. Cross-check new elements and materials against OpenSeesPy where one exists. PySees also runs
  `carapaceVsOpenSees.test.ts` against the bundled wasm. One deliberate exception: elastic-beam `PDelta` uses the consistent geometric
  stiffness (`docs/python-api.md`).

## Wasm build

`scripts/build-wasm.sh` is the one build, used by CI and PySees. It leaves out `wasm-opt`, which measured slower. After a change PySees should
see, run `../pysees/scripts/build-carapace.sh`, which builds and copies the output into `../pysees/src/app/carapace/wasm`.

## Checking a refactor

`comparison/check_refactor.sh` compares numerical output with the recorded baseline (`comparison/baseline/`) and should show no drift after a
refactor. When a change is meant to alter results, run it with `--record` and commit the new baseline with that change, so the check stays
usable.
