# Performance audit: large models

Audit date: 2026-10-13. Trigger: a ~30-story 3D elastic frame stalled after 64 transient steps, and a
pushover took ~30 s after Run completion to display the deformed shape.

Two separate problems: the engine re-factors a constant matrix every step and the recorder payload is very
wide (transient freeze), and the results reader scans the whole stored run before drawing (slow deformed
shape).

## Measured: engine (native release, 3D elastic frame, Newmark transient)

Throwaway benchmark (deleted): stories x bays grid, 3D `ElasticBeamColumn3`, nodal masses, Rayleigh
damping, uniform ground motion, `dt = 0.01`.

| Frame | Free DOFs | Time per step |
|---|---|---|
| 30 stories x 3 bays | 2.9k | 20 ms |
| 30 stories x 5 bays | 6.5k | 115 ms |
| 30 stories x 8 bays | 14.6k | 550 ms |

Doubling the DOFs makes a step ~5x slower (roughly quadratic). At 14.6k DOFs one step breaks down as:

| Phase | Time |
|---|---|
| Numeric LU factorization | 0.47 s (~90%) |
| `Domain` clone (rollback snapshot) | 0.057 s |
| Sparse-matrix build from triplets | 0.033 s |
| Element assembly | 0.018 s, run twice per step |
| Triangular solve | 0.007 s |

Wasm is typically several times slower than native. Not profiled in wasm or the browser.

## Engine findings (by payoff)

1. **Linear transient re-factors an unchanged matrix every step.** `stiffness_coeff*K + mass_coeff*M` is
   constant for elastic material and fixed `dt`. The `Algorithm::Linear` arm in
   `core/src/analysis/transient.rs` reassembles it and calls `solver.solve()`, which factors from scratch.
   Factor once and cache: step drops from ~0.55 s to ~0.1 s.
2. **`multiply_stiffness` reassembles all element tangents just to compute K*x**
   (`core/src/model/domain.rs`), called every Linear step. Cache K for linear elements or accumulate K*x in
   the same assembly pass.
   *Partly done (2026-12):* transient steps skip `multiply_stiffness` entirely when `betaK` is 0 (mass-only
   or `betaKComm` damping). `betaKComm` assembles the committed tangent once per step and multiplies its
   triplets directly, rather than reassembling every Newton iteration. Results are unchanged bit for bit.
   `benchmark_rc_frame --transient` (alphaM-only damping), native, median of 7: 5x3 993 -> 574 ms (1.73x),
   `--materials 01` 719 -> 446 ms (1.61x), 10x4 3100 -> 1902 ms (1.63x).
3. **Pushover likely has the same problem (not benchmarked).** `TangentStrategy::Current` in
   `core/src/analysis/state.rs` factors every Newton iteration, and a step assembles the tangent extra times
   for the predictor. Skip refactoring when the tangent is unchanged, or default to a cached tangent when no
   material is nonlinear.
4. **General LU on an SPD matrix.** `core/src/analysis/solver.rs` uses `faer` `SymbolicLu` (COLAMD +
   partial pivoting). Sparse Cholesky/LDL^T with AMD should give less fill and perhaps ~2x faster factoring
   (estimate; benchmark first). Keep LU as fallback for indefinite/nonlinear stages.
5. **Every `step()` clones the whole `Domain`** for rollback. Snapshot only mutable state (node vectors,
   element history), or restore lazily on failure.
   *Done (2026-12):* static steps already saved only displacements. Transient and arc-length steps now do
   the same (`Domain::kinematics` / `displacements`), since element and material state only change on
   commit. Arc-length also stopped cloning the domain per attempt and per exact-landing retake. Results
   are unchanged bit for bit. `benchmark_rc_frame` (2D RC fiber frame, 31 fibers x 5 points), median of 7:

   | Case | Native | Wasm |
   | --- | ---: | ---: |
   | `--transient` 5x3, 1000 steps | 1083 -> 928 ms (1.17x) | 1375 -> 1283 ms (1.07x) |
   | `--transient --stories 10 --bays 4` | 3409 -> 3043 ms (1.12x) | 3917 -> 3514 ms (1.11x) |
   | `--transient --materials 01` | 790 -> 715 ms (1.11x) | 1069 -> 992 ms (1.08x) |
   | `--arclength` 5x3 to 2% drift | 257 -> 164 ms (1.57x) | 302 -> 239 ms (1.26x) |
   | `--arclength --stories 10 --bays 4` | 464 -> 343 ms (1.35x) | 556 -> 418 ms (1.33x) |
   | static cyclic 5x3 (control) | 86 -> 86 ms | 144 -> 151 ms (noise) |
6. **`Domain::reaction` and `lumped_mass_at` scan every element per call.** ~60 ms per recorded step for 81
   base nodes x 6 DOFs on the largest frame. Build a node -> elements index once.
   *Done (2026-12):* see "Recorder overhead" below.
7. **Release profile untuned.** No `[profile.release]` (`lto`, `codegen-units = 1`) and the build script does
   not run `wasm-opt -O3`.

## Recorder / boundary findings (estimated from code, not measured)

8. **Default recorders record everything.** `pysees/src/app/lib/analysisBlocks.ts` `toRecorders` records
   disp, reaction, and (dynamic) vel + accel for all nodes, plus force for all elements (12 columns each in
   3D). The 30x8 frame is ~127k scalar recorders, ~1 MB per step.
9. **Every recorder scalar is its own `(time, value)` pair array.** `record_sample` pushes per-scalar samples,
   `advance()` clones them into `RecorderBatch.samples`, and `serde-wasm-bindgen` turns each pair into a JS
   array: ~8M tiny arrays per 64-step advance plus a ~130 MB Rust clone, inside wasm32 memory. Likely cause
   of the freeze at step 64 (progress is only reported every `STEP_BUDGET = 64` steps, so a pause may be
   memory pressure rather than solve time). Fix: one typed array per `advance()`.
   *Measured (2026-12):* see "Recorder overhead" below. Bulk recorders already cross as typed arrays;
   scalar ones still do not.
10. **`element_end_force` is recomputed once per component** (12x per element, 11 discarded). Only ~13 ms per
    step natively, but compute each element once.
    *Done (2026-12):* consecutive recorders of one element share one evaluation (fiber recorders too).

## Recorder overhead (measured 2026-12)

Strut/OpenSees comparisons showed recorder setup dwarfing the solve with many recorders and repeated
`analyze 1`. Carapace has no recorder files, so `advance(1)` reopens nothing. The cost was all in sampling and
in the wasm boundary.

Setup: `input/examples/benchmark_recorders.rs` (native, or `--dump-input` for
`comparison/wasm_recorders.mjs`, which runs the shipped wasm build under Node and repacks batches the way
PySees does). 3D elastic frame, 20 stories x 5 x 5 bays (756 nodes, 4,320 free DOFs, 1,920 elements), linear
Newmark under a ground motion. `scalar` is PySees-style: one recorder per node and DOF for displacement,
velocity, acceleration and reaction, plus one per end-force component (24,192 recorders, 41k values per step,
16.5 MB per 50 steps). `bulk` records the same values in five `bulk` recorders.

Cause: per scalar `reaction` recorder, `Domain::reaction` swept every element and rebuilt the tangent of those
touching the node. In a transient stage `lumped_mass_at` then swept every element again for the ground-motion
inertia. Both ran once per node and DOF, so cost grew with recorders x elements. `element_end_force` ran once
per component. In wasm, each scalar recorder then became a JS object and an array of `[t, v]` pairs on every
call.

Fix (engine only, no wire change; recorded values identical bit for bit):
- `sample_domain` serves every reaction recorder of a sample, scalar and bulk, from one `reactions_all` pass.
  `reactions_all` now sums in `reaction`'s order, so bulk and scalar reactions agree bit for bit
  (`input/tests/wire/bulk.rs` now asserts exact equality; it previously allowed 1e-9).
- `TransientAnalysis` computes lumped masses once (`Domain::lumped_masses_all`), not per reaction.
- Consecutive recorders of one element share one end-force and one fiber-response evaluation.
- The transient arm of `record_sample` now uses `sample_domain` instead of its own copy.

Native, ms per step (20x5 frame):

| Recorders | Before | After |
| --- | ---: | ---: |
| none (solve only) | 16 | 16 |
| bulk | 30 | 23 |
| scalar, transient | 109 | 23.5 |
| scalar, static (Newton, 5 steps) | 190 | 33 |

`advance(1)` and `advance(N)` are within noise natively.

Wasm (shipped build, Node 22), 20 steps, total ms including the consumer, median of 3 interleaved:

| Recorders | `advance(1)` before | `advance(1)` after | `advance(N)` before | `advance(N)` after |
| --- | ---: | ---: | ---: | ---: |
| none | 881 | 855 | 891 | 877 |
| bulk | 1113 | 934 | 1107 | 922 |
| scalar | 4291 | 1624 | 3947 | 1248 |

What remains for scalar recorders in wasm is the boundary: about 25 ms per step of conversion plus 10 ms of
repacking at 24k recorders, and `advance(1)` costs 30% more than `advance(N)` because every call builds 24k
objects. A prototype packing all of one call's scalar samples into typed arrays (`recorderIndex`, `firstSample`,
`offsets` as `Uint32Array`, `progress`/`values` as `Float64Array`) measured 942 ms at `advance(1)` and 928 ms at
`advance(N)`, level with bulk. One `Float64Array` per recorder was worse at `advance(1)` (2,140 ms), because
creating 24k small typed arrays per call costs more than the arrays it replaces.

Still open:
- **Packed scalar batches** (above): a wire change, so PySees' `StorageStream` must change with it.
  Alternatively, PySees could record whole-model results with `bulk` recorders, which give identical values,
  and keep scalar recorders for a handful of user-picked channels.
- **`reactions_all` assembles every element tangent** to get resisting forces. For fiber models that is
  about one extra Newton iteration per recorded step whenever any reaction is recorded. A resistance-only
  assembly, or reusing the resisting force from the last converged iteration, would remove it.
- **`RecorderBatch` samples are cloned** out of the per-call buffers (`advance`); swapping buffers would avoid
  one copy per call (small next to the above).

## Results reader findings (estimated from code)

11. **Deformed view blocks on a full-run scan.** `ResultsDriver.tsx` awaits `source.extents(...)` in
    `Promise.all` before drawing. `queryRunExtents` (`pysees/src/app/lib/resultsStorage/db.ts`) opens a
    cursor over every block, structured-cloning each, and walks every recorder component of every sample.
12. **The scan runs twice on a fresh run.** First with no case range (whole run), then again once `cases()`
    resolves and the range changes. `cases()` -> `timeline()` -> `queryColumns(runId, [])` is a third full
    read just to get pseudo-time and stage columns.
13. **Deformed shape only needs displacements,** but extents are computed for forces, vel, accel,
    reactions and shell stresses too.
14. **Dense rows make single-column reads expensive.** Store per-step `pseudoTime`/`stage` in run metadata to
    avoid the full read in `cases()`; compute max |disp| incrementally during the run and store it.

## Suggested order

1. Factor once for linear transient and cache K (items 1, 2). Biggest, simplest win; existing tests stay valid.
2. Narrow default recorders and pack samples into typed arrays (items 8, 9; touches the wire format, so
   update `docs/input-format.md` and PySees `CarapaceInputV1`).
3. Make the deformed view not wait on extents (items 11-13).
4. Adaptive `advance` budget so progress reports every few hundred ms regardless of model size.
5. Items 3-7, benchmarking each.

Open: build a wasm benchmark to confirm items 8 and 9 before changing the wire format.
