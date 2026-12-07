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
   *Done (2026-12):* scalar samples cross packed in typed arrays (`recorderSamples`), and PySees' worker sizes
   each `advance()` call to about 250 ms instead of a fixed 64 steps. See "Recorder overhead" below.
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

### Packed scalar samples (2026-12)

`StepOutcome.recorderSamples` replaces `recorderBatches` (breaking; see `docs/input-format.md`): one object per
`advance()` call with `recorderIndex`, `firstSample`, `offsets` (`Uint32Array`) and `progress`, `values`
(`Float64Array`), each on its own buffer so a worker can transfer them. Native callers keep
`RecorderSamples::batches()`. Same frame and machine as above (a different run from the tables above, so
compare within this table), total ms, median of 3:

| Recorders | native `advance(1)` before | after | native `advance(20)` before | after | wasm `advance(1)` before | after | wasm `advance(20)` before | after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| none | 319 | 320 | 320 | 309 | 673 | 659 | 665 | 651 |
| bulk | 448 | 353 | 414 | 355 | 734 | 710 | 709 | 713 |
| scalar | 375 | 377 | 423 | 368 | 1,094 | 727 | 899 | 708 |

Native is unchanged (the packing replaces the clone; recorded values are bit-identical, same fingerprints).
In wasm, 24k scalar recorders now cost 50-70 ms over no recorders at either budget, against about 420 ms
(`advance(1)`) and 230 ms (`advance(20)`) before, and `advance(1)` no longer costs more than `advance(20)`.

PySees (browser, end to end): `scripts/perf-e2e.mjs` in headless Chromium against the dev server, frame3d
template 12 stories x 4 x 4 bays (325 nodes), gravity, modal and a 1000-step earthquake (1,112 samples, 6
stages, whole-model bulk recorders plus scalar stud-wall channels), median of 3. "Drawn" is after the
"Run complete" status appears:

| | Before | After |
| --- | ---: | ---: |
| Run | 32.2 s | 32.3 s |
| First deformed shape drawn | 2.5 s | 0 s (drawn as the run ends) |
| Last redraw (autoscaled over the case) | 6.2 s | 6.0 s |

The run is engine time: of 32.4 s in the worker, `advance()` took 31.7 s over 141 calls and storing the
samples 0.14 s, since PySees already records whole-model output with bulk recorders. The draw no longer waits
on the extents scan. It scales the shown step by its own values, then redraws when the case's displacement
extents arrive. Reader changes in PySees:
- `timeline()`/`cases()` read a per-block `blockTimes` store (pseudo-time and stage only) instead of every block.
- `queryRunExtents` reads only the blocks in the case's range and only the kinds the view scales by
  (displacements for the deformed shape). Display settings share the driver's cached scan instead of a
  second all-kinds one.
- The storage worker's main-thread fallback now transfers block buffers.

Still open:
- **The results table** (`ResultsPanel`) loads `queryJointDisplacements` for the whole run on opening Results,
  one object per node per step (361k here, requested twice in the dev build). The extents reply arrives about
  2.3 s after the run ends, so the remaining wait for the last redraw is most likely the main thread building
  those rows. The table should page by case and step instead.
- **`reactions_all` assembles every element tangent** to get resisting forces. For fiber models that is
  about one extra Newton iteration per recorded step whenever any reaction is recorded. A resistance-only
  assembly, or reusing the resisting force from the last converged iteration, would remove it.
- **`RecorderBatch` samples are cloned** out of the per-call buffers (`advance`); swapping buffers would avoid
  one copy per call (small next to the above).

## Strut comparison: fiber wall transient (measured 2026-12)

Model: `comparison/wall60.py`, the wall of Strut issue #53 ported to `CarapaceInputV1`. 60-storey RC cantilever
wall, 121 nodes, 120 `dispBeamColumn2d` with 2 Legendre points, one 116-fiber section (Concrete02 confined
ends and unconfined web, Steel02 bars in six layers of 8 plus 20 web bars), gravity then 300 Newmark steps,
KrylovNewton, NormDispIncr 1e-6, 3% Rayleigh damping on the committed stiffness. Run with
`benchmark_recorders --input` (native, one thread) and `comparison/wasm_recorders.mjs` (Node). Strut 0.1.0
runs the same model through `wall60_recorders.py`; `STRUT_THREADS=1` makes it single-threaded.

Transient wall time, 300 steps, no recorders (± about 10% run to run):

| Engine | Time |
| --- | ---: |
| Carapace native, `main` (c23cb36) | 1.70 s |
| Carapace native, this change | 0.70 s |
| Carapace wasm (Node), `main` | 2.96 s |
| Carapace wasm (Node), this change | 1.15 s |
| Strut, 1 thread | 0.50 s |
| Strut, 4 threads (default) | 0.33 s |

Final roof displacement: OpenSees -0.146641684954, Strut -0.146641684957, Carapace -0.146641684957 (native and
wasm bit-identical).

What changed, in the order found:
- **KrylovNewton now follows OpenSees** (`core/src/analysis/krylov.rs`). The old accelerator fitted force
  residuals, stored the raw rather than the applied corrections and dropped the `-Av` term, refactored after
  `maxDimension` iterations instead of `maxDimension + 1`, and tested the accelerated increment. With
  `tangent: "reuseAtStepStart"` (OpenSees' default `KrylovNewton`) it ended 6e-4 away from OpenSees on this
  model; it now agrees to 11 digits, at about 2 iterations and 1 factorization per step. No faster by itself:
  the element sweeps dominate. (`"current"` refactors every iteration, which is plain Newton.)
- **Committed stiffness reused** (`TransientAnalysis::next_committed_k`): with `betaKComm`, `Kc` of a step is the
  stiffness the previous step converged with, so the extra assembly at step start is gone. Bit-identical. ~7%.
- **2D fibers at the same `y` merged** (`FiberSection::new`): the 8-bar layers collapse, 116 fibers become 74
  (Steel02 68 -> 26). Exact up to the order of the section sums; `fiber` recorders keep their indices. ~30%.
  Strut does the same (`_condense_fiber_cells_by_y`, with a tolerance; this one needs bit-equal `y`).
- **Sparsity pattern cached** (`TripletPattern`): the effective operator was rebuilt from triplets with a sort
  every iteration; now the sorted pattern is kept and only values are gathered. Bit-identical. ~15%.
- **Transient `stepDiagnostics`**: iterations and factorizations are now reported for transient steps too.

Tried and dropped: a branch-free `exp(y ln x)` `pow` so the `Steel02` curve vectorizes (what Strut does). It cut
instructions by 30% but not time: an A/B on the final code measured glibc's `pow` as fast natively and
compiler-builtins' `pow` as fast on wasm, so it was not worth leaving `powf`'s results (same as the note in
`docs/fiber-kernels.md`).

Recorders (same 300 steps, native ms; `step` = `advance(1)` per step, Strut `analyze(1)`):

| Recorders | Carapace `advance(300)` | Carapace `advance(1)` | Strut 1 thread `analyze(300)` | Strut 1 thread 300 x `analyze(1)` |
| --- | ---: | ---: | ---: | ---: |
| none | 650 | 750 | 500 | 505 |
| every node displacement (363 scalar) | 730 | 670 | 526 | 16,184 |
| every element force (720 scalar) | 840 | 910 | 624 | 19,342 |
| fiber strains / section deformation (240) | 910 | 900 | 545 | 12,994 |

Carapace pays nothing per call, so `advance(1)` costs what `advance(N)` does. Its `section` case records two
fiber strains per element (there is no section-deformation recorder), which evaluates the section at point 0
once more per step.

Where the remaining single-thread gap to Strut is (callgrind, 40 steps): `Steel02` evaluation is still the
largest item, and **commit re-evaluates every fiber** (about 17% of instructions, 7% of it Concrete02). Strut,
like OpenSees, keeps the trial state from the last evaluation and commits by copying it; Carapace's trial
evaluation is read-only (`&self`, so assembly can run elements in parallel), so its commit has to evaluate
again. Caching the converged trial stress would recover part of that, at the price of interior mutability in
the fiber runs. Strut also assembles `K_eff` only when it refactors; Carapace still forms it every iteration
(now cheap: a gather into the cached pattern, about 2%).

## Results reader findings (estimated from code)

*Items 11-14 done (2026-12), except incremental max |disp|; see "Packed scalar samples" above.*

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
