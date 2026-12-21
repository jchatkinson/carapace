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
   *Done (2026-12):* `SparseSolver::factor` returns the previous factorization when the matrix is
   bit-identical to the last one factored. See "Numeric factorization reuse" below.
2. **`multiply_stiffness` reassembles all element tangents just to compute K*x**
   (`core/src/model/domain.rs`), called every Linear step. Cache K for linear elements or accumulate K*x in
   the same assembly pass.
   *Partly done (2026-12):* transient steps skip `multiply_stiffness` entirely when `betaK` is 0 (mass-only
   or `betaKComm` damping). `betaKComm` assembles the committed tangent once per step and multiplies its
   triplets directly, rather than reassembling every Newton iteration. Results are unchanged bit for bit.
   `benchmark_rc_frame --transient` (alphaM-only damping), native, median of 7: 5x3 993 -> 574 ms (1.73x),
   `--materials 01` 719 -> 446 ms (1.61x), 10x4 3100 -> 1902 ms (1.63x).
3. **Pushover likely has the same problem.** *Done (2026-12) for unchanged tangents, by the same cache;
   see "Numeric factorization reuse" below.* `TangentStrategy::Current` in
   `core/src/analysis/state.rs` factors every Newton iteration, and a step assembles the tangent extra times
   for the predictor. Skip refactoring when the tangent is unchanged, or default to a cached tangent when no
   material is nonlinear.
4. **General LU on an SPD matrix.** *Done before 2026-12: symmetric positive-definite matrices take sparse
   Cholesky (AMD), LU is the fallback.* `core/src/analysis/solver.rs` uses `faer` `SymbolicLu` (COLAMD +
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

## Numeric factorization reuse (2026-12)

`SparseSolver::factor` keeps the last numeric factorization with a copy of its matrix. A request whose
pattern and value bits both match (a 64-bit hash of the values first, then an exact comparison) gets the
cached factors back, shared through an `Arc`. Bits, not `==`: `-0.0` against `0.0` is a miss. Failed
factorizations are not cached. After 4 misses in a row the cache sits out 8 requests without hashing or
copying, doubling to 64 while the misses continue, so a matrix that changes every iteration pays almost
nothing (the RC controls below). No call site changed: the linear transient arm, the linear static arm and
`Newton` with `TangentStrategy::Current` on an unchanged tangent all benefit. Extra memory: one copy of the
values and the pattern. `StepResult::factorizations` still counts factor requests;
`SparseSolver::numeric_factorizations` and `reused_factorizations` count the work done and the hits.

Results are bit-identical: `baseline_dump` against `main` at `--rtol 0 --atol 0` (native serial, native
`parallel` at 4 threads, and the `wasm32-wasip1` build, which also matches native), the cyclic material CSVs,
and every benchmark fingerprint below. `core/tests/analysis/sparse_solver.rs` runs each cache case with reuse
on and off and requires identical bits.

Setup: AMD Ryzen 7 5700 (8 cores, WSL2), Rust 1.98.1, release profile; wasm is `wasm32-wasip1` with `+simd128`
under Node 24 (WASI). Baseline `8767b5e`, branch `75b6f78` (`perf/factor-reuse`). Interleaved A/B runs, 7
rounds, median paired ratio (baseline / branch) with min-max; 1-minute load average 2.1 at the start (the
machine was otherwise idle). `benchmark_frame --transient` is the audit's 3D elastic frame, rebuilt: 30 stories
of `bays x bays` bays, linear Newmark, `alphaM = 0.3`, `betaK = 0`, `dt = 0.01`.

| Case | Native serial | Native `parallel`, 4 threads | Wasm |
| --- | --- | --- | --- |
| `benchmark_frame --transient --bays 3` (2.9k DOFs, 100 steps) | 661 -> 461 ms, 1.44x [1.41-1.46] | 778 -> 564 ms, 1.41x [1.04-1.63] | 1124 -> 577 ms, 1.95x [1.93-1.97] |
| `--transient --bays 5` (6.5k DOFs) | 2236 -> 1435 ms (100 steps), 1.56x [1.54-1.58] | 2146 -> 1396 ms, 1.54x [1.50-1.56] | 2160 -> 816 ms (50 steps), 2.65x [2.57-2.66] |
| `--transient --bays 8` (14.6k DOFs, 40 steps) | 3532 -> 2665 ms, 1.35x [1.30-1.39] | 3563 -> 2513 ms, 1.42x [1.41-1.46] | not run |
| `benchmark_frame` elastic static `Newton`, 10x3, 50 steps | 5.9 -> 4.4 ms, 1.33x [1.31-1.40] | 5.8 -> 4.3 ms, 1.34x [1.27-1.39] | not run |
| `benchmark_frame` elastic static, 30x8, 50 steps | 50.3 -> 32.1 ms, 1.56x [1.55-1.59] | 94.2 -> 70.4 ms, 1.34x [1.32-1.37] | 89.8 -> 66.1 ms, 1.35x [1.29-1.41] |
| `benchmark_frame --model fiber` (two `Steel01` fibers, mostly elastic) | 8.7 -> 7.3 ms, 1.20x [1.15-1.25] | 8.7 -> 7.3 ms, 1.19x [1.16-1.22] | 30.1 -> 22.0 ms, 1.35x [1.31-1.42] |
| `benchmark_rc_frame --transient` (control) | 491 -> 495 ms, 0.99x [0.98-1.01] | 493 -> 492 ms, 1.00x [0.98-1.01] | 705 -> 699 ms, 1.01x [1.00-1.02] |
| `benchmark_rc_frame` static cyclic (control) | 72.5 -> 72.1 ms, 1.01x [0.98-1.06] | 72.3 -> 72.8 ms, 0.99x [0.93-1.02] | 118 -> 119 ms, 0.99x [0.96-1.05] |

Per step on the 14.6k-DOF frame, native: 88 -> 67 ms. The audit's ~0.1 s estimate was measured against LU;
Cholesky has since cut the factorization itself, so what remains per step is mostly element assembly, the
triplet build of `K_eff` and the triangular solves. Separately, the 30x8 static row shows the 4-thread build
slower than serial on these 2D frames with or without this change (threaded assembly overhead at ~500
elements); worth its own look.

## Steel02 power shortcut (2026-12)

`menegotto_pinto_powers` (`core/src/model/materials/steel02.rs`), used by `Material::evaluate` and the batch
fiber kernel, skips both Menegotto-Pinto `powf` calls when `|eps_ratio|^r` is certainly below `2^-55`, bounded
from the exponent bits of `|eps_ratio|`. Then `1 + |eps_ratio|^r` rounds to exactly 1.0 and its `1/r` power is
exactly 1.0, so the output is bit-identical (proof in the helper's doc comment; a property test checks it with
this platform's `powf`). The `d1.powf(0.8)` hardening shifts are untouched.

Results are bit-identical: `baseline_dump` against `main` at zero tolerance (native serial, native `parallel` at
4 threads, `wasm32-wasip1`), all cyclic-material CSVs including `steel02` (native and wasm, wasm equal to
native), and every benchmark fingerprint below.

Setup as in "Numeric factorization reuse" above. Baseline `f9c2781`, branch `c26ab31`
(`perf/steel02-pow-skip`). 7 interleaved rounds, 11 where marked; 1-minute load average 1.5 at the start.

| Case | Native serial | Native `parallel`, 4 threads | Wasm |
| --- | --- | --- | --- |
| `benchmark_rc_frame` static cyclic 5x3 (11 rounds) | 70.9 -> 64.0 ms, 1.10x [1.07-1.12] | 70.8 -> 65.8 ms, 1.08x [1.06-1.11] | 117 -> 118 ms, 1.00x [0.98-1.03] |
| `benchmark_rc_frame --stories 10 --bays 4` (11 rounds) | 196 -> 177 ms, 1.10x [1.09-1.12] | not run | not run |
| `benchmark_rc_frame --transient` (11 rounds) | 488 -> 437 ms, 1.12x [1.08-1.15] | 487 -> 440 ms, 1.11x [1.10-1.15] | 707 -> 711 ms, 1.00x [0.96-1.05] |
| `benchmark_rc_frame --3d` | 2950 -> 2927 ms, 1.02x [0.97-1.08] | 2921 -> 2825 ms, 1.01x [0.97-1.20] | 3605 -> 3659 ms, 0.99x [0.91-1.01] |
| `benchmark_rc_frame --materials 01` (control, no Steel02; 11 rounds) | 49.3 -> 49.5 ms, 0.99x [0.96-1.05] | | |
| `benchmark_fiber_section` (RC) | 142 -> 144 ms, 0.99x [0.97-1.01] | | 297 -> 295 ms, 1.00x [0.99-1.11] |
| `benchmark_fiber_section --3d` | 523 -> 524 ms, 1.00x [0.89-1.01] | | 1071 -> 1081 ms, 0.99x [0.97-1.01] |
| `benchmark_fiber_section --steel` (24 `Steel02`) | 394 -> 399 ms, 1.00x [0.96-1.06] | | 606 -> 623 ms, 0.97x [0.95-1.03] |

Native 2D RC frames gain 10-12%, more than Strut's 6-7%, because there most Steel02 fibers stay in or near
their elastic range, where `r` is still near `R0` and the shortcut fires. The section microbenchmark cycles every
fiber to about 4x yield curvature, which softens `r` until the shortcut almost never fires, so it only pays the
check; the 3D frame sits in between. Wasm shows no gain on any case. Not profiled; one guess is that the
wasm32 `pow` (Rust's libm) is a smaller share of Steel02's cost there than glibc's is natively. In wasm the all-`Steel02` section is about 3% slower (range
overlaps 1). Passes the 2% gate on the native 2D frames only.

## Line-search assembly (2026-12)

**Step 1, measured.** A temporary `perf-counters` feature (`core/src/perf.rs` at `0e30fb8`, native only; removed
afterwards to keep the hot paths plain, recover it from history to re-measure) tagged every
`form_system` call in `iterate_to_equilibrium` with its purpose, timed the global scatter in the sinks
(`PatternSink`, `TripletSink`, and the `K_eff` triplet build of `assemble_newmark_system`; per-element timers
with their own overhead subtracted), and added up the scatter of tangents formed and then thrown away
unfactored. `benchmark_rc_frame` and `benchmark_frame` take `--line-search <bisection|regula-falsi>` with
OpenSees' (and PySees') defaults, `tol 0.8`, `maxIter 10`, `maxEta 10`. Branch `perf/line-search-measure`,
`0e30fb8`; same machine as above.

| Case (`regula-falsi`) | Newton iterations | Line searches | Trials per iteration | Re-evaluations at an unevaluated `eta` | Discarded-tangent scatter, share of solve |
| --- | ---: | ---: | ---: | ---: | ---: |
| `benchmark_rc_frame` static cyclic 5x3 | 477 | 317 | 1.30 | 0 | 3.6% |
| `benchmark_rc_frame --transient` | 3746 | 2746 | 1.26 | 0 | 9.3% |
| `benchmark_rc_frame --stories 10 --bays 4` | 523 | 363 | 1.42 | 0 | 4.1% |
| `benchmark_rc_frame --3d` | 488 | 328 | 1.31 | 0 | 2.8-3.0% |
| `benchmark_rc_frame --materials 01` | 468 | 308 | 1.38 | 4 | 5.3% |
| `benchmark_frame --model fiber` | 115 | 65 | 1.23 | 0 | 10.7% |
| `benchmark_frame --model fiber --stories 30 --bays 8 --steps 100` | 411 | 311 | 2.11 | 12 | 18.4% |

The RC rows ran twice and agreed within 0.2 points. Every line search discards the `eta = 1` tangent and all but the last
trial's; the accepted step size is almost always the last one evaluated, so its system was already reused as
the next iteration's at no cost. In the transient most of the "scatter" is building `K_eff` from triplets
(sorting), since `assemble_newmark_system` does not use the cached pattern; that is about 21% of every
transient `form_system`, line search or not, and is a separate, probably larger, follow-up.

**Go.** Above 5% on the transient and the fiber frames.

**Step 2, rejected.** Force-only trials as planned: a `ResistanceSink` that drops `k`, `Domain::form_residual`
and a Newmark counterpart, trials evaluated with them, and the full system formed once at the accepted step
size. Results bit-identical (`baseline_dump` at zero tolerance, every fingerprint), but:

| Case (`regula-falsi`, 7 interleaved rounds) | Step 1 | Force-only trials | Ratio |
| --- | ---: | ---: | --- |
| `benchmark_rc_frame` static cyclic 5x3 | 125 ms | 143 ms | 0.87x [0.78-0.89] |
| `benchmark_rc_frame --transient` | 872 ms | 1017 ms | 0.86x [0.85-0.91] |
| `benchmark_rc_frame --stories 10 --bays 4` | 328 ms | 375 ms | 0.88x [0.86-0.89] |
| `benchmark_rc_frame --3d` | 4846 ms | 5585 ms | 0.86x [0.78-0.94] |
| `benchmark_frame --model fiber` | 14.7 ms | 16.1 ms | 0.95x [0.75-1.12] |
| `benchmark_frame --model fiber`, 30x8, 100 steps | 519 ms | 497 ms | 1.04x [1.02-1.07] |
| `benchmark_rc_frame`, no line search (control) | 74.0 ms | 72.9 ms | 1.00x |

Re-forming the tangent at the accepted step costs a whole element pass (material updates included) to save
scatters that are about a tenth of one, so it only pays where there are many trials and little material work.
Neither the plan's alternative ordering helps: the last trial is the accepted one, so a full first trial
followed by force-only ones still needs the extra pass. Kept in history as `c9ef516`, reverted in `463c5c5`.
What could pay is deferring the scatter instead of the element pass: record each trial's element tangents
(like the threaded assembly's arena) and replay only the accepted one. Its ceiling is the discarded share
times `(trials - 1) / trials` less the recording cost: about 2% static RC, 4% transient RC, 12% on the 30x8
two-fiber frame. Not attempted.

**Found on the way, and fixed: the line search did not follow OpenSees.** Every `--line-search bisection` run
above failed to converge early (RC static and transient at step 6, RC 3D, and both `benchmark_frame --model fiber`
sizes at step 1); `regula-falsi` converged. OpenSees' `BisectionLineSearch`/`RegulaFalsiLineSearch` skip the
search when `|s1/s0| <= tol`, judge every stop against `|s/s0|`, keep the bracket's lower end at 0, fall back to
`eta = 1` when no bracket is found, and accept the last step size evaluated. Carapace's `LineSearch::resolve`
searched on every unconverged iteration with `tol` as an absolute bound on `|s|`, and differed in the other
three too. It now follows OpenSees (with Xara's consistent sign for `s`; see `docs/algorithms.md`), checked
against OpenSeesPy 3.8.0.0 in `core/tests/analysis/algorithms.rs`. **The Step 1 and Step 2 numbers above were
measured with the old search** and no longer describe it: with OpenSees' `tol 0.8`, the RC frames never
search at all (results bit-identical to plain Newton), so there is no line-search assembly left to save there.
Old search -> fixed, `regula-falsi`, 5 interleaved rounds:

| Case | Old | Fixed | Ratio | Iterations |
| --- | ---: | ---: | --- | --- |
| `benchmark_rc_frame` static cyclic 5x3 | 116 ms | 72 ms | 1.59x [1.57-1.61] | 477 -> 485 (= plain Newton) |
| `benchmark_rc_frame --transient` | 888 ms | 492 ms | 1.80x [1.74-1.87] | 3746 -> 3755 (= plain Newton) |
| `benchmark_frame --model fiber`, 30x8, 100 steps | 474 ms | 228 ms | 2.08x [2.06-2.10] | 411 -> 391 (plain Newton 387) |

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
