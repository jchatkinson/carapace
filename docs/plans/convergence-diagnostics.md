# Convergence diagnostics (plan)

Status: implemented on branch `convergence-diagnostics` (one release with the adaptive recovery work). Where the build
differs from the proposal below: the attempt and event logs are JSON lines (`attempts.jsonl`, `events.jsonl`: small, appended,
read whole); the element state is one bulk quantity, `nonlinearity`, with two components (tangent ratio, regime) instead of two
channels; regimes are elastic, hardening, flat and softening (returning to elastic is an event, `unloaded`, not a regime); a step's
attempts reach the caller as `StepOutcome.attempts` (not `StepDiagnostic.failures`); first yield is read from the events
(high) rather than a summary entry; pre-flight warnings also go in the store manifest (`warnings`). Reference: `input-format.md`
(Convergence diagnostics, Pre-flight), `results-store.md`, `algorithms.md`. PySees' side (progress card, Convergence section,
Run options) is PySees' `docs/convergence-diagnostics-plan.md`.

## Goal

When a nonlinear analysis struggles, say **why** (diverging, oscillating, stalling, slow), **where** (nodes, elements, materials),
**what recovery is doing right now** and **what it cost**, from the run itself, without rerunning with a special build. Two
motivating cases from one 13k-node Perform-3D tower:

- It failed at t = 2.06 s; finding the cause (massless staged slab lines and flat-topped hinges) took a patched binary that
  printed the largest displacement corrections on each failed attempt. That should be a switch, not a patch.
- Later, one step (194, t = 3.86 s) ran for over 26 minutes inside recovery while the progress record, written only between
  steps, showed nothing at all. A run must never look frozen while it is working.

Two levels, chosen per run (`header.diagnostics: "normal" | "high"`, default `"normal"`):

- **normal** costs nothing measurable. It records only values the solver already computes.
- **high** adds per-DOF and per-element information. It costs a few percent, and only when switched on.

## Delivery: one branch, one merge, one release

Everything in this plan lands on main **once**, as one PR from one branch (`convergence-diagnostics`), and ships in **one** release
(`vX.Y.0`). PySees develops its side against dev wasm built from this branch and merges once, after that release exists
(`pysees/docs/convergence-diagnostics-plan.md` § Delivery). No partial release, and no second release to finish the UI's needs.

- The branch starts from `adaptive-recovery` (transient recovery that carries the piece size across steps), which is not merged
  separately: the release ships both, and PySees' recovery commits ride with its single merge.
- The milestones below are commits on the branch, each gated locally (tests plus the benchmark gate) so a regression is found where
  it was made. None is merged on its own.
- The wire format, store files and wasm exports are settled in milestone 1 for **both** levels (high's fields present and empty
  until later milestones fill them), so PySees can write its readers once against a fixed format early on.
- Before the merge: every PySees need listed in its plan is checked off against this branch's wasm (`npm run wasm`), the full
  suite and the benchmark gate pass on the branch tip, then one PR, CI, merge, tag.

## What the loop already has

`iterate_to_equilibrium` (`core/src/analysis/newton_loop.rs`) computes, every iteration: the increment `du` (its norm is the
`NormDispIncr` test), the residual `r` after reassembly (skipped on the iteration a `NormDispIncr` test passes, the early exit),
factorization counts, and whether the line search moved `eta`. `TransientAnalysis::recover` / `pieces` know each failed attempt's
algorithm, the piece size, the carried size and which attempt succeeded. `steps.dat` has a spare `u16` and unused flag bits.

## Normal

### Live progress inside a step

`advance` runs whole steps, so a long recovering step blocks both the native progress line and the wasm worker (which then cannot
answer `progress()` or a cancel until the step ends).

- Recovery becomes **resumable**: the state of a recovering step (`done` units, piece halvings, streak, failed attempts, work so far)
  lives in `TransientAnalysis` instead of on the stack of `recover`. `step()` keeps its meaning (runs the step to the end);
  `advance` with a budget may now return **between attempts** of a step, with `StepOutcome.inStep: true` and no step recorded.
  The next `advance` resumes at the next attempt. The solution is identical (the same attempts in the same order), which the
  bit-identity tests check.
- Cancelling mid-step is then possible in the browser too: the store ends at the last whole step, as now.
- `ProgressRecord.inStep?: { stageStep, attempt, algorithm, pieceDt, fraction, failedAttempts, elapsed }`: the step being worked on,
  the attempt running or last finished, the piece size, how much of the step is done (`done / total`), and seconds in this step.
  Native `run --progress` writes it on the same 250 ms rule, now also between attempts.
- Cost: one budget check per attempt (attempts take seconds on the models that need this).

### Iteration record

A fixed-capacity buffer owned by the caller (`IterationLog`, capacity = the largest `maxIter` of the stage's attempts, allocated
once per stage) receives per iteration: `|du|`, `|r|` (NaN when the early exit skipped reassembly), `eta` (1 without a line search)
and whether the tangent was factored. Three `f64` writes and a flag; no allocation, no extra norm (`|r|` is computed only where
the test already computes it; for `NormDispIncr` the loop computes `r.norm()` once more, which is O(n) against an O(n^1.x) solve).

### Verdict

At the end of a failed attempt (never on a converged one), classify the attempt from its record:

| verdict | signature | usual remedy |
|---|---|---|
| `diverging` | `|du|` (or `|r|`) grows over the last iterations, or goes non-finite | smaller step (halving), mechanism or missing mass |
| `oscillating` | alternating sign of successive differences, or a period-2 pattern in `|du|` | line search, different algorithm; often material chatter |
| `stalling` | ratio of successive `|du|` near 1 (no decrease) | refresh the tangent (Newton instead of a reused one) |
| `slow` | steady decrease that ran out of iterations, with an estimated rate | more iterations |
| `singular` | factorization failed or solved to non-finite | constraints, released DOFs, massless mechanism |

Thresholds live in one function with unit tests on synthetic sequences (each verdict, plus borderline cases). The verdict is a
diagnosis aid, not a decision the solver acts on.

### Step record (no size change)

- `steps.dat` flag bits 8–10: the verdict of the **last failed attempt** of the step (0 = none), so a recovered step says what it
  recovered from. Bit 11: the step went on in carried pieces (no full-size attempt).
- The spare `u16` becomes `recoveryDetail`: bits 0–4 the deepest halving reached, bits 5–9 the halving the step **ended** at (the
  size carried into the next step; 0 = whole), bits 10–15 the index of the attempt that converged last (0 = primary). The timeline
  can then show a stretch run at `dt/8` as one band rather than many red bars. `RecoveryInfo` gains the same three.
- `StepDiagnostic.failures: Vec<AttemptSummary { algorithm, dt, iterations, verdict, lastDu, lastR, seconds }>`, present only on
  steps that failed at least once.

### Failed-attempt log (new store file)

`attempts.jsonl`: one variable-length record per failed attempt (step index, attempt index, piece halving, algorithm, verdict,
seconds, the iteration record, and the high-level blocks below, empty at normal). Written only for failed attempts, so a clean run
writes nothing. Optional file: readers that don't know it ignore it; a new manifest field `diagnostics` (the level) says what to
expect. No `storeVersion` change.

### Cost by algorithm

The running summary (and so `summaries`, read without scans) keeps per algorithm, per stage: attempts, converged attempts, seconds
in converged attempts and seconds in failed ones. Which fallback earns its keep is a matter of seconds, not counts.

### Progress record

Besides `inStep`: `recovered` (steps that needed recovery so far), `lastFailure: { stageStep, verdict, attempts, depth }?`,
`worst: { stageStep, elapsed }` (the costliest step so far) and `pieceHalvings` (the size being carried, 0 = whole steps). All are
known when the record is written.

## High

All high-only work sits behind one branch per iteration or per assembly, decided from the stage's level; the normal path's per-
element loops are not touched (no flag test inside them).

### Hot DOFs (on failed attempts)

On the last two iterations of each failed attempt: the top-N (N = 20) equations by `|du_i|` and by scaled `|r_i|` (the scaling
`ForceTolerance` uses, so moments and forces compare), mapped to `(node, dof)` through the DOF table. A partial selection over n
values: tens of microseconds. Stored in the attempt's `attempts.jsonl` record.

### Element blame and chatter

- `ElementOps::probe(&self, nodes) -> Option<ElementProbe>` (default `None`, like the other optional responses): a small summary of
  the element's nonlinear state, `{ tangentRatio: f32 (current/initial, min over its materials or fibers), state: u8 }`, where
  `state` is a coarse code (elastic, loading on a hardening branch, flat/capped, softening, unloading). Implemented for
  zero-length (each material), `zeroLengthSection`, fiber beams (min over fibers), trusses and shells.
- Materials gain `fn regime(&self) -> Regime` (default derived from the tangent against the initial modulus, so a material without
  a custom impl still reports something sensible); `Hysteretic`/`HystereticSM`, `Steel01/02`, `Concrete01/02` get exact ones.
- Per iteration in high mode, the probe runs over **nonlinear elements only** (an index list built once per stage) and keeps the
  previous `state`; an element whose state changes back and forth (A→B→A) within one attempt counts a **flip**. Elements are ranked
  by flips, then by their share of the hot DOFs (an element "touches" a hot DOF when it connects that node).
- Stored per failed attempt: the top 20 elements (id, kind, material, flips, tangentRatio, state).

### Per-step nonlinearity map

At each **recorded** step's commit, `probe` over nonlinear elements gives one `tangentRatio` and one `state` per element: two new
element-table channels (`nonlinearity`, `regime`) in the ordinary frames/tiles, so the viewport can contour and scrub them like any
result and summaries give the step and the element where each first left the elastic range. Also per step (all steps, in
`attempts.jsonl`'s sibling `events.jsonl`): counts of elements that newly yielded, reversed, reached a cap or started softening.

### Cost split

Per step: seconds in assembly, factorization, solve and element commit (four `Instant` reads per iteration), in the step record's
high-mode extension (`StepDiagnostic.timing`) and `events.jsonl`.

## Pre-flight checks (both levels)

Run once at decode/compile, as warnings in the validation report, each naming its nodes or elements (they cost nothing during the
run):

- free DOFs with no mass in a transient stage whose only stiffness comes from elements that can soften or go flat (hinge-type
  materials with a flat or negative branch);
- coincident node pairs joined only by zero-length springs, neither carrying mass in a transient stage (on the tower, where
  failures moved once token masses were added elsewhere);
- penalty-spring stiffness (zero-length elastic DOFs) more than 1e4 times the stiffness of the members meeting at the node;
- hysteretic envelopes with an exactly flat post-yield branch;
- staged-only nodes carrying nodal mass (the mass activates the node before its elements exist, and the first stage fails as a
  singular system with no hint why).

Also, for display (not a warning): `installState` in the manifest, per staged-only node, the stage that installs it, so a frontend
can draw it offset by its partner's displacement at installation (PySees' staged-joint gap).

## Wire format and APIs

- `header.diagnostics?: "normal" | "high"` (absent = normal). Native: `carapace run --diagnostics high`. Wasm: the same header.
- `StepOutcome.inStep`, the progress fields, `RecoveryDetail` fields, the summary's per-algorithm costs, the manifest's
  `diagnostics` and `installState`, `attempts.jsonl` / `events.jsonl` and the two channels: all defined in milestone 1.
- `docs/input-format.md`, `docs/results-store.md` (flag bits, `recoveryDetail`, `attempts.jsonl`, `events.jsonl`, the channels, the
  progress fields) and `docs/algorithms.md` (verdicts and what each suggests, resumable recovery, high's measured cost).

## Benchmark gate

A `bench/convergence-diagnostics` script (checked in), run at each milestone and on the branch tip before the PR:

1. The tower perf case (`pysees: PERF=1 npx vitest run src/app/lib/perf`, dumped to native input) and the first 200 steps of the
   EQ1 input of the motivating model (kept out of the repo; any comparable private model will do), each three times, on main and on
   the branch at `normal`.
2. Normal must be within the run-to-run noise of main (target: median within 1%). A regression blocks the milestone.
3. High is measured on the same runs and its overhead is written into `docs/algorithms.md`.
4. Results identical: normal and high, and runs resumed mid-step, give bit-identical displacements to main.

## Milestones (commits on the one branch)

1. **Format and normal.** Wire, store and progress format for both levels; resumable recovery and `inStep`; iteration record,
   verdict, step-record bits, `attempts.jsonl`, per-algorithm costs, progress fields; pre-flight checks and `installState`. After
   this, PySees can build every normal-level view and the readers for high's data.
2. **High, solver side.** Hot DOFs and the cost split (no element changes).
3. **High, elements.** `ElementOps::probe`, material `regime`, flips and blame, the nonlinearity channels and `events.jsonl`.
4. **Close.** Docs, the high overhead number, PySees' checklist against this branch's wasm, full suite, gate, PR, merge, release.

## Tests

- Verdict classification on synthetic sequences (unit).
- Resumable recovery: a run advanced one attempt at a time is bit-identical to one advanced in whole steps, and `inStep` reports
  the attempt, piece size and fraction (core and wire).
- A small frame with a flat-topped hinge and a massless DOF that diverges at a known step: verdict `diverging`, hot DOF at that
  node, the hinge first in the blame list (core).
- A material driven to chatter (a bilinear spring near its yield point under a line-search-free Newton) reports `oscillating`
  and counts flips (core).
- Each pre-flight check fires on a minimal model and stays quiet on the verification cases (input).
- Normal and high runs bit-identical to a run with diagnostics off (core and wire).
- Store: `attempts.jsonl` absent on a clean run, present and readable after a recovered step; old readers ignore it (input).
