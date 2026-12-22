# Solver algorithms and JavaScript configuration

Static and transient analysis support linear solves, Newton iteration with
current/reused/initial tangents, bisection or regula-falsi line search, and
Krylov-accelerated Newton. The same Rust iteration driver serves both analysis
types. These options are exposed through `CarapaceInputV1` and its generated
TypeScript definitions, in both the planar and spatial profiles.

Modal analysis is an eigenvalue solve; it does not use these iteration settings.
Event-to-event stepping is still unimplemented.

Static stages can also use arc-length continuation
(`integrator: { kind: "arcLength", ... }`, see [below](#arc-length-continuation)
and the [design record](arclength.md)) to trace equilibrium paths through
load limits, softening and snap-back.

## Input format and defaults

The `algorithm` field accepts configurable objects:

| Input | Behavior |
| --- | --- |
| `{ kind: "linear" }` | One solve per step; no convergence iteration |
| `{ kind: "newton", ... }` | Newton with configurable tangent and optional line search |
| `{ kind: "krylovNewton", tangent, maxDimension }` | Newton with Krylov acceleration |

Static stages require `algorithm`. Transient stages may omit it; the default
is `{ kind: "newton", tangent: "current" }`, as OpenSees' default algorithm.
`linear` is one Newton iteration per step against the true residual, starting
from the Newmark predictor (OpenSees' `Linear`): exact for a linear model, and
for a nonlinear one the unbalance it leaves is not carried to the next step.
Both stage kinds accept an
optional `convergence` setting; the default is
`{ kind: "normUnbalance", tol: 1e-6, maxIter: 20 }`.
Linear solves ignore convergence settings. For nonlinear dynamic response,
select an iterative algorithm explicitly.

## Tangent strategy and line search

`tangent` is one of:

- `"current"`: rebuild and factor the effective tangent every iteration.
- `"reuseAtStepStart"`: factor once per step and reuse during that step.
- `"initial"`: reuse the initial tangent across steps within that stage.

Newton defaults to `"current"` when `tangent` is omitted. Krylov Newton
requires an explicit tangent and a positive integer `maxDimension`; using
`"reuseAtStepStart"` or `"initial"` trades factorization work for iteration.
Stage transitions construct a new analysis, so tangent caches reset there.

Krylov Newton follows OpenSees' `KrylovNewton` (`solveCurrentStep`/`leastSquares` in
`KrylovNewton.cpp`): the subspace is built from the raw corrections `J^-1 R` solved against the stale
tangent and the updates actually applied, each new update is `r_k + sum c_j (v_j - Av_j)` with `c` from
the least-squares fit, the tangent is re-formed once more than `maxDimension` updates are stored (so
`maxDimension + 1` iterations per factorization, with `maxDimension` capped at the number of equations),
and the convergence test sees the raw correction. OpenSees' `algorithm KrylovNewton` (which forms the
tangent at the start of each step and at each subspace restart) is therefore
`{ kind: "krylovNewton", tangent: "reuseAtStepStart", maxDimension: 3 }`; with `"current"` the tangent is
re-factored every iteration, which leaves nothing to accelerate (plain Newton).

Newton's optional `lineSearch` is either
`{ kind: "bisection", tol, maxIter, maxEta }` or
`{ kind: "regulaFalsi", tol, maxIter, maxEta }`.
Krylov Newton has no line-search field, matching the Rust algorithm enum.
Line-search tolerance must be finite and positive, `maxIter` a positive
integer, and `maxEta` finite and at least 1.

Both follow OpenSees' `BisectionLineSearch`/`RegulaFalsiLineSearch` on
`s(eta) = du . residual(eta)`, the residual after scaling the Newton
correction `du` by `eta`. `tol` is a ratio to `s(0)`, not an absolute
value (OpenSees' default is 0.8):

1. Only when the full step fails the convergence test, and only when
   `|s(1)/s(0)| > tol`. Otherwise `eta = 1`.
2. Bracket: while `s(eta)` keeps the sign of `s(0)` and `eta < maxEta`,
   multiply `eta` by 4; accept it at once if `|s(eta)/s(0)| < tol`. With no
   sign change by then, go back to `eta = 1`.
3. Refine within `[0, eta]`, at most `maxIter` times, until
   `|s/s(0)| <= tol`: the midpoint (`bisection`), or the false-position
   root (`regulaFalsi`) capped at `maxEta`, reset to 1 if the ratio grew
   past `|s(1)/s(0)|`, and at least 0.1 (OpenSees' `minEta` default, not
   configurable). The last step size evaluated is accepted.

Until 2026-12 `tol` was an absolute bound on `|s|` and the search ran on
every unconverged iteration, so with OpenSees' `tol 0.8` bisection failed on
fiber frames that plain Newton solves. `core/tests/analysis/algorithms.rs`
checks iteration counts and displacements against OpenSeesPy.

Convergence kinds are `"normUnbalance"`, `"normDispIncr"`, and `"energyIncr"`;
each takes a finite positive `tol` and positive integer `maxIter`. Transient
`dt` must also be finite and positive. Counts in
the input format are `u32`. Absolute residual tolerances should account for
the force scale and floating-point cancellation in the effective dynamic
system. A tighter tolerance is not necessarily achievable for every model.

`"normDispIncr"` needs no residual, so without a line search the iteration stops as soon as the
increment passes (`||du|| <= tol`, the raw correction under transient `krylovNewton`), before the
system is formed again at the accepted state: commit recomputes each element's state from the
node displacements anyway. That saves one assembly per step (per load step in a static stage);
the iteration count and the accepted state are the same as forming the system and then testing.

`{ kind: "combined", forceTol, momentTol?, relativeTol?, displacementTol?,
maxIter }` checks force equilibrium on every equation, and every configured
criterion must pass:
`|r_i| <= forceTol (momentTol on rotational equations) + relativeTol * F_ref_i`,
where `F_ref_i` is the largest of the committed external force, the
predicted external force, and the committed internal force on that
equation. `momentTol` defaults to `forceTol` and `relativeTol` to `1e-6`.
The optional `displacementTol` additionally bounds the largest component of
the last correction. Unlike a single norm, the per-equation check can't be
diluted by many quiet DOFs, and unlike `normDispIncr`/`energyIncr` it
certifies equilibrium.

Every test is evaluated at the **accepted state** of an iteration: the
residual is reassembled after the correction (and any line-search
rescaling) is applied. Earlier versions checked the residual the
correction was solved against. A linear system therefore converges on its
single solve, with no second confirming iteration, and a step whose
predictor is already balanced takes no solve at all under the force tests.
A zero `maxIter` is rejected.

### Recovering a transient step

A transient stage's `recovery` (input-format) retries a step that fails to converge instead of ending the
stage: at the same `dt` with each fallback algorithm (each with its own `maxIter`), then in pieces, each
committed when it converges and retried the same way; a failed piece halves the size (down to
`dt / 2^maxHalvings`) and two converged pieces double it again. This is what an OpenSees recovery script does
with `algorithm`, `test` and `analyze(1, h)`, so an exported script can reproduce it. The usual script restarts
each half at `dt / 2` whatever its first half needed, and on hard steps that repeats every failed size for every
piece: with eight halvings allowed, one step of a 13k-node tower ran for more than 25 minutes. Carrying the size
that worked into the rest of the step and into the steps after it (which grow back to whole steps once pieces
converge), and `maxFailedAttempts` as a hard cap, bound that cost: on that tower's hard stretch, restarting every
step at `dt` still cost 35–40 failed attempts (about 140 s) per step. The test type and tolerance stay the stage's own: a looser test would change what converged
means for those steps. Arc length has no place here: it solves for a load factor, and a transient step has
none (time fixes the load); halving `dt` is the transient counterpart, and the mass term keeps the effective
operator well conditioned as `dt` shrinks at DOFs that carry mass. A massless DOF gets no such help: a
local mechanism among massless nodes (members whose hinges have all gone flat) fails at any `dt`.

Recovery is a state machine (`TransientAnalysis::advance_attempt`): the step under way, its piece size, streak and
ladder rung live in the analysis, so a caller can take one attempt at a time and report between them (`in_step`)
without changing a bit of the solution. `step` is the loop over it.

### Convergence diagnostics

The shared Newton loop writes one record per iteration into a caller-owned log that keeps its capacity across attempts:
the correction norm the test saw, the residual norm at the accepted state (computed once more for a displacement test,
an O(n) pass against the solve), the line-search factor and whether the tangent was factored. A failed attempt's record
is classified (`analysis::classify`, unit-tested on synthetic sequences):

| verdict | signature | usual remedy |
|---|---|---|
| `diverging` | the correction grows: the rate (geometric mean of the last three ratios of successive norms) is above 1.2, the last is ten times the first, or it went non-finite; also any attempt an element ended by failing to determine its own state | a smaller step; a mechanism or missing mass |
| `oscillating` | the last three differences alternate in sign and each is over 5% of its value, or every other value repeats (within 10%) while neighbours differ | a line search or another algorithm; often a material flipping between branches |
| `stalling` | rate between 0.8 and 1.2 | refresh the tangent (Newton instead of a reused one) |
| `slow` | rate below 0.8, out of iterations | more iterations |
| `singular` | the tangent would not factor, or solved to non-finite values | constraints, released DOFs, a massless mechanism |

`normal` stops there: two clock reads per attempt and per step, the record, the verdict, nothing per element. `high` adds,
behind one level test per iteration: the last two iterations' corrections and (scaled) residuals, from which the
twenty equations that moved most are chosen on failure; a probe of every nonlinear element (those with a material that
can leave its initial stiffness) at each iteration, counting regime flips; and the time split of assembly,
factorization, solve and commit. After each step it probes the nonlinear elements once more for that step's events.
The probe takes the tangent just beyond the current strain, outward: at a committed point on the yield surface the
tangent at the point itself is still the elastic one, while the next load step sees the yielded one.

Measured overhead (`bench/convergence-diagnostics.sh`, the first 192 steps of a 13k-node tower's earthquake record with
recovery in its last steps, two runs each): `normal` took 365–382 s against 399–401 s without diagnostics (within noise),
`high` about 9% more (436 s). Stored results were bit-identical in every run.

## Examples

These objects go in `sequence.stages` or `sequence3.stages` of an otherwise
complete `CarapaceInputV1` payload:

```typescript
import type { StageSpec } from "./pkg/carapace_wasm.js";

const staticStage = {
  kind: "static",
  id: "pushover",
  steps: 100,
  integrator: { kind: "displacementControl", node: 1, dof: 0, increment: 0.01 },
  algorithm: {
    kind: "newton",
    tangent: "current",
    lineSearch: { kind: "bisection", tol: 0.8, maxIter: 10, maxEta: 10 },
  },
  convergence: { kind: "normUnbalance", tol: 1e-6, maxIter: 100 },
  holdPatternsAfter: [],
} satisfies StageSpec;

const transientStage = {
  kind: "transient",
  id: "earthquake",
  steps: 1000,
  dt: 0.01,
  damping: { alphaM: 0.1, betaK: 0 },
  groundMotions: [], // supply acceleration time series here when needed
  algorithm: { kind: "krylovNewton", tangent: "reuseAtStepStart", maxDimension: 3 },
  convergence: { kind: "normUnbalance", tol: 1e-6, maxIter: 100 },
} satisfies StageSpec;
```

## Arc-length continuation

`{ kind: "arcLength", initialRadius, scales, ... }` follows the equilibrium
path with a scaled spherical constraint, correcting displacement and load
factor together, so load limits, negative stiffness, snap-through and
snap-back pass without special handling. A stage's `steps` is its step
cap; the optional `stop` criteria can end it earlier. The full design,
derivations and verification are in [arclength.md](arclength.md).

| Field | Meaning |
| --- | --- |
| `initialRadius`, `minRadius?`, `maxRadius?` | Dimensionless radius; omitted bounds default to `initialRadius` (fixed radius) |
| `scales` | `{ kind: "explicit", displacement, rotation?, load }` (rotation required only when rotational DOFs are active: a model of trusses and membranes has none, so it can be omitted) or `{ kind: "auto", load }` (translation/rotation scales from the first elastic tangent) |
| `direction?` | `"increasing"` (default) or `"decreasing"` initial load direction |
| `predictor?` | `"secant"` (default; the tangent is still used after a cutback or sharp turn) or `"tangent"` |
| `seed?` | `{ components: [{ node, dof, value }], load }` orienting a singular first tangent |
| `targetIterations?`, `maxRetries?` | Radius adaptation target (default 6) and cutbacks per step (default 8) |
| `arcTolerance?`, `correctionTolerance?` | Constraint tolerance `|g|/s^2` (default `1e-8`); optional bound on the last coupled correction relative to the radius |
| `backtracking?` | `{ armijo, minStep }` (defaults `1e-4`, `1/128`) |
| `stop?` | `{ displacement?: { node, dof, value, exact? }, loadFactor?: { value, exact? }, loadFactorZeroCrossing?, maxChordLength? }` |

Arc length requires `{ kind: "newton" }` with the
current tangent and no line search (its own coupled backtracking replaces
line search), and a `normUnbalance` or `combined` test. When `convergence`
is omitted it defaults to `{ kind: "combined", forceTol: 1e-6, maxIter: 30 }`.
The stage must start in equilibrium, and active load patterns must be
`linear`, `constant` or held constant (an active `path` series is
rejected). Each step reports `StepOutcome.continuation`: radius, retries,
corrector solves, factorizations, force and constraint measures,
accumulated chord length, the sign of `det K`, `bifurcationSuspected` when
that sign changed without a load reversal, and which stop criterion ended
the stage. The load factor can fall and repeat during continuation, so
recorder samples are ordered by their sample index, never by load factor.

```typescript
const pushover = {
  kind: "static",
  id: "softening pushover",
  steps: 500,
  integrator: {
    kind: "arcLength",
    initialRadius: 0.05, minRadius: 0.005, maxRadius: 0.2,
    scales: { kind: "explicit", displacement: 0.01, rotation: 0.01, load: 100 },
    stop: { displacement: { node: 12, dof: 0, value: 0.5, exact: true } },
  },
  algorithm: { kind: "newton" },
  holdPatternsAfter: [],
} satisfies StageSpec;
```

Runtime arc-length failures are structured too: `initialStateNotInEquilibrium`,
`unsupportedLoadSeries`, `zeroLoadSensitivity`, `missingSeedDirection`,
`cutbacksExhausted { step, attempts, radius, lastFailure }`.

## Errors

Malformed shapes throw during input deserialization. Invalid numeric solver
settings throw a structured `DecodeError` with
`{ kind: "invalidAnalysisOption", stage, field }`. Failure to converge while
stepping appears in `StepOutcome.error`; it stops the sequence and remains
set on subsequent calls. Already-produced recorder batches remain available.

## Verification and remaining gaps

Native tests in `core/tests/analysis/algorithms.rs` and
`core/tests/dynamics/transient_corrector.rs` verify the solver implementations.
`input/tests/wire/stages.rs` verifies configurable algorithms
against nonlinear static and transient equilibrium. The generated-package
test `wasm-bridge/tests/boundary-smoke.ts` covers both profiles, algorithm objects, validation, transient convergence failure, and arc length.
Arc-length continuation is verified by `core/tests/analysis/arclength_softening.rs`,
`core/tests/analysis/arclength_continuation.rs` and
`input/tests/wire/arclength.rs`.

The JS interface still lacks initial nodal displacement/velocity input,
iteration/factorization diagnostics for the non-arc-length integrators,
and custom Series-material tolerance settings. PySees emits algorithm objects for its supported solver choices.

The [archived algorithm design](obsolete/algorithm-design.md) preserves the
original derivations, Xara references, section numbering used by source
comments, and implementation sequence. Its Part I is implemented. Part II
(§9–§17) describes the remaining event-to-event stepping proposal.
