# Carapace performance plan: three techniques from Strut

Dec 11, 2026 · @JA

Three self-contained performance changes to Carapace ([jchatkinson/carapace](https://github.com/jchatkinson/carapace), `main` at d62d741, v0.1.2), each an idea Strut measured this week and each rebuilt from scratch in Carapace's own Rust code. Do them in order: Task 1 has the largest payoff and Task 3 starts with a measurement that may end it.

## Context and ground rules

**Goal.** Make Carapace faster without changing any result. Every task below must leave every output bit-for-bit identical, on native and wasm32, serial and `parallel` builds.

**Ground rules for the agent**

- Do not add Strut as a dependency, vendor its code or port its Mojo line by line. Strut is cited only as evidence that the technique pays off.
- One task per branch and per PR. Each PR updates `docs/performance-audit.md` with measured before/after numbers (protocol in the verification section).
- Keep the existing invariants: `core` stays free of wasm-bindgen; results must not depend on the thread count (`core/tests/analysis/parallel.rs`); the `parallel` feature stays off for wasm32.
- Run `cargo test --workspace`, `cargo clippy --workspace --all-targets` and the wasm build before opening each PR. Follow `AGENTS.md` in the repo root for anything it specifies.
- If a task's measured gain is under 2% on every benchmark it targets, stop, record the result as rejected in `docs/performance-audit.md`, and do not merge the code.

**Where the hot paths are**

| Path | File | What it does today |
| --- | --- | --- |
| Linear solver | `core/src/analysis/solver.rs` | faer sparse Cholesky, LU fallback; caches the symbolic analysis by CSC pattern, always refactors numerically |
| Newton driver | `core/src/analysis/newton_loop.rs` | `iterate_to_equilibrium`, shared by static and transient; line search at \~L192 |
| Linear transient | `core/src/analysis/transient.rs` (`Algorithm::Linear` arm, \~L347) | Builds K\_eff and calls `solver.solve` every step |
| Linear static | `core/src/analysis/state.rs` (\~L308) | `form_tangent_and_residual` then `solver.solve` |
| Fiber kernels | `core/src/model/fiber_kernels.rs` | Structure-of-arrays Steel01/Steel02/Concrete01/Concrete02 chunks |
| Scalar Steel02 | `core/src/model/materials/steel02.rs` | `evaluate`, two `powf` per call |
| Assembly | `core/src/model/domain.rs` (`assemble_tangent_and_resistance` \~L1243), `domain/parallel.rs` | Pattern-cached sparse assembly; threaded element loop replays in element order |

## Task 1: Reuse the factorization of a bit-identical matrix

`SparseSolver::factor` should return the previous numeric factorization when the new matrix has exactly the same pattern and value bits. This closes item 1 of `docs/performance-audit.md` (the linear transient refactoring an unchanged K\_eff every step, about 90% of step time on a 14.6k-DOF frame) and item 3 (pushover with `TangentStrategy::Current`), without special-casing linear models.

**Evidence.** Strut added the same check to every solver path: `dyn_shell` went from 2.112 s to 1.006 s (2.10×) and `mrf_dyn` from 1.246 s to 1.128 s, while models whose matrix changes every step were unaffected (geomean −0.4%) ([#89](https://github.com/NathanaelRea/Strut/pull/89), [performance log](https://github.com/NathanaelRea/Strut/blob/main/docs/performance-log.md)).

**Design**

1. Make `SparseFactorization` cheap to clone: wrap `Factors` in an `Arc`. `solve` keeps its signature.
2. Add a numeric cache to `SparseSolver`, behind a `Mutex` like the two symbolic caches: a 64-bit hash of the value bits, an owned copy of the pattern and the values, and the cached `SparseFactorization`.
3. In `factor`, before `is_symmetric`: hash `k.val()` by `f64::to_bits` (FxHash-style or a simple multiply-xor loop; no new dependency needed). On a hash match, confirm with `same_pattern` and an exact comparison of the value bits. Both match → return a clone of the cached factorization. Otherwise factor as today and replace the cache, but only when factoring succeeded.
4. Compare bits, not `==`: `-0.0` vs `0.0` or a NaN counts as a miss. Conservative is correct here.
5. Back-off, so models whose matrix always changes pay almost nothing: after 4 misses in a row, skip the hash and the copy for 8 factorizations, doubling up to 64 while misses continue; any hit resets it. (Strut uses 4 misses and an 8–64 pause.)
6. Keep `StepResult::factorizations` meaning what it does today (factor requests), so `docs/algorithms.md` §8 tests keep passing. Add separate counters on the solver for numeric factorizations performed and cache hits, `#[cfg(test)]` like `symbolic_analyses`, and print them from the benchmark examples.

Call sites that benefit with no change: the `Algorithm::Linear` arms in `transient.rs` (\~L383) and `state.rs` (\~L310), and `newton_loop.rs` L145 when the tangent is unchanged. The extra memory is one copy of the matrix values (8 bytes × nnz).

**Tests** (`core/src/analysis/solver.rs` unit tests and `core/tests/analysis/sparse_solver.rs`)

- [ ] Same matrix twice → one numeric factorization, identical solutions.
- [ ] One value changed by one ulp → miss; `-0.0` vs `0.0` → miss; same values, different pattern → miss.
- [ ] A failed factorization (singular matrix) is not cached, and the next valid matrix still factors.
- [ ] Back-off: after 4 misses hashing pauses, results stay correct, and a repeat after the pause is a hit again.
- [ ] 3D elastic frame, linear transient, 200 steps: exactly 1 numeric factorization, and displacements bit-identical to `main`.
- [ ] Elastic model under `Newton` with `TangentStrategy::Current`: hits after the first factorization.
- [ ] A `PDelta` or corotational model: no false hits (the matrix changes every step).
- [ ] `baseline_dump` output identical to `main` (`comparison/compare_dumps.py`), native and wasm.

**Benchmark.** The audit's 30 × 8 3D elastic frame benchmark was deleted. Add `--transient` to `core/examples/benchmark_frame.rs` for the elastic model (Newmark, Rayleigh with βK = 0, uniform ground motion, dt = 0.01) and report time per step at 3, 5 and 8 bays. Also run `benchmark_rc_frame --transient` as a control that must not slow down by more than noise.

**Out of scope.** `multiply_stiffness` still reassembles every element when βK ≠ 0 (audit item 2). It is a separate follow-up.

**Effort:** about 1–2 days. **Expected benefit:** the audit estimates 0.55 s → \~0.1 s per step on the 14.6k-DOF elastic frame (an estimate; measure it).

## Task 2: Skip Steel02's two powers when they cannot change the result

When |eps\_ratio|^r is below 2⁻⁵⁵, `1.0 + |eps_ratio|.powf(r)` rounds to exactly 1.0 and `1.0.powf(1.0 / r)` is exactly 1.0. Both `powf` calls can then be skipped with bit-identical output. The check reads the exponent bits of |eps\_ratio| and needs no `pow`.

**Evidence.** Strut's version gave `rc_force` 1.070× and `rc_disp` 1.061× at 1 thread, byte-identical on all 950 output-writing cases ([#98](https://github.com/NathanaelRea/Strut/pull/98), [commit e2a314e](https://github.com/NathanaelRea/Strut/commit/e2a314e)). Carapace's `docs/fiber-kernels.md` already records that a vectorized `pow` was 15–20% slower, so skipping `pow` is the remaining lever.

**Where.** The powers are computed in exactly two places:

- `core/src/model/fiber_kernels.rs`, pass 3 of the Steel02 run (\~L999–1001).
- `core/src/model/materials/steel02.rs`, `evaluate` (\~L163–165).

The `d1.powf(0.8)` shift terms (\~L970 and steel02.rs L135/L148) are a different formula. Leave them alone.

**Design**

1. Add one `#[inline]` helper, shared by both call sites, e.g. `pub(crate) fn pow_below_half_ulp_of_one(x: f64, y: f64) -> bool` in `core/src/model/materials/steel02.rs` or a small `materials/math.rs`. `x` is non-negative.
2. Logic: return false if `y` is not > 0 or `x` is NaN/inf (biased exponent 0x7FF). Bound log₂(x) from above: a zero or subnormal `x` gives −1022; otherwise `x = m · 2^E` with m in \[1, 2) gives `E + min(1, (m − 1) / ln 2)`, valid because ln m ≤ m − 1. Return `bound * y <= -55.0`.
3. At both call sites: `let (dum1, dum2) = if pow_below_half_ulp_of_one(abs_ratio, r) { (1.0, 1.0) } else { let d1 = 1.0 + abs_ratio.powf(r); (d1, d1.powf(1.0 / r)) };` (the same operation order as today, so `dum1` is computed before `dum2`).
4. Put the proof in a doc comment on the helper: a true power below 2⁻⁵⁵, computed by any `pow` with error under a few ulps, stays below 2⁻⁵³ (half an ulp of 1.0), so the sum rounds to 1.0, and `pow(1, y) = 1` exactly. The −55 threshold leaves a factor-of-4 margin. This holds for both the native libm and Rust's wasm32 `pow`.

**Tests**

- [ ] Property test of the helper (use the existing `Lcg` in `fiber_kernels.rs` tests): for x across 2⁻¹⁰⁰…2¹⁰, plus 0, subnormals, 1.0, NaN and inf, and r in \[0.5, 30\], whenever the helper returns true, assert `1.0 + x.powf(r) == 1.0` and `(1.0 + x.powf(r)).powf(1.0 / r) == 1.0`.
- [ ] Also assert the helper fires for a meaningful share of realistic inputs (e.g. r = 20, |eps\_ratio| < 0.14), so the shortcut is not dead code.
- [ ] The existing bit-for-bit tests between the batch kernels and `Material::evaluate` still pass.
- [ ] `baseline_dump` identical to `main`, native and wasm.

**Benchmark.** `benchmark_fiber_section` (2D and `--3d`) and `benchmark_rc_frame` (default, `--3d`, `--transient`), native and wasm. Strut's 3–7% is the reference; apply the 2% gate.

**Effort:** about half a day. **Expected benefit:** a few percent on Steel02-heavy fiber models, more in mostly-elastic cycles.

## Task 3: Measure line-search assembly, then decide on force-only trials

This task starts with a measurement and may end there. Reading the code closely shows Carapace already avoids the waste Strut removed in [#100](https://github.com/NathanaelRea/Strut/pull/100) (`mrf_dyn` 1.237×): Strut ran a separate element pass after each line-search update, while Carapace's `iterate_to_equilibrium` forms the tangent and residual in one `form_system` call per trial and reuses the last one as the next iteration's system. The remaining waste is narrower: each rejected trial step size also scatters a global tangent that is thrown away.

**Where.** `core/src/analysis/newton_loop.rs` \~L192–220 (`ls.resolve` closure calls `form_system`); `form_system` comes from `state.rs` (static, via `Domain::form_tangent_and_residual`) and `transient.rs` (Newmark, via `assemble_newmark_system`). Element evaluation goes through `TangentSink` (`core/src/model/elements/ops.rs`); the global sinks are in `core/src/model/domain.rs` (\~L1641–1915).

**Step 1: measure (always do this)**

1. Add a `--line-search <bisection|regula-falsi>` option to `core/examples/benchmark_rc_frame.rs` (static cyclic and `--transient`) and to `benchmark_frame --model fiber`.
2. Count `form_system` calls by purpose (iteration start, line-search trial, final re-evaluation at an unevaluated step size) behind a `#[cfg(test)]` or feature-gated counter, and time two phases separately: element evaluation, and global scatter plus K\_eff combination.
3. Record in `docs/performance-audit.md`: line-search trials per Newton iteration, and the share of step time spent scattering tangents for trials that were later rejected.

**Go/no-go.** Continue only if that discarded-tangent scatter is at least 5% of step time on some benchmark. Otherwise record the measurement and stop: the result is still useful because it shows the line search is already efficient.

**Step 2: force-only trials (only on "go")**

1. Add a resistance-only sink in `domain.rs` that implements `TangentSink` but drops `k` and scatters only `r` (elements still compute their local tangent; only the global scatter is skipped). Add `Domain::form_residual(pseudo_time)` and a Newmark counterpart. Note: when Rayleigh βK ≠ 0 the Newmark residual calls `multiply_stiffness`, which reassembles; the force-only path must not be slower there.
2. Give `iterate_to_equilibrium` a second closure, `form_residual`. Use it for trial step sizes inside `ls.resolve`, then call `form_system` once at the accepted step size.
3. Watch the trade: today, when the accepted step size is the last one evaluated, its system is reused at no extra cost. The new path adds one full element pass in that case. Keep whichever ordering the Step 1 numbers favour, or switch on trial count (full system on the first trial, force-only after).
4. Results must be bit-identical: the tangent at the accepted state is formed by the same element code in the same order.

**Tests (Step 2 only).** Existing line-search tests in `core/tests/analysis/newton.rs` and `algorithms.rs` pass unchanged; a new test asserts identical displacements and iteration counts with and without the change on a softening fiber model; `baseline_dump` identical to `main`.

**Effort:** Step 1 about half a day; Step 2 about 1–2 days. **Expected benefit:** unknown until Step 1. Likely small for fiber models, where material evaluation (not the scatter) dominates.

## Verification and benchmarking

Every PR proves two things: results are bit-identical to `main`, and the targeted benchmark got faster by at least 2%, measured with interleaved runs.

**Bit-identical results**

1. Before changing code, on `main`: `cargo run --release -p carapace-core --example baseline_dump > /tmp/main.json`, and the same with `--features parallel` and 4 threads.
2. On the branch: produce the same dumps and run `python3 comparison/compare_dumps.py /tmp/main.json /tmp/branch.json --rtol 0 --atol 0`. The default tolerance (1e-9) is too loose for this work; zero tolerance means exact equality.
3. The dump includes iteration and factorization counters, so Task 1 must keep `StepResult::factorizations` counting factor requests, not numeric factorizations.
4. Run `comparison/check_refactor.sh` as well. Its cyclic-material CSV check is byte-for-byte and covers Steel02 directly (Task 2).
5. Repeat the dump comparison on the wasm build (`scripts/build-wasm.sh`, then `comparison/load_wasm.mjs`) for at least one transient and one fiber model.

**Timing**

- Release build. Run baseline and branch binaries alternately (A B A B …), at least 7 rounds; report the median paired ratio (baseline time / branch time) and its min–max range. `docs/wasm-performance.md` notes run-to-run noise of several percent, so single runs are not evidence.
- Report native serial, native `parallel` at 4 threads, and wasm under Node (`comparison/wasm_frame.mjs` or `comparison/benchmark.py`).
- Note the machine, the git SHAs and the 1-minute load average next to the numbers.
- Gate: under 2% on every targeted benchmark → rejected; log it in `docs/performance-audit.md` with the numbers so it is not retried.

**Each PR's description includes:** the before/after table, the compare\_dumps output, the new counters (Task 1: numeric factorizations and cache hits; Task 3: `form_system` calls by purpose), and the matching `docs/performance-audit.md` entry.

## Out of scope

- Opt-in changes that alter results (Strut's lagged tangent, 2.02× on its mega-tall but drift error 0.056% → 0.51%).
- Audit item 2 (`multiply_stiffness` reassembly when βK ≠ 0), huge pages, solver kernel work inside faer, and a benchmark CI harness. Each is a separate decision.
- Any dependency on Strut or code copied from it.

## Sources

- Strut [PR #89](https://github.com/NathanaelRea/Strut/pull/89) (factor reuse), [PR #98](https://github.com/NathanaelRea/Strut/pull/98) and [commit e2a314e](https://github.com/NathanaelRea/Strut/commit/e2a314e) (Steel02 shortcut), [PR #100](https://github.com/NathanaelRea/Strut/pull/100) (line-search pass). Figures are from Strut's [docs/performance-log.md](https://github.com/NathanaelRea/Strut/blob/main/docs/performance-log.md) and [speed-up research](https://github.com/NathanaelRea/Strut/blob/main/docs/research/strut-10x-speedup.md) at commit d59af07. The PR description pages themselves were not read.
- Carapace at d62d741: `docs/performance-audit.md`, `docs/fiber-kernels.md`, `docs/wasm-performance.md`, and the source files named above.
