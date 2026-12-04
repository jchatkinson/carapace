# Grouped fiber kernels (prototype)

`FiberSection` (2D) stores its fibers as runs of consecutive fibers of one material type with identical
parameters. `Steel02` and `Concrete02` runs (`core/src/model/fiber_kernels.rs`) keep the parameters once and
each per-fiber field as a column, all in one allocation per run, and are evaluated a chunk of fibers at a
time. Other materials stay a plain `Vec<Fiber>` on the old path. `FiberSection3` is unchanged.

Results are bit-identical to the scalar `Material::evaluate`:

- Every fiber does the same floating-point operations in the same order. Branches are computed and
  selected, not skipped. The section sums still run fiber by fiber in the original order.
- Values the scalar ports recompute on every call are cached. Some depend only on the parameters
  (`Concrete02`'s `ec0`, point R and envelope corners; `Steel02`'s `epsy` and `esh`). Others depend only on
  the committed history (`Concrete02`'s reloading line and tension unloading slope; `Steel02`'s `r`). Each
  is computed with the port's own expression, so it has the same bits, and a `Concrete02` trial needs one
  division instead of about fifteen.
- On x86-64 the kernels also run through a copy compiled with AVX2, chosen at run time. Rust never
  contracts `a * b + c` into an FMA, so the AVX2 copy gives the same bits.

`fiber_kernels::tests::batch_kernels_match_scalar_material_evaluate` checks bit equality over random cyclic
histories. The benchmarks print a fingerprint of every load factor (frame) or section response (section),
and the fingerprints match the unmodified tree. `baseline_dump` output and every `cyclic_material` CSV are
byte-identical to the unmodified tree.

## What vectorizes

`Concrete02` vectorizes: 4 lanes with AVX2, 2 with SSE2-only or wasm `simd128`. The SSE2-only copy did not
vectorize in testing, which is why the AVX2 copy exists. `Steel02` stays scalar because its three `powf`
calls are libm calls. Its gain comes from the layout, from dropping the per-fiber `Material` copies (about
30% of baseline instructions were `memcpy` and drop glue of `Material` values), and from the cached values.

A vectorizable `pow` (fdlibm-style `exp(y ln x)`) was tried for `Steel02` and removed. It was 15–20% slower
than glibc's `pow` on these runs, and not bit-identical.

## Measurements

4-core Intel Xeon VM (2.3 GHz, AVX-512), Rust 1.97, release profile (fat LTO). Wasm is the
`wasm32-wasip1` build of the same examples with `+simd128`, run under Node 22 (V8) through WASI, so each
sample includes JIT tier-up. Each figure is the median of 7 interleaved fresh-process runs. Times are
section-kernel ns per fiber evaluation, or solve time.

| Case | Native baseline | Native grouped | Speed-up | Wasm baseline | Wasm grouped | Speed-up |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RC section, 28 `Concrete02` + 3 `Steel02` fibers | 20.2 ns | 11.2 ns | 1.81x | 27.5 ns | 18.8 ns | 1.46x |
| Steel section, 24 `Steel02` fibers | 63.8 ns | 33.5 ns | 1.90x | 81.3 ns | 44.8 ns | 1.81x |
| RC frame 5x3, 35 elements, 160 cyclic steps | 136 ms | 79.5 ms | 1.71x | 196 ms | 129 ms | 1.52x |
| RC frame 10x4, 84 elements, 160 cyclic steps | 391 ms | 234 ms | 1.67x | 499 ms | 306 ms | 1.63x |

Reproduce with `benchmark_fiber_section [--steel]` and `benchmark_rc_frame [--stories 10 --bays 4]` from
`core/examples/`, built at this commit and at its parent.

Two intermediate versions are worth knowing about:

- With one `Vec` per field and per-fiber parameters (about 50 allocations per section), the 10x4 frame
  was slower than baseline despite 32% fewer instructions. The data had too many scattered streams.
  Homogeneous runs and one allocation per run fixed it.
- Without the cached values, computing every branch cost about 2.4x the scalar instructions and cancelled
  the gain.
