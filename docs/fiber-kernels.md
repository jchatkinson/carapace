# Grouped fiber kernels (prototype)

`FiberSection` (2D) and `FiberSection3` (3D) store their fibers as runs of consecutive fibers of one material
type with identical parameters, each run with its own coordinate and area arrays. `Steel01`, `Concrete01`,
`Steel02` and `Concrete02` runs (`core/src/model/fiber_kernels.rs`) keep the parameters once and each
per-fiber history field as a column, all in one allocation per run. They are evaluated 16 fibers at a time
from strains the section computes, so the same kernels serve 2D and 3D. Other materials stay a plain
`Vec<Material>` on the old path.

Results are bit-identical to the scalar `Material::evaluate`:

- Every fiber does the same floating-point operations in the same order. Branches are computed and
  selected, not skipped. The section sums still run fiber by fiber in the original order.
- Values the scalar ports recompute on every call are cached. Some depend only on the parameters
  (`Concrete02`'s `ec0`, point R and envelope corners; `Concrete01`'s `ec0` and softening slope;
  `Steel01`'s `fy(1-b)`, `esh`, `epsy`; `Steel02`'s `epsy` and `esh`). Others depend only on
  the committed history (`Concrete02`'s reloading line and tension unloading slope; `Steel02`'s `r`). Each
  is computed with the port's own expression, so it has the same bits, and a `Concrete02` trial needs one
  division instead of about fifteen.
- On x86-64 the kernels also run through a copy compiled with AVX2, chosen at run time. Rust never
  contracts `a * b + c` into an FMA, so the AVX2 copy gives the same bits.

`fiber_kernels::tests::batch_kernels_match_scalar_material_evaluate` checks bit equality for all four
materials (two parameter sets each) over random cyclic histories.
`fiber_section::tests::grouped_sections_match_naive_fiber_loop_bit_for_bit_2d_and_3d` checks 2D and 3D section
responses, tangents and fiber stresses against a naive fiber loop, with interleaved runs and an unbatched
material. The benchmarks print a fingerprint of every load factor (frame) or section response (section),
and the fingerprints match the unmodified tree. `baseline_dump` output and every `cyclic_material` CSV are
byte-identical to the unmodified tree.

## What vectorizes

`Concrete02`, `Concrete01` and the `Steel01` trial vectorize: 4 lanes with AVX2, 2 with SSE2-only or wasm
`simd128`. The SSE2-only copy did not vectorize in testing, which is why the AVX2 copy exists. A `Steel01`
trial needs no `powf`: its hardening shifts only change on a load reversal, so that bookkeeping (and its
`powf`) runs per fiber on commit. `Steel02` stays scalar because its three `powf`
calls are libm calls. Its gain comes from the layout, from dropping the per-fiber `Material` copies (about
30% of baseline instructions were `memcpy` and drop glue of `Material` values), and from the cached values.

A vectorizable `pow` (fdlibm-style `exp(y ln x)`) was tried for `Steel02` and removed. It was 15–20% slower
than glibc's `pow` on these runs, and not bit-identical. A faster approximate `pow` is possible, but results
would then drift from OpenSees in the last bits, so it is left out.

What is left is skipping the two Menegotto-Pinto `powf` calls when they cannot change the result
(`menegotto_pinto_powers` in `materials/steel02.rs`, shared by both paths). When `|eps_ratio|^r` is certainly
below `2^-55`, judged from the exponent bits of `|eps_ratio|`, `1 + |eps_ratio|^r` rounds to exactly 1.0 and its
`1/r` power is exactly 1.0, so the output is bit-identical. It fires near a reversal point and through most
of an elastic excursion while `r` is still near `R0` (at `r = 20`, for nearly every `|eps_ratio|` below 0.14), and
rarely once large excursions have softened `r`. Measurements: `docs/performance-audit.md`.

## Measurements

4-core Intel Xeon VM (2.3 GHz, AVX-512), Rust 1.97, release profile (fat LTO). Wasm is the
`wasm32-wasip1` build of the same examples with `+simd128`, run under Node 22 (V8) through WASI, so each
sample includes JIT tier-up. Each figure is the median of 7 interleaved fresh-process runs. Times are
section-kernel ns per fiber evaluation, or solve time.

| Case | Native baseline | Native grouped | Speed-up | Wasm baseline | Wasm grouped | Speed-up |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2D RC section, 28 `Concrete02` + 3 `Steel02` fibers | 21.0 ns | 11.8 ns | 1.77x | 29.0 ns | 20.4 ns | 1.42x |
| 2D RC section, 28 `Concrete01` + 3 `Steel01` fibers | 14.8 ns | 6.7 ns | 2.20x | 19.2 ns | 14.9 ns | 1.29x |
| 2D steel section, 24 `Steel02` fibers | 67.0 ns | 38.4 ns | 1.75x | 85.6 ns | 52.7 ns | 1.63x |
| 2D steel section, 24 `Steel01` fibers | 17.8 ns | 4.5 ns | 3.99x | 25.3 ns | 11.9 ns | 2.13x |
| 3D RC section, 112 `Concrete02` + 12 `Steel02` fibers | 22.5 ns | 10.2 ns | 2.21x | 30.0 ns | 18.4 ns | 1.63x |
| 3D RC section, 112 `Concrete01` + 12 `Steel01` fibers | 16.0 ns | 6.0 ns | 2.67x | 20.6 ns | 13.5 ns | 1.53x |
| 2D RC frame 5x3, 35 elements, `02` materials | 144 ms | 85.1 ms | 1.69x | 198 ms | 140 ms | 1.41x |
| 2D RC frame 5x3, 35 elements, `01` materials | 116 ms | 59.2 ms | 1.97x | 159 ms | 105 ms | 1.51x |
| 2D RC frame 10x4, 90 elements, `02` materials | 415 ms | 258 ms | 1.61x | 529 ms | 356 ms | 1.49x |
| 3D RC frame 3 stories, 2x2 bays, 63 elements, `02` materials | 1191 ms | 834 ms | 1.43x | 1522 ms | 1040 ms | 1.46x |
| 3D RC frame 3 stories, 2x2 bays, 63 elements, `01` materials | 995 ms | 689 ms | 1.44x | 1328 ms | 925 ms | 1.44x |

Frames run 160 cyclic displacement-controlled steps. The 3D frame's sections have 118 fibers (each concrete
layer in 4 strips, each bar layer as 2 bars); the rest of its time is the 12x12 element and larger system
work the kernels do not touch.

Reproduce with `benchmark_fiber_section [--steel] [--materials 01] [--3d]` and
`benchmark_rc_frame [--stories N --bays N] [--materials 01] [--3d]` from `core/examples/`, built at this
branch and at `main` (copy the two example files into the `main` tree).

Two intermediate versions are worth knowing about:

- With one `Vec` per field and per-fiber parameters (about 50 allocations per section), the 10x4 frame
  was slower than baseline despite 32% fewer instructions. The data had too many scattered streams.
  Homogeneous runs and one allocation per run fixed it.
- Without the cached values, computing every branch cost about 2.4x the scalar instructions and cancelled
  the gain.
