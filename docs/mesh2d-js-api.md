# Carapace `triangulate`: JavaScript API spec (handoff for CalcsApp)

The 2D mesher in Carapace (`carapace-mesh2d`, added in carapace PR #9), as the wasm export `triangulate`. It replaces `triangle-wasm` (Shewchuk's Triangle). This page is everything a caller needs; the design,
algorithms and measurements are in [mesh2d-plan.md](mesh2d-plan.md).

## Getting it

`triangulate` is exported by the same Carapace wasm module CalcsApp already vendors (`public/wasm/carapace`), so
there is no second module to load or initialise:

- Re-vendor with `scripts/vendor-carapace.sh` from a clean Carapace `main` that includes this page (it also has the
  option checks below). Check `public/wasm/carapace/COMMIT`; it should not end in `-dirty`.
- Browser/worker: `const { triangulate } = await loadCarapace()` (`lib/fem/carapace/loadWasm.js`).
- Node (tests, scripts): `const { triangulate } = await loadCarapaceNode()` (`lib/carapace/node.mjs`).

`triangulate` is synchronous. It keeps no module state: calls are independent, may run in several workers at once,
and need no lock, `init`, `makeIO` or `freeIO`. An error throws and leaves the module usable.

## Signature

```ts
triangulate(input: TriangulateInput, options?: TriangulateOptions): TriangulateOutput
```

The TypeScript types below are also in the vendored `carapace_wasm.d.ts`.

### Input (Triangle's field names)

Arrays may be typed arrays or plain number arrays.

| field | type | meaning |
|---|---|---|
| `pointlist` | `Float64Array \| number[]` | flat `x, y` pairs. Required. |
| `segmentlist` | `Uint32Array \| number[]` | flat point-index pairs (zero-based). Each segment becomes a chain of element edges. |
| `holelist` | `Float64Array \| number[]` | flat `x, y` seed pairs; the area around each, bounded by segments, is not meshed. |
| `regionlist` | `Float64Array \| number[]` | flat `[x, y, attribute, maxArea]` per region, as Triangle's `-A -a`. `maxArea <= 0` means no bound. `attribute` must be an integer. |
| `regionsizelist` | `Float64Array \| number[]` | optional, one target edge length per region (`<= 0`: none). New; Triangle has no equivalent. |
| `pointmarkerlist` | `Int32Array \| number[]` | optional, one per point. |
| `segmentmarkerlist` | `Int32Array \| number[]` | optional, one per segment. |

Other keys on the input object are ignored.

### Options

All optional. Unknown keys throw (`unknown option '…'`), so a typo is caught; strip wrapper-only keys (`wasmPath`,
`prepareWasm`) before passing options.

| option | default | meaning |
|---|---|---|
| `minAngle` | `28` | minimum angle in degrees (Triangle's `q`). `0` turns quality refinement off. At most 34. |
| `maxArea` | none | global triangle area bound (Triangle's `a<area>`). A hard limit. |
| `size` | none | global target edge length. |
| `sources` | `[]` | local sizes: `{ at: [x, y], to?: [x, y], size }` (a point, or a segment `at`–`to`). |
| `gradation` | `0.3` | how fast size grows away from a smaller size: `h(x) ≤ h_source + 0.3 · distance`. |
| `fixSegments` | `false` | `false`: any segment may be split. `'boundary'`: Triangle's `Y`. `'all'` or `true`: Triangle's `YY` (no added point on any segment). |
| `fixedEncroachment` | `'near'` | what happens to a new point inside the diametral circle of a segment `fixSegments` keeps whole. `'near'`: rejected only if it lies within a quarter of the segment's length of it. `'reject'`: always rejected, and the bad triangle left as it is (counted in `quality.belowMinAngle`); smoothing does not move points there either. This is Triangle's rule: `fixSegments: 'all'` with `'reject'` is the exact equivalent of `YY`. |
| `placement` | `'frontal'` | `'frontal'`: near-equilateral triangles in rows following the boundary. `'offCentre'`: classic Delaunay refinement, faster. |
| `smoothing` | `3` | smoothing passes over added interior points. `0` gives Triangle-like output. |
| `order` | `1` | `1`: 3-node triangles. `2`: 6-node triangles (Triangle's `o2`). |
| `convexHull` | `false` | keep the whole convex hull triangulated (Triangle's `c`). |
| `maxAddedPoints` | `5000000` | cap on added points; reaching it throws `tooManyPoints`. |
| `mergeTolerance` | `1e-10` | points closer than this × the bounding-box diagonal are merged; a point this close to a segment splits it. |

Switch mapping for the strings CalcsApp builds today:

| Triangle switch | `triangulate` |
|---|---|
| `p`, `z`, `Q` | always (PSLG in, zero-based, quiet) |
| `q30` | `minAngle: 30` |
| `a0.25` (global) | `maxArea: 0.25` |
| `A` + `a` (regional) | `regionlist` as today (attribute and max area per region) |
| `YY` | `fixSegments: 'all', fixedEncroachment: 'reject'` (exact); `fixSegments: 'all'` alone also refines next to fixed segments |
| `Y` | `fixSegments: 'boundary', fixedEncroachment: 'reject'` |

### Output

| field | type | meaning |
|---|---|---|
| `pointlist` | `Float64Array` | flat `x, y` of every node. See "Node numbering" below. |
| `pointmarkerlist` | `Int32Array` | input markers, else 1 on the boundary and 0 inside (Triangle's convention). |
| `trianglelist` | `Uint32Array` | `numberofcorners` nodes per triangle, counter-clockwise. For 6 nodes: corners, then the midsides of edges 0–1, 1–2, 2–0. |
| `numberofcorners` | `3 \| 6` | |
| `triangleattributelist` | `Int32Array` | the region attribute of each triangle (0 outside any region). One per triangle. Triangle returns floats; these are integers. |
| `neighborlist` | `Int32Array` | 3 per triangle: the neighbour across the edge opposite each corner, `-1` on the boundary. |
| `segmentlist` | `Uint32Array` | flat node pairs: every constraint edge of the mesh once (the input segments as split). |
| `segmentmarkerlist` | `Int32Array` | input markers, else 1 on the boundary and 0 inside. |
| `pointNodes` | `Uint32Array` | the node of each input point (`pointNodes[i]` for `pointlist` input index `i`). |
| `segmentNodes` | `{ offsets: Uint32Array, nodes: Uint32Array }` | the nodes along input segment `s`, in order from its first point to its second: `nodes.subarray(offsets[s], offsets[s + 1])`. With 6-node triangles, midside nodes are included between corners. |
| `quality` | object | `triangles`, `nodes`, `addedPoints`, `minAngle`, `maxAngle` (degrees), `medianMinAngle`, `belowMinAngle` (triangles under `minAngle`, from sharp input corners or fixed segments), `medianEdgeRatio` (median edge length / target size; `null` without a size). |
| `preprocessing` | object | `mergedPoints` (`[inputIndex, keptInputIndex]` pairs), `zeroLengthSegments` (input segment indices), `crossings` (points added where segments cross). |

### Node numbering

The output starts with the distinct input points in input order, then points added where segments cross, then points
added by refinement. An input point merged into an earlier one (a duplicate, or within `mergeTolerance`) has no node
of its own. So **output node `i` is input point `i` only when nothing was merged**: always map input points through
`pointNodes`. Input points inside holes still get nodes but no triangles, as in Triangle.

### Errors

Invalid input or a failed mesh throws a JS `Error` with a readable `message`. For mesher errors, `error.detail` is a
tagged object:

| `detail.kind` | extra fields | when |
|---|---|---|
| `invalidInput` | `message` | non-finite coordinates, segment index out of range, wrong marker counts, bad size or angle |
| `degenerate` | | fewer than 3 points, or all collinear |
| `segmentsCross` | `a`, `b` (input segments) | should not happen; crossings are split in preprocessing |
| `holeOutsideDomain` | `hole` | a hole seed outside the meshed area or in another hole (Triangle ignores these) |
| `regionOutsideDomain` | `region` | a region seed outside the meshed area or in a hole |
| `conflictingRegions` | `a`, `b` | two region seeds in the same area with different attribute or bounds |
| `emptyMesh` | | holes or an open outline remove everything (points with no enclosing segments too; pass `convexHull: true` to mesh their hull) |
| `tooManyPoints` | `limit` | `maxAddedPoints` reached (very small sizes or features) |
| `numerical` | `at: [x, y]` | floating-point failure placing a point (not seen in 40 000 random tests) |

Malformed arrays or options (odd-length `pointlist`, a non-integer attribute, an unknown option) throw an `Error`
with no `detail`.

## Behaviour that differs from Triangle

- **Fewer, rounder triangles by default.** `maxArea` stays a hard bound but also sets a target size (an equilateral
  triangle of 0.7 × the bound), and segments are first split to that size. Expect about 7 % fewer triangles and a
  median smallest angle near 60° (Triangle: about 46°). For output close to Triangle's (count, shape, speed), pass
  `placement: 'offCentre', smoothing: 0`.
- **`maxArea` alone implies a target size**: an equilateral triangle of 0.7 × the bound, and a triangle whose
  circumradius × √3 exceeds 1.3 × that size is refined even when its area is within the bound. So the right-triangle
  half of a square cell of side s at the bound (area s²/2) is refined: √3·R = 1.22 s against 1.3 × 0.90 s = 1.17 s.
  Callers that pre-seed a mesh (a lattice of fixed segments to keep whole) should also pass `size`, at least the
  largest cell's diagonal, and `fixedEncroachment: 'reject'`.
- **Fixed segments.** By default (`fixedEncroachment: 'near'`) refinement may place points inside the diametral
  circle of a segment it may not split, as long as they are not within a quarter of its length of it; Triangle never
  does. Pass `'reject'` for Triangle's behaviour, for example to keep each cell of a pre-seeded lattice two
  triangles.
- **Speed.** Default: about 2–3× Triangle's time (about 80 ms for 50 000 triangles in Node). `offCentre` with no
  smoothing: 0.9–1.5×. No size limit beyond memory (Triangle runs out of its 16 MiB heap at about 130 000 triangles).
- **Regional size.** `regionsizelist` replaces the global `size` inside that region, and a finer region grades into
  its neighbours. Area bounds combine as in Triangle (the smaller applies).
- **Seeds outside the domain are errors**, not ignored.
- **Overlapping outlines are fine.** Crossing segments, points on segments and duplicate points are handled and
  reported in `preprocessing`; no pre-splitting is needed.
- **Deterministic.** The same input and options give bit-identical output on the same build, so results can be cached
  by input.

## Example

```js
const { triangulate } = await loadCarapace()
const m = triangulate(
  {
    pointlist: [0, 0, 10, 0, 10, 5, 0, 5, 2, 2, 3, 2, 3, 3, 2, 3],
    segmentlist: [0, 1, 1, 2, 2, 3, 3, 0, 4, 5, 5, 6, 6, 7, 7, 4],
    holelist: [2.5, 2.5],
    regionlist: [5, 4, 1, -1],
  },
  { minAngle: 30, maxArea: 0.1 },
)
// m.trianglelist: Uint32Array, 3 per triangle; m.triangleattributelist: all 1
// nodes along the outline's bottom edge (input segment 0):
const { offsets, nodes } = m.segmentNodes
const bottom = nodes.subarray(offsets[0], offsets[1]) // starts at m.pointNodes[0], ends at m.pointNodes[1]
```

## Migration checklist (per call site)

1. Replace the `triangle-wasm` import, `init`/`makeIO`/`triangulate`/`freeIO` and the lock (`withLock`) with one
   `triangulate(input, options)` call on the loaded Carapace module. Delete the `prepareWasm` fetch shim
   (`createNodeWasmPrep`) once no caller needs it.
2. Translate the switch string with the mapping table above; pass `minAngle` explicitly.
3. Read `trianglelist`, `pointlist`, `triangleattributelist` and `segmentlist` as before. They are typed arrays
   already, so `Array.from` is only needed where code mutates them.
4. Replace coordinate searches for nodes on supports, plates or cuts with `pointNodes` and `segmentNodes`.
5. Map errors: show `error.message`, and branch on `error.detail?.kind` where a specific message helps
   (`holeOutsideDomain`, `regionOutsideDomain`, `conflictingRegions`, `emptyMesh`).
6. Decide per tool whether to keep the new defaults or pass `placement: 'offCentre', smoothing: 0` for
   Triangle-like meshes. Verification cases tuned to Triangle's element counts may need their expected values or
   tolerances revisited with the defaults.
7. When no caller is left, remove `triangle-wasm` from `package.json`.

Call sites as of CalcsApp `abd5884`:

- `lib/section-properties/geometry/triangulate.mjs` (used by `lib/section-properties/analyze.mjs` and
  `lib/mat-foundation/geometry.mjs`, `lib/mat-foundation/spike/model.mjs`): `pzQq{minAngle}[YY][A]a[maxArea]`.
  Its `fixSegments: true` can be passed through as is (it means `'all'`).
- `app/concrete/sectional-analysis/analysis/meshTriangulation.js`: `pzQq30Aa` or `pzQq30a{size}`. Also reads
  `segmentlist`.
- `app/concrete/csfm/femWorker.js`: `pzQq30a{area}YY` with guide segments → `{ minAngle: 30, maxArea, size,
  fixSegments: 'all', fixedEncroachment: 'reject', placement: 'offCentre', smoothing: 0 }` (`size`: the largest
  cell's diagonal), then its own triangle-to-Q4 recombination (unchanged; `neighborlist` can replace any adjacency it builds). Its plate-node and boundary-node
  searches can use `segmentNodes`/`pointNodes`.
- `lib/mat-foundation/geometry.mjs`: the 3-quad split stays until the mat moves to triangle shells (`ShellT3`,
  carapace plan `shell-t3-plan.md`). For the split, Triangle-like triangles (`offCentre`, `smoothing: 0`) are closest
  to today's behaviour.
