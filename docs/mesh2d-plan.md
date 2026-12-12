# mesh2d: a native 2D mesher for Carapace (plan, revised)

Status: phase 1 (triangles) implemented 2026-12-10 in `mesh2d/` (`carapace-mesh2d`), with the wasm export
`triangulate`, the `carapace mesh` CLI subcommand and tests; CalcsApp has not switched yet. Revises the first draft (written from the CalcsApp side) after a survey of
open-source meshers and of CalcsApp's Triangle call sites, and in light of `ShellT3` ([shell-t3-plan.md](shell-t3-plan.md)).

Goal: replace `triangle-wasm` in CalcsApp (and give PySees its missing general mesher) with a fast, reentrant 2D
mesher in Rust that ships in the Carapace wasm module. The first deliverable is a drop-in for how CalcsApp calls
Triangle today; it deviates where that buys quality, speed or less caller code.

## What changed from the first draft

1. **Triangles first, quads later.** With `ShellT3` (MITC3 bending and shear, ANDeS membrane) a triangle mesh carries
   the same physics as `Shell4`. The mat foundation no longer needs quads: it can mesh with triangles directly instead
   of splitting each triangle into 3 blunt quads. The all-quad pipeline (matching, clean-up, untangling) was the
   largest and riskiest part of the first draft; it moves to an optional later phase, decided on whether `ShellT3`
   meshes are good enough in practice.
2. **Own CDT, not `spade`.** See "Build or reuse" below.
3. **A size field, not only an area bound.** Triangle bounds triangle *area* (globally or per region). FE callers
   think in element *size*, and want grading near columns and corners. mesh2d takes a size field (global, per
   region, point and segment sources, a grading limit) and still accepts Triangle's `maxArea` for compatibility.
4. **Frontal point placement** as the quality mode (rows of near-equilateral triangles following boundaries), with
   classic off-centre Delaunay refinement as the guaranteed fallback. Pick the default by measurement.
5. **Node maps out.** Every CalcsApp caller recovers "which mesh nodes lie on this input segment / at this input
   point" by searching coordinates (the CSFM worker does an O(n) scan per point). mesh2d returns them directly.

## How CalcsApp uses Triangle today

| Call site | Switches | Uses |
|---|---|---|
| `lib/section-properties/geometry/triangulate.mjs` (also the mat foundation via `geometry.mjs`) | `pzQq{minAngle}[YY][A]a[maxArea]` | regions with attribute and max area, holes, global max area, `YY` for the structured/unstructured seam |
| `app/concrete/sectional-analysis/analysis/meshTriangulation.js` | `pzQq30Aa` or `pzQq30a{size}` | regions, holes; reads `pointlist`, `trianglelist`, `segmentlist`, attributes |
| `app/concrete/csfm/femWorker.js` | `pzQq30a{area}YY` | guide segments (no Steiner points on segments), then its own triangle-to-Q4 recombination; nearest-node searches for plate nodes |
| `lib/mat-foundation/geometry.mjs` | `minAngle 28`, `maxArea` from `2·size`, `fixSegments` for the seam | structured grid where it can, Triangle fill elsewhere, then each triangle split into 3 quads |

All four serialise calls behind a lock because `triangle-wasm` has module-level state and a fixed heap, and an abort
leaves it unusable. So the compatibility surface is small: `p`, `z`, `Q`, `q<angle>`, `A`, `a` (global and per
region), `Y`/`YY`. Outputs used: `pointlist`, `trianglelist`, `triangleattributelist`, `segmentlist`.

## Survey (what exists, what we can use)

Licences matter: Triangle's own page says it may not be sold or included in commercial products without a licence
from the author, so **its source must not be ported or translated** (that includes Triangle.NET, a port). The same
caution applies to JIGSAW (a fork's licence text says commercial distribution needs an arrangement with the author;
the original's LICENSE was not read) and to GPL codes (Gmsh, CGAL's Mesh_2 under GPL). We work from published
algorithms only. The robust predicates are public domain; the `robust` crate (MIT/Apache) implements them.

| Code | Licence | Algorithms | Takeaway |
|---|---|---|---|
| Triangle (Shewchuk) | non-free (see above) | divide-and-conquer Delaunay, CDT, Ruppert/Chew refinement | the behaviour to match; source off-limits |
| `spade` (Rust) | MIT/Apache | incremental CDT, refinement with angle limit, one global max area, `keep_constraint_edges`, outer faces found by flood fill from the outside without crossing constraints | good CDT, but refinement is too limited for us (below) |
| `cdt` (Rust) | MIT/Apache (check) | sweep-line CDT, exact predicates | CDT only, no refinement |
| Gmsh | GPL | MeshAdapt, Delaunay, Frontal-Delaunay (after Rebay), Frontal-Delaunay for quads (L∞ norm), Blossom-Quad recombination, quasi-structured quads | the reference for *quality* modes; read the papers, not the code |
| JIGSAW (Engwirda) | restricted (see above) | "restricted" Frontal-Delaunay with off-centre points | same frontal idea as Gmsh; papers only |
| CGAL Mesh_2 | GPL/commercial | Delaunay refinement, Lloyd and ODT optimisation | smoothing ideas |
| DistMesh (Persson & Strang) | GPL | force-based node relaxation on a size function | very good shapes but slow (many retriangulations); use its size-function ideas, not the method |
| delaunator / earcut | ISC | unconstrained Delaunay / polygon ear clipping | too limited |

Algorithms worth taking (references at the end, with what was checked):

- **Delaunay refinement** (Ruppert, Chew; unified by Shewchuk): split encroached segments, insert a point for each
  bad triangle. Terminates for minimum angles up to about 20° in general and works well to about 30° in practice.
- **Off-centres** (Üngör): put the new point on the perpendicular bisector of the bad triangle's shortest edge, no
  further than needed, instead of at the circumcentre. Same guarantees, noticeably fewer added points.
- **Frontal Delaunay** (Rebay; Gmsh's default 2D algorithm; JIGSAW): refine bad triangles adjacent to already-good
  ones first, and place the point so that it forms a (near) equilateral triangle of the local target size on the
  front edge. Gives rows of regular triangles following the boundary, which is what an engineer expects. It is the
  same Bowyer–Watson loop as refinement with a different queue order and point rule, so it is cheap to add.
- **Small input angles**: split segments at concentric shells (powers of two from the shared vertex) so splits near
  a sharp corner do not cascade, and do not try to fix triangles whose small angle is forced by the input. Plus a
  cap on added vertices that returns an error.
- **Size function with gradient limiting** (Persson): `h(x) = min(h_global, h_region, min_i(h_i + (g−1)·d_i(x)))`
  for point/segment sources, with a grading ratio `g` (about 1.2–1.3). The closed form for sources is enough here;
  no PDE solve.
- **Smoothing** (ODT, Chen): a few passes of ODT or "smart" Laplacian on Steiner points, each move accepted only if
  the worst angle of the patch improves, with Delaunay flips after each pass. Cheap, and Triangle has nothing like
  it.
- **Quads (later)**: frontal Delaunay in the L∞ norm (right-angled triangles aligned with the boundary) plus
  minimum-cost perfect matching (Blossom-Quad), as in Gmsh.

### Build or reuse the CDT

`spade` would give a CDT on day one, but we need from the data structure: per-triangle region tags propagated by
seed points (Triangle semantics, not parity), a size field and region-dependent area bounds in refinement, a record of
which input segment each sub-segment came from (for `segmentNodes` and markers), `YY`-style "never split this
segment", concentric-shell splitting, deterministic tie-breaking, and buffers reused between calls. That means
writing our own refinement against `spade`'s internals or a fork. A triangle-based CDT on flat arrays is a well
understood ~1–1.5k lines, gives us Triangle's `neighbors` output for free and keeps allocation under control.
**Decision: own CDT, `robust` for predicates, `spade` as a test oracle** (dev-dependency: the triangulation of a
point set without constraints must match, up to cocircular ties).

## Crate and API (as built)

Workspace crate `mesh2d/` (`carapace-mesh2d`): plain Rust, no wasm dependency, no dependency on `carapace-core`;
`robust` (MIT/Apache) for the exact predicates; a `tsify` feature for TypeScript derives. Exposed through
`carapace-wasm` (`wasm-bridge/src/mesh.rs`) and `carapace mesh` (`docs/native-api.md`).

### Rust

`triangulate(&Pslg, &MeshOptions) -> Result<Mesh, MeshError>` (`mesh2d/src/lib.rs` has the doc comments):

- `Pslg`: `points`, `pointMarkers`, `segments` (index pairs), `segmentMarkers`, `fixedSegments` (segments kept
  whole whatever `segmentSplitting` says, as `YY` for those only; input points on one still split it; Rust only, for
  `carapace-areamesh`'s shared lines, not in the JavaScript API), `holes` (seeds), `regions` (`seed`, `attribute`,
  `size`, `maxArea`).
- `MeshOptions` (defaults in brackets): `minAngle` [28, at most 34], `size`, `maxArea`, `sources` (point or segment
  with a size), `gradation` [0.3: `h(x) ≤ h_s + 0.3·distance`], `segmentSplitting` [`split` | `keepBoundary` (`Y`) |
  `keepAll` (`YY`)], `fixedEncroachment` [`near` | `reject`: Triangle's rule for points encroaching a segment that
  may not be split], `placement` [`frontal` | `offCentre`], `smoothing` [3 passes], `order` [`tri3` | `tri6`],
  `convexHull` [false; Triangle's `c`], `maxAddedPoints` [5 000 000], `mergeTolerance` [1e-10 of the bounding-box
  diagonal].
- `Mesh`: `points` (distinct input points first, in input order, then crossing points, then added points),
  `pointMarkers`, `triangles` (flat, 3 or 6 per triangle, counter-clockwise; `tri6` midsides on edges 0–1, 1–2, 2–0),
  `triangleAttributes`, `neighbors` (opposite each corner, -1 on the boundary), `segments` and `segmentMarkers` (each
  constraint edge once; Triangle's marker convention: input markers, else 1 on the boundary), `pointNodes`,
  `segmentNodes` (per input segment, nodes in order from its first point; `tri6` lists include midside nodes on
  pieces that are element edges), `quality` (min/max angle, median smallest angle, count below `minAngle`, median
  edge length / target size), `preprocessing` (merged points, zero-length segments, crossings added).
- `MeshError` (tagged, `kind`): `invalidInput`, `degenerate`, `segmentsCross`, `holeOutsideDomain`,
  `regionOutsideDomain`, `conflictingRegions` (two seeds in one area with different properties), `emptyMesh`,
  `tooManyPoints`, `numerical`. Nothing is dropped silently; merges are reported.

Semantics that differ from Triangle, on purpose:

- A region's `size` replaces the global `size` there (area bounds combine, as in Triangle). A region finer than its
  neighbour grades into it from their shared boundary.
- `maxArea` stays a hard bound, but it also sets a target size (the equilateral triangle of 0.7 × the bound), and
  segments are pre-split to the size field. So `maxArea` alone gives near-equilateral meshes rather than Triangle's
  spread of triangles under the bound, with about 7 % fewer triangles.
- A hole or region seed outside the domain is an error (Triangle ignores it).
- Smoothing is on by default (`smoothing: 0` for Triangle-like output).

### JavaScript

`triangulate(input, options?)` from the Carapace wasm module, with Triangle's field names and typed arrays (plain
arrays accepted). TypeScript types `TriangulateInput`/`TriangulateOptions`/`TriangulateOutput` are in the generated
`.d.ts`.

```ts
triangulate(
  { pointlist, segmentlist?, holelist?, regionlist?,      // regionlist: [x, y, attribute, maxArea]*, maxArea <= 0: none
    regionsizelist?, pointmarkerlist?, segmentmarkerlist? },
  { minAngle?, maxArea?, size?, sources?, gradation?, fixSegments?: boolean | 'boundary' | 'all',
    fixedEncroachment?: 'near' | 'reject', placement?: 'frontal' | 'offCentre', smoothing?, order?: 1 | 2, convexHull?, maxAddedPoints?, mergeTolerance? },
) => { pointlist, pointmarkerlist, trianglelist, numberofcorners, triangleattributelist, neighborlist,
       segmentlist, segmentmarkerlist, pointNodes, segmentNodes: { offsets, nodes }, quality, preprocessing }
```

Mapping from CalcsApp's switches: `pzQ` is implied, `q30` → `minAngle: 30`, `a<A>` → `maxArea: A`, `A` + regional
`a` → `regionlist` as today, `YY` → `fixSegments: 'all'` (or `true`). Unknown option keys throw. The full
caller-facing spec is [mesh2d-js-api.md](mesh2d-js-api.md). Attributes are integers (a non-integer attribute is an
error, not truncated). Errors throw an `Error` whose `detail` is the tagged `MeshError`; the module keeps working.
Calls are independent, so CalcsApp's locks can go. `wasm-bridge/tests/mesh-smoke.ts` (in CI) exercises it.

## Algorithm (as built)

1. **Preprocess** (`pre.rs`): merge points within the tolerance (grid hash), split segments at points lying on them
   and at proper crossings (sweep over x), report all of it.
2. **Delaunay** (`tri.rs`): flat triangle arrays with ghost triangles closing the hull; Bowyer–Watson insertion in
   Hilbert order; stochastic walk for point location.
3. **Segments**: remove the triangles a piece crosses and fill both sides as constrained Delaunay pseudo-polygons.
   Constraint edges that the removed region wraps around without crossing (a non-convex pair of removed triangles)
   are restored afterwards; found by the randomized test.
4. **Regions and holes**: flood fill bounded by constraints from the hull (unless `convexHull`), the hole seeds and
   the region seeds. Exterior triangles stay in the structure with an exterior tag, so splitting a boundary segment
   needs no special case. After this, cavities never grow into ghost or exterior triangles (the hull can become
   slightly non-convex once points are split onto hull segments, and exterior slivers of nearly collinear boundary
   points have no usable geometry); only the exterior triangle across a segment being split is replaced.
5. **Refine** (`refine.rs`): segments are first split to the size field (integrating 1/h along them); then a queue of
   encroached sub-segments (diametral circle; concentric-shell splits next to input vertices) and a priority queue of
   bad triangles (smallest angle below the limit, circumradius above 1.3 × h/√3, or area above the bound).
   - Shape-only bad triangles get Üngör's off-centre; too-large ones, in `frontal` mode, a point on the bisector of
     their front edge (shared with a good triangle or a segment) forming a near-equilateral triangle of the local
     size; in `offCentre` mode, the circumcentre. Where two fronts meet and the frontal point lands within h/2 of a
     vertex, the circumcentre is used instead (it otherwise leaves clusters of small triangles).
   - A point that encroaches a splittable segment is dropped and the segment split. A segment that may not be split
     (`Y`/`YY`, or shorter than 1e-9 of the domain, which only happens in cascades at very sharp corners) blocks a
     point beyond it or within a quarter of its length; the triangle is then left as it is and counted in
     `quality.belowMinAngle`. With `fixedEncroachment: reject`, a segment kept whole by `Y`/`YY` blocks any point in
     its diametral circle (Triangle's rule, so a lattice of fixed segments gets no points inside its cells), and
     smoothing does not move a point into one either; the tiny-segment case keeps the quarter-length rule.
   - Triangles in a sharp input corner (shortest edge joining two segments that meet at less than 60°, on the same
     concentric shell, third vertex nearer the corner) are not refined for angle.
   - Ties break on triangle index, so output is deterministic (tested byte for byte).
6. **Smooth**: per pass, each added interior point whose surrounding triangles have a smallest angle below about 37°
   tries the optimal-Delaunay position (area-weighted circumcentres), then the Laplacian one, keeping a move only if
   the worst triangle around it does not get worse and no area bound is broken; then Delaunay flips around the moved
   points.
7. **Output** (`output.rs`): numbering, markers, `tri6` midsides, segment node chains (following the segment's own
   constraint edges), quality.

## Measurements (2026-12-10)

Under Node 24 (wasm, `scripts/build-wasm.sh`), against `triangle-wasm` 1.0.0 as CalcsApp uses it, minimum angle 28,
best of 5 (`comparison/mesh2d_vs_triangle.mjs`). "Off-centre" is `placement: 'offCentre', smoothing: 0`; "frontal"
is the default.

| domain | max area | mesher | triangles | ms | min angle | median smallest angle |
|---|---|---|---|---|---|---|
| square 10×10 | 0.005 | Triangle | 30 951 | 22.9 | 28.0 | 46.2 |
| | | mesh2d off-centre | 30 822 | 20.1 | 28.7 | 46.2 |
| | | mesh2d frontal | 28 752 | 46.8 | 28.4 | 60.0 |
| plate 20×10, 10 holes | 0.005 | Triangle | 52 370 | 27.4 | 28.0 | 46.2 |
| | | mesh2d off-centre | 52 406 | 36.8 | 28.1 | 46.2 |
| | | mesh2d frontal | 48 830 | 79.5 | 30.2 | 60.0 |
| plate 20×10, 10 holes | 0.002 | Triangle | out of memory (fixed 16 MiB heap; module unusable after) | | | |
| | | mesh2d frontal | 121 919 | 207 | 28.8 | 60.0 |
| square 10×10 | 0.0005 | mesh2d frontal | 285 995 | 586 | 29.7 | 60.0 |

- Off-centre matches Triangle's quality at 0.9–1.5× its time. Frontal costs 2–3× Triangle's time and gives a
  near-equilateral lattice (median smallest angle 60°) with about 7 % fewer triangles.
- Smoothing (native, plate with holes, measured during development): with size 0.1 and frontal placement,
  triangles with an angle under 35° drop from 1.4 % to 0 % and the largest angle from 119° to 105°, for about 15 %
  more time; with an area bound only and off-centre placement, 5 % → 0.3 % under 35°.
- Native (`cargo run --release -p carapace-mesh2d --example bench`): about 0.5–1 million triangles per second.
- Robustness: `mesh2d/tests/random.rs` runs 400 random inputs per `cargo test`; 2 × 20 000 were run once (two seeds)
  with no failure and one input stopped by the added-point cap (a 33° request).

## Phases

1. **Triangles** (done in this crate): CDT, regions and holes, refinement with both placements, size field, smoothing,
   `tri6`, node maps, quality, CLI and wasm export, tests. Remaining for phase 1, on the CalcsApp side: switch the
   Section Properties Builder and sectional analysis (`lib/section-properties/geometry/triangulate.mjs`,
   `app/concrete/sectional-analysis/analysis/meshTriangulation.js`) to `triangulate`, drop the locks, and use
   `segmentNodes`/`pointNodes` instead of coordinate searches.
2. **Mat foundation on `ShellT3`** (after `ShellT3` lands): triangles at the target size, no 3-quad split; compare
   with the current structured + split-quad mesh on the closed-form plate and the CalcsApp verification cases. CSFM
   switches too (`fixSegments: 'all'`). Then remove `triangle-wasm`.
3. **Quads, only if needed**: L∞ frontal placement plus merging (greedy first, then minimum-cost perfect matching
   written from the published algorithm). Structured blocks stay with the callers, which pass their seams with
   `fixSegments: 'all'`.
4. **Wire format, optional**: an `input_v1` meshed-area table. PySees' auto mesh can call `triangulate` directly
   before that.

## Tests

- `mesh2d/tests/mesh.rs`: CDT only, sizes with both placements, holes and regions, Triangle-style area bounds,
  crossings and points on segments, `Y`/`YY`, `fixedEncroachment` (a CSFM-style lattice of fixed segments gets no
  interior points with `reject`; a free interior is still refined), `tri6`, a thin wedge, a graded source, determinism, every error kind,
  merge reporting. Each mesh passes a shared check (`tests/common`): positive triangles, symmetric neighbours, each
  input segment a chain of edges, constrained Delaunay, minimum angle met or the shortfall counted, area.
- `mesh2d/tests/shapes.rs`: CalcsApp-shaped inputs built in code (W section with fillets, filled hollow box, a mat
  with a sloped edge, rotated wall, column, opening and overlapping zone, a CSFM wall with fixed guides).
  `MESH2D_SVG_DIR=<dir>` writes an SVG of every test mesh.
- `mesh2d/tests/random.rs`: randomized inputs (see above).
- `wasm-bridge/tests/mesh-smoke.ts`: the wasm export.

Not yet: fixtures exported from real CalcsApp models, and an FE check (`ShellT3` plate on an unstructured mesh
against the closed form), which belongs with `ShellT3`.

## Open questions

- Default placement: frontal (quality) is the default; callers that need speed above all pass `offCentre`.
- Whether `ShellT3` on unstructured triangles is accepted for the mat foundation, or quads are still wanted there.
- Speed headroom if needed: a bucketed queue instead of the binary heap, a background grid for many size sources
  (evaluated linearly today), and fewer shape evaluations in frontal mode.

## References

Checked as noted; none of the full texts was read for this plan. Confirm details against the publisher before citing
any of these in a paper.

- Shewchuk, Triangle web page, cs.cmu.edu/~quake/triangle.html: licence statement (search snippet of the page).
- `spade` docs, docs.rs `RefinementParameters`: refinement options and outer-face flood fill (docs page summary).
- Üngör, off-centres, LATIN 2004; also Har-Peled and Üngör, arXiv cs/0501007 (abstracts via search).
- Shewchuk, "Delaunay Refinement Algorithms for Triangular Mesh Generation" (2001 manuscript; small-angle handling)
  (abstract via search). Concentric-shell splitting is analysed by Miller, Pav and Walkington (2003) (abstract).
- Rebay, "Efficient unstructured mesh generation by means of Delaunay triangulation and Bowyer-Watson algorithm",
  J. Comput. Phys., 1993, doi:10.1006/jcph.1993.1097 (record and abstract via search).
- Remacle et al., "Blossom-Quad", IJNME 89(9):1102–1119, 2012, doi:10.1002/nme.3279 (record and abstract).
- Remacle et al., "A frontal Delaunay quad mesh generator using the L∞ norm", IMR 2011 and IJNME 2013,
  doi:10.1002/nme.4458 (records and abstract).
- Persson, "Mesh size functions for implicit geometries and PDE-based gradient limiting", Eng. Comput. 22:95–109,
  2006, doi:10.1007/s00366-006-0014-1 (record and abstract).
- Chen, "Mesh smoothing schemes based on optimal Delaunay triangulations", 13th IMR, 2004, pp. 109–120 (abstract).
- Ruppert's and Chew's original refinement papers: [ref needed], not looked up.
