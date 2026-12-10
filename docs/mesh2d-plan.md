# mesh2d: a native 2D mesher for Carapace (plan)

Status: proposed 2026-12-10, not started. Written from the CalcsApp side (mat foundation tool) as a handoff.

Goal: a fast 2D mesher that produces good FE meshes (triangles and all-quad) and runs in the same wasm module as
Carapace.

## Why

CalcsApp meshes plan and section geometry in JavaScript with `triangle-wasm` (Shewchuk's Triangle compiled to wasm)
and hands the mesh to Carapace. Four tools do this: the mat foundation (`Shell4` plates, wire table `shell4s`), the
Section Properties Builder, CSFM (`femWorker.js`) and sectional analysis (`meshTriangulation.js`).

- **Poor quads.** `Shell4` (MITC4) needs quads. CalcsApp splits each Triangle triangle into 3 quads, which gives
  blunt corners (median largest angle about 120°). A structured grid covers axis-aligned layouts, but the band along
  sloped edges, circular columns and rotated items is still split triangles.
- **Triangle's runtime.** It has a fixed 16 MiB heap and module-level state, so calls run one at a time behind a lock,
  and an abort leaves the module unusable until it is re-initialised. It is also a second wasm module in every worker.
- **Licence.** As far as we know, Triangle's README says it may not be sold or included in commercial products without
  the author's permission. Confirm from the README or the `triangle.c` header. **Do not port or translate Triangle's
  source.** Work from the published algorithms. The robust predicates are public domain, and the `robust` crate
  (MIT/Apache) implements them.
- **One engine.** Mesh and solve in one module, with node ids, region tags and node lists produced where the model is
  built.

Meshing is not the bottleneck today (meshing plus model build is about 30 ms in the mat foundation spike), so the aim
is mesh quality at least as fast as now, not raw speed.

## Scope

A new workspace crate `mesh2d/` (`carapace-mesh2d`): plain Rust, with no wasm dependencies and no dependency on
`carapace-core`. It has a `tsify` feature like `carapace-input`. Add it to the workspace `members`, and to the Layout
section of `AGENTS.md` and `README.md`. It gets a `wasm-bridge` export and a `carapace mesh` CLI subcommand (JSON in,
JSON out) for fixtures and debugging.

Out of scope: 3D, curved boundaries (callers pass polylines), anisotropic meshing, and adaptivity driven by results.

### Input

```
Mesh2dInput {
  points: [[x, y]],                     // PSLG vertices; every point becomes a node
  segments: [{ a, b, tag? }],           // every segment is a union of element edges in the output
  holes: [[x, y]],                      // seed points
  regions: [{ seed: [x, y], tag, size? }],
  size: { global, sources?: [{ at: [x, y], size, radius }] },   // graded refinement near columns, corners
  element: "tri3" | "tri6" | "quad4",
  options: { minAngle?: 28, smoothing?: true },
}
```

Preprocessing: points closer than a tolerance (relative to the bounding box) are merged, and crossing segments are
split at their intersection. Callers can then overlap outlines (a load area over a thickness step) without
pre-splitting them. Each enclosed area is one face, and its region is the one whose seed lies in it. An overlap is
its own face, so callers that need both attributes give the overlap its own region. Real degeneracies are errors:
overlapping collinear segments that cannot be merged, a region seed in a hole or outside the domain, and zero or
negative sizes. A mesh is never silently altered.

### Output

- `nodes` (flat x, y) and `elements` (flat, 3, 6 or 4 nodes per element, counter-clockwise);
- `elementRegion` (tag per element);
- `pointNodes` (input point index to node);
- `segmentNodes` (for each input segment, its nodes in order along it, for supports, loads and constraints);
- `boundaryEdges`;
- `quality`: a short summary (worst and median corner angles, minimum scaled Jacobian) to log and catch regressions.

The wasm export returns the big arrays as `Float64Array`/`Uint32Array` (as `section_probe` already does), not as
tsify JSON. Node numbering does not need to minimise bandwidth because the solver reorders equations.

### Determinism

The same input on the same target gives bit-identical output, so CalcsApp can cache by model key. No hash-map
iteration order in output paths, a fixed number of smoothing iterations, and no randomness. Native and wasm may
differ in the last bits wherever `sin`/`cos` are used.

## Algorithms

1. **Predicates and CDT.** `robust` for orient2d and incircle, plus a constrained Delaunay triangulation. Look at
   `spade` (MIT/Apache) first: it has a CDT and refinement limited by angle and area. As far as we know, its area
   limit and its option to keep constraint edges are global, and it finds holes by even-odd parity, not seed points.
   So expect to use its CDT and write our own refinement on top, or write an incremental CDT if its CDT does not fit
   either. Record the decision here.
2. **Refinement.** Delaunay refinement in the style of Ruppert and Chew (off-centres are fine) to a size field: the
   global size, region sizes and graded sources. Limit how fast the size field grades.
   - Termination is only guaranteed up to about 20° for general input, and small input angles break it (fillets,
     circle polylines, a sloped edge meeting an axis). Protect acute corners (split segments at concentric shells and
     skip the angle test there).
   - Cap the number of added vertices and return an error when the cap is hit.
   - Target minimum angle: about 28° away from small input angles.
   - `tri6` adds straight midside nodes.
3. **Structured blocks.** Where a region's boundary is all on one pair of perpendicular axes (any rotation), mesh it
   as a grid, as CalcsApp's `structuredGrid` does (`CalcsApp/lib/mat-foundation/geometry.mjs`).
   - Grid lines stop at the block they belong to, and coordinates closer than a fraction of the size are snapped, so
     two edges 1 mm apart do not make a thin row across the whole mat.
   - Four-sided regions may use transfinite (mapped) meshing.
   - Mesh the structured blocks first. Their outlines, with nodes fixed, are then constraints for the unstructured
     fill, so the two meshes share nodes exactly.
4. **All-quad (the main item).** Near-square quads with rows following boundaries, and grading with no hanging nodes.
   `quad4` output is always all-quad.
   - **Start simple:**
     - triangulate at about 2× the target size, with points placed by a frontal-Delaunay method that favours
       right-angled triangles aligned with the nearest boundary;
     - merge triangle pairs into quads greedily, best quad quality first;
     - split every element once (each quad into 4, each leftover triangle into 3). This gives all quads by
       construction at the target size, and the leftover triangles are few, so few blunt quads come from them.
   - **Upgrade if needed:** a minimum-cost perfect matching (Blossom-Quad, as in Gmsh's recombination) instead of
     greedy merging, at about 1.4× the target size and with no split pass (boundary edge counts made even first).
     Weighted matching on about 40k triangles needs a sparse implementation. Write it from the published algorithm:
     existing matching codes (Blossom V, Concorde's Blossom IV) have research-only or academic licence terms, the same
     problem as Triangle.
   - **Clean-up and smoothing:** diagonal swaps and doublet and valence fixes, then smoothing that improves the worst
     scaled Jacobian, untangling first. Nodes on segments slide along them, and nodes at segment ends and input points
     stay fixed.
   - Q-Morph or paving are acceptable alternatives if they give better meshes with less code. Note what was tried.
5. **Never return an inverted element.** If smoothing cannot fix a sliver forced by the geometry, return the mesh, with
   the quality summary showing it.

## Quality bar

Informal: quads should look like a mesh an engineer would draw. That means mostly near-square quads, rows following
edges, and no blunt split-triangle quads along sloped edges or around circles. `tri3` should match what Triangle gives
at the same minimum angle. Check by eye in the fixtures' pictures and with the quality summary, and keep a regression
test on the summary so a change that makes the meshes worse is noticed.

## Tests

- **Fixtures** (JSON PSLGs in `mesh2d/tests/fixtures/`, exported from real CalcsApp models):
  - a rectangle with 2 columns;
  - the sloped-edge footing with a rotated wall;
  - an L-shaped mat with a hole;
  - a circular column;
  - the whole layout rotated 30°;
  - a thin strip 0.1 × 20;
  - an area load overlapping a thickness step;
  - section shapes (a W shape with fillets, a hollow box);
  - a CSFM wall with openings.
- **Unit tests:**
  - predicates;
  - the Delaunay property away from constraints;
  - every segment is a union of element edges;
  - `pointNodes` and `segmentNodes`;
  - region tags and holes;
  - crossing segments split;
  - determinism (two runs compared byte for byte).
- **Property tests:** random PSLGs give conforming meshes with no inverted elements.
- **FE checks** (in `input/tests` or with a core dev-dependency, since mesh2d does not depend on core):
  - the simply supported plate centre deflection (closed form, as in
    `core/tests/shells/shell4.rs::simply_supported_square_plate_centre_deflection`) on structured and unstructured
    meshes of the same density;
  - a patch test on an unstructured quad mesh.
- **Benchmarks** in `mesh2d/examples/`, native and wasm, against triangle-wasm plus the JS split.

## Phases

1. **Crate and triangles:**
   - the crate skeleton, predicates, CDT and refinement;
   - `tri3`/`tri6` output, the CLI subcommand and the wasm export;
   - the fixtures.

   Deliverable: the Section Properties Builder switches to it.
2. **Quads:** structured blocks, the all-quad pipeline (simple route first), and smoothing. Deliverable: the mat
   foundation switches to it and drops triangle-wasm there.
3. **Wire format (optional):** an `input_v1` meshed-region table (geometry, element type, section or material, size).
   It covers `shell4s`/`shell3s` in 3D and the 2D continuum and CSFM elements, so a caller sends geometry and gets
   back the model and the node maps in one call. Mirror it in PySees (`compileInputV1.ts`, the `CarapaceInputV1`
   type) and in `docs/input-format.md`.
4. **Migration:** CSFM and sectional analysis move to mesh2d, and triangle-wasm is removed from CalcsApp.

Each phase ends with `cargo fmt`, `cargo clippy` and the tests, and a short note here of what was tried and measured.

## Open questions

- `spade`'s CDT versus our own (decide in phase 1).
- Whether greedy merging plus the split pass is good enough, or matching is worth writing.
- A cross-field-guided quad mesh if rotated features still look poor.
