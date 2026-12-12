# Area meshing in Carapace (plan)

Status: phase 1 done (2026-12-10): `carapace-areamesh` with the `grid` method, wasm `meshAreas`, CLI `mesh-areas`. Moves PySees' area auto-mesh (`../pysees/src/app/lib/autoMesh.ts`) and its shell
subdivision command (`editor/meshShells.ts`) into Carapace, so PySees keeps the UI and the model bookkeeping and
Carapace owns the geometry. Builds on `mesh2d` ([mesh2d-plan.md](mesh2d-plan.md)), which CalcsApp now depends on.

## Why

- **Separation of concerns.** PySees should draw, edit and store models. Meshing is numerical geometry with its own
  tolerances, robustness problems and tests; it belongs beside the mesher and the elements it feeds.
- **One mesher.** Today PySees has its own grid mesher (about 540 lines plus 240 for `meshShells`) and does not use
  `triangulate`. Skew edges and openings become clipped slivers there, and nothing is graded. Carapace's CDT mesher
  and `ShellT3` (MITC3) handle that case well.
- **Other clients.** A native frontend, the CLI and the Python package get the same meshing. PySees' results already
  depend on it (the analysis model is the meshed model), so it should be tested where the elements are.

## What PySees does today

Summary of a review of PySees on 2026-12-10 (`autoMesh.ts`, `analysisModel.ts`, `editor/meshShells.ts`, `areas.ts`):

1. **Frames** (`divideFrames`): members with `autoMesh` are split where they cross each other, where nodes lie on
   them, and to a `maxLength`.
2. **Areas** (`meshAreas`):
   - Validation: 3D, at least 3 corners, a positive `meshSize`, an `ElasticMembranePlateSection`, nonzero area, and
     planarity.
   - Coplanar areas are grouped (Newell normal, canonical sign), each plane with (u, v) axes from `meshAngle`.
   - Grid lines are placed through outline and opening corners, existing nodes inside an area, in-plane members, lines
     where planes meet, and member crossings. Skew lines become cuts. Each gap is divided to `meshSize`.
   - Strips are clipped into convex pieces of 3 to 6 corners. A piece becomes a `ShellMITC4` (if its quality is at
     least 0.25), a `ShellDKGT`, or a best-angle split; `shellType: 'tri'` splits every piece into triangles.
   - Nodes merge through a spatial hash at `10 × mergeTolerance`.
   - Planes that meet exchange nodes on the shared line and are meshed once more (two passes, not iterated to
     convergence).
   - Members in or crossing a plane are split at mesh nodes. Hand-meshed shells left with hanging nodes are warned
     about.
3. **Bookkeeping, which stays in PySees:**
   - Ids: the first piece keeps the object's id; every piece gets `meshOf`.
   - The `pieces` map, and inheriting area args such as `soil`.
   - `pieceArgs`: releases and offsets on the end pieces, plus new transformations.
   - Load remapping (`remapLoads`), soil springs (`soilSprings.ts`), mass source and joist floors.
   - `MeshProblem` wording, which the area card matches by text.
4. **Where it runs:** synchronously on the main thread, cached per `Model` object. It is called by compile, export,
   verification, the results view, the mesh overlay, the area card, selection and area explode.
5. **Shell subdivision** (`meshShells`, the editor's "Mesh…" command): rewrites authored shells n × n or to a size, as
   bilinear patches made conforming across shared edges. Its connect option splits members at the new nodes.

Tests that pin this behaviour: `autoMesh.test.ts`, `editor/meshShells.test.ts`, the mat, footing, irregular-slab
and tower template tests, `areaEdit`, `soilSprings`, the golden exports, and the verification page.

## What CalcsApp depends on

CalcsApp (commit `90b31f7`, 2026-12-10) dropped `triangle-wasm`. Every mesh in it now comes from `triangulate`:

- **Section properties** (its own JS FE, tri6).
- **Sectional analysis** (fibres for Carapace's section probe).
- **Mat foundation** (`shellT3s` with soil springs in Carapace; options `{ minAngle: 30, size }`, default frontal
  placement and smoothing).
- **CSFM / strut-and-tie** (`fixSegments: 'all'`, `fixedEncroachment: 'reject'`, `placement: 'offCentre'`,
  `smoothing: 0`, then its own triangle-to-Q4 recombination).

It vendors the wasm by commit (`scripts/vendor-carapace.sh`, pinned in `public/wasm/carapace/COMMIT`). Its checks:

- `npm test`, `npm run test:verify`.
- `npm run verify:csfm`, which re-meshes and re-solves the CSFM examples. Its committed `*.computed.json` files are
  in effect mesh-sensitive goldens: the switch moved one shear beam from 205.5 to 215.9 kN.

**So the rule is:** nothing in this plan may change `triangulate`'s output for existing options. New mesh2d features
are opt-in, with defaults that reproduce today's bytes. Any change that does alter output is a deliberate, versioned
change, checked in both apps (see [Testing across clients](#testing-across-clients)).

## Design

### Where the code lives

A new workspace crate **`areamesh/` (`carapace-areamesh`)**: plain Rust, depending on `carapace-mesh2d`, not on
`carapace-core` (the same arrangement as `mesh2d`). It is exposed as `meshAreas` in `carapace-wasm` and as
`carapace mesh-areas` in the CLI. It is pure geometry: points, polygons and segments in; nodes, elements and maps out.
It knows nothing about sections, loads or ids.

The alternative, a meshed-area table in the wire format that the decoder expands, is not the first step. PySees needs
the explicit mesh before any analysis runs: to draw it, to map results back to objects, and to export OpenSees
scripts, which need explicit elements. The building expansion (`docs/building.md`) is the precedent: spec in,
explicit model plus a map out, so the client can show and re-export it. A wire table can be added on top later if a
client wants decode-time meshing.

### Interface

```text
meshAreas(input) -> { nodes, frames, shells, splits, planes, problems }

input:
  points:   [[x, y, z]]                      the model's nodes (index = the client's node, in its map order)
  members:  [{ i, j, split: { atIntersections, maxLength } | null }]   every 2-node member, by element id
  areas:    [{ outline: [pointIdx], openings: [[pointIdx]], size, shape: 'quad'|'tri', angle }]   by element id
  shells:   [[pointIdx]]                     hand-made shells, only for the hanging-node warning
  tolerance                                  merge tolerance (PySees passes 10 × mergeTolerance)

out:
  nodes:    new points only, numbered after input.points (existing nodes are reused, never moved)
  frames:   [{ member, chain }]              members divided by their own split, node chain from i to j
  shells:   [{ area, corners: [3|4] }]       in creation order, wound by the area's own normal
  splits:   [{ member, piece, chain }]       members (or pieces of divided ones) split at area mesh nodes, in the
                                             order PySees allocates element ids
  planes:   [{ normal, offset, origin, u, v, areas }]
  problems: [{ kind, severity, area | shell, ... }]   tagged, so PySees words them, not the mesher
```

`method` (`grid`/`free`/`auto`) joins the area in phase 3. PySees keeps the checks that need its model (a missing
node, fewer than three corners, the section type, a 3D model) and does not pass those areas.

- Indices, not ids. PySees maps them back: the first piece keeps the object's id, and `meshOf`, `pieceArgs`,
  `remapLoads`, soil springs and mass stay exactly as today, working on that output.
- Problems are tagged data (`notPlanar`, `noArea`, `selfIntersecting`, `angleOverridden`, `hangingNodes`, ...),
  so the area card no longer matches message text.

### Methods

- **`grid`**: today's algorithm, ported as it is. This is the parity target: the same nodes (to the tolerance) and
  the same connectivity as `autoMesh.ts` on every PySees test model. It keeps aligned quads where engineers expect
  them.
- **`free`**: each plane is meshed by `triangulate`. The PSLG is the outlines and openings, the in-plane members as
  segments, existing nodes inside as points, and the shared-line nodes from neighbouring planes as fixed points and
  segments. It returns triangles at `size`, with frontal placement and smoothing.
- **`auto`**: `grid` when every edge, opening and in-plane member lies along the plane's u or v axis, `free`
  otherwise. The decision is made per plane, so coplanar areas never mix methods.

**Conformity across planes** (in `free` and `auto` alike):
- Each line where planes meet is divided once, in 1D, at the smaller of the two sizes, before either plane is
  meshed.
- Both planes receive the same nodes on that line as points, and its pieces as segments that may not be split.
- This replaces the two-pass node exchange, and conformity then holds by construction.

### mesh2d additions (opt-in, defaults unchanged)

- **Per-segment fixing.** A marker or flag that keeps one segment whole (the `YY` behaviour for that segment only),
  so shared lines can be fixed while outlines and members still refine. Today `fixSegments` is global. Default: no
  segment is fixed beyond what `fixSegments` says, so output is identical.
- **Nothing else is planned.** Quads in `free` mode wait for mesh2d phase 3; `free` gives triangles.

### Element types (PySees' choice, not the mesher's)

The mesher returns corner lists. PySees chooses the elements:
- quads become `ShellMITC4`;
- triangles become `ASDShellT3`.

That second choice replaces `ShellDKGT`, which has no transverse shear and so does not match MITC4 next to it. It
changes the results of models with triangles, so it is a separate, announced PySees change with its own
verification-page regeneration. `ShellDKGT` stays available for hand-drawn elements.

## Phases

1. **Port `grid` with parity.**
   - Export every PySees test model's area-mesh input and output as JSON fixtures, using a small script in PySees
     that runs the current `autoMesh.ts`. Commit them to `areamesh/tests/fixtures/`.
   - Port the pipeline to Rust: grouping, grid lines, strip clipping, piece choice, node merging, exchange, frame
     division and member splitting.
   - Tests must reproduce the fixtures exactly in connectivity and to 1e-12 relative in coordinates. Add each
     `MeshProblem` case as a tagged problem.
   - No mesh2d change and no CalcsApp effect.
   - **Done.** 48 fixtures: 36 `withAutoMesh` calls from PySees' test suite (templates, mat, footings, irregular
     slab, tower, soil springs, member ends) and 12 extra cases for paths those miss (5- and 6-corner pieces,
     rotated mesh lines, skew openings, crossing members with a maximum length, a box of walls, problems). Every
     node is bit-identical to the TypeScript (the test allows 1e-12 relative, for `sin`/`cos` on other platforms);
     chains, shells and problems are exact. The port reproduces JavaScript's `Math.hypot`, `Math.round`,
     `toPrecision(12)` and `NodeGrid` hash. `wasm-bridge/tests/areamesh-smoke.ts` runs the fixtures through the
     wasm build (48 fixtures, 12k shells, 95 ms).
   - Not reachable in practice: `selfIntersecting` (a closed outline always crosses a strip an even number of
     times); kept for parity.
2. **Switch PySees to `meshAreas`.**
   - `withAutoMesh` keeps its signature and cache. It builds the input from the model, calls the wasm and applies
     the output with the existing bookkeeping. The geometry code in `autoMesh.ts` is deleted.
   - The wasm must be ready before the first synchronous call. Await `loadCarapaceWasm()` in the app's bootstrap,
     before a project opens. Tests already use `initSync`.
   - Every PySees test, golden and the verification page must pass unchanged. That is the proof of parity. Needs a
     Carapace release (PySees bundles releases).
   - **Done in PySees** (branch `areamesh-wasm`), waiting for this release. Checked against the old TypeScript on
     every `withAutoMesh` call of PySees' test suite (439), the 12 extra cases and the problem cases: identical
     nodes, elements, ids, transforms, loads, problems and pieces, map order included.
3. **`free` and `auto`, with per-segment fixing in mesh2d.**
   - Area option `method`, default `auto`. Existing projects keep `grid` (an absent `method` reads as `grid`), so
     saved models do not change on load.
   - Tests:
     - conformity across a slab and a skew wall;
     - an opening at 30°;
     - a circular-ish opening (a polygon of many sides);
     - member and column nodes present;
     - an FE check: a free-meshed `ASDShellT3` plate against the closed form, and against the `grid` MITC4 result
       on the same slab.
   - CalcsApp is checked because mesh2d changed, even though defaults are meant to be unchanged.
   - **Done** (Carapace side). Area option `method` (`grid` default in the wire input, so the fixtures and existing
     clients are unchanged; `free`; `auto`); coplanar areas use the first area's method (`methodOverridden` warning);
     `planes[].method` reports what each plane used; a mesh2d failure is `meshFailed` for the plane's areas.
     - mesh2d gained `Pslg::fixed_segments` (Rust only): the listed segments are kept whole, the rest refine. With
       the list empty the output is unchanged (tested against the same input without it).
     - `free` (`areamesh/src/free.rs`): per plane, outlines and openings, in-plane members clipped to the areas, and
       the lines other planes meet it on (fixed) as segments; nodes in an area and member crossings as points. Areas
       are told apart by region seeds from a first unrefined triangulation (one seed per region, the area its
       centroid lies in, at that area's size). Shared lines: in the first pass divided equally at the smaller of
       the two planes' sizes; in the second, the union of this plane's first-pass nodes on them and the other
       planes' (the `grid` exchange), so `free`–`free` and `free`–`grid` lines conform. Triangles only; `shape` is
       ignored.
     - `auto`: `grid` when every outline and opening edge, in-plane member and meeting line runs along u or v.
     - Tests (`areamesh/tests/free.rs`): a skew wall through a slab (`auto`: the slab `free`, the wall `grid`; and
       both `free`), a box of `free` walls and roof, an opening turned 30°, a 24-sided opening, a skew beam, a
       column and a node in a `free` slab, `auto` equal to `grid` on an aligned area, overridden methods. Each mesh
       is checked for no hanging nodes, exact area coverage, winding and smallest angle > 20°; the shared line of
       the slab and wall has the same nodes in both areas. Dropping the shared lines from `free` fails three tests.
     - FE check (`core/tests/shells/shell_t3.rs`): a simply supported square plate (a/h = 100) at size 1/12, centre
       deflection against Navier (0.004062 p a⁴ / D): `free` `ShellT3` −0.26 %, `grid` MITC4 −0.05 %.
     - CalcsApp (`7452bc7`): `npm test` and `npm run verify:csfm` pass on this build and on `main`'s, and the CSFM
       verification outputs are byte-identical between the two.
4. **Triangles as `ASDShellT3` in PySees.** Switch the `tri` pieces of `grid` mode and all of `free`; regenerate the
   verification page; note it in the changelog.
5. **Shell subdivision.** Port `meshShells` (bilinear patches, conforming edge counts, connect) as a second entry
   point, `subdivideShells`, with its own parity fixtures. It has fewer callers, so it comes last.
   - **Done** (Carapace side): `subdivide_shells` (`areamesh/src/shells.rs`), wasm `subdivideShells`, CLI
     `subdivide-shells`. 16 fixtures (`areamesh/tests/shell_fixtures/`): the 10 `meshShells` calls of PySees' tests
     and 6 extra (a warped quad, skew quad with a triangle at odd `n`, partly shared edges to a size, `connect` with
     skew in-plane members, a crossing column, inner nodes and a too-short member, a fold with a hanging neighbour, a
     2D model). Nodes bit-identical, shells, chains and hanging counts exact. Node merging reproduces PySees'
     `DrawBatch.node` (the first node in map order within the merge tolerance on each coordinate) through a grid.

## Testing across clients

**Carapace CI:**
- `areamesh` tests: parity fixtures, the random robustness inputs used for mesh2d, and determinism.
- `mesh2d` tests, plus a new **golden corpus**: the CalcsApp-shaped and PySees-shaped inputs, with a hash of each
  output. A change to `triangulate`'s output fails CI until the hashes are updated on purpose. This is the guard
  CalcsApp needs, because CalcsApp's own goldens only notice after it vendors a build.

**Before a release or merge that touches `mesh2d/` or `areamesh/`,** run a script (proposed:
`scripts/check-clients.sh`) that builds the wasm once and installs it into each client without committing anything:
- **PySees** (`../pysees/scripts/build-carapace.sh`): `npx vitest run` (golden exports, template mesh counts, the
  OpenSees comparison when available) and `npm run build`.
- **CalcsApp** (`../CalcsApp/scripts/vendor-carapace.sh`): `npm test`, `npm run test:verify` and
  `npm run verify:csfm`, then `git diff --stat app/concrete/csfm/verification/examples/` to show any moved results.

The script restores each client's bundled wasm afterwards and prints a pass/fail table. Any diff in CalcsApp's CSFM
results or PySees' goldens is reported. Whether it is accepted is a decision for the change's author, recorded in
the PR.

**AGENTS.md** gains a rule: changes under `mesh2d/` or `areamesh/` need `scripts/check-clients.sh` before merge, and
the PR states the result.

**Versions:** PySees bundles Carapace releases; CalcsApp vendors by commit. A mesher behaviour change gets a release
note that names the option and the expected effect, so either app can choose when to take it.

## Decisions to make

Taken (2026-12-11): 2, `auto` for new areas in PySees (existing areas keep `grid`); 3, yes, `meshShells` moved. 1 is
PySees' phase 4.

1. **`ASDShellT3` for triangles** (phase 4): this changes the results of existing PySees models that contain
   triangles. Proposed: yes, announced.
2. **Default `method` for new areas:** `auto` (proposed), or `grid` until `free` has been used for a while.
3. **Whether `meshShells` moves at all** (phase 5): it is editor geometry on authored shells, not analysis meshing.
   Proposed: yes, for the single-mesher reason, but last.
