# Model input format (`CarapaceInputV1`)

Reference for the JavaScript/TypeScript model API: the payload passed to
`decodeInput`, the session it returns, and the result and error shapes.

The Rust types in `wasm-bridge/src/input_v1/` are the source of truth. They
derive `serde` + `tsify::Tsify`, and this page summarizes the TypeScript
definitions generated from them. If this page and the types disagree, the types
win. To see the exact declarations:

```bash
scripts/build-wasm.sh
# -> pkg/carapace_wasm.d.ts  (generated, gitignored, do not edit)
```

PySees mirrors only the tables its compiler emits and omits the rest. Its current compiler has no stud-wall
support, so the wall (with its floor zone), diaphragm, floor-transfer and anchorage additions do not require a PySees change.

Field-level semantics live in the Rust doc comments, which tsify copies into the
`.d.ts`. `wasm-bridge/tests/boundary-smoke.ts` is a type-checked, working
example payload.

## Conventions

- **Naming.** All keys are `camelCase`. Tagged unions use a discriminator
  (`kind`, or `response` for recorders) with `camelCase` values.
- **Columnar tables.** Each table is a struct of parallel arrays, one entry per
  row (`nodeI[k]`, `nodeJ[k]`, `e[k]` all describe element `k`). Every array in
  a table must have the same length unless noted as *sparse* or *offset-indexed*.
- **Indices** are 0-based row indices into the named table. They are validated
  by the decoder and failures surface as a `DecodeError`.
- **Strided arrays.** Some flat arrays pack several values per row, for example
  `NodeTable.coords` (stride `ndm`).
- **Sparse tables** are lists of tuples or small objects keyed by a row index,
  such as `[row, dof, materialIndex]`, because most rows have no entry.
- **Offset-indexed tables** (fibers, linear constraints) flatten variable-length
  groups: group `k` occupies `offsets[k]..offsets[k+1]`, so the offsets array has
  `numGroups + 1` entries.
- **2D and 3D.** One format serves both. `header.ndm` selects 2D (`2`: 2
  coordinates, 3 DOFs per node `ux, uy, rz`) or 3D (`3`: 3 coordinates, 6 DOFs
  `ux, uy, uz, rx, ry, rz`); anything else is `unsupportedNdm`. Entities whose
  data is the same in both (nodes, trusses, zero-lengths, fibers, constraints,
  loads, the sequence) have one table. Formulations that differ (beam-columns)
  have one table per formulation, suffixed `2d`/`3d`. The table of the other
  profile must be empty or omitted: a non-empty one is `tableNotInProfile`, and
  an element kind of the other profile in a load or recorder is
  `elementKindNotInProfile`. The decoder picks the profile once from `ndm`.
- **Every table is optional.** An omitted table is an empty one, so a model
  lists only what it uses.
- **Plain JS values in, typed arrays for bulk out.** The boundary accepts ordinary objects and arrays
  as input (a typed-array input format is not implemented). The large per-step output, the `bulk`
  recorders' `progress` and `values`, comes back as transferable `Float64Array`s.

## Entry points

```ts
decodeInput(value: CarapaceInputV1): WasmSession   // throws DecodeError
session.advance(stepBudget: number): StepOutcome
session.currentStageId(): string | undefined       // undefined once all stages done
session.modelOutput(): ModelOutput                 // resolved embedded-bar segments, routing, sr
session.free()
```

`advance` runs up to `stepBudget` steps and returns, so a caller can run it in a
loop and keep a worker responsive. Once `error` is set it is sticky: later
stages are not attempted.


## `CarapaceInputV1`

Only `header` is required.

| Field | Type | Profile |
|---|---|---|
| `header` | `Header` | both |
| `nodes` | `NodeTable` | both |
| `materials` | `MaterialSpec[]` | both (shared arena) |
| `fibers` | `FiberTable` | both |
| `trusses` | `TrussTable` | both |
| `elasticBeamColumns2d` / `elasticBeamColumns3d` | `ElasticBeamColumn2dTable` / `ElasticBeamColumn3dTable` | 2D / 3D |
| `dispBeamColumns2d` / `dispBeamColumns3d` | `FiberBeamColumn2dTable` / `FiberBeamColumn3dTable` | 2D / 3D |
| `forceBeamColumns2d` / `forceBeamColumns3d` | `FiberBeamColumn2dTable` / `FiberBeamColumn3dTable` | 2D / 3D |
| `planeMaterials` | `PlaneMaterialSpec[]` | 2D (arena for `triangles`/`quads`) |
| `triangles` | `TriangleTable` | 2D |
| `quads` | `QuadTable` | 2D |
| `embeddedBars` | `EmbeddedBarSpec[]` | 2D (rebar polylines embedded in `triangles`/`quads`) |
| `shellSections` | `ShellSectionSpec[]` | 3D (arena for `shell3s`, `shellT3s`, `shell4s`) |
| `shell3s` | `Shell3Table` | 3D |
| `shellT3s` | `ShellT3Table` | 3D |
| `shell4s` | `Shell4Table` | 3D |
| `studWalls` | `StudWallSpec[]` | both (profile from `header.ndm`) |
| `diaphragms` | `DiaphragmTable` | 3D |
| `joistFloors` | `JoistFloorSpec[]` | 3D |
| `fiberWalls` | `FiberWallTable` | 3D |
| `stagedElements` | `StagedElementTable` | 3D |
| `floorLoads` | `FloorTransferSpec[]` | both (reactions become `wallLoad`s of the row's pattern at decode) |
| `zeroLengths` | `ZeroLengthTable` | both |
| `zeroLengthSections` | `ZeroLengthSectionTable` | both |
| `equalDofs` | `EqualDofTable` | both |
| `rigidDiaphragms` | `RigidDiaphragmTable` | both |
| `rigidLinks` | `RigidLinkTable` | both |
| `linearConstraints` | `LinearConstraintTable` | both |
| `loadPatterns` | `LoadPatternTable` | both |
| `nodalLoads` | `NodalLoadTable` | both |
| `elementLoads` | `ElementLoadTable` | both |
| `sequence` | `SequenceSpec` | both |

### `Header`

| Field | Type | Notes |
|---|---|---|
| `schemaVersion` | `number` | Wire format version, independent of the engine. |
| `ndm` | `number` | `2` or `3`; anything else is `unsupportedNdm`. |
| `engineVersion` | `string` | `carapace-core` version, recorded for provenance. |
| `recordInitial` | `boolean?` | See the analysis sequence. |
| `diagnostics` | `"normal" \| "high"?` | Convergence diagnostics (default `normal`); see *Convergence diagnostics* below. Native: `carapace run --diagnostics high` overrides it. |

## Nodes

`NodeTable`:

| Field | Meaning |
|---|---|
| `coords` | stride `ndm`: `(x, y)` in 2D, `(x, y, z)` in 3D |
| `fixed` | one bitmask per node, bit `k` = DOF `k`: `ux, uy, rz` in 2D; `ux, uy, uz, rx, ry, rz` in 3D |
| `massNodeIndex` | node indices that carry mass (sparse) |
| `mass` | stride `ndf` (3 in 2D, 6 in 3D): one value per DOF, parallel to `massNodeIndex` |

A DOF is an equation only if an element stiffens it, a constraint uses it as a master, it carries
a nonzero mass, or `fixed` pins it. DOFs nothing uses (a truss's rotations) need not be fixed.
A nodal load on such a DOF is rejected: `advance` returns `error.kind = "invalidModel"` with
`error.error = { kind: "loadOnInactiveDof", node, dof }`, and `decodeInput` rejects element
geometry problems the same way (`DecodeError` `invalidModel`).

## Materials

`materials: MaterialSpec[]` is one arena shared by all elements and fibers.
Elements and fibers refer to entries by arena index. Composite materials refer
to other arena entries; cycles are rejected (`cyclicMaterialReference`).

| `kind` | Parameters |
|---|---|
| `elastic` | `e` |
| `elasticPp` | `e`, `eyp` |
| `gap` | `e`, `gap` |
| `ent` | `e` (no tension) |
| `steel01` | `fy`, `e0`, `b`, `a1`..`a4` |
| `steel02` | `fy`, `e0`, `b`, `r0`, `cr1`, `cr2`, `a1`..`a4` |
| `concrete01` | `fpc`, `epsc0`, `fpcu`, `epscu` |
| `concrete02` | `fc`, `epsc0`, `fcu`, `epscu`, `rat`, `ft`, `ets` |
| `parallel` | `children: [materialIndex, factor][]` |
| `series` | `children: materialIndex[]` |
| `minMax` | `inner`, `minStrain`, `maxStrain` |
| `hysteretic` | `mom1p`/`rot1p`..`mom3p`/`rot3p`, `mom1n`/`rot1n`..`mom3n`/`rot3n`, `pinchX`, `pinchY`, `damfc1`, `damfc2`, `beta` |
| `hystereticSm` | `posEnv: [stress, strain][]` (2–7 points, strain increasing from a positive first one), `negEnv` (2–7 points, or absent/empty = the positive side mirrored), `pinch: [x, y]` (default `[1, 1]`), `damage: [ductility, energy]` (a negative ductility factor counts both sides), `beta`, `degEnv: [pos, neg]`, `rotY: [pos, neg]` (defaults 0). OpenSees' `HystereticSM` as of v3.8.0; a backbone OpenSees refuses is `invalidMaterial`. |
| `csfmRebar` | `es`, `fy`, `ft`, `epsU`, `fctm`, `ecm`, `diameter`, `rhoEff`, `lambda`, `tensionStiffening`. The CSFM embedded-rebar law; see [CSFM](#csfm-concrete-and-embedded-rebar). |
| `anchorage` | `tension`, `slack`, `bearing: { kind: "linear", k } \| { kind: "o86Crush", qr }`; invalid values are `invalidAnchorageMaterial`. |
| `pinching4` | `stress1p`/`strain1p`..`4p`, `…1n`..`4n`, `rDispP/N`, `rForceP/N`, `uForceP/N`, `gammaKParams`/`gammaDParams`/`gammaFParams` (4-tuples) with `gammaKLimit`/`gammaDLimit`/`gammaFLimit`, `gammaE`, `dmgCyc: "energyBased" \| "cycleBased"` |

## Elements

### Stud walls (with floor zones) and diaphragms

`studWalls` is an array of rows: `{ corners: [u32, u32, u32, u32], stations: { chord: "top" | "bottom" | "base", x, node }[], layout: WallLayoutSpec }`. Wall loads are not on the row: they are `wallLoad` element loads in load patterns (below).
The profile comes from `header.ndm`; there is no `plane` field. Local `x` follows `c0 → c1` and local `y`
follows `c0 → c3`; the axes must be orthogonal within relative `1e-9`, and every corner and station must lie
at its declared local coordinate. `layout.foundation` defaults to false. `layout.bearing` (optional,
exclusive with `foundation`): `{ kv, kh, holdDown?: { tension, slack, bearing } }` stands the wall on its `"base"`
stations (any `x` on the bottom line, also beyond the ends), see [stud-wall-bearing.md](stud-wall-bearing.md). The sheathing law is `{ kind: "linear",
ga }` or `{ kind: "o86", bv, nailSpacing, nailDiameter }`; every field of these tagged specs (shear laws,
wall loads, floor loads, anchorage bearing) is camelCase. Invalid node indices,
degenerate/non-orthogonal geometry and constructor failures produce decode errors.

`layout.floor` is optional: `{ depth, ga, rimEa }` puts a floor zone of depth `depth` on top of the wall (shear
rigidity `ga > 0`, rim axial stiffness `rimEa >= 0`; see [stud-wall.md](stud-wall.md#2a-floor-zone)). The exterior top
corners `c2`, `c3` and every top station then lie at local `y = H + depth`, and top loads act on that exterior row.
A top station between studs is an attach point: with `topDistribution: "direct"` it needs `topEi` (the plate spans
between the studs either side; see [stud-wall.md](stud-wall.md)). There is no `floorBands` table, `floorBand`
element kind or `floorBandBay` recorder: a floor band is the zone of the wall below it, joined to the wall above by
vertical `zeroLengths` and `equalDofs`. `building::expand` takes the zone from its storey (`floorDepth`, `bandGa`, `rimEa`) and rejects a spec wall's
`layout.floor`.
`diaphragms` is 3D only and contains `{ nodes, layout: { u, v, level, bays: (WallShearLawSpec | null)[], eaU, eaV } }`.
Its normal is the global axis on which all nodes share a coordinate. The in-plane coordinates follow the cyclic
axes `((normal + 1) % 3, (normal + 2) % 3)`; for a Y-normal grid this means `(u, v) = (Z, X)`.
Constructor failures are reported as `invalidMacroElement`; profile mismatches are `tableNotInProfile`.

`joistFloors` is 3D only. A row is one one-way joist floor (`core::JoistFloor`; design in [plans/joist-floor-element.md](plans/joist-floor-element.md)): `{ up, outline: [x, y][], level, angle, spacing, ei, continuity: "simple" | "continuous", joists: "static" | "elements", supports: u32[][], standing?: u32[] }`. `up` (0, 1, 2) is the vertical axis and `outline` is in the two plan axes after it, cyclically (Z up: X, Y). Joists run at `angle` degrees from the first plan axis, one every `spacing` from the outline's lowest offset across them (plus one at the far edge when the last falls short of it by a quarter spacing or more). Each `supports` entry is one support line: node rows in order along a straight line at `level` (a wall's top nodes, a beam's nodes); a line within 5° of the joists is ignored. A joist bears on a line over the length its band covers there, and its displacement and reaction are averaged over that window by the line's nodes, so a wall's load does not depend on where the joists fall between them. `static` adds the reactions of the joists on rigid supports (simple spans, or a constant-EI continuous beam) as loads and no stiffness; `elements` adds the joists' condensed stiffness too (`ei` > 0 required), so supports settle and `standing` nodes (each on a joist line, see `joistLines`, and not over a support) carry walls standing on the joists. The element stiffens and loads only the `up` slot of its nodes. Loads are `{ kind: "floorPressure", pressure }` element loads (force per plan area, downward positive; `joistFloor` rows only). A strip on fewer than two support lines, floor area beyond the joists' ends, a standing node off a joist line or over a support, standing nodes with `static`, or a crooked line are `invalidMacroElement` (table `joist_floors`). Element force recorders give, per distinct node in the order of first appearance, the vertical force the node applies to the floor (`K u − p F`, upward positive where the supports carry it). wasm also exports `joistLines(spec)` (the joist lines, for placing standing nodes and splitting beams) `checkJoistFloor({ floor, coords })` (the decode error a row would give, or nothing) and `joistFloorTakedown({ floor, coords })` (`{ lines }`: per support line, the downward force at each of its nodes per unit pressure on rigid supports, a node on several lines counted on each; for a takedown before a run) and `joistFloorFraming({ floor, coords })` (`{ pieces }`: each joist piece's `t`, `s0`, `s1` and chains, split at hinges, with per station `s`, plan `xy`, the `supports` lines it `bears` on and its `standing` node, and per segment the downward load per unit pressure `q`; for writing the joists out as beams to a program without this element).

`floorLoads` rows contain `{ bounds: [s0, s1, t0, t1], continuity: "simple" | "continuous", supports: [{ s, t0, t1, wall: { kind: "studWall", index }, xAtT0, reversed }], pattern: u32, loads: FloorTransferLoadSpec[] }`, where `pattern` indexes `loadPatterns` and the loads are `{ kind: "area", w, region? }`, `{ kind: "line", w, s, t0, t1 }`, `{ kind: "lineAlong", w, t, s0, s1 }` or `{ kind: "point", p, s, t }` (no `slot`; use one row per pattern, for example dead and live). The decoder runs the statics transfer and adds the reactions to the referenced walls as `wallLoad`s of that pattern, merged with that pattern's `wallLoad` rows on the same wall into one load case; the pattern's `scaleFactor` and series scale them. Invalid geometry or loads produce `invalidFloorTransfer`; a missing wall index is `unknownElementIndex`; a `pattern` past `loadPatterns` is `unknownPatternIndex` (table `floor_loads`).

There is no `building` table: a stud-wall building is generated by `building::expand` / `carapace expand` /
`expandBuilding` (see [building.md](building.md)), which returns an ordinary `CarapaceInputV1` made of these tables plus
an index map. The top level rejects unknown fields, so an input that still carries `building` fails to parse
(serde's "unknown field building") instead of being ignored. The old `buildingWallPier`, `buildingWallBase` and
`buildingStoreyDrift` recorders are gone too: use `studWallPier` / `studWallBase` on the mapped `studWalls` row and
`nodeDisp` / `nodeDifference` on the mapped master nodes.

`ElementLoadSpec` also accepts `{ kind: "wallLoad", load: WallLoadSpec }`, only on `studWall` rows (`unsupportedElementLoad` otherwise), where `WallLoadSpec` is `{ kind: "topPoint", x, fx, fy }` or `{ kind: "topLine", x0, x1, wx0, wx1, wy0, wy1 }` in the wall's local axes (`fy` and `wy` negative is down). All `wallLoad` rows of one pattern on one wall (and the reactions of that pattern's `floorLoads` rows) form one load case of that wall, which the pattern selects with factor 1 and scales by its own series and `scaleFactor`: the decoder emits one element load per (pattern, wall) pair, so a pattern's loads on a wall never split and different patterns never merge. There is no cap on the number of patterns that load a wall. Rows of one pair must share a `stage` (`invalidRow` otherwise); a `wallLoad` on a wall row past the table is `unknownElementIndex`. The retired `{ kind: "wallSlots" }` and the `loads` field of a `studWalls` row are rejected at parse. Element force recorders use the element's local-force vector; for a stud wall, components follow its condensed exterior-node ordering.

All element tables have `nodeI` / `nodeJ` (indices into the node table) and,
where present, a `density` array for mass.

| Table | Fields beyond `nodeI`, `nodeJ`, `density` |
|---|---|
| `TrussTable` (2D and 3D) | `area`, `material` (arena index) |
| `ElasticBeamColumn2dTable` | `e`, `a`, `iz`, `transform: TransformSpec[]`, `releases?: ReleaseRow[]`, `jointOffsets?: JointOffsetRow[]` |
| `ElasticBeamColumn3dTable` | `e`, `g`, `a`, `j`, `iy`, `iz`, `transform: TransformSpec3[]`, `releases?: ReleaseRow[]`, `jointOffsets?: JointOffsetRow[]` |
| `FiberBeamColumn2dTable` (disp and force) | `fiberSection` (index into `FiberTable.sectionOffsets`), `integration: IntegrationSpec[]`, `corotational: boolean[]`, `jointOffsets?: JointOffsetRow[]` |
| `FiberBeamColumn3dTable` (disp and force) | `g`, `j` (decoupled elastic torsion), `vecXz: [x,y,z][]`, `fiberSection`, `integration`, `jointOffsets?: JointOffsetRow[]` |
| `ZeroLengthTable` (2D and 3D) | `materials: [row, dof, material][]` (sparse), `friction?: FrictionRow[]`, `orient?: OrientRow[]` |
| `TriangleTable` (2D) | `nodeIds` (stride 3, counter-clockwise), `thickness`, `material` (index into `planeMaterials`), `density` |
| `QuadTable` (2D) | `nodeIds` (stride 4, counter-clockwise), `thickness`, `material`, `density`, `formulation: ("full" \| "enhanced")[]` |
| `Shell3Table` (3D) | `nodeIds` (stride 3; the node order sets the local normal by the right-hand rule), `section` (index into `shellSections`) |
| `ShellT3Table` (3D) | `nodeIds` (stride 3; the node order sets the local normal by the right-hand rule), `section` (index into `shellSections`), `integration?` (`"full" \| "reduced"` per row, or omitted for full), `localX?` (`[x, y, z]` per row, or omitted) |
| `Shell4Table` (3D) | `nodeIds` (stride 4; the node order sets the local normal by the right-hand rule), `section` (index into `shellSections`) |
| `ZeroLengthSectionTable` (2D and 3D) | `fiberSection`, `materials: [row, dof, material][]` for DOFs the section does not drive (`uy` in 2D; `uy`, `uz`, `rx` in 3D), `orient?: OrientRow[]` |

Notes:

- `FrictionRow`: `{ row, normalDof, shearDofs, mu, k0, b }`, at most one per row.
  `shearDofs` has one entry in 2D and two in 3D (both coupled to the same normal
  force); any other length is `invalidRow`.
- `OrientRow`: `{ row, x: [x1, x2, x3], yp?: [yp1, yp2, yp3] }`, at most one per
  row, following OpenSees' `-orient`. In 2D, `yp` must be absent, `x3` must be 0,
  local x is `(x1, x2)` and local y is local x turned 90° counter-clockwise, so
  `rz` is unchanged. In 3D, `yp` is required: local z is `x × yp`, local y is
  `z × x`. Every per-DOF material, friction coupling and the section's
  axial/flexural directions are evaluated on the relative displacement and
  rotation projected onto those axes (translations and rotations share the
  frame). Rows without an entry use the global axes, and the field may be
  omitted. A zero vector (or, in 3D, parallel vectors; in 2D, `x3 != 0`) decodes
  to `invalidOrientation`; a `yp` in 2D, or none in 3D, to `invalidRow`.
  Element forces recorded for an oriented element are still in global DOFs.
- `ReleaseRow` (elastic beam-columns): `{ row, z?, y? }`, at most one per row, OpenSees release codes (`0` none, `1` end
  i, `2` end j, `3` both). `z` releases the moment about local z (2D `-release`, 3D `-releasez`), `y` about local y (3D
  `-releasey`; non-zero in 2D is `invalidRow`). A released end moment is condensed out of the element stiffness and of
  its member-load end forces, so the end turns freely of its node and records zero moment. Nothing else holds the
  node's rotation for it: a node whose every member is released there needs a support or another element, as in OpenSees.
- `JointOffsetRow` (elastic and fiber beam-columns, disp only for fiber): `{ row, i: number[], j: number[] }`, `ndm`
  components each, at most one per row: OpenSees `geomTransf ... -jntOffset dI dJ`, global vectors from node i and node j to
  the ends of the deformable part. The element is formed between those points and tied to its nodes by rigid arms
  (small rotations), so it matches the member between explicit `rigidLinks`. Element forces and member loads are those
  of the deformable part (its length, its ends), as OpenSees reports them; lumped mass is over the deformable length,
  at the nodes. Offsets need `linear`/`pDelta` geometry: on a `corotational` member they are `invalidRow`, as is a
  wrong component count or a non-finite value. Both fields may be omitted.
- `TransformSpec` (2D): `"linear" | "pDelta" | "corotational"`. `pDelta` on an elastic beam uses the consistent
  geometric stiffness `Kg(N)` in both the resisting force and the tangent (`N` from the elastic axial force), so a
  converged solution includes P-Delta and P-small-delta. OpenSees' `PDelta` keeps only the chord-rotation terms, so
  results differ by about 1% per element (they agree as the mesh is refined).
  `TransformSpec3`: `{ kind: "linear3" | "pDelta3", vecXz: [x,y,z] }`. There is
  no 3D corotational transform. `vecXz` is a vector not parallel to the
  member axis; it fixes the local y/z orientation.
- `IntegrationSpec`: `{ kind: "legendre" | "lobatto", points }`.
- **Continuum elements** (`triangles` = `Tri3`, constant strain, one Gauss point; `quads` = `Quad4`,
  bilinear, 2x2 Gauss points) carry only translations (`ux`, `uy`), so their nodes need no rotational
  fixity. Nodes must be counter-clockwise; geometry is validated (coincident nodes, a clockwise
  or degenerate triangle, a quad with a non-positive Jacobian at any corner) and reported as
  `invalidModel`. `density` gives an exact lumped mass per translational DOF (a quad's masses are the
  row sums of the consistent mass). `formulation: "enhanced"` selects Wilson-Taylor incompatible
  modes, which relieve bending locking and need linear materials; it is not a mixed formulation and
  makes no volumetric-locking guarantee. Mass-bearing continuum elements cannot touch a rigid-link or
  diaphragm slave node (`invalidModel`: `massOnConstrainedDof`).
- `PlaneMaterialSpec` (the `planeMaterials` arena; strain is `[eps_x, eps_y, gamma_xy]` with
  engineering shear): `{ kind: "isotropic", e, nu, state: "planeStress" | "planeStrain" }`,
  `{ kind: "orthotropic", ex, ey, nuXy, gXy, angle }` (plane stress; `angle` in radians
  counter-clockwise from global x to material axis 1), `{ kind: "elasticMatrix", d: [d11, d12, d13,
  d22, d23, d33] }` (packed symmetric `D`). Invalid constants are `invalidPlaneMaterial`.
- **Shells** (`shell4s` = `Shell4`, the MITC4 flat shell, OpenSees `ShellMITC4`; `shell3s` = `Shell3`, the DKT/Allman flat triangle, OpenSees `ShellDKGT`; `shellT3s` = `ShellT3`, the shear-deformable ANDeS/MITC3 flat triangle, OpenSees `ASDShellT3`; 3D only) carry all
  six DOFs per node and use 2x2 Gauss points. The local frame follows OpenSees: `e1` from the edge
  midpoints, `e3 = e1 x e2` (the node order sets the sign), and a quad is treated as flat in that
  frame (warp is tolerated as OpenSees does). `ShellSectionSpec` (the `shellSections` arena):
  `{ kind: "elasticMembranePlate", e, nu, h, rho, modifiers? }` (invalid constants are `invalidShellSection`).
  `modifiers` are ETABS-style stiffness modifiers, `{ f11?, f22?, f12?, m11?, m22?, m12?, v13?, v23? }`, each
  defaulting to 1 and required to be finite and positive (otherwise `invalidShellSection`). `f11 f22` scale the
  membrane normal terms, `f12` the in-plane shear term, `m11 m22` the bending terms, `m12` the twisting term and
  `v13 v23` the transverse shear. The Poisson coupling terms scale by the geometric mean of the two diagonal
  factors (`sqrt(f11) sqrt(f22)`, `sqrt(m11) sqrt(m22)`), which keeps the tangent symmetric positive definite. The
  drilling stiffness of a `shell4s` row follows the modified membrane block. Recorded resultants and element
  forces include the modifiers, strains do not, and mass and body loads are unchanged. `v13` and `v23` have no
  effect on `shell3s` (no transverse shear). OpenSees has no such modifiers: a model matches OpenSees only when
  `f11 = f22 = f12 = f`, `m11 = m22 = m12 = m` and, for `shell4s`, `v13 = v23 = m`, exported as `E' = E f` with
  `Ep_modifier = m / f` (OpenSees takes the shear from the membrane modulus and multiplies it by `Ep_modifier`, so
  shear scales by `f (m / f) = m`).
  Mass is a row-sum lumped translational mass `rho h` (OpenSees uses a consistent mass), so modal
  frequencies agree with OpenSees only approximately. A `shell3s` triangle has no drilling penalty and no transverse shear (its `gamma_xz`, `gamma_yz` and `Qx`, `Qy` are zero) and its local x axis is the edge from node 0 to node 1. A triangle has 4 Gauss points `(1/3,1/3,1/3)` with weight `-9/16` and `(1/5,3/5,1/5)` permutations with `25/48`; a Gauss-point recorder on a `shell3s` or `shell4s` row has 4 points. A `shellT3s` triangle (ANDeS membrane with
  drilling, MITC3 bending and transverse shear) has 3 Gauss points (`invalidGaussPoint` past that), its local x
  axis is the edge from node 0 to node 1 unless the row has a `localX` (OpenSees `-local`: the vector projected onto
  the element's plane; a zero or nonfinite vector, or a `localX` column whose length is neither 0 nor the row count, is
  `invalidRow`, and one parallel to the normal is `invalidModel`). The local axes orient the recorded strains and
  resultants and the stiffness modifiers (`f11`, `m11` and `v13` act along local x), so a mesh with one `localX` reports
  `Mx` in one direction everywhere. `integration: "reduced"` (OpenSees `-reducedIntegration`) uses one centroid
  point with OpenSees' drilling stabilization; it exists for compatibility with OpenSees models, and the default
  `full` rule is the one to use. Its three Gauss points then report the same values. A column whose length is neither
  0 nor the row count is `invalidRow`. Its shear strains are scaled by `sqrt(h^2 / (h^2 + 0.1 l_max^2))`
  (`l_max` the longest edge) as OpenSees' shear stabilization does; `v13`/`v23` act on it. Every shell recorder has
  8 components per quantity, in OpenSees' section order and sign: strain `[eps_x, eps_y,
  gamma_xy, kappa_x, kappa_y, 2 kappa_xy, gamma_xz, gamma_yz]`, `stress` the resultants `[Nx, Ny, Nxy,
  Mx, My, Mxy, Qx, Qy]` in the local axes (OpenSees' bending resultants have the opposite sign to
  `M = D kappa`). An `elementForce` recorder reports the 24 (quad) or 18 (triangle) global nodal forces.
- `PlaneMaterialSpec` also has `{ kind: "csfmConcrete", fck, ecm?, law, softening, tensileRegularization? }`
  (see [CSFM](#csfm-concrete-and-embedded-rebar)).
- 3D fiber elements have no `corotational` flag and no `transform` field.

### CSFM concrete and embedded rebar

The Compatible Stress Field Method pieces: a rotating principal-strain concrete, the CSFM rebar
law, and rebar polylines embedded in a 2D continuum mesh. Units are N, mm, MPa throughout.

**`csfmConcrete`** (a `planeMaterials` entry; 2D only):

| Field | Meaning |
|---|---|
| `fck` | Characteristic strength, `0 < fck <= 65` MPa. Above 50 the EN 1992-1-1 Table 3.1 strength constants apply (`eps_c2`, `eps_cu2`, the parabola exponent `n` and `fctm`); up to 50 they are `-0.002`, `-0.0035`, `2` and `0.3 fck^(2/3)`. |
| `ecm?` | Replaces the derived `Ecm = 22000 ((fck + 8) / 10)^0.3`. Finite and positive. |
| `law` | `"parabolaRectangle"` (parabola `1 - (1 - eps/eps_c2)^n` to `eps_c2` (`-0.002`, `n = 2` up to C50/60), then a plateau) or `"elasticIdeallyPlastic"`. |
| `softening` | Kaufmann compression softening `kc2 = min(1, 1 / (0.8 + 140 eps_1))` on or off. |
| `tensileRegularization?` | `gamma`, `0 < gamma < 1`. Omitted gives the exact zero-tension law. |

It is a stateless rotating principal-strain law with `nu = 0`: stress depends on the current
principal strains only, and unloading retraces loading. The tangent is the analytic consistent
tangent, which is nonsymmetric when softening is on (the solver uses LU for it). Concrete has no
tensile strength. `tensileRegularization` is a **numerical regularization**, not a material
property: it adds a small tension stiffness `gamma * fctm (1 - exp(-eps / eps_reg))` so a cracked
element does not make the stiffness singular, and results (especially bar stress between cracks)
depend on it slightly. Choose it deliberately and report it with the results. `fck` outside the
range, a bad `ecm` or a bad `gamma` is `invalidPlaneMaterial`. The enhanced quad accepts linear
materials only, so `csfmConcrete` with `formulation: "enhanced"` is `invalidModel`
(`invalidElement`).

**`csfmRebar`** (a `materials` entry):

| Field | Meaning |
|---|---|
| `es`, `fy`, `ft`, `epsU` | Bare-steel bilinear properties; `ft > fy` and `epsU > fy / es`. |
| `fctm`, `ecm` | The host concrete's tensile strength and modulus, given explicitly (not referenced). |
| `diameter` | Bar diameter (mm). |
| `rhoEff` | Effective reinforcement ratio, `0 < rhoEff < 1`. |
| `lambda` | Crack-spacing calibration factor. |
| `tensionStiffening` | `true`: tension follows the TCM/POM average-strain relation. `false`: symmetric bare bilinear steel. Compression is always bare steel. |

With tension stiffening, `rhoEff` at or above `rho_crit = fctm / (fy - (es / ecm - 1) fctm)` routes to
the Tension Chord Model (TCM, crack spacing `sr`), below it to the Pull-Out Model (POM). The law is
stateless and nonlinear-elastic: unloading retraces the loading curve. Invalid steel, ratio or
bond inputs, and a TCM startup bridge with `2 sigma_min > fy`, are `invalidMaterial`
(`index`, `reason`). A bar is rupture-flagged strictly past `eps_m(ft)` (tension stiffening) or
`|eps| > epsU` (bare steel or compression).

**`embeddedBars`**: `{ polyline: [x0, y0, x1, y1, ...], area, material, hosts? }[]`, one row per
bar; `material` indexes `materials` (a `csfmRebar` for CSFM, but any uniaxial material works) and
`area` is the bar cross-section (mm^2). The polyline is split at every mesh-edge crossing so each
piece lies in one `triangles`/`quads` host, and each piece becomes an `embeddedBar` element whose
strain is the host displacement field projected on the piece (each piece is bound to the host
containing its midpoint). `hosts` is `"all"` (default) or `{ kind: "tri3" | "quad4", index }[]`,
which restricts the elements that may host the bar. Errors: fewer than two vertices, a bad area
or a non-finite coordinate is `invalidRow` (`embedded_bars`); an unknown material is
`unknownMaterialIndex`; an unknown host element is `unknownElementIndex`; a piece whose midpoint
is in no allowed host (outside the mesh, or across a hole) is `invalidModel` with
`embeddedBarOutsideMesh`, one in several overlapping hosts is `embeddedBarAmbiguousHost`, and a
path with no length is `embeddedBarDegeneratePath`. The table in a 3D model is `tableNotInProfile`.

**Bond slip** (`embeddedBars[i].bond`, ULS; omit for the perfect-bond bar above). The bar slips against the concrete
through bond springs; N, mm, MPa:

| Field | Meaning |
|---|---|
| `perimeter` | Total bar perimeter `n·π·Ø` (mm). |
| `fbd` | Design bond strength (MPa). |
| `gb` | Elastic bond stiffness `kG·Ec/Ø` (MPa per mm of slip). |
| `rf` | Plastic slope as a fraction of `gb`; default `1e-5`. |
| `slipLimit` | Stop slip `α·δumax` (mm) of the bond and anchorage springs. |
| `lockAngle` | Turn angle (degrees) above which a vertex is slip-locked; default 15. |
| `start`, `end` | Optional anchorage spring at the first/last point: `{ fau, ka, ksn? }` (N, N/mm, default `1e-2`). Omitted: a straight end. |

Each bar point gets a **concrete image** node (no DOFs of its own: the host's shape functions at the point) and a **rod node**
(free, with the motion normal to the bar tied to the image). The rod segments are `embeddedBar` elements between rod nodes (the
same law, rupture flag and recorders as a perfect-bond segment); an oriented `zeroLength` per rod node carries the bond law
(`steel01`: stiffness `Gb·P·l`, yield `fbd·P·l`, `l` the tributary length), and an end spring carries `Fau`, `Ka`. At a slip-locked
vertex the segments attach to the image node and no spring acts. The springs are appended to the `zeroLengths` table after its own
rows; `modelOutput().embeddedBars[i].bond.points[k]` gives each point's position, tangent, tributary length and the row of its
`spring` and `endSpring`. The springs report `bondSlip` / `anchorageSlip` utilization `|slip|/slipLimit` (location
`elementKind: "zeroLength"`, `elementIndex` that row), so `stop.materialLimit` and the limit history see them. The slip stays in the
spring's state (`steel01` is hysteretic): after plastic slip the bar unloads elastically with a permanent offset. Bulk recorder
`{ table: "zeroLengths", quantity: "deformation" | "force" }` records every `zeroLength` row (one value per row, along its first material
direction): the slip in mm and the spring force in N. Errors: a non-finite or non-positive `perimeter`, `fbd`, `gb`, `slipLimit`, an
`rf` outside [0, 1], or a bad end spring is `invalidRow` (`embedded_bars`).

**Anchored ends** (`embeddedBars[i].anchoredStart` / `anchoredEnd`, booleans, default `false`; with or without `bond`). The bar end is
anchored beyond the mesh: its rod node follows the concrete only normal to the bar, `u_R = (n·u_C) n`, and is held along the bar, so the
end force of the bar goes to that restraint and not into the concrete (a bar that runs into a foundation or a region that is not
modelled). No bond or anchorage spring acts at an anchored end. A perfectly bonded bar with an anchored end is built from the same
nodes, with every interior point slip-locked, and reports no `bond` group in `modelOutput()`. The bar must still start or end inside the
mesh (`embeddedBarOutsideMesh`); the anchored end point is the last point of the bar in the concrete.

**`modelOutput()`** is available right after `decodeInput`:
`{ embeddedBars: { firstSegment, segments, routing?, sr?, bond? }[] }`, one group per `embeddedBars` row.
`segments[s]` is `{ start, end, length, hostKind, hostNodes }` (undeformed end points in drawing
order; the host's nodes as `nodes` rows). Results are indexed `(bar, segment)`; the flat
`embeddedBar` element index of segment `s` of bar `b` is `groups[b].firstSegment + s`. For a
`csfmRebar` bar, `routing` (`"tcm"` or `"pom"`) and `sr` (crack spacing, mm; `0` for POM) report
what the material resolved to.

### Fiber walls

`fiberWalls` is 3D only. A row is one Perform-3D style shear-wall panel (`core::FiberWall`): `nodeIds` (stride 4) in Perform's order `I`, `J` along the bottom edge, `K` above `I`, `L` above `J`, with the sides `I-K` and `J-L` parallel: a rectangle or a trapezoid such as a ramp wall (sides within about half a degree, nodes within 1% of the panel's size of its plane, else `invalidElement`); `fiberSection` indexes `fibers` (`y` across the panel from its centre toward `J`, `z` must be 0; the fibers' strain is `eps0 - y kappa`); `shearStiffness` (G times shear thickness); `transverseStiffness` (horizontal modulus times transverse thickness); `outOfPlane` `[bending thickness, modulus, torsion thickness, Poisson ratio]`; optional `pDelta` (bool per row). In plane the vertical strain is linear across the length and constant up the height (`(w_top(y) - w_bottom(y)) / h`), the shear strain constant (`(u_top - u_bottom) / h + mean dw/dy`), the horizontal strain taken on each edge and varied linearly up the height. Out of plane it is a MITC4 plate with no membrane, its twisting scaled by `(torsion / bending thickness)^3`. The nodes get no in-plane rotational stiffness beyond a token `1e-6 G t b h` spring on each node's rotation less the panel's (frames that must be fixed to the wall are embedded in it, as in Perform). `pDelta` adds the panel's axial force on the top edge's sway (along the panel and normal to it) over the height. No mass. Element force recorders give 29 components: the 24 nodal forces (global axes, `I J K L`), then the axial force (tension positive), in-plane moment, shear force and the horizontal force on the bottom and top edges per unit height. Fiber recorders read point 0.

### Fiber sections

`FiberTable` (`y`, `z?`, `area`, `material`) holds fibers for all sections,
flattened and offset-indexed by `sectionOffsets` (see conventions). `material`
is an arena index parallel to the coordinate arrays. `z` is omitted (or empty)
for a 2D model and parallel to `y` in a 3D model (biaxial bending); a mismatch
is `invalidRow`. Fiber sections carry no torsion; 3D elements supply it through
their own `g`/`j`.

In a 2D section, fibers with the same `y` (bit for bit) and the same material entry and state are merged
into one fiber with their summed area: they always see the same strain, so only the order of the section's
sums changes. A section written for 3D (a patch with several fibers through the thickness, a layer of bars
across it) then costs only one fiber per `y`. `fiber` recorders still address fibers by their index in the
table.

`y` (and `z`) are measured from the element axis, which Carapace takes as given.
OpenSees instead measures a fiber section's coordinates from the area-weighted
centroid of all its fibers (steel and concrete alike), so a section that is not
symmetric about the origin it was written against bends differently there under
an axial load on the element axis. A producer that wants OpenSees' behaviour
moves the origin to that centroid before filling the table; PySees' compiler
does.

## Constraints

All constraints are linear multi-point constraints resolved by the transformation
handler (the session chooses it when the model has any).

- `EqualDofTable`: row `i` ties `constrained[i]` to `retained[i]` for each
  `[row, dof]` in the sparse `dofs`.
- `RigidDiaphragmTable`: `retained[]`, `constrained: [row, node][]`, and in 3D
  only `normal?: ("x" | "y" | "z")[]` (one per row; omitted means `"y"` for
  every row; a 2D model must omit it). In 2D it ties each listed node's `ux` to
  the retained node. In 3D it ties the two in-plane translations (perpendicular
  to the normal) including the rotation lever-arm term.
- `RigidLinkTable`: `master[]`, `slave[]` node pairs. The slave moves with the
  master as a rigid body: its rotations equal the master's and its translations
  equal the master's plus the small-rotation lever arm, taken from the node
  coordinates (`core::Domain::rigid_link`).
- `LinearConstraintTable`: general `u[slaveNode, slaveDof] = Σ coeff · u[node,
  dof]`, as flattened sparse rows: `slaveNode[]`, `slaveDof[]`, `termOffsets[]`
  (`rows + 1` entries, ending at the term count; may be omitted for an empty
  table), and the parallel term arrays `termNode[]`, `termDof[]`, `termCoeff[]`.
  Row `i` uses terms `termOffsets[i]..termOffsets[i + 1]`. Structural problems
  (a slave defined twice, a fixed slave, a dependency cycle, a prescribed
  master) are reported as `invalidModel`.

## Loads

- `LoadPatternTable`: `series: TimeSeriesSpec[]`, `scaleFactor: number[]`.
  `TimeSeriesSpec` is `{ kind: "constant" }`, `{ kind: "linear", slope }`, or
  `{ kind: "path", times, factors }`, or `{ kind: "boundedPath", times, factors, useLast }`.
  `path` retains its endpoint-holding behavior. `boundedPath` is zero before its first sample
  and after its last sample (unless `useLast` is true), for OpenSees-compatible accelerograms.
  Both require nonempty, equally sized finite arrays and strictly increasing times.
- `NodalLoadTable`: `pattern`, `node`, `dof`, `value`, `stage`. `stage` is the
  index of the stage at whose start the load is registered, which matters when
  an earlier stage must not ramp this pattern.
- `ElementLoadTable`: `pattern`, `elementKind`, `elementIndex` (row in the table
  named by `elementKind`), `load`, `stage`.
  - `elementKind` (shared with recorders): `"truss" | "elasticBeamColumn2d" |
    "elasticBeamColumn3d" | "dispBeamColumn2d" | "dispBeamColumn3d" |
    "forceBeamColumn2d" | "forceBeamColumn3d" | "zeroLength" | "zeroLengthSection" | "tri3" | "quad4" |
    "shell3" | "shellT3" | "shell4" | "embeddedBar" | "studWall" | "diaphragm"`.
    A kind of the other profile is `elementKindNotInProfile`.
  - `load`: `{ kind: "uniform", wx, wy, wz? }`. Uniform force per length in the
    element's **local** axes: `wx` along the member axis, `wy`/`wz` transverse
    (3D local `y`/`z` come from the element's `vecXz`). `wz` is 3D only (omitted
    means 0; a nonzero value in 2D is `invalidRow`). The beam-column kinds accept
    element loads today; any other `elementKind` fails decode with
    `unsupportedElementLoad`. Several rows for the same element and pattern sum.
  - `load`: `{ kind: "trapezoid", wxI, wyI, wxJ, wyJ }`. Linearly varying force per length in the
    element's **local** axes: intensity `(wxI, wyI)` at node i varying linearly to `(wxJ, wyJ)` at node j.
    2D `elasticBeamColumn2d` only (consistent equivalent nodal loads and fixed-end forces are exact);
    every other kind, including the 3D beam, `dispBeamColumn2d` and `forceBeamColumn2d`, fails decode with
    `unsupportedElementLoad`. It sums with `uniform` and other `trapezoid` rows on the element.
  - Continuum loads (2D `tri3`/`quad4` only; a beam, truss or spring takes none of them, and a
    continuum element takes no `uniform`, both `unsupportedElementLoad`):
    `{ kind: "body", bx, by }` (force per unit volume, global axes),
    `{ kind: "edgeTraction", edge, tx, ty }` (force per unit edge length, global axes) and
    `{ kind: "edgePressure", edge, pressure }` (positive into the element along the inward
    normal). Edge `k` joins local node `k` to node `k + 1` (a triangle has edges 0..3, a quad
    0..4; past that is `invalidRow`). Body forces are integrated with the same weights as the
    lumped mass, edges with a 2-point Gauss rule. Rows add up per element and pattern.
  - Joist floor loads (`joistFloor` only): `{ kind: "floorPressure", pressure }`, force per plan area, downward positive.
  - Shell loads (`shell3`, `shellT3` and `shell4` only; a shell takes no `uniform`): `{ kind: "shellPressure", pressure }`
    (per unit area, positive along the local normal `e3`) and `{ kind: "shellBody", bx, by, bz }`
    (a body acceleration in global axes, force per area `rho h b`; a gravity vector points down).
    Both are consistent nodal forces `integral(N_i) * value`, translations only. OpenSees'
    `ShellMITC4` has no pressure load and applies `-selfWeight` with the opposite sign, and `ShellDKGT` applies twice
    the self-weight (a bug in its integration weight), so exporters expand pressure, and a triangle's self-weight, into
    nodal loads and negate the quad's body vector. `ASDShellT3` takes no element loads at all, so exporters expand both
    for `shellT3` rows.
  - `elementForce` recorders report member end forces including the fixed-end
    effect of element loads (the free end of a loaded cantilever reports zero).

## Analysis sequence

`SequenceSpec`: `{ stages: StageSpec[], recorders: RecorderSpec[] }`.
Stages run in order.

### `StageSpec`

| `kind` | Fields |
|---|---|
| `static` | `id`, `steps`, `integrator`, `algorithm`, `convergence?`, `holdPatternsAfter: number[]` |
| `modal` | `id`, `modes` |
| `responseSpectrum` | `id`, `modes`, `direction` (global translation, 0-based), `series: TimeSeriesSpec` (Sa against period), `scaleFactor` |
| `reset` | `id` |
| `installSheathing` | `id` |
| `installStaged` | `id` |
| `transient` | `id`, `steps`, `dt`, `damping: { alphaM, betaK, betaKComm?, betaKInit?, modalAnchors? }`, `groundMotions: GroundMotionSpec[]`, `algorithm?` (default `{ kind: "newton", tangent: "current" }`), `initialAcceleration?: "committed" \| "equilibrium"`, `convergence?`, `recovery?: { attempts: { algorithm: AlgorithmSpec, maxIter }[], maxHalvings, maxFailedAttempts? }` |

`damping` is OpenSees' `rayleigh alphaM betaK betaKinit betaKcomm`:
`C = alphaM*M + betaK*K_t + betaKComm*K_c`. `K_t` is the current (trial) tangent and `K_c` the tangent
at the last committed state, held fixed for the whole step. Coefficients must be finite and `>= 0`;
absent `betaKComm` means 0. Prefer `betaKComm` over `betaK` for nonlinear models: `K_t` jumps when a
fiber cracks, yields or unloads, which makes the `betaK` damping force discontinuous and can stall
Newton. `betaKInit` (initial-stiffness damping) is not supported yet; it may be omitted or `0`, and any
other value fails decoding (`InvalidAnalysisOption`, field `damping.betaKInit`). Unknown keys in
`damping` or `modalAnchors` fail parsing (OpenSees spells it `betaKcomm`; the wire key is `betaKComm`).

`initialAcceleration` sets the accelerations the first Newmark step starts from. `"committed"`
(default) continues from the accelerations the domain arrived with, as OpenSees' Newmark does: zero after a
static stage or at the start, the last committed values after a preceding `transient` stage. `"equilibrium"`
solves `M a0 = F(0) - R(u0) - C v0` instead, for a load that is suddenly applied at the stage's start
(a step response from rest); a model without mass at every free DOF it touches then fails to solve.

`recovery` keeps a step that fails to converge (or whose element cannot determine its own state, `elementFailed`) from ending the stage, as an OpenSees script's recovery loop
does. The step is restored and retried at the same `dt` with each of `attempts` in turn: its `algorithm` (not
`linear`) allowed its `maxIter` iterations, with the stage's test type and tolerance. A full Newton attempt
converges in a few iterations or not at all, so a small `maxIter` keeps a failing one cheap on a large model.
If all of them fail, the step is taken in pieces, starting at `dt / 2`: each piece is a Newmark step of its
own, committed when it converges (as `analyze(1, h)` would be) after the same ladder. A piece that fails halves
the piece size, down to `dt / 2^maxHalvings` (`maxHalvings` at most 20); two converged pieces in a row double it
again (up to `dt / 2`, and only where the larger piece starts on its own grid), so the rest of the step goes on at
the size that worked instead of starting over. The next steps go on at the size the last one ended with, without
trying the whole step, and grow the same way (back to whole steps after two converged `dt / 2` pieces), so a hard
stretch of the record does not pay for the failing sizes on every step. Pieces are exact powers of two of `dt` and tile it. Only the full
step is recorded, at its time on the stage's grid. `maxFailedAttempts` (optional, at least 1) caps the failed
attempts one step may spend, its first included (a step that goes on in pieces starts at none), so a hopeless step fails in bounded time. If the smallest pieces
fail, or the cap is reached, the stage fails with `failedToConverge`, with the model at the last converged piece. A retry factors its own tangent, so an
`initial` tangent is formed again for it at the state it starts from. Without `recovery` the stage fails at
the step.

Optional `damping.modalAnchors: { mode1, mode2, ratio, stiffness? }` uses positive, 1-based
mode numbers and a damping ratio in `[0, 1]`. At transient-stage entry, the engine
solves the requested modes from the current domain (including preceding gravity)
and overrides `alphaM`, `betaK` and `betaKComm` to match that ratio at both modal frequencies.
`stiffness` picks the tangent the anchored beta multiplies: `"current"` (default, sets `betaK`) or
`"committed"` (sets `betaKComm`).
No preceding modal stage is required. Unavailable modes fail the run; invalid
mode numbers or ratios fail decoding. Omitting `modalAnchors` preserves direct
coefficient behavior.

A `static` stage starts at the load factor (pseudo-time) the previous `static` stage ended at,
unless that stage held patterns (`holdPatternsAfter` non-empty, OpenSees' `loadConst -time 0`) or a
`reset` or `transient` stage came between; then it starts at `0`. A `modal` stage in between changes
nothing. This is OpenSees' domain time carrying over between `analyze` calls, so a cyclic protocol
written as successive `displacementControl` stages on one reference pattern continues that pattern's
load factor instead of restarting it.

`GroundMotionSpec`: `{ direction, series: TimeSeriesSpec, scaleFactor }`.
`direction` is `0` for x, `1` for y, and `2` for z (3D only).

`reset` reverts the model to its as-built state (OpenSees `reset`): displacements,
velocities and all element/material history return to their starting values and time to
`0`. Like OpenSees it does not undo `holdPatternsAfter` freezes: a held pattern stays
applied at its frozen factor, so the next stage sees that load in full from its first
step (patterns that were not held ramp again from `0`). It takes no steps and records
nothing. With `header.recordInitial`, the next `static`/`transient` stage's initial sample is the reset
state itself: zero displacement and no load acting, so a held element load's fixed-end forces appear only
from that stage's first step.

`installSheathing` installs the stud walls' sheathing (pier shear fields and floor-zone bays) at the current state. With
one anywhere in the sequence, every `studWalls` row with sheathing or a floor zone is built uninstalled: its shear fields keep
1e-6 of their stiffness (enough to close the racking mode), so the stages before it take gravity down the framing alone,
the hand-calc stick takedown. Installation is stress-free (each field measures its strain from there) and keeps the state
continuous, so the stages after it put only their own loads on the sheathing. The intended order is gravity stages,
`installSheathing`, then lateral stages. It takes no steps, records nothing and leaves the load factor as it was; a
second one installs nothing more. See `docs/stud-wall-panel.md` §6.1 and §6.4.

`installStaged` (3D) installs every `stagedElements` row (`{ elementKind: [], elementIndex: [] }`, one element of any kind per
row) not installed yet. Until then a staged element stiffens, loads and weighs nothing, and a node only it connects has no
equations; from then on it measures its nodes' displacements from where they were when it was installed, so it is
stress-free there and carries only what later stages apply (Perform-3D's `*BUILD`: outriggers left out of the gravity
analysis). Its force and fiber recorders read zero before. It takes no steps, records nothing and leaves the load factor as
it was; a second one installs nothing more. A row staging an element twice is `invalidRow`; the table in a 2D model is an
error.

`header.recordInitial` (optional, default `false`): record one sample of every supported
recorder at the start of each `static`/`transient` stage, before its first step, at
load factor/time it starts from (`0`, or the carried load factor above): the stage's initial conditions, i.e. step 0 of that analysis.

### Integrators

- `{ kind: "loadControl", increment }`
- `{ kind: "loadControlCutbacks", increment, minIncrement }`: load control with adaptive
  substepping, `0 < minIncrement <= increment`. A step that fails to converge (globally, or because
  an element cannot determine its own state: `elementFailed`) is reverted and retried at half its size, down to `minIncrement`, after which the stage fails with
  `loadControlExhausted`. The stage's `steps` counts **nominal** increments: it ends when
  `steps * increment` of load factor has been accepted, however many substeps that took, and the
  uncovered remainder of a cut-back step is requested again by the next substep. Every accepted
  substep counts against an `advance` budget and records one sample of every recorder. This is a
  Carapace extension, not OpenSees' `LoadControl dLambda numIter minLambda maxLambda`, which
  rescales the next step by iteration count without ever reverting a failed one; a plain
  `loadControl` stays exactly OpenSees' fixed-increment semantics.
- `{ kind: "displacementControl", node, dof, increment }`
- `{ kind: "arcLength", ...ArcLengthSpec }`. See [arclength.md](arclength.md)
  for behavior. Fields: `initialRadius`, `minRadius?`, `maxRadius?` (both default
  to `initialRadius`), `targetIterations?`, `maxRetries?`,
  `direction?: "increasing" | "decreasing"`, `scales`, `predictor?: "secant" | "tangent"`,
  `seed?`, `arcTolerance?`, `correctionTolerance?`,
  `backtracking?: { armijo, minStep }`, and `stop?`.
  - `scales`: `{ kind: "explicit", displacement, rotation?, load }` or
    `{ kind: "auto", load }`.
  - `seed`: `{ components: { node, dof, value }[], load? }`.
  - `stop`: `{ displacement?: { node, dof, value, exact? }, loadFactor?: { value, exact? }, loadFactorZeroCrossing?, maxChordLength?, materialLimit? }`.
  - `stop.materialLimit`: `{ exact?, concreteCrushingLimit?, concreteTensileLimit?, rebarStrainLimit? }`
    stops when the controlling CSFM material-limit utilization reaches `1` (crushing at
    `|eps_cu2| = 0.0035` and rebar rupture are always checked; the optional positive strain limits
    replace the crushing limit or add a concrete tensile-strain / user rebar-strain limit). With
    `exact` the bracketing step is retaken so the stage ends on the limit
    (`continuation.stop.reason = "materialLimit"`). A non-positive or non-finite limit is
    `invalidAnalysisOption` with field `integrator.stop.materialLimit`.

### Algorithms and convergence

`algorithm` is a tagged object:

- `{ kind: "linear" }`
- `{ kind: "newton", tangent?, lineSearch? }`
- `{ kind: "krylovNewton", tangent, maxDimension }`

`tangent`: `"current" | "reuseAtStepStart" | "initial"`.
`lineSearch`: `{ kind: "bisection" | "regulaFalsi", tol, maxIter, maxEta }`, as OpenSees'
`NewtonLineSearch`: `tol` bounds `|s/s0|`, the ratio of the line-search energy to its value before the
correction (OpenSees' default 0.8), not `|s|` itself. See `docs/algorithms.md`.

`convergence`:

- `{ kind: "normUnbalance" | "normDispIncr" | "energyIncr", tol, maxIter }`, as OpenSees' tests: converged when
  `||r|| <= tol`, `||du|| <= tol` or `0.5 |du . r| <= tol` (2-norms; `r` is the residual after the update).
  Under `krylovNewton`, `du` is the applied (accelerated) increment in a `static` stage and the raw correction
  in a `transient` stage, as in OpenSees.
- `{ kind: "combined", forceTol, momentTol?, relativeTol?, displacementTol?, maxIter }`

### Recorders

Each recorder is one scalar channel, tagged by `response`. `elementKind` is the
shared kind enum above. `dof` is bounded by the profile's DOFs per node
(`invalidDof`). `component` of an `elementForce` recorder indexes the element's
local force vector (width 6 in 2D, 12 in 3D) and of an `elementLoad` recorder
the load (3D: 7 components, `wx, wy, wz, bx, by, bz, pressure`; 2D: 18 components, `[wx, wy, bx, by, t0x, t0y, p0, ..., t3x, t3y, p3, dwx, dwy]` for beam uniform, body force, traction and pressure of each edge, then the beam taper; a stud wall's case selection is not a recorder component); one past the width is
`invalidRecorderComponent`.

Every recorder samples every accepted step. Within one sample, all `reaction` recorders (scalar and
bulk) share one pass over the model, and an element's results (end forces, fiber states) are computed
once for consecutive recorders of that element, so list an element's components together. Scalar
recorders cross the wasm boundary together, as one packed `recorderSamples` object of typed arrays per
call (see `StepOutcome`), but each still costs a sample loop and a table lookup per step; for
whole-model output the `bulk` recorders below are cheaper.

| `response` | Fields |
|---|---|
| `nodeDisp`, `nodeVel`, `nodeAccel`, `reaction` | `node`, `dof` |
| `nodeDifference` | `node`, optional `otherNode` (omitted means zero), `dof` |
| `elementForce`, `elementLoad` | `elementKind`, `elementIndex`, `component` |
| `studWallPier` | `elementKind: "studWall"`, `elementIndex`, `pier`, `quantity: "q" \| "gamma" \| "momentBase" \| "momentTop" \| "chordLeft" \| "chordRight"`; a missing pier is `invalidRecorderPier`. |
| `diaphragmBay` | `elementIndex`, `bay`, `quantity: "q" \| "gamma"`; an out-of-range bay is `invalidRecorderBay`. |
| `studWallBase` | `elementKind: "studWall"`, `elementIndex`, `component: "shear" \| "axial" \| "moment"`: the wall's total base reaction in its local axes (`StudWallResponse::base`; axial follows local `+y`, so a gravity takedown is positive; moment is `Σ (x − L/2) f_y`). |
| `modeShape` | `mode`, `node`, `dof` |
| `fiber` | `elementKind`, `elementIndex`, `point`, `fiber`, `quantity: "strain" \| "stress"` |
| `gaussPoint` | `elementKind` (`tri3`/`quad4`), `elementIndex`, `point` (`tri3`: 0; `quad4`: 0..4 in node order of the 2x2 rule), `quantity: "strain" \| "stress" \| "principalStrain" \| "principalStress" \| "kc2"`, `component` (0..3 = x, y, xy; engineering shear for strain). The enhanced quad reports the recovered values including the internal modes. Static and transient stages only. For `principalStrain`/`principalStress`, components `0, 1, 2` are `eps_1 >= eps_2` (`sigma_1 >= sigma_2`) and `theta`, the counter-clockwise angle in radians from global x to the first principal direction; a shell records nothing for them. `kc2` has one component (`0`) and needs a `csfmConcrete` point (`recorderNotApplicable` otherwise). `elementKind: "embeddedBar"` addresses a segment by its flat index and reports axial strain/stress in component 0. |
| `embeddedBar` | `bar`, `segment`, `quantity: "axialForce" \| "strain" \| "stress" \| "ruptured"` (`axialForce = stress * area`, tension positive; `ruptured` is 1 past the rupture strain, else 0). Static and transient stages only. `table: "elements", elementKind: "joistFloor", quantity: "joists"` records, per joist piece in the order `joistFloorFraming` lists them, `[maxMoment, minMoment, maxShear, maxDeflection]` (moments sagging positive, deflection downward relative to the supports), then `[moment, shear, q]` for each of its segments in the order of the pieces' chains and stations: the moment and shear just right of the segment's start and its downward load per length, so the moment along it is `moment + shear·x − q x²/2` and the shear `shear − q x`. The segment values are linear in the loads, so rows superpose (the piece extremes do not); `Σ (4 + 3·segments)` components; record one floor per recorder unless they have as many. |
| `bulk` (`nonlinearity`) | `table: "elements"` (any `elementKind`) or `"zeroLengths"`, `quantity: "nonlinearity"`: per element `[tangentRatio, regime]` (see *Convergence diagnostics*), `NaN` for an element with nothing nonlinear. |
| `bulk` | `table: "triangles" \| "quads" \| "embeddedBars" \| "nodes"`, `quantity: "strain" \| "stress" \| "principalStrain" \| "principalStress" \| "kc2" \| "axialForce" \| "ruptured" \| "displacement" \| "reaction"`. Records every element and Gauss point of the table at every accepted step as flat arrays, in `StepOutcome.bulkBatches` instead of `recorderSamples` (`recorderSamples` has no batch for this recorder). `axialForce`/`ruptured` belong to `embeddedBars` (`strain`/`stress` work on all three element tables, one value per segment); principal values and `kc2` belong to the continuum tables, and `kc2` needs every point to be `csfmConcrete`. `nodes` takes `displacement` or `reaction` only (and they take only `nodes`): every node in input node-table order, one point, `ndf` components (`ux, uy, rz` in 2D; the six DOFs in 3D), a fixed DOF reporting its prescribed displacement (`0` at a support), and a free DOF's reaction being only the convergence residual. A reaction frame costs one pass over the model, not one per DOF; in a `transient` stage it includes the ground-motion inertial load, as the scalar `reaction` recorder does. Bulk and scalar recorders of the same quantity record identical values. `table: "elements", elementKind: "studWall", quantity: "memberForce"` records each wall's framing members (`StudWallResponse`): the counts `[studs, jacks, cripples]`, then `[x, bottom, top]` per full-height stud, jack and cripple (tension positive; a jack's or cripple's two ends are its one force), then the count of header points and `[x, shear, moment]` at each (both ends of every header segment between the opening's edges and its cripples, in `x` order per opening; moment positive sagging), `4 + 3·(members + header points)` components; every row must have as many members, so record one wall per recorder. Static and transient stages only. |

## Results: `StepOutcome`

Returned by `advance`:

| Field | Meaning |
|---|---|
| `done` | All stages finished (or stopped by `error`). |
| `stageComplete` | The current stage finished during this call. |
| `stepsTaken` | Steps taken in this call. |
| `loadFactor` | Static: integrator load factor. Transient: elapsed time. Modal: `0`. |
| `error` | `AnalysisErrorDetail \| undefined`; sticky once set. |
| `continuation` | Arc-length diagnostics for the last accepted step, or `undefined`. |
| `recorderSamples` | `RecorderSamples`: the scalar recorders' samples produced by this call, packed. |
| `bulkBatches` | `BulkBatch[]`: this call's `bulk` recorder output. |
| `stepDiagnostics` | `StepDiagnostic[]`: the solver work of each `static` or `transient` step this call took (see below). |
| `attempts` | `AttemptDetail[]`: every attempt at a `transient` step this call made (see *Convergence diagnostics*). |
| `inStep` | `InStepDetail \| undefined`: the `transient` step under way when the call returned between the attempts of its recovery. |
| `events` | `StepEventDetail[]`: at `diagnostics: "high"`, one per `transient` step this call took. |
| `limitHistory` | `LimitSample[]`: the controlling CSFM material-limit utilization at each sample (see below). |

`RecorderSamples`: `{ stageIndex, recorderIndex: Uint32Array, firstSample: Uint32Array, offsets: Uint32Array,
progress: Float64Array, values: Float64Array }`, one object per call whatever the recorder count. It holds one
batch per scalar recorder that recorded in the call (none when no step was taken; a `bulk` recorder never has
one): batch `k` is recorder `recorderIndex[k]`'s samples `firstSample[k]`, `firstSample[k] + 1`, ..., stored at
`offsets[k]` to `offsets[k + 1] - 1` of `progress` (load factor or time; a modal stage's mode-shape recorder
stores the frequency) and `values`. `offsets` has one more entry than there are batches and starts at 0. Every
batch belongs to `stageIndex`: a call never crosses a stage. Each array is a fresh buffer of its own, so a worker
can transfer them. `firstSample` plus the batch length gives the sample range, so a failed persist can be
retried without renumbering. With arc length the load factor can decrease and repeat, so order samples by
sample index, never by load factor. The caller accumulates batches; there is no "history so far" accessor.

Breaking change (2026-12): `recorderSamples` replaced `recorderBatches: { recorderIndex, stageIndex,
firstSample, samples: [pseudoTime, value][] }[]`, whose per-recorder and per-sample JS objects cost more than
the analysis with tens of thousands of recorders. The input format is unchanged (`schemaVersion` 1). Native
callers can still read `RecorderSamples::batches()`.

`BulkBatch`: `{ recorderIndex, stageIndex, firstSample, elements, points, components, progress, values }`.
`progress` and `values` are `Float64Array`s, not `number[]`: each is a fresh buffer of its own (not a view of
wasm memory), so a worker can list `values.buffer` in `postMessage`'s transfer list and hand the frames to the
main thread without a copy. `values` holds `progress.length` consecutive frames of `elements * points * components` numbers,
in element, then point, then component order (element = table row, or the flat segment index for
`embeddedBars`); `progress[i]` is frame `i`'s load factor or time. `firstSample` continues across
`advance` calls like `recorderSamples`'.

`LimitSample`: `{ progress, utilization, kind, elementKind, elementIndex }` for each sample a
`static` stage recorded in the call (every accepted step, plus the initial state with
`header.recordInitial`). `utilization >= 1` means a limit is reached. `kind` is
`"concreteCrushing" | "concreteTensileStrain" | "rebarRupture" | "rebarStrainLimit" | "bondSlip" | "anchorageSlip"` (the default
report checks crushing at `|eps_cu2| = 0.0035` and rupture only; the other two appear only through
`stop.materialLimit`). The location is element-level: `elementIndex` is the row in the table of
`elementKind` (the flat segment index for `embeddedBar`, mapped to `(bar, segment)` by
`modelOutput()`). The list is empty for a model with no `csfmConcrete` or `csfmRebar`, and for
`transient` and `modal` stages.

`StepDiagnostic`: `{ progress, iterations, factorizations, cutback?, recovery?, seconds }` for each step a `static` or `transient` stage took in
the call, in order, so entry `k` belongs with frame `k` of every `bulkBatches` entry and with `limitHistory[k]`
(`header.recordInitial`'s initial sample has a frame and a limit entry but no step, so it shifts them by one).
`progress` is the load factor (`transient`: the time) the step ended at; `iterations` the Newton iterations (corrector solves under arc
length) of the accepted attempt; `factorizations` the tangent factorizations over the step, failed attempts
included. Under `loadControlCutbacks`, `cutback` is `{ nominalIncrement, acceptedIncrement, retries }`: the step
asked for `nominalIncrement`, halved `retries` times, and landed `acceptedIncrement`, the rest being asked again
by the next step. `cutback` is absent for any other integrator and for `transient` steps. A `transient` step that
`recovery` took (it failed at first, or went on in the pieces the step before ended with) has
`recovery: { failedAttempts, pieces, smallestDt, deepestHalving, endHalving, convergedRung, carried, verdict? }`: the
attempts that failed (the first included; possibly none for a step that went on in pieces), the converged pieces it was
taken in (`1` when a fallback algorithm took it whole), the smallest piece's size, the deepest halving it reached and the
one it ended at (carried into the next step; 0 = whole steps again), the ladder rung of the attempt that converged last
(0 = the stage's own algorithm, `k` = the `k`-th fallback), whether it went on in the previous step's pieces, and the
verdict on its last failed attempt; its `iterations` and `factorizations` add up the converged pieces. `seconds` is the
step's wall time on the host's clock (0 without one). The list is empty for `modal` stages.

### Convergence diagnostics

`advance` returns between the attempts of a recovering `transient` step instead of running the step to its end (no
step is recorded; `stepsTaken` counts only finished steps), with `inStep: { stageStep, attempts, failedAttempts,
halvings, fraction, nextAlgorithm, seconds }`: the step being worked on, the attempts made and failed, the piece size
being tried (`dt / 2^halvings`), the share of the step already converged and the seconds in it so far. A long hard step
is then never silent, and a cancel between calls takes effect within one attempt. The next call goes on with the next
attempt; the solution is the same as running whole steps.

`AttemptDetail`: `{ stageStep, index, halvings, rung, algorithm, maxIter, iterations, converged, verdict?, seconds,
record?, hot?, blame?, cost? }` for every attempt. `algorithm` is `newton`, `modifiedNewton`, `newtonInitial`,
`krylovNewton` or `linear` (`+lineSearch` with one). A failed attempt has `verdict` (`diverging`: the corrections grow
or go non-finite, or an element could not determine its state; `oscillating`: they go up and down, often a material flipping between branches; `stalling`: they stay
the same size, a stale tangent; `slow`: they fall steadily but ran out of iterations; `singular`: the tangent would not
factor or solved to non-finite values) and `record`: per iteration `{ du, residual, eta, factored }`, the norm of the
correction the test saw, the residual norm at the accepted state (`null` when a displacement test passed before
reassembly), the line-search factor and whether the tangent was factored. Verdicts are a diagnosis aid: the solver never
acts on them.

At `diagnostics: "high"` a failed attempt also has `hot`: the node DOFs that moved most on its last two iterations,
`{ node, dof, du, residual }` (up to 20; the residual scaled by the test's force tolerance when it has one), `blame`: the
nonlinear elements most likely behind it, `{ elementKind, row, flips, hot, tangentRatio, regime }` (up to 20; ranked by
`flips`, the times the element's regime returned to the one it left within the attempt, then by the hot DOFs it touches,
then by its tangent ratio), and `cost`: `{ assembly, factorization, solve, commit }` seconds. Each `transient` step adds
an `events` entry `{ stageStep, yielded, flat, softening, unloaded, cost }`: how many nonlinear elements left the elastic
range, reached a flat branch, started softening or returned to elastic at that step, and the step's time split. An
element's state comes from its probe: the smallest tangent ratio (tangent just beyond the current strain over the
initial tangent) among its nonlinear materials or fibers, and its regime (0 elastic: ≥ 0.95; 1 hardening; 2 flat:
within 0.05 of zero; 3 softening: negative). Zero-length, zero-length-section (its direction materials), truss and
fiber beam elements report one; a force beam's is at its committed section state. The same probe is the `nonlinearity`
bulk quantity, so a run can record it at every step at either level. `high` costs about 10% of run time (see
`algorithms.md`); `normal` records only what the solver computes anyway and gives bit-identical results to `high`.

### Pre-flight

`modelOutput().warnings` lists model features that often defeat nonlinear convergence, found once at decode:
`{ kind, message, nodes, elements, materials }`, the rows named per kind:

- `masslessNonlinear` (with a `transient` stage): free massless nodes held only by nonlinear elements;
- `masslessSpringPair` (with a `transient` stage): zero-length springs joining two massless nodes, one of which only
  springs reach;
- `penaltySpring`: zero-length elastic springs (along global axes) more than 10⁴ times stiffer than everything else on
  their DOF at the start;
- `flatBranch`: materials with an exactly flat post-yield branch (elastic-perfectly-plastic, `steel01` with `b = 0`,
  `hysteretic`/`hystereticSm` envelopes with equal consecutive stresses);
- `stagedNodeMass`: nodes that only staged elements reach and that carry a nodal mass (the mass makes them active before
  their elements are installed).

`modelOutput().installState` lists the nodes that only staged elements reach: `{ node, stage, partner? }`, the
`installStaged` stage that installs them and the node a staged zero-length ties each to. Their displacements are
measured from the state they join at.

`ContinuationDetail`: `radius, `nextRadius`, `retries`, `correctorSolves`,
`factorizations`, `forceMeasure`, `arcError`, `chordLength`, `detSign`,
`bifurcationSuspected`, `displacementScale`, `rotationScale`, `stop`
(`{ reason, landedExactly, overshoot }`, where `reason` is
`"displacementTarget" | "loadFactorTarget" | "loadFactorZeroCrossing" | "chordLength" | "stepCount" | "materialLimit"`).

### Response spectrum stages

A `responseSpectrum` stage solves the `modes` lowest modes of the current state, then takes one step per mode
(progress = the mode number, 1-based) recording that mode's peak response alone: `u = φ Γ Sa(T) scaleFactor / ω²`
with `Γ = φᵀ M r_direction` and `Sa(T)` the series at the mode's period, imposed on the as-built model with no load
acting (OpenSees' `responseSpectrumAnalysis -mode m`). Displacements, reactions and element forces are the mode's;
velocities and accelerations are zero. The model the next stage starts from is unchanged. Its modes are reported in
`modalResults()` under its own `stageId`. Combining the modes (SRSS, CQC) is left to the caller.

### Modal results: `modalResults()`

A `modal` stage records nothing in the step timeline. After it finishes,
`session.modalResults()` returns `{ stages: ModalStageResult[] }` (every modal
or response spectrum stage finished so far, in order; empty until one completes):

`ModalStageResult`: `{ stageIndex, stageId, ndf, shapesFrom?, modes: ModeResult[], totalMass: number[] }`.
`shapesFrom` is set when an earlier stage solved the same eigenproblem (same stiffness, mass and number of
modes, e.g. one spectrum case per direction): the modes were reused, not solved again, their `shape` is empty here
and is found in the stage whose `stageIndex` is `shapesFrom`.
`totalMass[d]` is the total mass `rᵀMr` in global translation direction `d`.

`ModeResult`: `{ frequency, shape, participation, massRatio }`, ascending
frequency.
- `frequency`: circular frequency ω in rad/time (period `T = 2π/ω`).
- `shape`: node-major over every node in input node-table order,
  `shape[node * ndf + dof]`; fixed DOFs are `0`. Mass-normalized (`φᵀMφ = 1`)
  and sign-fixed so the largest-magnitude entry is positive.
- `participation[d]`: `φᵀ M r_d`. `massRatio[d]`: `participation[d]² / totalMass[d]`.
  Models with rigid diaphragms get approximate ratios (a slave node's
  translation is not exactly 1 on its retained equation).

Massless DOFs (e.g. rotations with no rotational inertia) are statically
condensed; at least `modes` DOFs must carry mass, or the stage fails with `invalidModeCount`
whose `freeDofs` is the number of DOFs that do (it is the number of free DOFs when `modes` exceeds
that). Repeated frequencies (e.g. the X/Y pairs of a symmetric building with rigid diaphragms) are
all found. A mechanism (numerically singular stiffness) fails with `singularSystem`.

### `AnalysisErrorDetail` (`kind`)

`failedToConverge {step}`, `singularSystem`, `invalidConstraint`,
`invalidModeCount {requested, freeDofs}`, `invalidOption {field}`,
`unsupportedLoadSeries`, `zeroLoadSensitivity` (arc length: no reference load; `displacementControl`: the reference load does not move the controlled DOF),
`initialStateNotInEquilibrium {measure}`, `missingSeedDirection`,
`cutbacksExhausted {step, attempts, radius, lastFailure}`, `continuationComplete`,
`loadControlExhausted {step, acceptedLoadFactor}` (a `loadControlCutbacks` stage halved down to
`minIncrement` and still failed; `acceptedLoadFactor` is the last committed load factor),
`elementFailed {element, failure}` (element `element`, in wire element order, could not determine
its own state, so the step was rejected and nothing committed; `failure` is
`{kind: "stateDetermination", subdivisions}` when a force-based beam's internal iteration did not
converge even after splitting the increment into `subdivisions` sub-steps).

`lastFailure` is one of `"notConverged" | "stagnated" | "noDescent" | "nonFinite" | "singularSystem" | "inaccurateSolve" | "branchOrientation" | "degenerateConstraint" | "elementState"` (`elementState`: an element could not determine its state at the attempt's trial point).

## Errors: `DecodeError`

`decodeInput` throws a `{ kind, ... }` object (not an `Error` instance):

| `kind` | Extra fields |
|---|---|
| `invalidAnalysisOption` | `stage`, `field` |
| `unsupportedNdm` | `got` |
| `unknownNodeIndex`, `unknownMaterialIndex`, `unknownPatternIndex`, `unknownElementIndex`, `unknownStageIndex` | `table`, `row` |
| `cyclicMaterialReference` | `index` |
| `unknownFiberSectionIndex` | `row` |
| `unsupportedElementLoad` | `elementKind` |
| `invalidDof` | `table`, `row`, `dof` |
| `unknownConstraintRow` | `table`, `row` |
| `tableNotInProfile` | `table` (a 2D/3D formulation table of the other profile is not empty) |
| `elementKindNotInProfile` | `table` (an element kind of the other profile in a load or recorder) |
| `invalidGaussPoint` | `recorder`, `point`, `count` (the element's Gauss-point count, 0 for a kind without any) |
| `invalidPlaneMaterial` | `index`, `reason` |
| `invalidMaterial` | `index`, `reason` (a `materials` entry with unusable constants, today a `csfmRebar`) |
| `invalidEmbeddedBarSegment` | `recorder`, `bar`, `segment`, `count` (an `embeddedBar` recorder past the bar's piece count) |
| `recorderNotApplicable` | `recorder`, `reason` (a quantity the target cannot produce: `kc2` off a `csfmConcrete` point, an empty `bulk` table, a `bulk` quantity the table does not have) |
| `invalidRecorderComponent` | `recorder` (index), `component`, `width` |
| `invalidRow` | `table`, `row`, `reason` (a row shape that is wrong for the profile or its sparse encoding) |
| `invalidOrientation` | `table`, `row` |
| `invalidModel` | `error` (a `core` model error, e.g. `{ kind: "loadOnInactiveDof", node, dof }`) |

## Extending the format

Add or change the Rust types and decoder, then rebuild to regenerate the
TypeScript definitions, and update this page. A new binding is only needed for
a new operation exposed to JavaScript. A new material or solver behind the
existing session interface does not need one.

Rules for new tables:

- Every core capability that a model can use gets a wire table in the same
  change that adds it; nothing is reachable from core only.
- One table per element *formulation*, not per profile. If the 2D and 3D
  versions have the same fields (truss, zero-length), they share a table and the
  decoder branches on `ndm` only where the element constructors differ. If the
  fields differ, add `…2d`/`…3d` tables, a matching `ElementKind` variant for
  each, and a `tableNotInProfile` check in the other profile's decoder.
- Add the table to `CarapaceInputV1` with `#[serde(default)]` and
  `#[tsify(optional)]`, add its decoding to `decode/shared.rs` if it is
  dimension-agnostic (or `decode/elements_2d.rs` / `elements_3d.rs`), and a
  `DecodeError` for any new way a row can be wrong.
