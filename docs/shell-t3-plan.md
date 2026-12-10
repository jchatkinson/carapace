# ShellT3: a shear-deformable 3-node shell (plan)

Status: implemented 2026-12-10 (default 3-point rule; see "Outcome" at the end).

## Why

`Shell3` is OpenSees' `ShellDKGT`: DKT (Kirchhoff) bending plus an Allman membrane. It has no transverse shear, so
its `gamma_xz`, `gamma_yz`, `Qx` and `Qy` are zero and the `v13`/`v23` modifiers do nothing. For thick plates (mat
foundations, transfer slabs, walls with `a/h` of about 5 to 10) it misses the shear deflection, which is 10 to 35 %
of the total. `Shell4` (MITC4) includes it, but needs quads.

OpenSees has a shear-deformable triangle, `ASDShellT3` (in OpenSeesPy 3.8.0, `comparison/.venv`). A triangle that
matches it would give triangle meshes the same physics as `Shell4`, and `mesh2d` (see
[mesh2d-plan.md](mesh2d-plan.md)) could produce `tri3` meshes for shells without any quad step.

`Shell3` stays as it is: it is the `ShellDKGT` match and very good for thin plates.

## The OpenSees element

From the OpenSees documentation page for `ASDShellT3` (the papers it cites have not been read here):

- **Bending and transverse shear:** MITC3 (the page lists Lee and Bathe, *Development of MITC isotropic triangular
  shell finite elements*, Computers & Structures 82, 2004).
- **Membrane:** ANDeS, which uses the corner drilling rotations (the page lists Felippa, *A study of optimal membrane
  triangles with drilling freedoms*, CMAME 192, 2003).
- **Drilling:** with the default 3-point rule, ANDeS has full rank. With `-reducedIntegration` (1 point), the
  spurious membrane modes are held by a Hughes–Brezzi drilling penalty (the page lists Hughes and Brezzi, *On drilling
  degrees of freedom*, CMAME 72, 1989).
- **Options:**
  - `-corotational`;
  - `-reducedIntegration`;
  - `-drillingNL` (with the reduced rule only);
  - `-damp`;
  - `-local x1 x2 x3` (local x axis; the default is the edge from node 1 to node 2).

Checked in OpenSeesPy:

- `eleResponse(e, 'stresses')` and `'strains'` return 3 points × 8 components with nonzero `Qx`, `Qy`. With
  `-reducedIntegration`, the one point is repeated 3 times.
- `'force'` returns 18 global nodal forces.
- On a simply supported square plate (rotations free on the edges, uniform load, structured mesh with each cell split
  into 2 triangles), centre deflection × D/(p a⁴):

  | a/h | mesh | `ShellMITC4` | `ShellDKGT` | `ASDShellT3` |
  |---|---|---|---|---|
  | 5 | 16×16 | 0.00551 | 0.00405 | 0.00544 |
  | 10 | 8×8 | 0.00447 | 0.00402 | 0.00435 |
  | 10 | 32×32 | 0.00460 | 0.00406 | 0.00458 |
  | 1000 | 16×16 | 0.00406 | 0.00405 | 0.00405 |

  `ASDShellT3` follows MITC4 on thick plates, shows no shear locking when thin, and is slightly stiffer than MITC4 on
  coarse meshes with the same nodes. This was a rough run (loads lumped to the nodes, one diagonal direction).

## Scope

`ShellT3` (`core/src/model/elements/shell_t3.rs`): 18 DOFs, linear kinematics, `ShellSection`, reproducing
`ASDShellT3` term by term as `Shell4` reproduces `ShellMITC4` (tolerance 1e-8 relative to the largest value).

- **Integration:** the default 3-point rule, plus the 1-point rule with the Hughes–Brezzi penalty, as a formulation
  enum like `Quad4Formulation`. `-drillingNL` matters only for nonlinear sections, which Carapace's shells do not have
  yet, so it is left out.
- **Local axes:** the default x axis is the edge from node 0 to node 1, plus the optional local x vector (projected
  onto the element plane; an error if it is zero or parallel to the normal).
- **Modifiers:** applied as on `Shell4`, with `v13`/`v23` acting on the shear. Decide how the drilling penalty follows
  the modified membrane block, as on `Shell4`.
- **Loads:** `shellPressure` and `shellBody` as consistent nodal forces, as for the other shells. Check what OpenSees'
  `ASDShellT3` does with self-weight and surface loads, and list any difference in `shells-and-membranes.md`.
- **Mass:** row-sum lumped `rho h` on translations, like the other shells. Check what OpenSees uses and document it.
- **Responses:** `shell_responses` with 3 Gauss points and 8 components in OpenSees' order and sign, plus the
  18-component force recorder.
- **Out of scope:** corotational kinematics (no shell has it yet), `-damp`, and nonlinear sections.

Follow "Adding an element" in [architecture.md](architecture.md):

- add a variant to `Element3` and the catalog arms (check the enum size note above `Element3`);
- `dof_mask` (all six slots), `accepts_load`, `validate` (`validate_triangle`) and `prepare` (cached frame and `B`
  matrices per point);
- the mask-conformance test.

## Wire

A new per-formulation table, `shellT3s` (`ShellT3Table`): nodes, the section from the `shellSections` arena, and
optional `integration: "full" | "reduced"` and `localX`.

Follow "Adding a wire table":

- an `ElementKind` variant;
- decoding in `decode/elements_3d.rs`, with the 2D profile rejecting the table;
- recorder validation for 3 Gauss points;
- a native-vs-wire test in `input/tests/wire/shells.rs` and a case in `boundary-smoke.ts`;
- `input-format.md` and `shells-and-membranes.md`.

Mirror it in PySees (the `CarapaceInputV1` type and `compileInputV1.ts`). Export `ASDShellT3` with
`-reducedIntegration` and `-local` where set.

## Tests (`core/tests/shells/shell_t3.rs`)

Against OpenSeesPy `ASDShellT3`, on the exact models built in the tests:

- distorted, tilted patches: displacements, clamp reactions, and Gauss-point strains and resultants, for both
  integration rules;
- a warped or non-default `localX` case;
- a column framing into a triangle corner;
- the Scordelis-Lo roof on a triangulated mesh.

Closed form and properties:

- rigid-body modes and the constant-curvature and constant-shear patch tests;
- simply supported plate centre deflection in the thin limit (`0.004062 p a^4 / D`), and a thick-plate case against
  a Mindlin reference value;
- no shear locking (deflection stays within a tolerance of the thin value as `a/h` goes to 10⁴);
- pressure resultant `p A e3`;
- modifier scalings (`v13`/`v23` act, and uniform factors equal scaling `E`);
- fundamental frequency of the simply supported plate (closed form, since the mass may differ from OpenSees).

## Open questions

- The name: settled as `ShellT3`/`shellT3s`.
- Whether to add MITC3+ later, the variant with a cubic bubble on the rotations, which is reported to be less stiff on
  coarse meshes. There is no OpenSees reference for it, so it would be checked against closed forms only.

## Outcome (2026-12-10)

Implemented as `ShellT3` (`core/src/model/elements/shell_t3.rs`), wire table `shellT3s` (`ElementKind` `shellT3`).
The constants were found by extracting `ASDShellT3`'s element stiffness (unit displacements, 18 runs) and Gauss-point
strains from OpenSeesPy and fitting the published forms to them. The element reproduces both to rounding on tilted,
distorted triangles:

- **Membrane:** ANDeS with `alpha_b = 3/2` and the optimal `beta_1..9`. The higher-order stiffness factor is the
  constant `3/4 * 3/2`, independent of Poisson's ratio (checked at `nu` = 0, 0.25, 0.3, 0.4). The higher-order
  strains enter `B` scaled by `sqrt(9/8)`, which shows in the recorded membrane strains. It has full rank: there is no
  drilling penalty with the 3-point rule.
- **Shear:** MITC3, tied at the edge midpoints, times `sqrt(h^2 / (h^2 + 0.1 l_max^2))`, with `l_max` the longest
  edge. This is a shear stabilization the OpenSees page does not mention, and the recorded shear strain includes it.
  It was checked on six geometries and thicknesses.
- **Loads and mass:** `ASDShellT3` rejects `-selfWeight` element loads, so self-weight and pressure are checked
  against closed forms only. Mass is row-sum lumped, as for the other shells.

Tests: `core/tests/shells/shell_t3.rs`, `input/tests/wire/shells.rs` and the `boundary-smoke.ts` pressure case.

Not done:

- **Corotational** kinematics and `-drillingNL`.
- **Tests:** the Scordelis-Lo roof on triangles and a column framing into a triangle corner.
- **PySees:** only the `CarapaceInputV1` type is mirrored (`shellT3s` with `integration` and `localX`, `shellT3`). PySees has no `ASDShellT3`
  element yet (`commands/tables.ts`, `isShell`, the compiler branch, auto-mesh), and its OpenSees export must expand
  self-weight and pressure into nodal loads, because `ASDShellT3` takes no element loads.

`-local` was added afterwards (2026-12-10): `ShellT3::with_local_x` and a `localX` column on `shellT3s`. OpenSees
computes the element in its default frame and rotates the section strains and stresses by the angle to the user axis
(the vector projected onto the plane: `e1 = (e3 x v) x e3`). Carapace builds the element directly in the user frame,
which gives the same result because the formulation is invariant under an in-plane rotation. It matches OpenSeesPy for
an axis along global X and for an oblique one. Stiffness modifiers already worked on `ShellT3` through the section, and
they act along the local axes, so `localX` also sets their directions.

`-reducedIntegration` was added afterwards too (2026-12-10), for compatibility only: `ShellT3Integration::Reduced` and an
`integration` column on `shellT3s` (default `full`). OpenSees' source (`ASDShellT3.cpp`) identified the rank-3 term
that the earlier fit could not fully explain. At the centroid there is a Hughes-Brezzi penalty
`k A (theta_z - omega)^2` with `k = 0.233 * mean(D_section(2,2))`, plus a drilling-curvature term
`k A 0.1 L^2 (theta_z,x^2 + theta_z,y^2)`, where `L` is `Element::getCharacteristicLength()`: the shortest node-to-node
distance. The membrane is the basic ANDeS part and the shear is MITC3 at the centroid. It matches OpenSeesPy,
displacements, reactions and Gauss-point values, with and without `-local`.
