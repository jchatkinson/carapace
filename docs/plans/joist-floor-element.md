# Joist floor element (plan; phase 1 implemented)

A one-way joist floor as one 3D element, `JoistFloor`, in the closed `Element3` catalog: a plan polygon framed by joists at an
angle and spacing, bearing on support lines given as nodes. It replaces PySees' own floor statics (`floors.ts`) and its
compile-time joist beams (`joistElements.ts`), so every floor is solved here and a wood-frame model needs no client to be solved.
`floorLoads` rows stay as they are (rectangles on square walls, used by the building expansion).

## Connectivity: nodes only

The element refers to no other element. Its nodes are:

- **support lines**: each an ordered list of at least two nodes on a straight line at the floor's level (a wall's top nodes, a
  beam's nodes). A line within 5° of the joists carries none of them and is ignored, as in PySees.
- **standing nodes** (Elements mode only): nodes of walls or posts that stand on the joists. Each must lie on a joist line
  (`joist_lines` gives them) and not on a support crossing.

The element stiffens, and loads, only the vertical slot of these nodes (`up`), so something else must hold them in plan.

## Geometry

`outline` (plan points in the two in-plane axes, cyclic after `up`: Z-up → X, Y), `level`, `angle` (degrees from the first
in-plane axis; 0/90/180/270 give exact axes), `spacing`. Joist lines run at `t = lo + k·spacing` across the outline from its
lowest `t`, plus one at the far edge when the last falls short of it by a quarter spacing or more; a line that only touches a
vertex is dropped. Each joist line takes the band halfway to its neighbours, cut at outline corners; a band chord's area goes to the
joist where they overlap, scaled by chord / overlap (exact totals at a skew), and a chord no joist reaches is an error (lost load).
These are PySees' rules (`joistElements.ts`), ported.

Each piece of a joist line (a concave outline gives several) bears on the support lines it crosses inside the piece. Fewer than two
distinct crossings is an error. Supports at the same crossing share it equally.

## Bearing on a line: averaged, not a point

A joist bears on a support line over the length its band covers there, `width / |across|`, kept on the line (shifted inward at an
end, or the whole line when it is shorter). The joist's vertical displacement at the bearing is the average of the line's linear
interpolation over that window, and its reaction goes to the line's nodes by the same weights. So results do not depend on where a
joist falls between nodes (or between studs), the load on a wall is the line-averaged tributary load, and nodes at every stud are
not required for accuracy of the wall load.

## Two modes, one solver

Each joist piece is an Euler–Bernoulli beam in its vertical plane (`w`, `θ` per station), stations at its ends, supports, band
chord ends and standing nodes, uniform load `p × band width` per segment (exact for uniform loads). `Simple` floors hinge at
interior supports (separate rotations either side), `Continuous` ones don't; overhangs past the end supports are cantilevers.

Exterior DOFs `u` are the vertical slots of the element's nodes. Station displacements are `q = T u + S z`: support stations
follow `T` (averaged line weights), standing stations equal their node, the rest (`z`: every rotation, free `w`) are condensed:

```
K = Tᵀ(K_qq − K_qz K_zz⁻¹ K_zq)T        F = Tᵀ(f_q − K_qz K_zz⁻¹ f_z)  (per unit pressure)
```

- **Static** (`joists: static`): supports treated as rigid; the element adds no stiffness, only `p F` (the continuous-beam or
  simple-span reactions, i.e. the hand calculation). Standing nodes are an error.
- **Elements** (`joists: elements`): the element adds `K` and `p F`; supports settle, walls can stand on joists.

Both are linear: `K` and `F` are built once in `prepare`. The load is the element load `pressure` (force per area, downward
positive, summed over patterns × factors).

## Results

`Domain::element_joist_floor_response`: per joist piece its line `t`, `[s0, s1]`, station values (`s`, `w`, `M`, `V`), segments
(`s0`, `s1`, start `M` and `V`, `q`, max deflection), support reactions, max/min moment, max shear and max deflection. `local_force` is the force the element applies to each exterior node's
vertical slot (`K u − p F`, upward positive). Wire: bulk recorder `quantity: "joists"` on `elementKind: "joistFloor"`,
per piece `[maxM, minM, maxV, maxW]` then per segment `[M, V, q]` (the moment and shear along it follow; segment values superpose). Helpers for clients: `joist_lines` (wasm `joistLines`)
`JoistFloor::check` (wasm `checkJoistFloor`) and `JoistFloor::takedown` (wasm `joistFloorTakedown`: each support line's share on rigid supports) and `JoistFloor::framing_of` (wasm `joistFloorFraming`: the joists as framed, stations, bearings and segment loads, so an export writes them as beams without laying them out again), so a client places standing nodes, reports problems and shows a takedown before a run.

## Not in this phase

- In-plane (diaphragm) action: next phase, same element; until then hold the nodes in plan (rigid diaphragm or supports).
- Point and line loads on the floor, loads on part of it, openings in the outline.
- Shear deformation of I-joists, joist mass.

## Tests

- Rectangle, two supports, Static: each wall `w·L/2` per length, exact.
- Two unequal continuous spans: three-moment reactions (`R = 1.625, 4.125, 0.25` for 4 m + 2 m, w = 1); Simple gives 2, 3, 1.
- Cantilever: overhang moment, uplift unclamped.
- Skewed support (30°): reactions per joist equal the square case, total = load.
- Elements on rigid supports equals Static; Elements on a spring support matches a hand beam-on-spring solution.
- Wall standing on a cantilever (Elements): equals an explicit beam model built from `ElasticBeamColumn3`.
- Errors: unsupported piece, lost area, standing node off a joist line, standing node in Static, a crooked support line.
