"""wall60: the 60-storey RC cantilever wall of Strut issue #53 as a `CarapaceInputV1` document.

The same model as `wall60_recorders.py` (Strut / OpenSeesPy): 121 nodes, 120 dispBeamColumn2d elements with
2 Legendre points, a 12 m x 1 m fiber wall section (Concrete02 confined ends / unconfined web, Steel02 bars),
storey masses, gravity in 10 load-control steps held constant, then Newmark (0.5, 0.25) with KrylovNewton and
3% Rayleigh damping on the committed stiffness anchored at modes 1 and 2. Units kN, m, s, t.

    python comparison/wall60.py --steps 300 --recorders none > /tmp/wall60.json
    cargo run --release -p carapace-input --example benchmark_recorders -- --input /tmp/wall60.json --budget 1
    node comparison/wasm_recorders.mjs /tmp/wall60.json 1

--recorders: none | disp (every node, 3 DOFs, scalar) | bulkdisp (the same as one bulk recorder) |
             force (every element, 6 local end forces) | section (fibers 0 and last at point 0 of every element)
"""

import argparse
import json
import math
import sys

STOREYS, STOREY_H, ELEMS_PER_STOREY, DT, RECORD_STEPS = 60, 3.0, 2, 0.01, 2999


def ground_motion(n=RECORD_STEPS + 1, dt=DT, pga_g=0.4):
    freqs = [0.18, 0.35, 0.6, 0.9, 1.4, 2.1, 3.0, 4.4, 6.5]
    phases = [0.3, 1.9, 4.0, 2.2, 5.1, 0.8, 3.6, 1.2, 4.7]
    amps = [0.6, 1.0, 0.9, 0.8, 0.7, 0.6, 0.45, 0.3, 0.2]
    raw = []
    for k in range(n):
        t = k * dt
        env = (t / 4.0) ** 2 if t < 4.0 else (1.0 if t < 14.0 else math.exp(-0.25 * (t - 14.0)))
        raw.append(env * sum(a * math.sin(2 * math.pi * f * t + p) for f, a, p in zip(freqs, amps, phases)))
    peak = max(abs(v) for v in raw)
    return [pga_g * v / peak for v in raw]


def section():
    """Fibers as OpenSees' patch rect / layer straight lay them out in 2D (y only), centroid at 0."""
    y, area, mat = [], [], []
    length, thick, boundary = 12.0, 1.0, 1.5
    half = length / 2

    def patch(m, n, y0, y1):
        dy = (y1 - y0) / n
        for k in range(n):
            y.append(y0 + (k + 0.5) * dy); area.append(dy * thick); mat.append(m)

    def layer(m, n, a, y0, y1):
        for k in range(n):
            y.append(y0 + (y1 - y0) * (k / (n - 1) if n > 1 else 0.0)); area.append(a); mat.append(m)

    # Arena: 0 unconfined Concrete02, 1 confined Concrete02, 2 Steel02.
    patch(1, 6, -half, -half + boundary)
    patch(0, 36, -half + boundary, half - boundary)
    patch(1, 6, half - boundary, half)
    for yb in (-half + 0.1, -half + 0.6, -half + 1.1, half - 1.1, half - 0.6, half - 0.1):
        layer(2, 8, 0.0008, yb, yb)
    layer(2, 20, 0.0002, -half + boundary, half - boundary)
    return y, area, mat


def build(steps, recorders):
    n_nodes = STOREYS * ELEMS_PER_STOREY + 1
    dz = STOREY_H / ELEMS_PER_STOREY
    coords, fixed = [], []
    for i in range(n_nodes):
        coords += [0.0, i * dz]
        fixed.append(0b111 if i == 0 else 0)
    mass_nodes = [s * ELEMS_PER_STOREY for s in range(1, STOREYS + 1)]
    fc, ec0 = -40e3, -0.002
    materials = [
        {"kind": "concrete02", "fc": fc, "epsc0": ec0, "fcu": 0.2 * fc, "epscu": -0.006, "rat": 0.1,
         "ft": 3.0e3, "ets": 1.5e6},
        {"kind": "concrete02", "fc": 1.3 * fc, "epsc0": 2 * ec0, "fcu": 0.3 * fc, "epscu": -0.02, "rat": 0.1,
         "ft": 3.5e3, "ets": 1.75e6},
        {"kind": "steel02", "fy": 500e3, "e0": 200e6, "b": 0.01, "r0": 18.0, "cr1": 0.925, "cr2": 0.15,
         "a1": 0.0, "a2": 1.0, "a3": 0.0, "a4": 1.0},
    ]
    y, area, mat = section()
    n_el = n_nodes - 1
    accel = ground_motion()
    rec = []
    if recorders == "disp":
        rec = [{"response": "nodeDisp", "node": n, "dof": d} for n in range(n_nodes) for d in range(3)]
    elif recorders == "bulkdisp":
        rec = [{"response": "bulk", "table": "nodes", "quantity": "displacement"}]
    elif recorders == "force":
        rec = [{"response": "elementForce", "elementKind": "dispBeamColumn2d", "elementIndex": e, "component": c}
               for e in range(n_el) for c in range(6)]
    elif recorders == "section":
        rec = [{"response": "fiber", "elementKind": "dispBeamColumn2d", "elementIndex": e, "point": 0,
                "fiber": f, "quantity": "strain"} for e in range(n_el) for f in (0, len(y) - 1)]
    elif recorders != "none":
        raise SystemExit(f"unknown --recorders {recorders}")
    return {
        "header": {"schemaVersion": 1, "ndm": 2, "engineVersion": "0"},
        "nodes": {"coords": coords, "fixed": fixed, "massNodeIndex": mass_nodes,
                  "mass": [v for _ in mass_nodes for v in (200.0, 200.0, 0.0)]},
        "materials": materials,
        "fibers": {"sectionOffsets": [0, len(y)], "y": y, "area": area, "material": mat},
        "dispBeamColumns2d": {
            "nodeI": list(range(n_el)), "nodeJ": list(range(1, n_nodes)), "fiberSection": [0] * n_el,
            "integration": [{"kind": "legendre", "points": 2}] * n_el, "corotational": [False] * n_el,
            "density": [0.0] * n_el},
        "loadPatterns": {"series": [{"kind": "linear", "slope": 1.0}], "scaleFactor": [1.0]},
        "nodalLoads": {"pattern": [0] * STOREYS, "node": mass_nodes, "dof": [1] * STOREYS,
                       "value": [-200.0 * 9.81] * STOREYS, "stage": [0] * STOREYS},
        "sequence": {
            "recorders": rec,
            "stages": [
                {"kind": "static", "id": "gravity", "steps": 10,
                 "integrator": {"kind": "loadControl", "increment": 0.1},
                 "algorithm": {"kind": "newton", "tangent": "current"},
                 "convergence": {"kind": "normDispIncr", "tol": 1e-8, "maxIter": 20},
                 "holdPatternsAfter": [0]},
                {"kind": "transient", "id": "eq", "steps": steps, "dt": DT,
                 "damping": {"alphaM": 0.0, "betaK": 0.0,
                             "modalAnchors": {"mode1": 1, "mode2": 2, "ratio": 0.03, "stiffness": "committed"}},
                 "groundMotions": [{"direction": 0, "scaleFactor": 9.81, "series": {
                     "kind": "boundedPath", "times": [k * DT for k in range(len(accel))], "factors": accel,
                     "useLast": False}}],
                 "algorithm": {"kind": "krylovNewton", "tangent": "reuseAtStepStart", "maxDimension": 3},
                 "convergence": {"kind": "normDispIncr", "tol": 1e-6, "maxIter": 50}},
            ],
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--steps", type=int, default=300)
    p.add_argument("--recorders", default="none")
    a = p.parse_args()
    json.dump(build(a.steps, a.recorders), sys.stdout)
