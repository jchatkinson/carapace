"""OpenSees counterpart of core/examples/benchmark_plate.rs (same mesh, section, supports, loads and solver settings).

A 10 m square, 200 mm slab of ShellMITC4 elements, simply supported on all edges, under 10 kPa as nodal loads.
The timed region is the single analyze(1) call: assembly, factorisation and solve.
"""

import math
from time import perf_counter

import openseespy.opensees as ops

SIDE, THICKNESS, PRESSURE = 10000.0, 200.0, 0.01


def run(n, system="UmfPack", numberer="RCM"):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    at = lambda i, j: j * (n + 1) + i + 1
    spacing = SIDE / n
    for j in range(n + 1):
        for i in range(n + 1):
            ops.node(at(i, j), i * spacing, j * spacing, 0.0)
            edge = i in (0, n) or j in (0, n)
            if edge:
                ops.fix(at(i, j), int(i == 0 and j == 0), int(j == 0 and i in (0, n)), 1, 0, 0, 0)
    ops.section("ElasticMembranePlateSection", 1, 30000.0, 0.2, THICKNESS, 0.0)
    tag = 0
    for j in range(n):
        for i in range(n):
            tag += 1
            ops.element("ShellMITC4", tag, at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for j in range(n + 1):
        for i in range(n + 1):
            share = [1.0, 0.5, 0.25][(i in (0, n)) + (j in (0, n))]
            ops.load(at(i, j), 0.0, 0.0, -PRESSURE * spacing * spacing * share, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer(numberer)
    ops.system(*system.split())
    ops.test("NormDispIncr", 1e-9, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    start = perf_counter()
    if ops.analyze(1) != 0:
        raise RuntimeError("OpenSees plate analysis failed")
    solve_ms = (perf_counter() - start) * 1000.0
    norm = math.sqrt(sum(ops.nodeDisp(at(i, j), d) ** 2 for j in range(n + 1) for i in range(n + 1) for d in range(1, 7)))
    return {"engine": "opensees", "solve_ms": solve_ms, "iterations": ops.testIter(),
            "centre_uz": ops.nodeDisp(at(n // 2, n // 2), 3), "disp_norm": norm}
