"""OpenSeesPy references for `core/tests/shells/pinched_cylinder.rs`.

The pinched cylinder of OpenSees' `EXAMPLES/verification/PinchedCylinder.tcl` (R = 300, L = 600, t = 3, E = 3e6,
nu = 0.3, rigid diaphragms at the ends, two opposite unit point loads at mid-length), as an octant: theta from 0
(x = R) to pi/2 (z = R), y from the diaphragm (y = 0) to mid-length (y = L/2), load P/4 at (0, L/2, R). The mesh and
the quad split into triangles match the Rust test exactly. Prints the load-point deflection per element and mesh.

    comparison/.venv/bin/python comparison/pinched_cylinder.py
"""

import math

import openseespy.opensees as ops

R, HALF, T, E, NU = 300.0, 300.0, 3.0, 3.0e6, 0.3


def deflection(element: str, n: int) -> float:
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.section("ElasticMembranePlateSection", 1, E, NU, T, 0.0)

    def tag(i, j):
        return i * (n + 1) + j + 1

    for i in range(n + 1):
        a = 0.5 * math.pi * i / n
        x, z = R * math.cos(a), R * math.sin(a)
        for j in range(n + 1):
            ops.node(tag(i, j), x, HALF * j / n, z)
            fix = [0] * 6
            if i == 0:  # symmetry plane z = 0
                fix[2] = fix[3] = fix[4] = 1
            if i == n:  # symmetry plane x = 0
                fix[0] = fix[4] = fix[5] = 1
            if j == 0:  # rigid diaphragm
                fix[0] = fix[2] = 1
            if j == n:  # symmetry plane y = L/2
                fix[1] = fix[3] = fix[5] = 1
            ops.fix(tag(i, j), *fix)
    e = 1
    for i in range(n):
        for j in range(n):
            q = [tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1)]
            if element == "ShellMITC4":
                ops.element("ShellMITC4", e, *q, 1)
                e += 1
            else:
                for tri in ([q[0], q[1], q[2]], [q[0], q[2], q[3]]):
                    ops.element(element, e, *tri, 1)
                    e += 1
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(tag(n, n), 0.0, 0.0, -0.25, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-9, 5)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return ops.nodeDisp(tag(n, n), 3)


if __name__ == "__main__":
    exact = -164.24 / (E * T)
    for element in ("ShellMITC4", "ShellDKGT", "ASDShellT3"):
        for n in (4, 8, 16, 32):
            w = deflection(element, n)
            print(f"{element:12s} n={n:2d} w={w!r:24s} w/exact={w / exact:.4f}")
