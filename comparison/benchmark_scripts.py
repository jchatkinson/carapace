"""Writes each docs-site benchmark's model as a flat OpenSeesPy script, for the pictures on the benchmark page.

The scripts are recorded from the same builders run_benchmarks.py times OpenSees with (opensees_frame.py,
opensees_scaling.py, opensees_panel.py): every `ops.*` call up to the analysis setup is written out with its
arguments, so loops are unrolled and the script opens in PySees' importer (which reads, never runs, a script).
The pictures are screenshots of those scripts in PySees (`pysees/scripts/screenshot-model.mjs`). PySees has no 2D
`quad` element yet, so the panel's script draws the same mesh, supports and loads as flat `ShellMITC4`s in 3D
(`as_shells`); it is a picture of the mesh only, never solved.

Usage: python3 comparison/benchmark_scripts.py <out-dir>
"""

import ast
import sys
from pathlib import Path

import opensees_frame
import opensees_panel
import opensees_plate
import opensees_scaling

# One representative case per benchmark (its smallest); the image shows the shape and the loads, not the size.
CASES = {
    "frame-nonlinear": (opensees_scaling, {"stories": 20, "bays": 4, "steps": 1}),
    "frame-elastic": (opensees_frame, {"stories": 30, "bays": 4, "steps": 1}),
    "panel-quad4": (opensees_panel, {"n": 40}),
    "plate-shell": (opensees_plate, {"n": 20}),
}


class Done(Exception):
    pass


class Recorder:
    """Stands in for `openseespy.opensees`: records model commands and stops at the analysis setup."""

    def __init__(self):
        self.lines = ["import openseespy.opensees as ops", ""]

    def __getattr__(self, name):
        def call(*args):
            if name in ("constraints", "numberer", "system", "test", "algorithm", "integrator", "analysis"):
                raise Done
            self.lines.append(f"ops.{name}({', '.join(repr(a) for a in args)})")
        return call


def as_shells(lines):
    """The 2D Quad4 panel as the same mesh of flat ShellMITC4s (for PySees, which has no `quad`).

    PySees' 3D models are Z-up, so the panel's y becomes z: the mesh lies in the XZ plane, facing the elevation view.
    """
    out = []
    for line in lines:
        name, args = (line[4:line.index("(")], ast.literal_eval(line[line.index("("):])) if line.startswith("ops.") else (None, None)
        args = args if isinstance(args, tuple) else (args,)
        if name == "model":
            line = "ops.model('basic', '-ndm', 3, '-ndf', 6)"
        elif name == "node":
            line = f"ops.node({args[0]}, {args[1]!r}, 0.0, {args[2]!r})"
        elif name == "fix":
            line = f"ops.fix({args[0]}, 1, 1, 1, 1, 1, 1)"
        elif name == "nDMaterial":
            line = f"ops.section('ElasticMembranePlateSection', 1, {args[2]!r}, {args[3]!r}, 1.0, 0.0)"
        elif name == "element":
            line = f"ops.element('ShellMITC4', {args[1]}, {args[2]}, {args[3]}, {args[4]}, {args[5]}, 1)"
        elif name == "load":
            line = f"ops.load({args[0]}, {args[1]!r}, 0.0, {args[2]!r}, 0.0, 0.0, 0.0)"
        out.append(line)
    return out


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name, (module, kwargs) in CASES.items():
        recorder = Recorder()
        module.ops = recorder
        try:
            module.run(**kwargs)
        except Done:
            pass
        lines = as_shells(recorder.lines) if module is opensees_panel else recorder.lines
        (out / f"{name}.py").write_text("\n".join(lines) + "\n")
        print(f"wrote {out / name}.py ({len(recorder.lines)} lines)")


if __name__ == "__main__":
    main()
