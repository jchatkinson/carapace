#!/usr/bin/env python3
"""Builds the docs-site benchmark page from the committed results in docs-site/benchmarks/*.json.

Usage: gen_benchmarks.py <out.html>
  python3 docs-site/gen_benchmarks.py target/doc/benchmarks/index.html

The results are produced locally by comparison/run_benchmarks.py (they depend on the machine and need
OpenSeesPy), so CI only renders them. Each benchmark's picture, docs-site/benchmarks/<id>.webp (a PySees
screenshot of comparison/benchmark_scripts.py's script), is copied next to the page. Standard library only.
"""

import html
import json
import math
import shutil
import sys
from pathlib import Path

from gen_tests import CSS as BASE_CSS

HERE = Path(__file__).resolve().parent
ORDER = ["frame-nonlinear", "frame-elastic", "panel-quad4", "plate-shell"]

CSS = BASE_CSS + """
.machine{background:var(--card);border:1px solid var(--border);border-radius:.6rem;padding:.6rem 1rem;margin:0 0 1rem;font-size:.92rem}
.machine dl{display:grid;grid-template-columns:max-content 1fr;gap:.15rem 1rem;margin:0}.machine dt{color:var(--muted)}.machine dd{margin:0}
.method{color:var(--muted);font-size:.92rem}.method li{margin:.2rem 0}
section.bench{margin:1.5rem 0 2.5rem}section.bench h2{margin-top:0}
.chartbox{background:var(--card);border:1px solid var(--border);border-radius:.6rem;padding:.6rem .8rem;margin:.75rem 0}
.chartbox{overflow-x:auto}.chartbox svg{display:block;width:100%;min-width:32rem;max-width:42rem;margin:0 auto;height:auto}.chartbox figcaption{color:var(--muted);font-size:.85rem;margin-top:.3rem}
svg text{fill:var(--fg);font:11px system-ui,sans-serif}svg .case{font-weight:600}svg .note,svg .tick{fill:var(--muted);font-size:10px}
svg .grid{stroke:var(--border);stroke-width:1;opacity:.6}svg .sep{stroke:var(--border);stroke-width:1}svg .zone{fill:var(--accent);fill-opacity:.06}svg .one{stroke:var(--fg);stroke-width:1.5;stroke-dasharray:4 3}
svg .wasm{fill:var(--card);stroke:var(--fg);stroke-width:1.5}svg .fast{fill:var(--ok)}
figure.model{margin:.75rem 0;background:#fff;border:1px solid var(--border);border-radius:.6rem;overflow:hidden}
figure.model img{display:block;max-width:100%;max-height:24rem;width:auto;margin:0 auto;height:auto}
figure.model figcaption{color:#555;font-size:.85rem;padding:.3rem .8rem .5rem}svg .slow{fill:var(--accent)}
table{border-collapse:collapse;width:100%;font-size:.9rem;margin:.5rem 0;overflow-x:auto;display:block}
th,td{padding:.35rem .6rem;border-bottom:1px solid var(--border);text-align:right;white-space:nowrap}
th:first-child,td:first-child{text-align:left}th{color:var(--muted);font-weight:600}
td.faster{color:var(--accent);font-weight:600}td.failed{color:var(--muted);font-style:italic}tr.ours td{font-weight:700;background:var(--card)}
tr.count td{color:var(--muted);border-top:2px solid var(--border)}th small{font-weight:400}
svg .dot{fill:var(--muted);fill-opacity:.7;stroke:var(--card);stroke-width:1}svg .dot.best{fill:var(--accent);fill-opacity:1;stroke:var(--fg);stroke-width:1.5}
td.best{outline:2px solid var(--accent);outline-offset:-2px;font-weight:700}
"""


def fmt_ms(ms):
    return f"{ms / 1000:.2f} s" if ms >= 1000 else f"{ms:.1f} ms"


def cell(record, carapace_ms, carapace_iterations):
    """Table cell (class, text) for one OpenSees configuration at one case."""
    status = record["status"]
    if status == "ok":
        text = fmt_ms(record["median_ms"])
        if record["iterations"] != carapace_iterations:  # rounding can change how many Newton iterations a run needs
            text += f" <small>{record['iterations']} it</small>"
        return ("faster" if record["median_ms"] < carapace_ms else "slower"), text
    if status == "timeout":
        return "failed", f"&gt; {fmt_ms(record['limit_ms'])}"
    if status == "differs":
        return "failed", f"differs ({record['max_relative_difference']:.0e})"
    return "failed", "error"


def wasm_cell(case):
    """Table cell for Carapace-Wasm: its time and how many times native Carapace's it took."""
    w, native = case["carapace_wasm"], case["carapace"]
    if w["status"] != "ok":
        return f"<td class=failed>differs ({w['max_relative_difference']:.0e})</td>"
    it = f" <small>{w['iterations']} it</small>" if w["iterations"] != native["iterations"] else ""
    return f"<td>{fmt_ms(w['median_ms'])} <small>{w['median_ms'] / native['median_ms']:.1f}&times; native</small>{it}</td>"


def fastest(case):
    """Index of the fastest OpenSees configuration in a case, or None if none finished."""
    done = [k for k, c in enumerate(case["opensees"]) if c["status"] == "ok"]
    return min(done, key=lambda k: case["opensees"][k]["median_ms"], default=None)


WIDE_TICKS = [2.0 ** k for k in range(-6, 7)]
NARROW_TICKS = [round(0.5 + 0.1 * k, 1) for k in range(0, 26)]  # 0.5, 0.6, ... 3.0


def axis_ticks(low, high, position, gap=46):
    """Tick values within [low, high]: powers of two over a wide range, steps of 0.1 over a narrow one.

    Starts from 1 and works outward, keeping each tick at least `gap` units (of `position`) from the last.
    """
    values = WIDE_TICKS if high / low > 6 else NARROW_TICKS
    kept = [1.0]
    for direction in ([v for v in values if v > 1], [v for v in values if v < 1][::-1]):
        last = 1.0
        for value in direction:
            if low <= value <= high and abs(position(value) - position(last)) >= gap:
                kept.append(value)
                last = value
    return sorted(kept)


def swarm(dots, radius):
    """Vertical offsets that keep dots (x, is_best) from overlapping; the fastest is placed first, at zero."""
    placed, offsets = [], {}
    order = sorted(range(len(dots)), key=lambda k: (not dots[k][1], dots[k][0]))
    for k in order:
        x = dots[k][0]
        candidates = [0] + [sign * step for step in range(4, 21, 4) for sign in (-1, 1)]
        gap = lambda dy: min((math.hypot(x - px, dy - py) for px, py in placed), default=99.0)
        choice = next((dy for dy in candidates if gap(dy) >= 2 * radius + 1), max(candidates, key=gap))
        placed.append((x, choice))
        offsets[k] = choice
    return offsets


def strip_plot(cases):
    """One row per case: a dot for every OpenSees configuration on a log axis of its time relative to Carapace's.

    The axis fits the data of the whole benchmark so rows stay comparable. Each row's label sits above its dots
    so it can never clip, and overlapping dots are spread vertically. The fastest configuration is highlighted.
    """
    ratios = [c["median_ms"] / case["carapace"]["median_ms"] for case in cases
              for c in case["opensees"] + [case["carapace_wasm"]] if c["status"] == "ok"]
    low, high = min(ratios + [1.0]) / 1.2, max(ratios + [1.0]) * 1.2
    left, width, row, pad, radius = 14, 560, 72, 30, 3.5
    height = pad + row * len(cases) + 40
    span = math.log2(high / low)
    x = lambda ratio: left + width * math.log2(ratio / low) / span
    bottom = pad + row * len(cases)
    out = [f"<svg viewBox='0 0 {left + width + 14} {height}' role=img "
           "aria-label='OpenSees time relative to Carapace for every solver configuration, per case'>",
           f"<rect class=zone x={left} y={pad - 10} width={x(1) - left:.1f} height={bottom - pad + 10} />"]
    for tick in axis_ticks(low, high, x):
        out.append(f"<line class=grid x1={x(tick):.1f} x2={x(tick):.1f} y1={pad - 10} y2={bottom} />"
                   f"<text class=tick x={x(tick):.1f} y={bottom + 14} text-anchor=middle>{tick:g}&times;</text>")
    for k, case in enumerate(cases):
        top = pad + row * k
        centre = top + 46
        carapace, best = case["carapace"]["median_ms"], fastest(case)
        if k:
            out.append(f"<line class=sep x1={left} x2={left + width} y1={top} y2={top} />")
        stopped = sum(1 for c in case["opensees"] if c["status"] != "ok")
        note = []
        if best is not None:
            b = case["opensees"][best]
            note.append(f"fastest OpenSees: {html.escape(b['solver'])}, {html.escape(b['numberer'])} ({b['median_ms'] / carapace:.2f}&times;)")
        if stopped:
            note.append(f"{stopped} stopped")
        out.append(f"<text class=case x={left} y={top + 16}>{html.escape(case['label'])}</text>"
                   f"<text class=note x={left + width} y={top + 16} text-anchor=end>{' &middot; '.join(note)}</text>")
        ok = [(index, c) for index, c in enumerate(case["opensees"]) if c["status"] == "ok"]
        points = [(x(c["median_ms"] / carapace), index == best) for index, c in ok]
        wasm = case["carapace_wasm"]
        if wasm["status"] == "ok":
            points.append((x(wasm["median_ms"] / carapace), False))
        offsets = swarm(points, radius)
        for n, (index, c) in enumerate(ok):
            ratio = c["median_ms"] / carapace
            title = html.escape(f"{c['solver']}, {c['numberer']}: {fmt_ms(c['median_ms'])} ({ratio:.2f}x Carapace)"
                                + (" - fastest OpenSees" if index == best else ""))
            out.append(f"<circle class='dot{' best' if index == best else ''}' cx={x(ratio):.1f} cy={centre + offsets[n]} "
                       f"r={5 if index == best else radius}><title>{title}</title></circle>")
        if wasm["status"] == "ok":
            (wx, _), wy, r = points[-1], centre + offsets[len(points) - 1], 5.5
            title = html.escape(f"Carapace-Wasm: {fmt_ms(wasm['median_ms'])} ({wasm['median_ms'] / carapace:.2f}x native Carapace)")
            out.append(f"<path class=wasm d='M{wx:.1f} {wy - r:.1f} l{r} {r} l{-r} {r} l{-r} {-r} z'><title>{title}</title></path>")
    out.append(f"<line class=one x1={x(1):.1f} x2={x(1):.1f} y1={pad - 10} y2={bottom} />"
               f"<text class=tick x={x(1):.1f} y=14 text-anchor=middle>Carapace</text>"
               f"<text class=tick x={left} y={height - 6}>&larr; OpenSees faster</text>"
               f"<text class=tick x={left + width} y={height - 6} text-anchor=end>Carapace faster &rarr;</text></svg>")
    return "".join(out)


def bench_section(b):
    cases = b["cases"]
    head = "".join(f"<th>{html.escape(c['label'])}<br><small>{c['free_dofs']:,} DOFs</small></th>" for c in cases)
    rows = ["<tr class=ours><td>Carapace</td>" + "".join(
        f"<td>{fmt_ms(c['carapace']['median_ms'])} <small>{c['carapace']['iterations']} it</small></td>" for c in cases) + "</tr>",
            "<tr class=ours><td>Carapace-Wasm</td>" + "".join(wasm_cell(c) for c in cases) + "</tr>"]
    best = [fastest(c) for c in cases]
    for k, first in enumerate(cases[0]["opensees"]):
        label = f"OpenSees {html.escape(first['solver'])}, {html.escape(first['numberer'])}"
        cells = []
        for c in cases:
            klass, text = cell(c["opensees"][k], c["carapace"]["median_ms"], c["carapace"]["iterations"])
            if k == best[cases.index(c)]:
                klass += " best"
            cells.append(f"<td class='{klass}'{' title=\"Fastest OpenSees configuration for this case\"' if 'best' in klass else ''}>{text}</td>")
        rows.append(f"<tr><td>{label}</td>{''.join(cells)}</tr>")
    counts = []
    for c in cases:
        faster = sum(1 for r in c["opensees"] if r["status"] == "ok" and r["median_ms"] < c["carapace"]["median_ms"])
        counts.append(f"<td>{faster} of {len(c['opensees'])}</td>")
    rows.append(f"<tr class=count><td>OpenSees configurations faster than Carapace</td>{''.join(counts)}</tr>")
    wasm_counts = []
    for c in cases:
        w = c["carapace_wasm"]
        faster = sum(1 for r in c["opensees"] if r["status"] == "ok" and w["status"] == "ok" and r["median_ms"] < w["median_ms"])
        wasm_counts.append(f"<td>{faster} of {len(c['opensees'])}</td>")
    rows.append(f"<tr class=count><td>OpenSees configurations faster than Carapace-Wasm</td>{''.join(wasm_counts)}</tr>")
    return (f"<section class=bench><h2>{html.escape(b['title'])}</h2><p>{html.escape(b['description'])}</p>"
            f"<p class=method>{html.escape(b.get('note', ''))}</p>" + picture(b) +
            f"<figure class=chartbox>{strip_plot(cases)}<figcaption>Each dot is one OpenSees solver and numberer combination, placed by its time divided by "
            "native Carapace&rsquo;s (log scale). Left of the dashed line means faster than Carapace. The larger, outlined dot is the "
            "fastest OpenSees run and the hollow diamond is Carapace-Wasm. Hover a dot to see which combination it is. "
            "Runs that were stopped or gave a different answer have no dot.</figcaption></figure>"
            f"<table><thead><tr><th>Median solve time</th>{head}</tr></thead><tbody>"
            + "".join(rows) + "</tbody></table></section>")


PICTURES = {
    "frame-nonlinear": "The Small frame (20 x 4) in PySees: Steel02 fibre beam-columns, fixed base, lateral loads on the left column line.",
    "frame-elastic": "The Small frame (30 x 4) in PySees: elastic beam-columns, fixed base, lateral loads on the left column line.",
    "plate-shell": "The 20 x 20 mesh in PySees: ShellMITC4 elements, simply supported edges, a nodal load on every node.",
    "panel-quad4": "The 40 x 40 mesh in PySees, clamped on the left edge with a downward load on each right-edge node. PySees has no "
                   "2D Quad4 element yet, so the picture draws the same mesh as flat shells; the benchmark solves Quad4s.",
}


def picture(b):
    """The benchmark's model as drawn in PySees, if its screenshot exists (copied next to the page by main)."""
    if not (HERE / "benchmarks" / f"{b['id']}.webp").exists():
        return ""
    return (f"<figure class=model><img src='{b['id']}.webp' loading=lazy alt='{html.escape(PICTURES.get(b['id'], b['title']))}'>"
            f"<figcaption>{html.escape(PICTURES.get(b['id'], ''))}</figcaption></figure>")


def machine_block(benchmarks):
    """One block per machine and toolchain; benchmarks run at different commits share it and list their commits."""
    run_keys = ("commit", "dirty", "date")
    groups = {}
    for b in benchmarks:
        m = b["machine"]
        env = json.dumps({k: v for k, v in m.items() if k not in run_keys}, sort_keys=True)
        runs = groups.setdefault(env, (m, {}))[1]
        runs.setdefault(tuple(m.get(k) for k in run_keys), []).append(b["title"])
    out = []
    for m, runs in groups.values():
        lines = []
        for (commit, dirty, date), titles in runs.items():
            which = f" ({html.escape(', '.join(titles))})" if len(runs) > 1 else ""
            lines.append(f"commit <code>{html.escape(commit)}</code>{' (with uncommitted changes)' if dirty else ''}, "
                         f"run {html.escape(date)}{which}")
        out.append("<div class=machine><dl>"
                   f"<dt>CPU</dt><dd>{html.escape(m['cpu'])}, {m['threads']} threads</dd>"
                   f"<dt>OS</dt><dd>{html.escape(m['os'])}</dd>"
                   f"<dt>Rust</dt><dd>{html.escape(m['rustc'])}</dd>"
                   f"<dt>Wasm runtime</dt><dd>Node {html.escape(m['node'])}</dd>"
                   f"<dt>OpenSees</dt><dd>OpenSeesPy {html.escape(m['openseespy'])}</dd>"
                   f"<dt>Carapace</dt><dd>{'<br>'.join(lines)}</dd>"
                   "</dl></div>")
    return "".join(out)


def render(benchmarks):
    b0 = benchmarks[0]
    return ("<!doctype html><html lang=en><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'>"
            f"<title>Carapace benchmarks</title><link rel=icon href=../favicon.png><style>{CSS}</style><main>"
            "<p><a href=../>&larr; Carapace</a></p><h1>Benchmarks</h1>"
            "<p class=sub>How fast is Carapace compared to OpenSees?</p>"
            "<p>Each benchmark builds the same model in Carapace and OpenSees, solves it in both, and times the solve. "
            "Carapace is timed twice: once as a native program, and once as the WebAssembly build PySees runs in the browser "
            "(<b>Carapace-Wasm</b>). OpenSees has a choice of solvers and node numberers, so every combination is run and "
            "shown.</p>"
            "<p>A time only counts if the answer is right. An OpenSees run that lands more than 1e-6 away from Carapace is "
            "marked &ldquo;differs&rdquo; instead of timed. Carapace-Wasm is checked against native Carapace the same "
            "way.</p>"
            + machine_block(benchmarks) +
            "<h2>How it&rsquo;s measured</h2><ul class=method>"
            "<li>Only the solve is timed, from the first load step to the last. Starting up and building the model aren&rsquo;t "
            "included.</li>"
            f"<li>Every time is a median. Carapace (native and wasm) gets {b0['runs']} runs after {b0['warmups']} warm-up, and "
            f"each OpenSees combination gets {b0['opensees_runs']} runs after {b0['opensees_warmups']} warm-up.</li>"
            f"<li>An OpenSees run that takes more than {b0['timeout_factor']}&times; as long as Carapace (or {b0['min_timeout_s']:g} s, "
            "whichever is longer) is stopped and shown as &ldquo;&gt;&rdquo; the limit.</li>"
            "</ul><h2>Reading the tables</h2><ul class=method>"
            "<li>Orange cells are OpenSees runs that beat native Carapace. The outlined cell is the fastest OpenSees run for "
            "that case. The dot plots show the same thing at a glance.</li>"
            "<li><i>&times; native</i> is how many times longer Carapace-Wasm took than native Carapace.</li>"
            "<li><i>it</i> is the total number of Newton iterations, shown for Carapace and for any other run that "
            "needed a different number.</li>"
            "<li>Everything can be rerun with <code>comparison/run_benchmarks.py</code>. Read the "
            "<a href=#limitations>limitations</a> before drawing conclusions.</li></ul>"
            + "".join(bench_section(b) for b in benchmarks) +
            "<section id=limitations><h2>Limitations</h2><ul class=method>"
            "<li>The runs are from one machine, not CI, and times elsewhere will be different. Compare the ratios between engines, "
            "not the absolute numbers.</li>"
            "<li>There are only four models, all static: nonlinear fibre frames, elastic frames and an elastic Quad4 panel "
            "(2D), and an elastic shell plate (3D). Dynamics, 3D frames and other materials aren&rsquo;t benchmarked here.</li>"
            "<li>Carapace runs on one thread. OpenSees runs through OpenSeesPy, so its times include a little Python "
            "overhead on every step.</li>"
            "<li>Carapace-Wasm runs under Node, not in a browser, with one <code>advance(1)</code> call per step. A "
            "browser&rsquo;s WebAssembly engine could be a bit faster or slower. Decoding the input isn&rsquo;t timed.</li>"
            "<li>OpenSees&rsquo; band and profile solvers (BandGeneral, BandSPD, ProfileSPD) were run with the Plain and RCM "
            "numberers only. AMD is meant for sparse solvers and gives these an almost dense band. The sparse solvers "
            "(SuperLU, UmfPack, SparseSPD, SparseSYM) got all three numberers.</li>"
            "<li>Round-off in the linear solver can change how many Newton iterations a run needs, especially on the "
            "elastic frames where the convergence test sits close to round-off. An extra iteration costs time without "
            "the solver being any slower.</li>"
            "<li>The pictures are PySees screenshots of the smallest case in each benchmark. PySees doesn&rsquo;t have a 2D "
            "Quad4 element yet, so the panel is drawn with shells. The benchmark itself solves Quad4s.</li>"
            "</ul></section>"
            "<footer>Generated from <code>docs-site/benchmarks/*.json</code> (<code>docs-site/gen_benchmarks.py</code>). "
            "<a href=https://github.com/jchatkinson/carapace>Source on GitHub</a></footer></main></html>")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    found = {json.loads(p.read_text())["id"]: json.loads(p.read_text()) for p in (HERE / "benchmarks").glob("*.json")}
    if not found:
        sys.exit("no benchmark results in docs-site/benchmarks/")
    stale = [i for i, b in found.items() if not all(k in c for c in b["cases"] for k in ("opensees", "carapace", "carapace_wasm"))]
    if stale:
        sys.exit(f"results for {', '.join(stale)} use an old format: rerun comparison/run_benchmarks.py")
    benchmarks = [found[i] for i in ORDER if i in found] + [b for i, b in sorted(found.items()) if i not in ORDER]
    dest = Path(sys.argv[1])
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(render(benchmarks))
    for b in benchmarks:
        image = HERE / "benchmarks" / f"{b['id']}.webp"
        if image.exists():
            shutil.copyfile(image, dest.parent / image.name)
    print(f"wrote {dest}: {len(benchmarks)} benchmarks")


if __name__ == "__main__":
    main()
