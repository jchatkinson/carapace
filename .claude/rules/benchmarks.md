---
paths:
  - "comparison/**"
  - "docs-site/**"
  - "core/examples/**"
---

# Benchmarks and the docs site

- `comparison/` is the Python harness against real OpenSeesPy; it runs in `comparison/.venv`.
- `docs-site/gen_benchmarks.py` renders the committed `docs-site/benchmarks/*.json`. The numbers depend on the machine and need OpenSeesPy (and
  Node, for the Carapace-Wasm row), so CI does not produce them. Regenerate with
  `comparison/.venv/bin/python comparison/run_benchmarks.py [--only ID]` and commit the JSON. New benchmarks go in `BENCHMARKS` there.
- Each benchmark's picture (`docs-site/benchmarks/<id>.webp`) is a PySees screenshot of the script `comparison/benchmark_scripts.py` writes, taken
  with `../pysees/scripts/screenshot-model.mjs`.
