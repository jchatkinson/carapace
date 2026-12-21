#!/usr/bin/env bash
# Benchmark gate for convergence diagnostics (docs/plans/convergence-diagnostics.md): runs each model with a baseline
# `carapace` (today's main) and with this branch's at `--diagnostics normal` and `high`, REPS times each, and prints the
# median engine seconds and the overhead against the baseline. Fails when normal's median is more than 1% (or GATE_PCT)
# over the baseline's, or when any run's stored results (frames.dat, every recorded value) differ from the baseline's.
#
#   bench/convergence-diagnostics.sh <baseline carapace> <branch carapace> model.json [model.json ...]
#
# Use models that exercise recovery (the motivating tower's first EQ1 steps; any comparable private model) and a large
# linear one (PySees: PERF=1 DUMP=tower.json npx vitest run src/app/lib/perf). Models stay out of the repo.
set -euo pipefail
base=$1; branch=$2; shift 2
reps=${REPS:-3}; gate=${GATE_PCT:-1}; threads=${THREADS:-0}
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
median() { sort -n | awk '{a[NR]=$1} END {print (NR%2 ? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2)}'; }
run() { # bin label model rep [args...]
  local bin=$1 label=$2 model=$3 rep=$4; shift 4
  local dir="$work/$label-$rep"
  "$bin" run "$model" --threads "$threads" --store "$dir" "$@" > "$dir.json"
  python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["elapsed"])' "$dir.json" >> "$work/$label.times"
  sha256sum "$dir/frames.dat" | cut -d' ' -f1 > "$dir.sha"
}
status=0
for model in "$@"; do
  name=$(basename "$model" .json)
  rm -f "$work"/*.times
  for rep in $(seq "$reps"); do
    run "$base" base "$model" "$rep"
    run "$branch" normal "$model" "$rep" --diagnostics normal
    run "$branch" high "$model" "$rep" --diagnostics high
  done
  b=$(median < "$work/base.times"); n=$(median < "$work/normal.times"); h=$(median < "$work/high.times")
  pct() { python3 -c "print(f'{(float($1)/float($2)-1)*100:+.1f}%')"; }
  echo "$name: baseline ${b}s, normal ${n}s ($(pct "$n" "$b")), high ${h}s ($(pct "$h" "$b"))"
  if python3 -c "import sys; sys.exit(0 if float('$n') <= float('$b')*(1+$gate/100) else 1)"; then :; else
    echo "  normal is over the ${gate}% gate"; status=1; fi
  ref=$(cat "$work/base-1.sha")
  for f in "$work"/*.sha; do
    if [ "$(cat "$f")" != "$ref" ]; then echo "  results differ: $(basename "$f" .sha)"; status=1; fi
  done
done
exit $status
