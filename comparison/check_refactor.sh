#!/usr/bin/env bash
# Before/after check for a refactor: compares the current tree against the recorded results in comparison/baseline/:
#   1. baseline_dump JSON (dump.json), within --rtol/--atol
#   2. cyclic material CSVs (csv/*_carapace.csv), byte-identical
# Run from anywhere: comparison/check_refactor.sh [--rtol 1e-9] [--atol 1e-12]
# After a deliberate change of results, comparison/check_refactor.sh --record writes the baseline anew; commit it with that change.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
BASE=comparison/baseline
BIN="$ROOT/target/release/examples"
cargo build -q --release -p carapace-core --example baseline_dump --example cyclic_material

if [ "${1:-}" = --record ]; then
  "$BIN/baseline_dump" > "$BASE/dump.json"
  for csv in "$BASE"/csv/*_carapace.csv; do "$BIN/cyclic_material" "$(basename "$csv" _carapace.csv)" "$csv" >/dev/null; done
  git status --short -- "$BASE"
  exit
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
status=0

echo "== baseline_dump =="
"$BIN/baseline_dump" > "$TMP/dump.json"
python3 comparison/compare_dumps.py "$BASE/dump.json" "$TMP/dump.json" "$@" || status=1

echo "== cyclic material CSVs =="
for expected in "$BASE"/csv/*_carapace.csv; do
  name="$(basename "$expected" _carapace.csv)"
  "$BIN/cyclic_material" "$name" "$TMP/$name.csv" >/dev/null
  if cmp -s "$expected" "$TMP/$name.csv"; then echo "  identical: $name"; else echo "  DIFFERS:   $name"; status=1; fi
done
exit $status
