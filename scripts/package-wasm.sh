#!/usr/bin/env bash
# Packs a scripts/build-wasm.sh output as a release asset: carapace-wasm-<tag>.tar.gz (the JS glue, typings, wasm and a
# build-info.json naming the tag, commit, checksum and tools) plus its .sha256. Used by .github/workflows/release.yml;
# PySees unpacks it with its scripts/fetch-carapace.sh.
# Usage: scripts/package-wasm.sh <pkg-dir> <tag> <out-dir>
set -euo pipefail

pkg="$1"; tag="$2"; out="$3"
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
files=(carapace_wasm.js carapace_wasm.d.ts carapace_wasm_bg.wasm carapace_wasm_bg.wasm.d.ts)
for f in "${files[@]}"; do [ -f "$pkg/$f" ] || { echo "error: $pkg/$f is missing (run scripts/build-wasm.sh first)" >&2; exit 1; }; done

commit="$(git -C "$root" rev-parse HEAD)"
dirty="$(git -C "$root" status --porcelain --untracked-files=no | grep -q . && echo true || echo false)"
sha="$(sha256sum "$pkg/carapace_wasm_bg.wasm" | cut -d' ' -f1)"
rustc_v="$(cd "$root" && rustc --version)"
bindgen_v="$(wasm-bindgen --version)"
printf '{ "release": "%s", "commit": "%s", "dirty": %s, "wasmSha256": "%s", "rustc": "%s", "wasmBindgen": "%s" }\n' \
  "$tag" "$commit" "$dirty" "$sha" "$rustc_v" "$bindgen_v" > "$pkg/build-info.json"

mkdir -p "$out"
name="carapace-wasm-$tag.tar.gz"
# Fixed order, owner and mtime so the same files always give the same archive.
tar --sort=name --owner=0 --group=0 --numeric-owner --mtime='@0' -C "$pkg" -czf "$out/$name" "${files[@]}" build-info.json
(cd "$out" && sha256sum "$name" > "$name.sha256")
echo "$out/$name"
