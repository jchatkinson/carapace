// Run with Node 22.18+ after scripts/build-wasm.sh (tests the shipped build).
// Drives `meshAreas` and `subdivideShells` (carapace-areamesh) through the generated JS glue on the parity fixtures
// exported from PySees' autoMesh.ts and meshShells.ts: plain objects in and out, the same results as the native
// tests, a `free` plane, and invalid input throwing `{ kind: "invalidAreaMesh" | "invalidShellMesh", reason }` with
// the module still usable afterwards.
import { readdirSync, readFileSync } from "node:fs";
import { loadCarapace } from "../../comparison/load_wasm.mjs";

const { meshAreas, subdivideShells } = await loadCarapace();

function assert(condition: boolean, message: string): asserts condition {
  if (!condition) throw new Error(message);
}

const dir = new URL("../../areamesh/tests/fixtures/", import.meta.url);
const files = readdirSync(dir).filter((f) => f.endsWith(".json")).sort();
assert(files.length >= 30, "fixtures missing");
let shells = 0;
const t0 = performance.now();
for (const f of files) {
  const { input, expected } = JSON.parse(readFileSync(new URL(f, dir), "utf8"));
  const out = meshAreas(input);
  assert(out.nodes.length === expected.nodes.length, `${f}: ${out.nodes.length} nodes, expected ${expected.nodes.length}`);
  out.nodes.forEach((x: number[], k: number) =>
    x.forEach((v, c) => assert(Math.abs(v - expected.nodes[k][c]) <= 1e-12 * Math.max(1, Math.abs(expected.nodes[k][c])), `${f}: node ${k}`)),
  );
  for (const key of ["frames", "shells", "splits"]) assert(JSON.stringify(out[key]) === JSON.stringify(expected[key]), `${f}: ${key} differ`);
  assert(out.problems.length === expected.problems.length, `${f}: problems differ`);
  expected.problems.forEach((p: Record<string, unknown>, k: number) =>
    Object.entries(p).forEach(([key, v]) => assert(out.problems[k][key] === v, `${f}: problem ${k} ${key}`)),
  );
  shells += out.shells.length;
}
console.log(`meshAreas: ${files.length} fixtures, ${shells} shells in ${(performance.now() - t0).toFixed(1)} ms`);

let threw = false;
try {
  meshAreas({ points: [[0, 0, 0]], areas: [{ outline: [0, 1, 2], size: 1 }], tolerance: 1e-5 });
} catch (e) {
  threw = true;
  assert((e as { kind?: string }).kind === "invalidAreaMesh", `tagged error, got ${JSON.stringify(e)}`);
}
assert(threw, "a bad index throws");
const ok = meshAreas({ points: [[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0]], areas: [{ outline: [0, 1, 2, 3], size: 1 }], tolerance: 1e-5 });
assert(ok.shells.length === 2 && ok.nodes.length === 2, "usable after an error");
const free = meshAreas({ points: [[0, 0, 0], [4, 0, 0], [3, 3, 0], [0, 2, 0]], areas: [{ outline: [0, 1, 2, 3], size: 0.5, method: "auto" }], tolerance: 1e-5 });
assert(free.planes[0].method === "free" && free.shells.length > 40 && free.shells.every((s: { corners: number[] }) => s.corners.length === 3), "a free plane");

const shellDir = new URL("../../areamesh/tests/shell_fixtures/", import.meta.url);
const shellFiles = readdirSync(shellDir).filter((f) => f.endsWith(".json")).sort();
assert(shellFiles.length >= 16, "shell fixtures missing");
for (const f of shellFiles) {
  const { input, expected } = JSON.parse(readFileSync(new URL(f, shellDir), "utf8"));
  const out = subdivideShells(input);
  assert(out.nodes.length === expected.nodes.length, `${f}: ${out.nodes.length} nodes, expected ${expected.nodes.length}`);
  out.nodes.forEach((x: number[], k: number) =>
    x.forEach((v, c) => assert(Math.abs(v - expected.nodes[k][c]) <= 1e-12 * Math.max(1, Math.abs(expected.nodes[k][c])), `${f}: node ${k}`)),
  );
  for (const key of ["elements", "splits", "hanging"]) assert(JSON.stringify(out[key]) === JSON.stringify(expected[key]), `${f}: ${key} differ`);
}
console.log(`subdivideShells: ${shellFiles.length} fixtures`);
threw = false;
try {
  subdivideShells({ points: [[0, 0, 0]], shells: [[0, 1, 2]], mode: "divide", n: 2, tolerance: 1e-5, mergeTolerance: 1e-6 });
} catch (e) {
  threw = true;
  assert((e as { kind?: string }).kind === "invalidShellMesh", `tagged error, got ${JSON.stringify(e)}`);
}
assert(threw, "a bad shell throws");
console.log("areamesh smoke: ok");
