// Run with Node 22.18+ after scripts/build-wasm.sh (tests the shipped build).
// Drives `meshAreas` (carapace-areamesh) through the generated JS glue on the parity fixtures exported from PySees'
// autoMesh.ts: plain objects in and out, the same nodes, shells, chains and problems as the native test, and an
// invalid input throwing `{ kind: "invalidAreaMesh", reason }` with the module still usable afterwards.
import { readdirSync, readFileSync } from "node:fs";
import { loadCarapace } from "../../comparison/load_wasm.mjs";

const { meshAreas } = await loadCarapace();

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
console.log("areamesh smoke: ok");
