// Wasm counterpart of input/examples/benchmark_recorders.rs: runs a dumped input through the shipped build and
// splits the time between `advance` (engine plus the wasm -> JS conversion of its outcome) and a consumer that
// packs every batch into one Float64Array per recorder, as PySees' storage stream does before posting it on.
// Usage:
//   cargo run --release -p carapace-input --example benchmark_recorders -- --recorders scalar --dump-input /tmp/in.json
//   node comparison/wasm_recorders.mjs /tmp/in.json [budget] [warm-runs]
import { readFileSync } from "node:fs";
import { performance } from "node:perf_hooks";
import { loadCarapace } from "./load_wasm.mjs";

const { decodeInput } = await loadCarapace();
const [path, budgetArg = "1", warmArg = "0"] = process.argv.slice(2);
const budget = +budgetArg;
const input = JSON.parse(readFileSync(path, "utf8"));

function run() {
  const t0 = performance.now();
  const session = decodeInput(input);
  const setupMs = performance.now() - t0;
  let advanceMs = 0, consumeMs = 0, steps = 0, calls = 0, values = 0, checksum = 0;
  for (;;) {
    const a = performance.now();
    const out = session.advance(budget);
    const b = performance.now();
    if (out.error) throw new Error("analysis failed: " + JSON.stringify(out.error));
    for (const batch of out.recorderBatches) {
      const packed = new Float64Array(batch.samples.length * 2);
      batch.samples.forEach(([t, v], i) => { packed[2 * i] = t; packed[2 * i + 1] = v; });
      values += batch.samples.length;
      checksum += packed[packed.length - 1];
    }
    for (const batch of out.bulkBatches) {
      values += batch.values.length;
      checksum += batch.values[batch.values.length - 1];
    }
    consumeMs += performance.now() - b;
    advanceMs += b - a;
    steps += out.stepsTaken;
    calls += 1;
    if (out.done) break;
  }
  session.free();
  return { setupMs, advanceMs, consumeMs, steps, calls, values, checksum };
}

for (let i = 0; i < +warmArg; i++) run();
const r = run();
console.log(JSON.stringify({ engine: "wasm", budget, ...r, totalMs: r.advanceMs + r.consumeMs }));
