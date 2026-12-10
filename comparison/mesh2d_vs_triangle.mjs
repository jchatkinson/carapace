// mesh2d (wasm `triangulate`) against triangle-wasm (Shewchuk's Triangle, as CalcsApp uses it) under Node: the same
// PSLGs and area bounds, minimum angle 28; times are the best of 5 calls. Triangle is not in this repo (its licence);
// point the script at an installed copy, e.g. CalcsApp's node_modules. Results: docs/mesh2d-plan.md.
// Usage: node comparison/mesh2d_vs_triangle.mjs <carapace pkg dir, e.g. pkg> <triangle-wasm dir>
import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
const [pkg, triDir] = process.argv.slice(2);
const car = await import(pathToFileURL(path.join(pkg, 'carapace_wasm.js')).href);
car.initSync({ module: fs.readFileSync(path.join(pkg, 'carapace_wasm_bg.wasm')) });
const Triangle = (await import(pathToFileURL(path.join(triDir, 'index.js')).href)).default;
const wasmPath = path.join(triDir, 'triangle.out.wasm');
process.removeAllListeners('uncaughtException');
const realFetch = globalThis.fetch;
globalThis.fetch = async (url, o) => url === wasmPath ? new Response(fs.readFileSync(wasmPath), { headers: { 'Content-Type': 'application/wasm' } }) : realFetch(url, o);
await Triangle.init(wasmPath);

function poly(g, pts) { const b = g.pointlist.length / 2; pts.forEach(p => g.pointlist.push(...p)); pts.forEach((_, i) => g.segmentlist.push(b + i, b + (i + 1) % pts.length)); }
const circle = (cx, cy, r, n) => Array.from({ length: n }, (_, k) => [cx + r * Math.cos(2 * Math.PI * k / n), cy + r * Math.sin(2 * Math.PI * k / n)]);
function plate() { const g = { pointlist: [], segmentlist: [], holelist: [] }; poly(g, [[0, 0], [20, 0], [20, 10], [0, 10]]); for (let i = 0; i < 5; i++) for (let j = 0; j < 2; j++) { const c = [2 + 4 * i, 2.5 + 5 * j]; poly(g, circle(c[0], c[1], 1, 32)); g.holelist.push(...c); } return g; }
function square() { const g = { pointlist: [], segmentlist: [], holelist: [] }; poly(g, [[0, 0], [10, 0], [10, 10], [0, 10]]); return g; }

function runTriangle(g, minAngle, maxArea) {
  const input = Triangle.makeIO({ pointlist: g.pointlist, segmentlist: g.segmentlist, ...(g.holelist.length ? { holelist: g.holelist } : {}) });
  const output = Triangle.makeIO();
  Triangle.triangulate(`pzQq${minAngle}a${maxArea}`, input, output);
  const n = output.trianglelist.length / 3;
  const tl = Array.from(output.trianglelist), pl = Array.from(output.pointlist);
  Triangle.freeIO(input, true); Triangle.freeIO(output);
  return { n, tl, pl };
}
function runCarapace(g, opts) {
  const m = car.triangulate({ pointlist: g.pointlist, segmentlist: g.segmentlist, holelist: g.holelist }, opts);
  return { n: m.trianglelist.length / 3, tl: m.trianglelist, pl: m.pointlist, q: m.quality };
}
function minAngles({ n, tl, pl }) {
  const out = [];
  for (let t = 0; t < n; t++) {
    const p = [0, 1, 2].map(k => [pl[2 * tl[3 * t + k]], pl[2 * tl[3 * t + k] + 1]]);
    const a = [0, 1, 2].map(k => { const o = p[k], u = p[(k + 1) % 3], v = p[(k + 2) % 3]; const x = [u[0] - o[0], u[1] - o[1]], y = [v[0] - o[0], v[1] - o[1]]; return Math.atan2(Math.abs(x[0] * y[1] - x[1] * y[0]), x[0] * y[0] + x[1] * y[1]) * 180 / Math.PI; });
    out.push(Math.min(...a));
  }
  out.sort((a, b) => a - b);
  return { min: out[0], median: out[out.length >> 1] };
}
function time(fn, reps = 5) { let best = Infinity, r; for (let i = 0; i < reps; i++) { const t = performance.now(); r = fn(); best = Math.min(best, performance.now() - t); } return [best, r]; }

let dead = false;
console.log('| domain | max area | mesher | triangles | ms | min angle | median min angle |');
console.log('|---|---|---|---|---|---|---|');
const cases = [['square 10x10', square(), 0.05], ['square 10x10', square(), 0.005], ['plate 20x10, 10 holes', plate(), 0.05], ['plate 20x10, 10 holes', plate(), 0.005], ['plate 20x10, 10 holes', plate(), 0.002], ['square 10x10', square(), 0.0005]];
for (const [name, g, a] of cases) {
  {
    const rows = [
      ['Triangle (q28)', () => runTriangle(g, 28, a)],
      ['mesh2d off-centre, no smoothing', () => runCarapace(g, { minAngle: 28, maxArea: a, placement: 'offCentre', smoothing: 0 })],
      ['mesh2d frontal (default)', () => runCarapace(g, { minAngle: 28, maxArea: a })],
    ];
    for (const [label, fn] of rows) {
      if (label.startsWith('Triangle') && dead) { console.log(`| ${name} | ${a} | ${label} | module dead after OOM | | | |`); continue; }
      let ms, r;
      try { [ms, r] = time(fn); } catch (e) { dead = true; console.log(`| ${name} | ${a} | ${label} | ${String(e.message || e).slice(0, 40)} | | | |`); continue; }
      const q = minAngles(r);
      console.log(`| ${name} | ${a} | ${label} | ${r.n} | ${ms.toFixed(1)} | ${q.min.toFixed(1)} | ${q.median.toFixed(1)} |`);
    }
  }
}
