// Run with Node 22.18+ after scripts/build-wasm.sh (tests the shipped build).
// Drives `triangulate` (carapace-mesh2d) through the generated JS glue with Triangle-style input (a plate with a hole
// and a fine region): typed arrays and plain arrays in, typed arrays out, segment node lists, a thrown error with a
// tagged `detail`, and the module still usable after the error (triangle-wasm aborts and must be re-initialised).
import { loadCarapace } from "../../comparison/load_wasm.mjs";

const { triangulate } = await loadCarapace();

function assert(condition: boolean, message: string): asserts condition {
  if (!condition) throw new Error(message);
}

const square = (x0: number, y0: number, x1: number, y1: number) => [x0, y0, x1, y0, x1, y1, x0, y1];
const ring = (base: number, n: number) => Array.from({ length: n }, (_, i) => [base + i, base + ((i + 1) % n)]).flat();
const pointlist = new Float64Array([...square(0, 0, 10, 5), ...square(2, 2, 3, 3), ...square(6, 1, 9, 4)]);
const segmentlist = new Uint32Array([...ring(0, 4), ...ring(4, 4), ...ring(8, 4)]);
const input = {
  pointlist,
  segmentlist,
  holelist: [2.5, 2.5],
  regionlist: [1, 4, 1, -1, 7, 2, 2, 0.01], // [x, y, attribute, maxArea]
};

const t0 = performance.now();
const m = triangulate(input, { minAngle: 30, maxArea: 0.1 });
console.log(`triangulate: ${m.trianglelist.length / 3} triangles in ${(performance.now() - t0).toFixed(1)} ms`);
assert(m.pointlist instanceof Float64Array && m.trianglelist instanceof Uint32Array, "typed arrays out");
assert(m.numberofcorners === 3, "three corners");
const nt = m.trianglelist.length / 3;
assert(m.triangleattributelist.length === nt && m.neighborlist.length === 3 * nt, "per-triangle arrays");
let area = 0;
const p = m.pointlist;
for (let t = 0; t < nt; t++) {
  const [a, b, c] = [0, 1, 2].map((k) => m.trianglelist[3 * t + k]);
  const a2 = (p[2 * b] - p[2 * a]) * (p[2 * c + 1] - p[2 * a + 1]) - (p[2 * b + 1] - p[2 * a + 1]) * (p[2 * c] - p[2 * a]);
  assert(a2 > 0, `triangle ${t} is counter-clockwise`);
  area += a2 / 2;
  const attr = m.triangleattributelist[t];
  assert(attr === 1 || attr === 2, "region attributes");
  if (attr === 2) assert(a2 / 2 <= 0.01 * (1 + 1e-9), "regional area bound");
}
assert(Math.abs(area - (50 - 1)) < 1e-9, `area ${area}`);
assert(m.quality.minAngle >= 30 - 1e-6, `min angle ${m.quality.minAngle}`);
// Segment node lists start and end at the segment's points.
const { offsets, nodes } = m.segmentNodes;
assert(offsets.length === segmentlist.length / 2 + 1, "one node list per segment");
for (let s = 0; s < segmentlist.length / 2; s++) {
  const list = nodes.subarray(offsets[s], offsets[s + 1]);
  assert(list[0] === m.pointNodes[segmentlist[2 * s]] && list[list.length - 1] === m.pointNodes[segmentlist[2 * s + 1]], `segment ${s} ends`);
}

// Errors throw with a tagged detail, and the module keeps working.
let threw = false;
try {
  triangulate({ pointlist: square(0, 0, 1, 1), segmentlist: ring(0, 4), holelist: [5, 5] });
} catch (e: any) {
  threw = true;
  assert(e.detail?.kind === "holeOutsideDomain", `error detail ${JSON.stringify(e.detail)}`);
}
assert(threw, "hole outside the domain throws");
const again = triangulate({ pointlist: square(0, 0, 1, 1), segmentlist: ring(0, 4) }, { size: 0.25, order: 2 });
assert(again.numberofcorners === 6 && again.trianglelist.length % 6 === 0, "usable after an error; tri6");
console.log("mesh smoke: ok");
