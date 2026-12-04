// Wasm counterparts of the docs-site benchmarks (comparison/run_benchmarks.py): the same models as
// core/examples/benchmark_{frame,scaling,panel,plate}.rs, built as wire input and run through the shipped wasm build
// (pkg/, from scripts/build-wasm.sh) under Node. Prints one JSON line with the same fields as the native example.
// Only the step loop is timed (`advance(1)` per step, as the native examples call `step()`); decoding the input
// is reported as setup_ms.
// Usage: node comparison/wasm_benchmarks.mjs <frame|scaling|panel|plate> '<kwargs as JSON>'
//   e.g. node comparison/wasm_benchmarks.mjs scaling '{"stories":20,"bays":4,"steps":50,"load_base":1.0}'
import { performance } from "node:perf_hooks";
import { loadCarapace } from "./load_wasm.mjs";

const { decodeInput } = await loadCarapace();
const [model, kwargsArg = "{}"] = process.argv.slice(2);
const kw = JSON.parse(kwargsArg);
const STORY = 3000, BAY = 6000, E = 200000, COLUMN = [8000, 2e8], BEAM = [6000, 3e8];
const empty = () => ({ nodeI: [], nodeJ: [], density: [] });
const pattern = { series: [{ kind: "linear", slope: 1 }], scaleFactor: [1] };
const loads = (rows) => ({ pattern: rows.map(() => 0), node: rows.map((r) => r[0]), dof: rows.map((r) => r[1]), value: rows.map((r) => r[2]), stage: rows.map(() => 0) });

/** A fixed-base 2D frame (benchmark_frame elastic, benchmark_scaling fibre): nodes, members and the static stage. */
function frame({ stories, bays, steps, displacement_increment, load_base }, members) {
  const idx = (s, b) => s * (bays + 1) + b, coords = [], fixed = [], columns = [], beams = [];
  for (let s = 0; s <= stories; s++) for (let b = 0; b <= bays; b++) { coords.push(b * BAY, s * STORY); fixed.push(s === 0 ? 0b111 : 0); }
  for (let s = 0; s < stories; s++) for (let b = 0; b <= bays; b++) columns.push([idx(s, b), idx(s + 1, b)]);
  for (let s = 1; s <= stories; s++) for (let b = 0; b < bays; b++) beams.push([idx(s, b), idx(s, b + 1)]);
  const roof = idx(stories, 0);
  const input = {
    header: { schemaVersion: 1, ndm: 2, engineVersion: "bench" },
    nodes: { coords, fixed, massNodeIndex: [], mass: [] },
    loadPatterns: pattern,
    nodalLoads: loads(Array.from({ length: stories }, (_, k) => [idx(k + 1, 0), 0, load_base * (k + 1)])),
    ...members(columns, beams),
    sequence: {
      recorders: [{ response: "nodeDisp", node: roof, dof: 0 }],
      stages: [{
        kind: "static", id: "bench", steps,
        integrator: displacement_increment === undefined ? { kind: "loadControl", increment: 1 / steps }
          : { kind: "displacementControl", node: roof, dof: 0, increment: displacement_increment },
        algorithm: { kind: "newton", tangent: "current" },
        convergence: { kind: "normDispIncr", tol: 1e-6, maxIter: 30 }, holdPatternsAfter: [],
      }],
    },
  };
  return { input, steps, elements: columns.length + beams.length, free_dofs: stories * (bays + 1) * 3 };
}

const builders = {
  // benchmark_frame --model elastic (load base 10000 N per story index).
  frame: (k) => frame({ load_base: 10000, ...k }, (columns, beams) => {
    const t = { ...empty(), e: [], a: [], iz: [], transform: [] };
    [...columns.map((m) => [m, COLUMN]), ...beams.map((m) => [m, BEAM])].forEach(([[i, j], [a, iz]]) => {
      t.nodeI.push(i); t.nodeJ.push(j); t.density.push(0); t.e.push(E); t.a.push(a); t.iz.push(iz); t.transform.push("linear");
    });
    return { elasticBeamColumns2d: t };
  }),
  // benchmark_scaling: dispBeamColumn, Legendre points, rectangular sections of equal-area Steel02 fibres.
  scaling: (k) => frame({ load_base: 1.0, ...k }, (columns, beams) => {
    const n = k.fibers ?? 20, points = k.points ?? 5;
    const fibers = { sectionOffsets: [], y: [], area: [], material: [] };
    for (const [area, inertia] of [COLUMN, BEAM]) {
      const depth = Math.sqrt(12 * inertia / area);
      fibers.sectionOffsets.push(fibers.y.length);
      for (let i = 0; i < n; i++) { fibers.y.push(-depth / 2 + (i + 0.5) * depth / n); fibers.area.push(area / n); fibers.material.push(0); }
    }
    fibers.sectionOffsets.push(fibers.y.length);
    const t = { ...empty(), fiberSection: [], integration: [], corotational: [] };
    [...columns.map((m) => [m, 0]), ...beams.map((m) => [m, 1])].forEach(([[i, j], section]) => {
      t.nodeI.push(i); t.nodeJ.push(j); t.density.push(0); t.fiberSection.push(section);
      t.integration.push({ kind: "legendre", points }); t.corotational.push(false);
    });
    return {
      materials: [{ kind: "steel02", fy: 355, e0: E, b: 0.02, r0: 18.5, cr1: 0.925, cr2: 0.15, a1: 0, a2: 1, a3: 0, a4: 1 }],
      fibers, dispBeamColumns2d: t,
    };
  }),
  // benchmark_panel: N x N unit plane-stress Quad4s clamped on the left, a unit downward load on each right-edge node.
  panel: ({ n }) => {
    const id = (i, j) => j * (n + 1) + i, coords = [], fixed = [], quads = [];
    for (let j = 0; j <= n; j++) for (let i = 0; i <= n; i++) { coords.push(i, j); fixed.push(i === 0 ? 0b011 : 0); }
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) quads.push(id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1));
    const m = n * n;
    return {
      steps: 1, elements: m, free_dofs: 2 * n * (n + 1), n,
      input: {
        header: { schemaVersion: 1, ndm: 2, engineVersion: "bench" },
        nodes: { coords, fixed, massNodeIndex: [], mass: [] },
        planeMaterials: [{ kind: "isotropic", e: 200000, nu: 0.3, state: "planeStress" }],
        quads: { nodeIds: quads, thickness: Array(m).fill(1), material: Array(m).fill(0), density: Array(m).fill(0), formulation: Array(m).fill("full") },
        loadPatterns: pattern,
        nodalLoads: loads(Array.from({ length: n + 1 }, (_, j) => [id(n, j), 1, -1])),
        sequence: {
          recorders: [{ response: "bulk", table: "nodes", quantity: "displacement" }],
          stages: [{
            kind: "static", id: "bench", steps: 1, integrator: { kind: "loadControl", increment: 1 },
            algorithm: { kind: "newton", tangent: "current" }, convergence: { kind: "normDispIncr", tol: 1e-9, maxIter: 10 }, holdPatternsAfter: [],
          }],
        },
      },
    };
  },
  // benchmark_plate: a 10 m, 200 mm slab of N x N Shell4s, simply supported, 10 kPa as tributary nodal loads (N, mm).
  plate: ({ n }) => {
    const side = 10000, spacing = side / n, id = (i, j) => j * (n + 1) + i, coords = [], fixed = [], quads = [], rows = [];
    for (let j = 0; j <= n; j++) for (let i = 0; i <= n; i++) {
      coords.push(i * spacing, j * spacing, 0);
      const edge = i === 0 || i === n || j === 0 || j === n;
      fixed.push(edge ? 0b100 | (i === 0 && j === 0 ? 0b001 : 0) | (j === 0 && (i === 0 || i === n) ? 0b010 : 0) : 0);
      const share = [1, 0.5, 0.25][(i === 0 || i === n ? 1 : 0) + (j === 0 || j === n ? 1 : 0)];
      rows.push([id(i, j), 2, -0.01 * spacing * spacing * share]);
    }
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) quads.push(id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1));
    const m = n * n;
    return {
      steps: 1, elements: m, free_dofs: 6 * (n + 1) * (n + 1) - (4 * n + 3), n,
      input: {
        header: { schemaVersion: 1, ndm: 3, engineVersion: "bench" },
        nodes: { coords, fixed, massNodeIndex: [], mass: [] },
        shellSections: [{ kind: "elasticMembranePlate", e: 30000, nu: 0.2, h: 200, rho: 0 }],
        shell4s: { nodeIds: quads, section: Array(m).fill(0) },
        loadPatterns: pattern,
        nodalLoads: loads(rows),
        sequence: {
          recorders: [{ response: "bulk", table: "nodes", quantity: "displacement" }],
          stages: [{
            kind: "static", id: "bench", steps: 1, integrator: { kind: "loadControl", increment: 1 },
            algorithm: { kind: "newton", tangent: "current" }, convergence: { kind: "normDispIncr", tol: 1e-9, maxIter: 10 }, holdPatternsAfter: [],
          }],
        },
      },
    };
  },
};

const build = builders[model];
if (!build) throw new Error(`unknown model ${model}: expected ${Object.keys(builders).join(", ")}`);
const { input, steps, ...counts } = build(kw);
const t0 = performance.now();
const session = decodeInput(input);
const setup_ms = performance.now() - t0;
const roof = [], load = [];
let iterations = 0, nodal = null;
const t1 = performance.now();
for (let i = 0; i < steps; i++) {
  const out = session.advance(1);
  if (out.error) throw new Error("analysis failed: " + JSON.stringify(out.error));
  if (out.stepsTaken !== 1) throw new Error(`step ${i} took ${out.stepsTaken} steps`);
  load.push(out.loadFactor);
  for (const d of out.stepDiagnostics) iterations += d.iterations;
  const values = out.recorderSamples.values;
  if (values.length) roof.push(values[values.length - 1]);
  if (out.bulkBatches.length) nodal = out.bulkBatches.at(-1).values;
}
const solve_ms = performance.now() - t1;
session.free();
const nodalResult = {
  // Every 2D node has ux, uy, rz in the bulk frame (rz is 0 for continuum-only nodes); the panel's norm is over ux, uy.
  panel: () => {
    let sum = 0;
    for (let k = 0; k < nodal.length; k += 3) sum += nodal[k] ** 2 + nodal[k + 1] ** 2;
    return { tip_uy: nodal[3 * ((counts.n + 1) * (counts.n + 1) - 1) + 1], disp_norm: Math.sqrt(sum) };
  },
  // Six DOFs per 3D node; the plate's norm is over all of them.
  plate: () => {
    const centre = (counts.n / 2) * (counts.n + 1) + counts.n / 2;
    return { centre_uz: nodal[6 * centre + 2], disp_norm: Math.sqrt(nodal.reduce((sum, v) => sum + v * v, 0)) };
  },
};
const result = nodalResult[model]
  ? nodalResult[model]()
  : { final_roof_disp: roof.at(-1), roof_disp_history: roof, load_factor_history: load };
console.log(JSON.stringify({ engine: "wasm", model, ...counts, steps, setup_ms, solve_ms, iterations, ...result }));
