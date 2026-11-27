// Spike harness: load the WASM core, check parity against the native
// binding's fixtures, and time each entry point per structure: the puzzler
// and checker (Phase 1) and the guaranteed pipeline with Auto exterior (WP5,
// fixtures from add_guaranteed_fixtures.py), including the pseudoknot tier's
// crossing pairs and routed lines (WP7; pseudoknot fixtures have no puzzler data).
// Usage: node web/spike/harness.mjs build-wasm/rna_layout.mjs web/spike/fixtures.json
import { readFileSync } from "node:fs";
import { performance } from "node:perf_hooks";

const [, , modulePath, fixturePath] = process.argv;
const { default: createModule } = await import(modulePath);
const M = await createModule();
const fx = JSON.parse(readFileSync(fixturePath, "utf8"));

const rl_layout = M.cwrap("rl_layout_puzzler", "number", ["string", "number", "number", "number", "number", "number"]);
const rl_count = M.cwrap("rl_check_overlaps_count", "number", ["number", "number", "number", "number", "number", "number", "number", "number"]);
const rl_report = M.cwrap("rl_check_overlaps_report", "number", ["number", "number", "number", "number", "number", "number", "number", "number", "number", "number"]);
const rl_err = M.cwrap("rl_last_error", "string", []);
const rl_guaranteed = M.cwrap("rl_layout_guaranteed", "number", ["string", "number", "number", "number", "number", "number", "number", "number", "number", "number", "number", "number", "number"]);
const rl_pairs = M.cwrap("rl_last_crossing_pairs", "number", ["number", "number"]);
const rl_lines = M.cwrap("rl_last_crossing_lines", "number", ["number", "number", "number", "number"]);
const EXTERIOR = ["auto", "line", "arc", "circle"];
const ENGINE = ["empty", "production", "fallback", "circle_plot", "arc_plot", "constructive", "pseudoknot"];
const META = 11;

function layout(ss) {
  const n = ss.length;
  const px = M._malloc(8 * n), py = M._malloc(8 * n);
  const rc = rl_layout(ss, 0, 0, 1.0, px, py);
  if (rc < 0) throw new Error(rl_err());
  const x = new Float64Array(M.HEAPF64.buffer, px, n).slice();
  const y = new Float64Array(M.HEAPF64.buffer, py, n).slice();
  M._free(px); M._free(py);
  return { x, y };
}
function check(x, y, pm, p, withReport) {
  const n = x.length;
  const px = M._malloc(8 * n), py = M._malloc(8 * n), pp = M._malloc(4 * n);
  M.HEAPF64.set(x, px / 8); M.HEAPF64.set(y, py / 8); M.HEAP32.set(pm, pp / 4);
  let total;
  if (withReport) {
    const maxW = 4096, po = M._malloc(4 * 5 * maxW);
    total = rl_report(px, py, pp, n, p[0], p[1], p[2], p[3], po, maxW);
    const w = new Int32Array(M.HEAP32.buffer, po, 5 * Math.min(total, maxW)).slice();
    M._free(po);
    M._free(px); M._free(py); M._free(pp);
    return { total, witnesses: w };
  }
  total = rl_count(px, py, pp, n, p[0], p[1], p[2], p[3]);
  M._free(px); M._free(py); M._free(pp);
  return { total };
}
// The last call's crossing pairs [[i, j], ...] and routed lines [[i, j, [[x, y], ...]], ...].
function crossings(meta) {
  const [nPairs, nLines, nPoints] = [meta[8], meta[9], meta[10]];
  const pp = M._malloc(8 * Math.max(nPairs, 1));
  rl_pairs(pp, nPairs);
  const flat = new Int32Array(M.HEAP32.buffer, pp, 2 * nPairs).slice();
  M._free(pp);
  const pairs = [];
  for (let k = 0; k < nPairs; k++) pairs.push([flat[2 * k], flat[2 * k + 1]]);
  const pl = M._malloc(12 * Math.max(nLines, 1)), pv = M._malloc(16 * Math.max(nPoints, 1));
  if (rl_lines(pl, pv, nLines, nPoints) < 0) throw new Error(rl_err());
  const heads = new Int32Array(M.HEAP32.buffer, pl, 3 * nLines).slice();
  const verts = new Float64Array(M.HEAPF64.buffer, pv, 2 * nPoints).slice();
  M._free(pl); M._free(pv);
  const lines = [];
  for (let k = 0, at = 0; k < nLines; k++) {
    const points = [];
    for (let p = 0; p < heads[3 * k + 2]; p++, at++) points.push([verts[2 * at], verts[2 * at + 1]]);
    lines.push([heads[3 * k], heads[3 * k + 1], points]);
  }
  return { pairs, lines };
}
// Auto exterior, standard diagram, engine orientation; budget < 0 = unbounded
// (budgets: post-pass, Auto total, constructive compaction, constructive area-min, pseudoknot).
function guaranteed(ss, postpassBudget, totalBudget, compactionBudget, areaMinBudget, pseudoknotBudget) {
  const n = ss.length;
  const px = M._malloc(8 * n), py = M._malloc(8 * n), pm = M._malloc(4 * META);
  const rc = rl_guaranteed(ss, 10.0, 0, 0, 0, postpassBudget, totalBudget, compactionBudget, areaMinBudget, pseudoknotBudget, px, py, pm);
  if (rc < 0) throw new Error(rl_err());
  const x = new Float64Array(M.HEAPF64.buffer, px, n).slice();
  const y = new Float64Array(M.HEAPF64.buffer, py, n).slice();
  const meta = new Int32Array(M.HEAP32.buffer, pm, META).slice();
  M._free(px); M._free(py); M._free(pm);
  return { x, y, meta, ...crossings(meta) };
}
// Max |Δ| over the routed vertices, or Infinity if the lines' (i, j, point count) differ.
function linesDiff(got, want) {
  if (got.length !== want.length) return Infinity;
  let worst = 0;
  for (let k = 0; k < got.length; k++) {
    const [gi, gj, gp] = got[k], [wi, wj, wp] = want[k];
    if (gi !== wi || gj !== wj || gp.length !== wp.length) return Infinity;
    for (let p = 0; p < gp.length; p++) worst = Math.max(worst, Math.abs(gp[p][0] - wp[p][0]), Math.abs(gp[p][1] - wp[p][1]));
  }
  return worst;
}
function timeOnce(fn) {
  const t0 = performance.now();
  fn();
  return performance.now() - t0;
}
function bench(fn, reps) {
  fn(); // warm
  const t0 = performance.now();
  for (let i = 0; i < reps; i++) fn();
  return (performance.now() - t0) / reps;
}

let allOk = true;
for (const [name, f] of Object.entries(fx)) {
  if (!f.x) continue; // pseudoknot fixtures: guaranteed pipeline only
  const n = f.ss.length;
  const { x, y } = layout(f.ss);
  let maxDiff = 0;
  for (let i = 0; i < n; i++) maxDiff = Math.max(maxDiff, Math.abs(x[i] - f.x[i]), Math.abs(y[i] - f.y[i]));
  const pm = Int32Array.from(f.pair_map);
  const r = check(x, y, pm, f.params, true);
  const ok = maxDiff < 1e-6 && r.total === f.count; // 1e-6: libm drift over long chains (see plan Phase 1)
  allOk &&= ok;
  const reps = n > 1000 ? 5 : 50;
  const tl = bench(() => layout(f.ss), reps);
  const tc = bench(() => check(x, y, pm, f.params, false), reps);
  console.log(
    `${name.padEnd(9)} n=${String(n).padStart(4)}  parity ${ok ? "OK " : "FAIL"} (max|Δ|=${maxDiff.toExponential(1)}, overlaps wasm=${r.total} py=${f.count})` +
    `  layout wasm ${tl.toFixed(1)} ms vs native ${(f.native_layout_s * 1000).toFixed(1)} ms` +
    `  check wasm ${tc.toFixed(2)} ms vs native ${(f.native_check_s * 1000).toFixed(2)} ms`
  );
}
for (const [name, f] of Object.entries(fx)) {
  const g = f.guaranteed;
  let r;
  const unboundedMs = timeOnce(() => { r = guaranteed(f.ss, -1, -1, -1, -1, -1); });
  const defaultMs = timeOnce(() => guaranteed(f.ss, 2.0, 6.0, 8.0, 4.0, 2.0)); // the default budgets
  let maxDiff = 0;
  for (let i = 0; i < f.ss.length; i++) maxDiff = Math.max(maxDiff, Math.abs(r.x[i] - g.x[i]), Math.abs(r.y[i] - g.y[i]));
  const [, flagged, engine, exterior, , overlaps, nodeR1000] = r.meta;
  const ok = maxDiff < 1e-6 && ENGINE[engine] === g.engine_name && EXTERIOR[exterior] === g.exterior_used &&
    !!flagged === g.flagged && overlaps === g.num_overlaps && nodeR1000 === Math.round(g.node_r * 1000);
  const pairsOk = JSON.stringify(r.pairs) === JSON.stringify(g.crossing_pairs);
  const lineDiff = linesDiff(r.lines, g.crossing_lines);
  const crossOk = pairsOk && lineDiff < 1e-6;
  allOk &&= ok && crossOk;
  console.log(
    `${name.padEnd(12)} guaranteed  parity ${ok && crossOk ? "OK " : "FAIL"} (max|Δ|=${maxDiff.toExponential(1)}, ${ENGINE[engine]}/${EXTERIOR[exterior]}` +
    ` vs ${g.engine_name}/${g.exterior_used}, overlaps ${overlaps} vs ${g.num_overlaps}, flagged ${!!flagged}` +
    `, crossing pairs ${r.pairs.length}${pairsOk ? "" : " MISMATCH"}, routed lines ${r.lines.length} max|Δ|=${lineDiff.toExponential(1)})` +
    `  unbounded wasm ${(unboundedMs / 1000).toFixed(2)} s vs native ${g.native_unbounded_s.toFixed(2)} s` +
    `  budgeted wasm ${(defaultMs / 1000).toFixed(2)} s (native default ${g.native_default_s.toFixed(2)} s)`
  );
}
console.log(allOk ? "ALL PARITY CHECKS PASSED" : "PARITY FAILURE");
process.exit(allOk ? 0 : 1);
