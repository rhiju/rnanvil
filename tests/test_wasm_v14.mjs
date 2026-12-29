// Run after rebuilding, or point RNANVIL_WASM_DIR at a staging directory.
import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";
import path from "node:path";
import fs from "node:fs";
import vm from "node:vm";

const require = createRequire(import.meta.url);
const dir = path.resolve(process.env.RNANVIL_WASM_DIR ||
  fileURLToPath(new URL("../web/wasm", import.meta.url)));
const A = "AAAAAAAAA", C = "CCCCCCCCC";
const options = { seconds: 1, seed: 17, worker_id: 2, polish_only: true, init_seqs: [C, A, C] };
const puzzle = { folder: "EternaFold", structure: ".........", constraints: "SHAPE,0" };
const quota = { ...puzzle, constraints: "SHAPE,0,AU,1" };

async function load(name) {
  const module = await require(path.join(dir, name))();
  assert.equal(typeof module._rnanvil_solve_v2_json, "function", "Rebuild WASM with the v1.4 bridge");
  const call = (fn, ...args) => JSON.parse(module.ccall("rnanvil_" + fn + "_json",
    "string", args.map(x => typeof x), args));
  const info = call("info");
  assert.match(info.version, /2\.5\.0-v1\.4-omni/);
  const solve = (p, opts = options) => {
    const json = JSON.stringify(p);
    const result = call("solve_v2", json, JSON.stringify(opts));
    for (const field of ["bp","gap","elapsed_s","stage","evals","sequence","solved",
                         "reasons","preds","e_targets","e_preds","pool","finishers"])
      assert.ok(field in result, field);
    assert.deepEqual(Object.keys(result.pool).sort(), ["feasible","infeasible","surrogate","switch"]);
    if (result.sequence) {
      const ev = call("eval", json, result.sequence);
      for (const key of ["solved","bp","gap","reasons","preds","e_targets","e_preds"])
        assert.deepEqual(result[key], ev[key], key);
    }
    return result;
  };
  return { solve, call, info };
}

const { solve, call, info } = await load("rnanvil.js");
const warm = solve(puzzle);
assert.equal(warm.solved, true);
assert.deepEqual(warm.pool.feasible.map(x => x.sequence), [A,C]);
assert.equal(solve(puzzle, { ...options, init_seqs: [] }).stage, "invalid_options");
const miss = solve(quota, { ...options, relay_waves: 2 });
assert.equal(miss.solved, false);
assert.equal(miss.bp, 0);
assert.ok(miss.pool.infeasible.every(x => x.n_reasons > 0));
assert.ok(miss.pool.infeasible.length >= 2);
assert.deepEqual(miss.finishers, ["u1","p99_cegar","ef_cegar_sat"]);
const restored = solve(quota, { ...options, pool: miss.pool, init_seqs: [], run_finishers: false });
assert.deepEqual(restored.finishers, []);
assert.equal(restored.sequence, miss.sequence);
assert.equal(solve(puzzle, { seconds: 1, seed: 3 }).solved, true);
const multi = solve({ ...puzzle, constraints: "SHAPE,0,SHAPE,1", states: [
  { type: "single", secstruct: puzzle.structure }, { type: "single", secstruct: "(((...)))" },
] });
assert.equal(multi.pool.switch.length, 2);
assert.equal(multi.pool.switch[0].worst_state_gap, Math.max(...multi.state_gaps));
const legacy = call("solve", JSON.stringify(puzzle), 1, 0, A);
assert.ok(legacy.solved && call("eval", JSON.stringify(puzzle), legacy.sequence).solved);
if (info.engines.includes("LinearFoldE")) {
  assert.ok(solve({ ...puzzle, folder: "LinearFoldE" }).pool.surrogate.length);
  assert.deepEqual(solve({ ...quota, folder: "LinearFoldE" }).finishers, ["lfe_repair_beam","ef_cegar_sat"]);
}
if (info.engines.includes("Vienna"))
  assert.deepEqual(solve({ ...quota, folder: "Vienna" }).finishers, ["u1","lns_rival_cuts","p99_cegar","p100b","solver_f"]);
if (fs.existsSync(path.join(dir, "rnanvil_v2.js"))) {
  const v2 = await load("rnanvil_v2.js");
  assert.ok(v2.solve({ ...puzzle, folder: "Vienna2" }).solved);
}

// Exercise worker dispatch with both generations of older glue.
for (const fn of ["rnanvil_solve_v2_json","rnanvil_solve_seeded_json","rnanvil_solve_json"]) {
  let request;
  const mod = { ["_" + fn]: true, ccall(name, ret, types, args) {
    request = { name, args };
    return "{}";
  }};
  const self = { postMessage() {}, createRNAnvilModule: async () => mod };
  vm.runInNewContext(fs.readFileSync(new URL("../web/worker.js", import.meta.url), "utf8"),
    { self, importScripts() {} });
  await self.onmessage({ data: { type: "solve", puzzle, ...options, run_finishers: false } });
  assert.equal(request.name, fn);
  if (fn === "rnanvil_solve_v2_json")
    assert.deepEqual(JSON.parse(request.args[1]), { ...options, run_finishers: false, relay_waves: 1 });
  else assert.equal(request.args[3], C);
}
// Drive the actual coordinator with deterministic clocks and two mock workers.
const fields = {};
const noop = () => {};
const element = id => fields[id] ??= {
  value: "", style: {}, classList: { add: noop, remove: noop, toggle: noop },
  querySelector: () => ({}), querySelectorAll: () => [], setAttribute: noop, addEventListener: noop, add: noop,
};
const workers = [];
let time = 0;
class Worker {
  constructor() { workers.push(this); }
  postMessage(msg) { this.last = msg; }
  terminate() {}
}
vm.runInNewContext(fs.readFileSync(new URL("../web/app.js", import.meta.url), "utf8"), {
  document: { getElementById: element }, window: {}, navigator: { hardwareConcurrency: 2 },
  location: { protocol: "file:" }, performance: { now: () => time },
  Option: class {}, Worker, setInterval: noop, clearInterval: noop, setTimeout: noop, clearTimeout: noop,
});
element("targetStruct").value = puzzle.structure;
element("secondsInput").value = "200";
element("workersSelect").value = "2";
element("btnSolve").onclick();
assert.equal(workers.length, 2);
for (let wave = 0; wave < 4; ++wave) {
  time += 1000;
  if (wave === 3) element("targetStruct").value = ""; // Skip SVG painting in this DOM stub.
  for (const [i, w] of workers.entries()) {
    assert.equal(w.last.seed, wave * 2 + i);
    assert.equal(w.last.run_finishers, wave === 3);
    if (wave) assert.deepEqual([...w.last.init_seqs].sort(), [A,C]);
    const row = { sequence: i ? C : A, bp: 1, gap: i, n_reasons: 1 };
    w.onmessage({ data: { type: "solve_result", result: {
      ...row, evals: 5, elapsed_s: 0.1, pool: { infeasible: [row] },
    }}});
  }
}
assert.equal(element("mTime").textContent, "4.000s");
assert.equal(element("mEvals").textContent, "40");
console.log("WASM_V14_OK", info.engines);
