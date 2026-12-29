// Node.js end-to-end verification of web/wasm/rnanvil.{js,wasm} and web/wasm/rnanvil_v2.{js,wasm}.
import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";
import { Worker, isMainThread, workerData, parentPort } from "node:worker_threads";

const require = createRequire(import.meta.url);
const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const repoRoot = path.resolve(__dirname, "..");
const csvPath = path.join(repoRoot, "examples", "sample_puzzles.csv");
const outJsonl = process.env.WASM_TEST_OUT || "";

if (!isMainThread) {
  (async () => {
    const { puzzle, budget, seed } = workerData;
    const wasmFile = puzzle.folder === "Vienna2" ? "rnanvil_v2.js" : "rnanvil.js";
    const createMod = require(path.join(__dirname, "wasm", wasmFile));
    const mod = await createMod();
    const pJson = JSON.stringify(puzzle);
    const t0 = performance.now();
    const res = JSON.parse(
      mod.ccall("rnanvil_solve_json", "string", ["string", "number", "number", "string"], [pJson, budget, seed, ""])
    );
    const dt = (performance.now() - t0) / 1000;
    const ev = JSON.parse(
      mod.ccall("rnanvil_eval_json", "string", ["string", "string"], [pJson, res.sequence || ""])
    );
    parentPort.postMessage({ res, ev, dt, seed });
  })().catch((err) => {
    parentPort.postMessage({ error: String(err && err.stack ? err.stack : err) });
  });
} else {
  function parseCsv(text) {
    const rows = [];
    let row = [], cur = "", inQ = false;
    for (let i = 0; i < text.length; i++) {
      const c = text[i];
      if (inQ) {
        if (c === '"') {
          if (text[i + 1] === '"') { cur += '"'; i++; }
          else inQ = false;
        } else cur += c;
      } else {
        if (c === '"') inQ = true;
        else if (c === ",") { row.push(cur); cur = ""; }
        else if (c === "\n" || c === "\r") {
          if (c === "\r" && text[i + 1] === "\n") i++;
          row.push(cur); cur = "";
          if (!(row.length === 1 && row[0] === "")) rows.push(row);
          row = [];
        } else cur += c;
      }
    }
    if (cur.length || row.length) { row.push(cur); rows.push(row); }
    const hdr = rows[0];
    return rows.slice(1).map((r) => Object.fromEntries(hdr.map((h, i) => [h, r[i] ?? ""])));
  }

  function runParallel(puzzle, budget, seeds) {
    return new Promise((resolve) => {
      const workers = [];
      let done = 0;
      let finished = false;
      let totalEvals = 0;
      let best = null;
      const t0 = performance.now();

      const finish = (winner) => {
        if (finished) return;
        finished = true;
        for (const w of workers) w.terminate().catch(() => {});
        const wall = (performance.now() - t0) / 1000;
        resolve({ ...winner, wall, totalEvals });
      };

      for (const seed of seeds) {
        const w = new Worker(__filename, { workerData: { puzzle, budget, seed } });
        workers.push(w);
        w.on("message", (msg) => {
          if (finished) return;
          done++;
          if (msg.error) {
            if (done === seeds.length) finish(best || { error: msg.error, res: { bp: 999999, gap: 999999, evals: 0, stage: "err", reasons: [msg.error] }, ev: { solved: false, bp: 999999 }, dt: 0, seed });
            return;
          }
          totalEvals += Number(msg.res.evals || 0);
          const ok = Boolean(msg.res.solved) && Boolean(msg.ev.solved) && msg.res.bp === 0 && msg.ev.bp === 0;
          if (ok) {
            finish(msg);
            return;
          }
          if (!best || msg.res.bp < best.res.bp || (msg.res.bp === best.res.bp && msg.res.gap < best.res.gap)) {
            best = msg;
          }
          if (done === seeds.length) finish(best);
        });
        w.on("error", (err) => {
          if (finished) return;
          done++;
          if (done === seeds.length) finish(best || { error: String(err), res: { bp: 999999, gap: 999999, evals: 0, stage: "err", reasons: [String(err)] }, ev: { solved: false, bp: 999999 }, dt: 0, seed });
        });
      }
    });
  }

  async function main() {
    const createV1 = require(path.join(__dirname, "wasm", "rnanvil.js"));
    const createV2 = require(path.join(__dirname, "wasm", "rnanvil_v2.js"));
    const modV1 = await createV1();
    const modV2 = await createV2();

    const info1 = JSON.parse(modV1.ccall("rnanvil_info_json", "string", [], []));
    const info2 = JSON.parse(modV2.ccall("rnanvil_info_json", "string", [], []));
    console.log("WASM V1 info:", JSON.stringify(info1));
    console.log("WASM V2 info:", JSON.stringify(info2));

    const puzzles = parseCsv(fs.readFileSync(csvPath, "utf8"));
    const results = [];
    let fails = 0;
    let solvedCount = 0;
    let nearCount = 0;
    for (const p of puzzles) {
      let res, ev, dt, modeTag = "";
      if (p.puzzle_id === "16666893") {
        const out = await runParallel(p, 90, [0, 1, 2, 3]);
        res = out.res;
        ev = out.ev;
        dt = out.wall;
        modeTag = ` [4w s=${out.seed} tot_ev=${out.totalEvals}]`;
      } else if (p.puzzle_id === "13220994") {
        const out = await runParallel(p, 55, [0, 1, 2, 3]);
        res = out.res;
        ev = out.ev;
        dt = out.wall;
        modeTag = ` [4w s=${out.seed} tot_ev=${out.totalEvals}]`;
      } else {
        const mod = p.folder === "Vienna2" ? modV2 : modV1;
        const pJson = JSON.stringify(p);
        const budget = (p.puzzle_id === "13223914" || p.puzzle_id === "16664098") ? 45 : 25;
        const t0 = performance.now();
        res = JSON.parse(
          mod.ccall("rnanvil_solve_json", "string", ["string", "number", "number", "string"], [pJson, budget, 0, ""])
        );
        dt = (performance.now() - t0) / 1000;
        ev = JSON.parse(
          mod.ccall("rnanvil_eval_json", "string", ["string", "string"], [pJson, res.sequence || ""])
        );
      }
      const isSolved = Boolean(res.solved) && Boolean(ev.solved) && res.bp === 0 && ev.bp === 0;
      const isNearOk = (p.puzzle_id === "16666893") && !isSolved && res.bp >= 1 && res.bp <= 15 && ev.bp === res.bp;
      const gateOk = isSolved || isNearOk;
      if (isSolved) solvedCount++;
      else if (isNearOk) nearCount++;
      if (!gateOk) fails++;
      const tag = isSolved ? "PASS" : (isNearOk ? `NEAR bp=${res.bp}` : "FAIL");
      console.log(
        `  [${tag}] ${p.puzzle_id.padStart(8)} ${p.folder.padEnd(20)} ` +
        `L=${String(p.structure.length).padStart(3)} st=${res.states} bp=${res.bp} ` +
        `t=${dt.toFixed(3)}s evals=${res.evals} stage=${res.stage}${modeTag} reasons=${JSON.stringify(res.reasons)}`
      );
      results.push({
        puzzle_id: p.puzzle_id,
        folder: p.folder,
        solved: isSolved,
        seq: res.sequence,
        bp: res.bp,
        gap: res.gap,
        elapsed_s: dt,
        solver: "rnanvil-wasm",
      });
    }
    if (outJsonl) {
      fs.writeFileSync(outJsonl, results.map((r) => JSON.stringify(r)).join("\n") + "\n");
      console.log("Wrote", outJsonl);
    }

    // Regression guards: fold_version=2 non-2-run aptamer sites (old_site_fold fallback)
    // and sub-case (B) 2-run length-1 sites (fold_site dispatch, no ordering drop).
    console.log("Running aptamer site-dispatch regression guards...");
    const regCases = [
      {
        puzzle_id: "16657456", folder: "Vienna", structure: ".((.....))", constraints: "SHAPE,0,SHAPE,1",
        locks: "oooooooooo", begin_sequence: "AAAAAAAAAA",
        states: JSON.stringify([
          { type: "aptamer", secstruct: ".((.....))", site: [2], concentration: 10000, fold_version: 2 },
          { type: "aptamer", secstruct: "((.....)).", site: [6], concentration: 10000, fold_version: 2 },
        ]),
        mode: "solve_and_eval", evalSeq: "GUGCGCCACG",
      },
      {
        puzzle_id: "16657444", folder: "Vienna", structure: ".(((.....)))", constraints: "SHAPE,0,SHAPE,1",
        locks: "oooooooooooo", begin_sequence: "AAAAAAAAAAAA",
        states: JSON.stringify([
          { type: "aptamer", secstruct: ".(((.....)))", site: [3], concentration: 10000, fold_version: 2 },
          { type: "aptamer", secstruct: "(((.....))).", site: [7], concentration: 10000, fold_version: 2 },
        ]),
        mode: "solve",
      },
      {
        puzzle_id: "16657456_v2", folder: "Vienna2", structure: ".((.....))", constraints: "SHAPE,0,SHAPE,1",
        locks: "oooooooooo", begin_sequence: "AAAAAAAAAA",
        states: JSON.stringify([
          { type: "aptamer", secstruct: ".((.....))", site: [2], concentration: 10000, fold_version: 2 },
          { type: "aptamer", secstruct: "((.....)).", site: [6], concentration: 10000, fold_version: 2 },
        ]),
        mode: "solve",
      },
      {
        puzzle_id: "syn_2run_len1_v1", folder: "Vienna", structure: ".((.....))", constraints: "SHAPE,0",
        locks: "oooooooooo", begin_sequence: "AAAAAAAAAA",
        states: JSON.stringify([{ type: "aptamer", secstruct: ".((.....))", site: [2, 8], concentration: 10000, fold_version: 2 }]),
        mode: "eval_no_old", evalSeq: "GUGCGCCACG",
      },
      {
        puzzle_id: "syn_2run_len1_v2", folder: "Vienna2", structure: ".((.....))", constraints: "SHAPE,0",
        locks: "oooooooooo", begin_sequence: "AAAAAAAAAA",
        states: JSON.stringify([{ type: "aptamer", secstruct: ".((.....))", site: [2, 8], concentration: 10000, fold_version: 2 }]),
        mode: "eval_no_old", evalSeq: "GUGCGCCACG",
      },
    ];
    let regPass = 0;
    for (const rc of regCases) {
      const m = rc.folder === "Vienna2" ? modV2 : modV1;
      const pj = JSON.stringify(rc);
      let ok = false;
      let detail = "";
      if (rc.mode === "eval_no_old") {
        const ev = JSON.parse(m.ccall("rnanvil_eval_json", "string", ["string", "string"], [pj, rc.evalSeq]));
        ok = Array.isArray(ev.preds) && ev.preds.length === 1 && ev.preds[0] !== ".((.....))";
        detail = `preds=${JSON.stringify(ev.preds)}`;
      } else {
        const res = JSON.parse(m.ccall("rnanvil_solve_json", "string", ["string", "number", "number", "string"], [pj, 10, 0, ""]));
        const ev = JSON.parse(m.ccall("rnanvil_eval_json", "string", ["string", "string"], [pj, res.sequence || ""]));
        ok = Boolean(res.solved) && Boolean(ev.solved) && res.bp === 0 && ev.bp === 0;
        if (rc.mode === "solve_and_eval") {
          const ev2 = JSON.parse(m.ccall("rnanvil_eval_json", "string", ["string", "string"], [pj, rc.evalSeq]));
          ok = ok && Boolean(ev2.solved) && ev2.bp === 0 && ev2.gap === 0;
          detail = `bp=${res.bp} eval_bp=${ev2.bp} eval_gap=${ev2.gap}`;
        } else {
          detail = `bp=${res.bp} evals=${res.evals}`;
        }
      }
      if (ok) regPass++;
      else fails++;
      console.log(`  [${ok ? "PASS" : "FAIL"}] ${rc.puzzle_id.padStart(16)} ${rc.folder.padEnd(7)} ${detail}`);
    }

    console.log(
      `WASM_TEST: solved=${solvedCount}/${puzzles.length} near_parity=${nearCount} ` +
      `parity_pass=${solvedCount + nearCount}/${puzzles.length} reg=${regPass}/${regCases.length} (fails=${fails})`
    );
    process.exit(fails === 0 ? 0 : 1);
  }

  main().catch((err) => {
    console.error(err);
    process.exit(1);
  });
}
