/* RNAnvil Web Worker: manages rnanvil.wasm (V1/EF/EFTK/LFE) and lazy rnanvil_v2.wasm (Vienna2). */
"use strict";

const ASSET_VER = "2.5.0-ui2";

let modV1 = null;
let modV2 = null;
let initPromiseV1 = null;
let initPromiseV2 = null;

function installProgressHook() {
  globalThis.__rnanvilOnProgress = function (evals, bp, gap, elapsed_s, stage, best_seq) {
    self.postMessage({
      type: "progress",
      evals: evals,
      bp: bp,
      gap: gap,
      elapsed_s: elapsed_s,
      stage: stage,
      best_seq: best_seq,
    });
  };
}

async function ensureModule(folder) {
  installProgressHook();
  const isV2 = folder === "Vienna2";
  if (isV2) {
    if (modV2) return modV2;
    if (!initPromiseV2) {
      importScripts("wasm/rnanvil_v2.js?v=" + ASSET_VER);
      initPromiseV2 = self.createRNAnvilV2Module({
        locateFile: (p) => "wasm/" + p + "?v=" + ASSET_VER,
      }).then((m) => {
        modV2 = m;
        return m;
      }).catch((e) => {
        initPromiseV2 = null;
        throw e;
      });
    }
    return initPromiseV2;
  }
  if (modV1) return modV1;
  if (!initPromiseV1) {
    importScripts("wasm/rnanvil.js?v=" + ASSET_VER);
    initPromiseV1 = self.createRNAnvilModule({
      locateFile: (p) => "wasm/" + p + "?v=" + ASSET_VER,
    }).then((m) => {
      modV1 = m;
      return m;
    }).catch((e) => {
      initPromiseV1 = null;
      throw e;
    });
  }
  return initPromiseV1;
}

function callJson(mod, fnName, argTypes, args) {
  const ptr = mod.ccall(fnName, "string", argTypes, args);
  return JSON.parse(ptr || "{}");
}

self.onmessage = async function (ev) {
  const msg = ev.data || {};
  try {
    if (msg.type === "init") {
      const m = await ensureModule("Vienna");
      const info = callJson(m, "rnanvil_info_json", [], []);
      self.postMessage({ type: "ready", info: info });
      return;
    }
    if (msg.type === "eval") {
      const puzzle = msg.puzzle || {};
      const m = await ensureModule(puzzle.folder || "Vienna");
      const res = callJson(
        m,
        "rnanvil_eval_json",
        ["string", "string"],
        [JSON.stringify(puzzle), String(msg.seq || "")]
      );
      self.postMessage({ type: "eval_result", result: res });
      return;
    }
    if (msg.type === "solve") {
      const puzzle = msg.puzzle || {};
      self.postMessage({
        type: "status",
        text: puzzle.folder === "Vienna2" ? "Loading Vienna2 WASM module..." : "Initializing solver...",
      });
      const m = await ensureModule(puzzle.folder || "Vienna");
      self.postMessage({ type: "status", text: "Solving..." });
      const rawInit = Array.isArray(msg.init_seqs) ? msg.init_seqs : (msg.initSeq ? [msg.initSeq] : []);
      const init = rawInit.map(String).filter(Boolean).slice(0, 12);
      const opts = {
        seconds: Number(msg.seconds || 15), seed: Number(msg.seed || 0),
        worker_id: Number(msg.worker_id || 0), init_seqs: init,
        polish_only: !!msg.polish_only, run_finishers: msg.run_finishers !== false,
        relay_waves: Number(msg.relay_waves || 1),
      };
      if (msg.pool && typeof msg.pool === "object") opts.pool = msg.pool;
      const json = JSON.stringify(puzzle);
      const res = m._rnanvil_solve_v2_json
        ? callJson(m, "rnanvil_solve_v2_json", ["string", "string"], [json, JSON.stringify(opts)])
        : callJson(m, m._rnanvil_solve_seeded_json ? "rnanvil_solve_seeded_json" : "rnanvil_solve_json",
            ["string", "number", "number", "string"], [json, opts.seconds, opts.seed, init[0] || ""]);
      self.postMessage({ type: "solve_result", result: res });
      return;
    }
  } catch (err) {
    self.postMessage({
      type: "error",
      error: err && err.message ? err.message : String(err),
    });
  }
};
