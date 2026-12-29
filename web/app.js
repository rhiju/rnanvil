/* RNAnvil Web UI Controller */
"use strict";

(function () {
  const $ = (id) => document.getElementById(id);

  // The Stage box flips between sw_omni_ls / sw_omni_helix several times a
  // second during a solve, which reads as flicker. Hold each value on screen
  // for STAGE_HOLD_MS; terminal writes (starting/done/stopped/reset) jump the
  // queue so the final state is never a stale held value.
  const STAGE_HOLD_MS = 500;
  let stageShown = "", stagePending = null, stageTimer = 0, stageLast = 0;
  function setStage(text, force) {
    if (force) {
      clearTimeout(stageTimer);
      stageTimer = 0;
      stagePending = null;
      stageShown = text;
      stageLast = performance.now();
      $("mStage").textContent = text;
      return;
    }
    if (text === stageShown) return;
    stagePending = text;
    if (stageTimer) return;
    const wait = Math.max(0, STAGE_HOLD_MS - (performance.now() - stageLast));
    stageTimer = setTimeout(() => {
      stageTimer = 0;
      if (stagePending === null) return;
      stageShown = stagePending;
      stagePending = null;
      stageLast = performance.now();
      $("mStage").textContent = stageShown;
    }, wait);
  }
  const ASSET_VER = "2.5.0-ui1";

  function createRNAnvilWorker() {
    if (window.__RNANVIL_STANDALONE__ && typeof window.__RNANVIL_STANDALONE__.createWorker === "function") {
      return window.__RNANVIL_STANDALONE__.createWorker();
    }
    return new Worker("worker.js?v=" + ASSET_VER);
  }

  function formatWasmStatus(info) {
    const ver = (info && info.version) ? info.version : "WASM";
    const engs = (info && info.engines) ? info.engines.join(", ") : "ready";
    const mode = window.__RNANVIL_STANDALONE__ ? " · standalone" : "";
    return `${ver} · ${engs} (+ Vienna2 2.4.9 lazy)${mode}`;
  }

  function fmtEvals(n) {
    const v = Number(n || 0);
    return v >= 1000 ? (v / 1000).toFixed(1) + "k" : String(v);
  }

  function renderWorkerStrip(workers, bestWi) {
    const el = $("workerStrip");
    if (!el) return;
    if (!workers || !workers.length) {
      el.classList.add("hidden");
      el.innerHTML = "";
      return;
    }
    el.classList.remove("hidden");
    el.innerHTML = workers.map((w, wi) => {
      const cls = w.solved ? "wchip wchip-done" : (wi === bestWi ? "wchip wchip-best" : "wchip");
      const bpTxt = (w.bp === null || w.bp === undefined) ? "…" : `bp=${w.bp}`;
      // "sw_omni_helix" doesn't fit a half-width chip; the Stage box above
      // carries the full name.
      const stg = (w.stage || "init").replace(/^sw_omni_/, "");
      return `<span class="${cls}">w${wi} s=${w.seed}: ${stg} ${bpTxt} ${fmtEvals(w.evals)}</span>`;
    }).join("");
  }

  let worker = null;
  let extraWorkers = [];
  let runGen = 0;
  let running = false;
  let solveStart = 0;
  let solveBudget = 20;
  let tickTimer = null;
  let lastResult = null;
  let extraStates = []; // [{type, secstruct, site, concentration, fold_version}]
  let poolState = null;

  function stopExtraWorkers() {
    for (const w of extraWorkers) {
      try { w.terminate(); } catch (_) {}
    }
    extraWorkers = [];
  }

  const ENGINE_NOTES = {
    Vienna: 'Patched ViennaRNA 1.8.5 (<code>dangles=1</code>) supports single-state and multi-state aptamer switches (<code>-4.86 kcal/mol</code>).',
    Vienna2: 'ViennaRNA 2.4.9 (<code>dangles=2</code>, energies identical to the game\'s 2.1.9). Loaded lazily via <code>rnanvil_v2.wasm</code>; supports single-state and multi-state aptamer switches (<code>-4.86 kcal/mol</code>).',
    EternaFold: 'Exact in-process EternaFold Viterbi using embedded <code>EternaFoldParams.v1</code> (BSD-3).',
    EternaFoldThreshknot: 'EternaFold posteriors + ThreshKnot (<code>θ=0.15</code>, <code>max_iter=3</code>, <code>min_len_helix=2</code>) supporting crossing pseudoknots, accelerated by exact Pearlmutter adjoint inside–outside.',
    LinearFoldE: 'In-process LinearFoldE (<code>beam=100</code>, sharp turns off, EternaFold weights).',
  };

  function setStatusPill(text, cls) {
    const el = $("resultBadge");
    el.textContent = text;
    el.className = "status-pill" + (cls ? " " + cls : "");
  }

  function spawnWorker() {
    if (worker) {
      try { worker.terminate(); } catch (_) {}
    }
    worker = createRNAnvilWorker();
    worker.onmessage = handleWorkerMessage;
    worker.onerror = (err) => {
      running = false;
      stopTick();
      setButtonsRunning(false);
      setStatusPill("Worker Error", "status-err");
      showReasons([err.message || "Unexpected Web Worker error"]);
    };
    worker.postMessage({ type: "init" });
  }

  function handleWorkerMessage(ev) {
    const msg = ev.data || {};
    if (msg.type === "ready") {
      $("wasmStatus").textContent = formatWasmStatus(msg.info);
      return;
    }
    if (msg.type === "status") {
      setStage(msg.text);
      if (poolState && poolState.workers[0]) {
        poolState.workers[0].stage = msg.text;
        renderWorkerStrip(poolState.workers, 0);
      }
      return;
    }
    if (msg.type === "progress") {
      $("mBp").textContent = String(msg.bp);
      $("mGap").textContent = Number(msg.gap || 0).toFixed(2);
      $("mEvals").textContent = String(msg.evals);
      $("mTime").textContent = Number(msg.elapsed_s || 0).toFixed(2) + "s";
      setStage(msg.stage || "search");
      if (poolState && poolState.workers[0]) {
        Object.assign(poolState.workers[0], {
          stage: msg.stage || "search",
          bp: Number(msg.bp),
          gap: Number(msg.gap || 0),
          evals: Number(msg.evals || 0),
        });
        renderWorkerStrip(poolState.workers, 0);
      }
      if (msg.best_seq) {
        $("outputSeq").value = msg.best_seq;
        updateCopyButtons(true);
        drawSetSequence(msg.best_seq);
      }
      const pct = Math.min(98, (Number(msg.elapsed_s || 0) / Math.max(1, solveBudget)) * 100);
      $("progressFill").style.width = pct.toFixed(1) + "%";
      return;
    }
    if (msg.type === "eval_result") {
      renderResult(msg.result, false);
      return;
    }
    if (msg.type === "solve_result") {
      running = false;
      stopTick();
      setButtonsRunning(false);
      renderResult(msg.result, true);
      return;
    }
    if (msg.type === "error") {
      running = false;
      stopTick();
      setButtonsRunning(false);
      setStatusPill("Error", "status-err");
      showReasons([msg.error || "Unknown error"]);
    }
  }

  function startTick() {
    stopTick();
    tickTimer = setInterval(() => {
      if (!running) return;
      const dt = (performance.now() - solveStart) / 1000;
      $("mTime").textContent = dt.toFixed(1) + "s";
      const pct = Math.min(99, (dt / Math.max(1, solveBudget)) * 100);
      $("progressFill").style.width = pct.toFixed(1) + "%";
    }, 250);
  }

  function stopTick() {
    if (tickTimer) {
      clearInterval(tickTimer);
      tickTimer = null;
    }
  }

  function setButtonsRunning(isRun) {
    $("btnSolve").disabled = isRun;
    $("btnEval").disabled = isRun;
    $("btnStop").classList.toggle("hidden", !isRun);
  }

  function updateCopyButtons(enabled) {
    $("btnCopySeq").disabled = !enabled;
    $("btnCopyFasta").disabled = !enabled;
    $("btnDownloadJson").disabled = !enabled || !lastResult;
  }

  function checkBalance(ss) {
    const pairs = { ")": "(", "]": "[", "}": "{", ">": "<" };
    const openers = new Set(["(", "[", "{", "<"]);
    const stks = {};
    let nPairs = 0;
    for (let i = 0; i < ss.length; i++) {
      const c = ss[i];
      if (c === ".") continue;
      if (openers.has(c) || (c >= "a" && c <= "z")) {
        (stks[c] = stks[c] || []).push(i);
      } else if (pairs[c] || (c >= "A" && c <= "Z")) {
        const op = pairs[c] || c.toLowerCase();
        if (!stks[op] || !stks[op].length) return { ok: false, err: `Unmatched '${c}' at position ${i + 1}` };
        stks[op].pop();
        nPairs++;
      } else {
        return { ok: false, err: `Invalid character '${c}' at position ${i + 1}` };
      }
    }
    for (const [op, arr] of Object.entries(stks)) {
      if (arr.length) return { ok: false, err: `Unclosed '${op}' at position ${arr[0] + 1}` };
    }
    return { ok: true, pairs: nPairs };
  }

  function updateStructMeta() {
    const ss = ($("targetStruct").value || "").replace(/\s+/g, "");
    const chk = checkBalance(ss);
    $("structMeta").textContent = `L=${ss.length} · ${chk.ok ? chk.pairs + " pairs" : "invalid"}`;
    $("structError").textContent = ss.length === 0 ? "" : (chk.ok ? "" : chk.err);
  }

  function syncConstraintsFromInputs() {
    const parts = [];
    const nStates = Math.max(1, extraStates.length);
    for (let k = 0; k < nStates; k++) parts.push("SHAPE", String(k));
    const maxGC = $("maxGC").value.trim();
    const minGU = $("minGU").value.trim();
    const minAU = $("minAU").value.trim();
    if (maxGC !== "") parts.push("GC", maxGC);
    if (minGU !== "") parts.push("GU", minGU);
    if (minAU !== "") parts.push("AU", minAU);
    $("rawConstraints").value = parts.join(",");
  }

  function parseConstraintsIntoInputs(raw) {
    $("maxGC").value = "";
    $("minGU").value = "";
    $("minAU").value = "";
    const toks = (raw || "").split(",").map((s) => s.trim()).filter(Boolean);
    for (let i = 0; i + 1 < toks.length; i += 2) {
      if (toks[i] === "GC") $("maxGC").value = toks[i + 1];
      if (toks[i] === "GU") $("minGU").value = toks[i + 1];
      if (toks[i] === "AU") $("minAU").value = toks[i + 1];
    }
  }

  function renderStatesEditor() {
    const box = $("statesContainer");
    box.innerHTML = "";
    $("stateCountBadge").textContent = extraStates.length >= 2
      ? `(${extraStates.length} states)`
      : (extraStates.length === 1 && extraStates[0].type === "aptamer" ? "(1 aptamer state)" : "(single state)");
    extraStates.forEach((st, idx) => {
      const div = document.createElement("div");
      div.className = "state-card";
      // Stored/JSON site indices are 0-based; display 1-based (Eterna convention).
      const siteStr = (Array.isArray(st.site) ? st.site : []).map((x) => x + 1).join(",");
      div.innerHTML = `
        <div class="state-card-head">
          <span>State ${idx + 1}</span>
          <button type="button" class="btn btn-ghost btn-sm" data-rm="${idx}">Remove</button>
        </div>
        <div class="row-3">
          <div class="field">
            <label>Type</label>
            <select data-field="type" data-idx="${idx}">
              <option value="single" ${st.type === "single" ? "selected" : ""}>single</option>
              <option value="aptamer" ${st.type === "aptamer" ? "selected" : ""}>aptamer</option>
            </select>
          </div>
          <div class="field">
            <label>Site (nt positions, 1-based)</label>
            <input type="text" class="mono" data-field="site" data-idx="${idx}" value="${siteStr}" placeholder="e.g. 6,7,8,21,22,23" />
          </div>
          <div class="field">
            <label>Concentration</label>
            <input type="number" data-field="concentration" data-idx="${idx}" value="${st.concentration || 10000}" />
          </div>
        </div>
        <div class="field" style="margin-bottom:0">
          <label>Structure</label>
          <input type="text" class="mono" data-field="secstruct" data-idx="${idx}" value="${st.secstruct || ""}" />
        </div>`;
      box.appendChild(div);
    });
    box.querySelectorAll("[data-rm]").forEach((btn) => {
      btn.onclick = () => {
        extraStates.splice(Number(btn.dataset.rm), 1);
        renderStatesEditor();
        syncConstraintsFromInputs();
      };
    });
    box.querySelectorAll("[data-field]").forEach((el) => {
      el.oninput = el.onchange = () => {
        const i = Number(el.dataset.idx);
        const f = el.dataset.field;
        if (f === "site") {
          // Display input is 1-based (Eterna convention); stored/JSON wire form is 0-based (reject <= 0).
          extraStates[i].site = el.value.split(/[\s,]+/).filter(Boolean).map(Number).filter((x) => !Number.isNaN(x)).map((x) => x - 1).filter((x) => x >= 0);
        } else if (f === "concentration") {
          extraStates[i].concentration = Number(el.value || 10000);
        } else {
          extraStates[i][f] = el.value.trim();
          if (i === 0 && f === "secstruct") {
            $("targetStruct").value = extraStates[0].secstruct;
            updateStructMeta();
          }
        }
        refreshDraw();
      };
    });
  }

  // A real Eterna puzzle gets a link back to its page, crediting the player who
  // built it. Opens in a new tab so an in-progress solve is never interrupted.
  function updateEternaCredit(p) {
    const el = $("eternaCredit");
    if (!el) return;
    const id = String((p && p.puzzle_id) || $("puzzleTitle").value || "").trim();
    if (!/^\d+$/.test(id)) { el.classList.add("hidden"); el.textContent = ""; return; }
    el.innerHTML = "";
    const title = (p && p.title && !/^\d+$/.test(String(p.title))) ? String(p.title) : "";
    const author = (p && p.author) ? String(p.author) : "";
    if (title || author) {
      const by = document.createElement("span");
      by.className = "by";
      by.textContent = (title ? "\u201c" + title + "\u201d" : "Puzzle " + id)
        + (author ? " by " + author : "") + " \u00b7 ";
      el.appendChild(by);
    }
    const a = document.createElement("a");
    a.href = "https://eternagame.org/puzzles/" + encodeURIComponent(id);
    a.target = "_blank";
    a.rel = "noopener noreferrer";
    a.textContent = "open on eternagame.org \u2197";
    el.appendChild(a);
    el.classList.remove("hidden");
  }

  // Four controls can each load a puzzle: the preset dropdown, the Eterna ID
  // box, the offline library search, and the CSV/JSON import. Whichever one is
  // used, the other three must stop claiming to hold the current puzzle --
  // otherwise the dropdown still reads "Switch 2-state ..." while the panel
  // below shows The Founder. Every load clears all four here, and the caller
  // re-asserts its own afterwards, so exactly one of them is ever filled in.
  const LIB_MSG_DEFAULT = ($("libMsg") || {}).textContent || "";

  function clearPuzzleSources() {
    const ps = $("presetSelect"); if (ps) ps.value = "";
    const ei = $("eternaId"); if (ei) ei.value = "";
    const em = $("eternaMsg"); if (em) em.textContent = "";
    const ls = $("libSearch"); if (ls) ls.value = "";
    const lr = $("libResults"); if (lr) { lr.classList.add("hidden"); lr.innerHTML = ""; }
    // Where the fetch box is hidden, the gating block below owns this line and
    // explains why live lookup is unavailable; do not overwrite it with the
    // generic hint. (The startup preset load runs after that block.)
    const lm = $("libMsg"); if (lm && ETERNA_CORS_OK) lm.textContent = LIB_MSG_DEFAULT;
    const im = $("importText"); if (im) im.value = "";
    const ims = $("importMsg"); if (ims) ims.textContent = "";
  }

  function loadPuzzleObject(p) {
    clearPuzzleSources();
    $("puzzleTitle").value = p.puzzle_id || p.title || "custom";
    updateEternaCredit(p);
    $("engineSelect").value = p.folder || "Vienna";
    $("engineNote").innerHTML = ENGINE_NOTES[$("engineSelect").value] || "";
    $("targetStruct").value = p.structure || "";
    $("rawConstraints").value = p.constraints || "SHAPE,0";
    parseConstraintsIntoInputs(p.constraints || "");
    $("locksInput").value = p.locks || "";
    $("beginSeqInput").value = p.begin_sequence || "";
    extraStates = [];
    if (p.states) {
      try {
        const parsed = typeof p.states === "string" ? JSON.parse(p.states) : p.states;
        if (Array.isArray(parsed) && parsed.length) {
          extraStates = parsed.map((s) => ({
            type: s.type || "single",
            secstruct: s.secstruct || p.structure || "",
            site: s.site || [],
            concentration: s.concentration || 10000,
            fold_version: s.fold_version || 2,
          }));
        }
      } catch (_) {}
    }
    $("switchPanel").open = extraStates.length > 1;
    $("constraintPanel").open = Boolean((p.constraints || "").match(/GC|GU|AU/) || (p.locks || "").includes("x"));
    const ssLen = (p.structure || "").length;
    const isConEF = (p.folder === "EternaFold" && Boolean((p.constraints || "").match(/GC|GU|AU/)));
    if (extraStates.length >= 3) $("secondsInput").value = "60";
    else if (ssLen >= 60 || isConEF) $("secondsInput").value = "25";
    else $("secondsInput").value = "20";
    renderStatesEditor();
    updateStructMeta();
    resetRunPanel();
    refreshDraw(true);
  }

  // Everything a previous run left on screen. loadPuzzleObject() used to clear
  // only the sequence box, so a newly fetched puzzle inherited the old progress
  // bar, metrics and worker chips and read as if it were already solved.
  function resetRunPanel() {
    $("outputSeq").value = "";
    $("pairPills").innerHTML = "";
    $("reasonsBox").classList.add("hidden");
    $("reasonsBox").innerHTML = "";
    $("statesTableWrap").classList.add("hidden");
    $("statesTableBody").innerHTML = "";
    $("alignmentWrap").classList.add("hidden");
    $("alignmentView").innerHTML = "";
    $("progressFill").style.width = "0%";
    $("progressFill").classList.remove("done");
    ["mBp", "mGap", "mEvals", "mTime"].forEach((id) => { $(id).textContent = "\u2014"; });
    setStage("\u2014", true);
    $("workerStrip").classList.add("hidden");
    $("workerStrip").innerHTML = "";
    poolState = null;
    setStatusPill("Ready", "");
    updateCopyButtons(false);
    lastResult = null;
    dMode = "target";
    cancelPreview();
  }

  function buildPuzzlePayload() {
    const structure = ($("targetStruct").value || "").replace(/\s+/g, "");
    const chk = checkBalance(structure);
    if (!structure) throw new Error("Target structure is empty.");
    if (!chk.ok) throw new Error(chk.err);
    const folder = $("engineSelect").value;
    const puzzle = {
      puzzle_id: ($("puzzleTitle").value || "custom").trim(),
      title: ($("puzzleTitle").value || "custom").trim(),
      folder: folder,
      structure: structure,
      constraints: ($("rawConstraints").value || "SHAPE,0").trim(),
      locks: ($("locksInput").value || "").replace(/\s+/g, ""),
      begin_sequence: ($("beginSeqInput").value || "").replace(/\s+/g, "").toUpperCase(),
      states: "",
    };
    if (extraStates.length) {
      const cleanStates = extraStates.map((s, idx) => {
        const obj = { type: s.type || "single", secstruct: (s.secstruct || (idx === 0 ? structure : "")).replace(/\s+/g, "") };
        if (obj.type === "aptamer") {
          obj.site = Array.isArray(s.site) ? s.site : [];
          obj.concentration = Number(s.concentration || 10000);
          obj.fold_version = Number(s.fold_version || 2);
        }
        return obj;
      });
      puzzle.states = JSON.stringify(cleanStates);
    }
    return puzzle;
  }

  function showReasons(reasons) {
    const box = $("reasonsBox");
    if (!reasons || !reasons.length) {
      box.classList.add("hidden");
      box.innerHTML = "";
      return;
    }
    box.classList.remove("hidden");
    box.textContent = reasons.join(" · ");
  }

  function renderAlignment(targets, preds) {
    const wrap = $("alignmentWrap");
    const view = $("alignmentView");
    if (!targets.length || !preds.length) {
      wrap.classList.add("hidden");
      return;
    }
    wrap.classList.remove("hidden");
    const W = 60;
    let html = "";
    targets.forEach((tgt, si) => {
      const pr = preds[si] || "";
      if (targets.length > 1) html += `<div style="color:#ffd166;margin:6px 0 4px;font-weight:700">State ${si + 1}</div>`;
      for (let off = 0; off < tgt.length; off += W) {
        const tChunk = tgt.slice(off, off + W);
        const pChunk = pr.slice(off, off + W);
        let pHtml = "";
        for (let i = 0; i < tChunk.length; i++) {
          const ok = pChunk[i] === tChunk[i];
          const ch = pChunk[i] || " ";
          pHtml += `<span class="${ok ? "aln-ok" : "aln-bad"}">${ch}</span>`;
        }
        const label = String(off + 1).padStart(4, " ");
        html += `<div class="aln-block">` +
          `<div><span class="aln-lbl">${label}</span><span class="aln-seq">${tChunk}</span></div>` +
          `<div><span class="aln-lbl">pred</span>${pHtml}</div>` +
          `</div>`;
      }
    });
    view.innerHTML = html;
  }

  function renderResult(res, isSolve) {
    lastResult = res;
    cancelPreview();
    const solved = Boolean(res.solved);
    setStatusPill(solved ? "SOLVED" : (isSolve ? "UNSOLVED" : "FAIL"), solved ? "status-ok" : "status-err");
    $("progressFill").style.width = solved ? "100%" : $("progressFill").style.width;
    $("progressFill").classList.toggle("done", solved);
    $("mBp").textContent = String(res.bp ?? "—");
    $("mGap").textContent = res.gap !== undefined ? Number(res.gap).toFixed(2) : "—";
    if (res.evals !== undefined) $("mEvals").textContent = String(res.evals);
    if (res.elapsed_s !== undefined) $("mTime").textContent = Number(res.elapsed_s).toFixed(3) + "s";
    setStage(res.stage || (isSolve ? "done" : "eval"), true);

    if (res.sequence) $("outputSeq").value = res.sequence;
    updateCopyButtons(Boolean($("outputSeq").value));

    const pills = $("pairPills");
    pills.innerHTML = "";
    if (res.gc !== undefined) {
      [["GC", res.gc], ["GU", res.gu], ["AU", res.au]].forEach(([k, v]) => {
        const sp = document.createElement("span");
        sp.className = "pill";
        sp.textContent = `${k}: ${v}`;
        pills.appendChild(sp);
      });
    }

    if (solved) {
      showReasons([]);
    } else {
      const rlist = (res.reasons || (res.error ? [res.error] : [])).slice();
      if (isSolve && extraStates.length > 1) {
        rlist.push("Tip: click +N next to Seed to try a fresh seed batch, or increase Parallel workers / Time budget.");
      }
      showReasons(rlist);
    }

    const preds = res.preds || [];
    const targets = extraStates.length ? extraStates.map((s) => s.secstruct) : [$("targetStruct").value.replace(/\s+/g, "")];
    const tb = $("statesTableBody");
    tb.innerHTML = "";
    if (preds.length) {
      $("statesTableWrap").classList.remove("hidden");
      preds.forEach((_, idx) => {
        const stype = extraStates[idx] ? extraStates[idx].type : "single";
        const tr = document.createElement("tr");
        const bp = res.state_bps ? res.state_bps[idx] : "—";
        const et = res.e_targets ? Number(res.e_targets[idx]).toFixed(2) : "—";
        const ep = res.e_preds ? Number(res.e_preds[idx]).toFixed(2) : "—";
        tr.innerHTML = `<td>${idx + 1}</td><td>${stype}</td><td>${bp}</td><td>${et}</td><td>${ep}</td>`;
        tb.appendChild(tr);
      });
      renderAlignment(targets, preds);
    } else {
      $("statesTableWrap").classList.add("hidden");
      $("alignmentWrap").classList.add("hidden");
    }
    refreshDraw();
  }

  function parseCsvRow(line) {
    const out = [];
    let cur = "";
    let inQ = false;
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (inQ) {
        if (c === '"') {
          if (line[i + 1] === '"') { cur += '"'; i++; }
          else inQ = false;
        } else cur += c;
      } else {
        if (c === '"') inQ = true;
        else if (c === ",") { out.push(cur); cur = ""; }
        else cur += c;
      }
    }
    out.push(cur);
    return out;
  }

  function handleImport() {
    const raw = ($("importText").value || "").trim();
    if (!raw) return;
    try {
      if (raw.startsWith("{")) {
        loadPuzzleObject(JSON.parse(raw));
        $("importMsg").textContent = "Loaded JSON puzzle.";
        return;
      }
      const lines = raw.split(/\r?\n/).filter((l) => l.trim());
      let header = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states"];
      let rowLine = lines[0];
      if (lines.length >= 2 && lines[0].includes("puzzle_id") && lines[0].includes("structure")) {
        header = parseCsvRow(lines[0]);
        rowLine = lines[1];
      }
      const vals = parseCsvRow(rowLine);
      const obj = {};
      header.forEach((h, i) => { obj[h.trim()] = vals[i] || ""; });
      if (!obj.structure) throw new Error("No structure column found.");
      loadPuzzleObject(obj);
      $("importMsg").textContent = `Loaded puzzle ${obj.puzzle_id || "row"}.`;
    } catch (err) {
      $("importMsg").textContent = "Parse error: " + (err.message || err);
    }
  }

  // ---- Load a live puzzle from eternagame.org --------------------------------

  // Accepts a bare id or any Eterna puzzle URL:
  //   16667375
  //   https://eternagame.org/puzzles/16667375
  //   https://eternagame.org/puzzles/16667375/play
  //   https://eternagame.org/game/puzzle/16667375/
  //   https://eternagame.org/get/?type=puzzle&nid=16667375
  function parseEternaRef(raw) {
    const s = (raw || "").trim();
    if (!s) return null;
    if (/^\d+$/.test(s)) return s;
    const m = s.match(/(?:[?&]nid=|\/puzzles\/|\/puzzle\/)(\d+)/);
    if (m) return m[1];
    const runs = s.match(/\d{4,}/g);         // last resort: a long digit run
    return runs ? runs[runs.length - 1] : null;
  }

  // Eterna's record -> the shape loadPuzzleObject() already understands.
  // `objective` is the same per-state JSON as the certified-puzzle `states` column.
  function eternaToPuzzleObject(p, nid) {
    return {
      puzzle_id: String(p.id || nid),
      title: p.title || "",
      folder: p.folder || "Vienna",
      structure: p.secstruct || "",
      constraints: p.constraints || "SHAPE,0",
      locks: p.locks || "",
      begin_sequence: p.beginseq || "",
      states: p.objective || "",
    };
  }

  // eternagame.org does NOT reflect arbitrary Origins - it runs a server-side
  // allowlist. Probed 2026-12-28: it returns access-control-allow-origin only for
  // localhost / 127.0.0.1 (any port, http or https) and for bare
  // https://eternagame.org. "null" (what a file:// page sends), github.io hosts and
  // every other domain get no ACAO header at all, so the browser drops the response
  // and fetch() rejects. It also sets allow-credentials, which is why a wildcard
  // could never be used here. There is no JSONP fallback either: the endpoint
  // ignores ?callback= and always returns application/json, so a <script> tag
  // cannot read it. No client-side change fixes this; say so rather than surfacing
  // a bare "Fetch failed", which reads as if the puzzle does not exist.
  const FILE_URL_NOTE = "In Terminal, cd to this folder and run  python3 -m http.server  \u2014 then open http://localhost:8000";
  const HOSTED_NOTE = "Live loading works only from localhost, eternagame.org or rhiju.github.io; use the built-in library below.";
  const IS_FILE_URL = location.protocol === "file:";

  // Whether the Eterna API will answer *this* page. Mirrors the allowlist in
  // eterna-infra -> assets/config/website/proxy/nginx.conf ($cors_header_origin):
  //
  //   "~^https://((scratch-static)\.)?eterna(game|dev)\.org$"
  //   "~^https?://(localhost|127.0.0.1|192.168.1.\d+)(:\d+)?$"
  //
  // Anywhere else gets no Access-Control-Allow-Origin header and the fetch can
  // only fail, so we hide the control instead of showing one that is dead and
  // blaming the player's browser for it. file:// sends "Origin: null", which
  // matches neither, so it is covered too. Keep this in step with that map: if
  // a host is added there, add it here or the box stays hidden for it.
  const ETERNA_CORS_OK =
    /^https:\/\/((scratch-static)\.)?eterna(game|dev)\.org$/.test(location.origin) ||
    /^https:\/\/rhiju\.github\.io$/.test(location.origin) ||
    /^https?:\/\/(localhost|127\.0\.0\.1|192\.168\.1\.\d+)(:\d+)?$/.test(location.origin);

  async function handleEternaFetch() {
    const msg = $("eternaMsg");
    const btn = $("btnFetchEterna");
    const nid = parseEternaRef($("eternaId").value);
    if (!ETERNA_CORS_OK) { msg.textContent = IS_FILE_URL ? FILE_URL_NOTE : HOSTED_NOTE; return; }
    if (!nid) {
      msg.textContent = "Enter a puzzle ID (e.g. 16667375) or an eternagame.org puzzle URL.";
      return;
    }
    btn.disabled = true;
    msg.textContent = "Fetching puzzle " + nid + "\u2026";
    try {
      // credentials:"omit" on purpose - never send the player's Eterna session
      // cookie to the API from this page. The endpoint is public.
      const r = await fetch(
        "https://eternagame.org/get/?type=puzzle&nid=" + encodeURIComponent(nid),
        { credentials: "omit" }
      );
      if (!r.ok) throw new Error("HTTP " + r.status);
      const j = await r.json();
      const p = j && j.data && j.data.puzzle;
      if (!p || !p.secstruct) throw new Error("no puzzle " + nid + " (is that ID right?)");

      const obj = eternaToPuzzleObject(p, nid);
      loadPuzzleObject(obj);
      $("eternaId").value = String(nid);   // re-assert: this is the real source

      const nStates = extraStates.length || 1;
      let note = "Loaded \u201c" + (p.title || nid) + "\u201d"
        + (p.username ? " by " + p.username : "")
        + " \u2014 L=" + (obj.structure || "").length
        + ", " + nStates + " state" + (nStates > 1 ? "s" : "")
        + ", " + obj.folder + ".";

      const avail = Array.from($("engineSelect").options).map((o) => o.value);
      if (!avail.includes(obj.folder)) {
        $("engineSelect").value = "Vienna";
        $("engineNote").innerHTML = ENGINE_NOTES.Vienna || "";
        note += "  \u26a0 " + obj.folder + " is not in the browser build (NuPACK and"
          + " LinearFoldC/V are native-CLI only), so this fell back to Vienna and the"
          + " result will NOT match Eterna.";
      }
      // Multi-state switches work in the browser on Vienna 1.8.5 and Vienna2.
      // Anything else would just report UNSOLVED, which reads as a bad design
      // rather than an unsupported engine, so say so.
      if (nStates > 1 && obj.folder !== "Vienna" && obj.folder !== "Vienna2") {
        note += "  \u26a0 This build solves multi-state switches on Vienna 1.8.5 and"
          + " Vienna2 only, so a " + obj.folder + " switch here will just report"
          + " UNSOLVED. Use the native CLI to check this one.";
      }
      msg.textContent = note;
    } catch (err) {
      msg.textContent = "Fetch failed: " + (err.message || err)
        + ". Check the ID, and that nothing is blocking requests to eternagame.org.";
    } finally {
      btn.disabled = false;
    }
  }

  /* =======================================================================
     draw_rna-style structure viewer

     Layout is the classic "radiate" scheme (one circle per loop, straight
     ladders for helices), computed in bond-length units so the SVG viewBox
     can simply be fitted to the result. Only nested () pairs drive the
     layout; []{}<> are drawn afterwards as dashed chords, exactly the way
     forna/draw_rna handle crossing pairs.
     ======================================================================= */

  const BASE_COLORS = { A: "#f2e14c", U: "#5b8dff", G: "#ef5350", C: "#52c17a" };
  const BASE_UNKNOWN = "#d4dae3";
  // 4000 nt is the longest target in the Eterna archive, so nothing is refused
  // outright. Big structures stay cheap by dropping work rather than frames:
  // above DRAW_LETTER_MAX no <text> node is created at all (a third of the
  // elements), above DRAW_MORPH_MAX_N the layout change is applied in one jump
  // instead of tweened, and the live preview refolds less often. Tweening
  // thousands of nodes at 60 Hz is the cost here, not drawing them once.
  const DRAW_MAX_N = 4000;
  const DRAW_LETTER_MAX = 300;
  const DRAW_MORPH_MAX_N = 1200;
  const DRAW_SLOW_N = 1200;      // past here, refold for the live view less often
  const MORPH_MS = 620;

  let dHasText = true;           // per-base <text> nodes exist (short structures only)
  let dStates = [];              // [{label, ss, site:Set}]
  let dIdx = 0;
  let dMode = "target";
  let dSeq = "";
  let dLocks = "";
  let dPos = null;               // flat [x0,y0,x1,y1,...] currently displayed
  let dBonds = [];               // [[i,j,isPk]] currently displayed
  let dVB = null;                // [x,y,w,h]
  let dAnim = 0;
  let dNodeCount = -1;
  let dLive = null;              // positions actually on screen this frame
  let dVBLive = null;
  let dBondsLive = [];
  let dLastSS = null;            // skip relayout when the structure is unchanged
  let gBondsOld = null, gBonds = null, pBack = null, gBases = null;

  function pairTableOf(ss) {
    const n = ss.length;
    const pt = new Int32Array(n).fill(-1);
    const pk = [];
    const stacks = { "(": [], "[": [], "{": [], "<": [] };
    const closers = { ")": "(", "]": "[", "}": "{", ">": "<" };
    for (let i = 0; i < n; i++) {
      const c = ss[i];
      if (stacks[c]) stacks[c].push(i);
      else if (closers[c]) {
        const st = stacks[closers[c]];
        if (!st.length) continue;
        const j = st.pop();
        if (c === ")") { pt[i] = j; pt[j] = i; }
        else pk.push([j, i, true]);
      }
    }
    return { pt, pk };
  }

  // Radiate layout. Returns flat xy array in bond-length units.
  function layoutStructure(ss) {
    const n = ss.length;
    const { pt, pk } = pairTableOf(ss);
    const xy = new Float64Array(2 * n);
    const virt = new Map();                       // the -1 / n sentinel pair
    const setP = (i, px, py) => {
      if (i < 0 || i >= n) virt.set(i, [px, py]);
      else { xy[2 * i] = px; xy[2 * i + 1] = py; }
    };
    const getP = (i) => (i < 0 || i >= n) ? virt.get(i) : [xy[2 * i], xy[2 * i + 1]];

    setP(-1, 0, 0);
    setP(n, 1, 0);
    const work = [{ a: -1, b: n, dir: [0, 1] }];

    while (work.length) {
      const { a, b, dir } = work.pop();
      const pts = [a];
      const kids = [];
      let k = a + 1;
      while (k < b) {
        const q = (k >= 0 && k < n) ? pt[k] : -1;
        if (q > k && q < b) { pts.push(k, q); kids.push([k, q]); k = q + 1; }
        else { pts.push(k); k++; }
      }
      pts.push(b);
      const M = pts.length;
      if (M < 3) continue;

      const R = 1 / (2 * Math.sin(Math.PI / M));
      const [ax, ay] = getP(a), [bx, by] = getP(b);
      const h = Math.sqrt(Math.max(0, R * R - 0.25));
      const cx = (ax + bx) / 2 + dir[0] * h;
      const cy = (ay + by) / 2 + dir[1] * h;
      const thA = Math.atan2(ay - cy, ax - cx);
      const thB = Math.atan2(by - cy, bx - cx);
      const D = 2 * Math.PI / M;
      const wrap = (t) => Math.atan2(Math.sin(t), Math.cos(t));
      // step from a to b the long way round: pick the sign that lands on b
      const sgn = Math.abs(wrap(thA + (M - 1) * D - thB)) <= Math.abs(wrap(thA - (M - 1) * D - thB)) ? 1 : -1;
      for (let t = 1; t < M - 1; t++) {
        const th = thA + sgn * t * D;
        setP(pts[t], cx + R * Math.cos(th), cy + R * Math.sin(th));
      }

      for (const [p, q] of kids) {
        const [px, py] = getP(p), [qx, qy] = getP(q);
        let ox = (px + qx) / 2 - cx, oy = (py + qy) / 2 - cy;
        const on = Math.hypot(ox, oy) || 1;
        ox /= on; oy /= on;
        let s = 1;
        while (p + s < q - s && pt[p + s] === q - s) s++;
        for (let t = 1; t < s; t++) {
          setP(p + t, px + ox * t, py + oy * t);
          setP(q - t, qx + ox * t, qy + oy * t);
        }
        const ia = p + s - 1, ib = q - s + 1;
        if (ib - ia > 1) work.push({ a: ia, b: ib, dir: [ox, oy] });
      }
    }

    const bonds = [];
    for (let i = 0; i < n; i++) if (pt[i] > i) bonds.push([i, pt[i], false]);
    for (const [i, j] of pk) bonds.push([i, j, true]);
    return { xy, bonds, n };
  }

  function fitViewBox(xy) {
    let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
    for (let i = 0; i < xy.length; i += 2) {
      if (xy[i] < x0) x0 = xy[i];
      if (xy[i] > x1) x1 = xy[i];
      if (xy[i + 1] < y0) y0 = xy[i + 1];
      if (xy[i + 1] > y1) y1 = xy[i + 1];
    }
    if (!Number.isFinite(x0)) return [0, 0, 10, 6];
    const pad = 1.6;
    return [x0 - pad, y0 - pad, Math.max(1, x1 - x0 + 2 * pad), Math.max(1, y1 - y0 + 2 * pad)];
  }

  function ensureDrawNodes(n) {
    const svg = $("drawSvg");
    if (!gBonds) {
      svg.innerHTML = "";
      const NS = "http://www.w3.org/2000/svg";
      gBondsOld = document.createElementNS(NS, "g");
      gBonds = document.createElementNS(NS, "g");
      pBack = document.createElementNS(NS, "path");
      pBack.setAttribute("fill", "none");
      pBack.setAttribute("stroke", "#9aa4b4");
      pBack.setAttribute("stroke-linejoin", "round");
      pBack.setAttribute("stroke-linecap", "round");
      gBases = document.createElementNS(NS, "g");
      svg.append(gBondsOld, gBonds, pBack, gBases);
    }
    if (dNodeCount === n) return;
    const NS = "http://www.w3.org/2000/svg";
    gBases.innerHTML = "";
    // Letters can never be shown above DRAW_LETTER_MAX, so do not build them.
    dHasText = n <= DRAW_LETTER_MAX;
    const frag = document.createDocumentFragment();
    for (let i = 0; i < n; i++) {
      const g = document.createElementNS(NS, "g");
      const c = document.createElementNS(NS, "circle");
      c.setAttribute("class", "base-dot");
      if (dHasText) {
        const t = document.createElementNS(NS, "text");
        t.setAttribute("text-anchor", "middle");
        t.setAttribute("dominant-baseline", "central");
        t.setAttribute("fill", "#1b2230");
        t.setAttribute("font-family", "Helvetica, Arial, sans-serif");
        g.append(c, t);
      } else {
        g.append(c);
      }
      frag.appendChild(g);
    }
    gBases.appendChild(frag);
    dNodeCount = n;
  }

  function buildBondGroup(g, bonds) {
    const NS = "http://www.w3.org/2000/svg";
    g.innerHTML = "";
    for (const [, , isPk] of bonds) {
      const ln = document.createElementNS(NS, "line");
      ln.setAttribute("stroke", isPk ? "#8e6bbf" : "#7b8798");
      ln.setAttribute("stroke-width", isPk ? 0.1 : 0.12);
      ln.setAttribute("stroke-linecap", "round");
      if (isPk) ln.setAttribute("stroke-dasharray", "0.26 0.22");
      g.appendChild(ln);
    }
  }

  function paintBondGroup(g, bonds, pos, opacity) {
    g.setAttribute("opacity", opacity.toFixed(3));
    const kids = g.childNodes;
    for (let b = 0; b < bonds.length; b++) {
      const [i, j] = bonds[b];
      const ln = kids[b];
      if (!ln) break;
      ln.setAttribute("x1", pos[2 * i].toFixed(3));
      ln.setAttribute("y1", pos[2 * i + 1].toFixed(3));
      ln.setAttribute("x2", pos[2 * j].toFixed(3));
      ln.setAttribute("y2", pos[2 * j + 1].toFixed(3));
    }
  }

  function paintGeometry(pos, vb, tOld, tNew, oldBonds, newBonds) {
    const svg = $("drawSvg");
    svg.setAttribute("viewBox", vb.map((v) => v.toFixed(3)).join(" "));
    const n = pos.length / 2;
    let d = "";
    for (let i = 0; i < n; i++) d += (i ? "L" : "M") + pos[2 * i].toFixed(3) + " " + pos[2 * i + 1].toFixed(3) + " ";
    pBack.setAttribute("d", d);
    pBack.setAttribute("stroke-width", "0.085");
    const kids = gBases.childNodes;
    for (let i = 0; i < n; i++) {
      const g = kids[i];
      if (!g) break;
      const x = pos[2 * i], y = pos[2 * i + 1];
      g.firstChild.setAttribute("cx", x.toFixed(3));
      g.firstChild.setAttribute("cy", y.toFixed(3));
      if (dHasText) {
        g.lastChild.setAttribute("x", x.toFixed(3));
        g.lastChild.setAttribute("y", y.toFixed(3));
      }
    }
    paintBondGroup(gBondsOld, oldBonds, pos, tOld);
    paintBondGroup(gBonds, newBonds, pos, tNew);
  }

  function paintColors() {
    if (!gBases) return;
    const st = dStates[dIdx];
    const site = (st && st.site) || new Set();
    const letters = dHasText && $("drawLetters").checked;
    const kids = gBases.childNodes;
    for (let i = 0; i < dNodeCount; i++) {
      const g = kids[i];
      if (!g) break;
      const ch = (dSeq[i] || "").toUpperCase();
      const c = g.firstChild;
      c.setAttribute("r", "0.33");
      c.setAttribute("fill", BASE_COLORS[ch] || BASE_UNKNOWN);
      if (dLocks[i] === "x" || dLocks[i] === "X") {
        c.setAttribute("stroke", "#0b0f16");
        c.setAttribute("stroke-width", "0.17");
      } else if (site.has(i)) {
        c.setAttribute("stroke", "#d99a00");
        c.setAttribute("stroke-width", "0.13");
      } else {
        c.setAttribute("stroke", "rgba(27,34,48,0.22)");
        c.setAttribute("stroke-width", "0.035");
      }
      if (dHasText) {
        const t = g.lastChild;
        t.textContent = letters ? (ch || "") : "";
        t.setAttribute("font-size", "0.42");
      }
    }
  }

  function morphTo(xy, bonds, durMs) {
    const newVB = fitViewBox(xy);
    // Start from what is actually on screen, not from the last committed
    // endpoint: live previews retarget every ~0.2s, mid-tween.
    const sameLen = dLive && dLive.length === xy.length;
    const fromPos = sameLen ? Float64Array.from(dLive) : xy;
    const fromVB = sameLen && dVBLive ? dVBLive.slice() : newVB;
    const fromBonds = sameLen ? dBondsLive : [];
    buildBondGroup(gBondsOld, fromBonds);
    buildBondGroup(gBonds, bonds);
    let dur = sameLen ? (durMs === undefined ? MORPH_MS : durMs) : 0;
    if (xy.length / 2 > DRAW_MORPH_MAX_N) dur = 0;
    const t0 = performance.now();
    if (dAnim) cancelAnimationFrame(dAnim);
    dBondsLive = bonds;
    const work = new Float64Array(xy.length);
    const step = () => {
      const raw = dur ? Math.min(1, (performance.now() - t0) / dur) : 1;
      const e = raw < 0.5 ? 2 * raw * raw : 1 - Math.pow(-2 * raw + 2, 2) / 2;
      for (let k = 0; k < xy.length; k++) work[k] = fromPos[k] + (xy[k] - fromPos[k]) * e;
      const vb = [0, 1, 2, 3].map((k) => fromVB[k] + (newVB[k] - fromVB[k]) * e);
      paintGeometry(work, vb, 1 - e, e, fromBonds, bonds);
      dLive = work;
      dVBLive = vb;
      if (raw < 1) dAnim = requestAnimationFrame(step);
      else {
        dAnim = 0;
        dPos = xy; dBonds = bonds; dVB = newVB;
        gBondsOld.innerHTML = "";
      }
    };
    step();
  }

  function renderStateSeg() {
    const seg = $("drawStateSeg");
    if (dStates.length <= 1) { seg.innerHTML = ""; return; }
    seg.innerHTML = dStates.map((s, i) =>
      `<button type="button" class="seg-btn${i === dIdx ? " is-on" : ""}" data-sidx="${i}">${s.label}</button>`
    ).join("");
    seg.querySelectorAll("[data-sidx]").forEach((b) => {
      b.onclick = () => { dIdx = Number(b.dataset.sidx); refreshDraw(); };
    });
  }

  function collectDrawStates() {
    const primary = ($("targetStruct").value || "").replace(/\s+/g, "");
    if (extraStates.length) {
      return extraStates.map((s, i) => ({
        label: "State " + (i + 1) + (s.type === "aptamer" ? " ⬡" : ""),
        ss: (s.secstruct || (i === 0 ? primary : "")).replace(/\s+/g, ""),
        site: new Set(s.type === "aptamer" && Array.isArray(s.site) ? s.site : []),
      }));
    }
    return [{ label: "State 1", ss: primary, site: new Set() }];
  }

  function refreshDraw(reset, fast) {
    const msg = $("drawMsg");
    dStates = collectDrawStates();
    if (reset) dIdx = 0;
    if (dIdx >= dStates.length) dIdx = 0;
    dLocks = ($("locksInput").value || "").replace(/\s+/g, "");
    dSeq = ($("outputSeq").value || "").replace(/\s+/g, "");

    const preds = currentPreds();
    const canPred = Boolean(preds[dIdx]) || (running && dSeq.length > 0);
    const predBtn = $("drawModeSeg").querySelector('[data-mode="pred"]');
    predBtn.disabled = !canPred;
    if (!canPred && dMode === "pred") dMode = "target";
    $("drawModeSeg").querySelectorAll("[data-mode]").forEach((b) => {
      b.classList.toggle("is-on", b.dataset.mode === dMode);
    });
    renderStateSeg();

    // In Predicted mode before the first fold comes back, keep the target on
    // screen rather than blanking the panel.
    let waiting = false;
    let ss = (dStates[dIdx] || {}).ss;
    if (dMode === "pred") {
      if (preds[dIdx]) ss = preds[dIdx];
      else waiting = true;
    }
    if (dMode === "pred" && running) requestPreview();
    if (!ss) {
      if (gBases) gBases.innerHTML = "";
      if (gBonds) { gBonds.innerHTML = ""; gBondsOld.innerHTML = ""; }
      if (pBack) pBack.setAttribute("d", "");
      dNodeCount = -1; dPos = null; dBonds = []; dVB = null; dLive = null; dLastSS = null;
      msg.textContent = "Load a puzzle to draw its target structure.";
      return;
    }
    if (ss.length > DRAW_MAX_N) {
      if (gBases) gBases.innerHTML = "";
      if (gBonds) { gBonds.innerHTML = ""; gBondsOld.innerHTML = ""; }
      if (pBack) pBack.setAttribute("d", "");
      dNodeCount = -1; dPos = null; dBonds = []; dVB = null; dLive = null; dLastSS = null;
      msg.textContent = `L=${ss.length} is past the ${DRAW_MAX_N} nt drawing limit; the solver still runs normally.`;
      return;
    }

    ensureDrawNodes(ss.length);
    let bonds = dBondsLive;
    if (ss === dLastSS && dLive) {
      // same shape as what is already drawn (the common case at 5 Hz) - no relayout
      paintColors();
    } else {
      const laid = layoutStructure(ss);
      bonds = laid.bonds;
      dLastSS = ss;
      morphTo(laid.xy, bonds, fast ? PREVIEW_MORPH_MS : MORPH_MS);
      paintColors();
    }

    const nPk = bonds.filter((b) => b[2]).length;
    const nLock = (dLocks.match(/[xX]/g) || []).length;
    const nSite = (dStates[dIdx].site || new Set()).size;
    const head = dMode === "pred" ? (waiting ? "Predicted (folding\u2026)" : (running ? "Predicted \u00b7 live" : "Predicted")) : "Target";
    msg.textContent = `${head} \u00b7 L=${ss.length} \u00b7 `
      + `${bonds.length - nPk} pairs` + (nPk ? ` + ${nPk} PK` : "")
      + (nLock ? ` \u00b7 ${nLock} locked` : "")
      + (nSite ? ` \u00b7 ${nSite} aptamer-site nt` : "")
      + (dSeq ? "" : " \u00b7 no sequence yet");
  }

  function drawSetSequence(seq) {
    dSeq = (seq || "").replace(/\s+/g, "");
    paintColors();
    if (running && dSeq) {
      // let the user flip to Predicted as soon as there is something to fold
      const pb = $("drawModeSeg").querySelector('[data-mode="pred"]');
      if (pb.disabled) pb.disabled = false;
    }
    if (dMode === "pred" && running) { previewPending = dSeq; schedulePreview(); }
    if (dSeq) {
      const msg = $("drawMsg");
      msg.textContent = msg.textContent.replace(" \u00b7 no sequence yet", "");
    }
  }

  /* --- live "Predicted" preview -------------------------------------------
     The solver workers report their best sequence but not its fold, so one
     extra idle worker folds it on demand. Throttled to PREVIEW_MS, with never
     more than one fold in flight: a slow engine or a long sequence just lowers
     the refresh rate instead of queueing work up behind itself. Nothing runs
     unless the Predicted tab is actually showing. */
  const PREVIEW_MS = 200;
  const PREVIEW_MORPH_MS = 190;
  let previewWorker = null;
  let previewPreds = null;
  let previewPending = null;
  let previewBusy = false;
  let previewTimer = 0;
  let previewLast = 0;

  function currentPreds() {
    if (previewPreds) return previewPreds;
    return (lastResult && lastResult.preds) || [];
  }

  function ensurePreviewWorker() {
    if (previewWorker) return previewWorker;
    previewWorker = createRNAnvilWorker();
    previewWorker.onmessage = (ev) => {
      const m = ev.data || {};
      if (m.type === "eval_result") {
        previewBusy = false;
        const pr = (m.result && m.result.preds) || null;
        if (pr && pr.length) {
          previewPreds = pr;
          if (dMode === "pred") refreshDraw(false, true);
        }
        if (previewPending) schedulePreview();
      } else if (m.type === "error") {
        previewBusy = false;              // a bad payload must not wedge the preview
      }
    };
    previewWorker.onerror = () => { previewBusy = false; };
    previewWorker.postMessage({ type: "init" });
    return previewWorker;
  }

  function requestPreview() {
    if (!running || !dSeq) return;
    previewPending = dSeq;
    schedulePreview();
  }

  function schedulePreview() {
    if (dMode !== "pred" || previewBusy || previewTimer || !previewPending) return;
    const every = dNodeCount > DRAW_SLOW_N ? PREVIEW_MS * 4 : PREVIEW_MS;
    const wait = Math.max(0, every - (performance.now() - previewLast));
    previewTimer = setTimeout(flushPreview, wait);
  }

  function flushPreview() {
    previewTimer = 0;
    if (dMode !== "pred" || previewBusy || !previewPending) return;
    const seq = previewPending;
    previewPending = null;
    let puzzle;
    try { puzzle = buildPuzzlePayload(); } catch (_) { return; }
    previewBusy = true;
    previewLast = performance.now();
    ensurePreviewWorker().postMessage({ type: "eval", puzzle, seq });
  }

  function cancelPreview() {
    if (previewTimer) clearTimeout(previewTimer);
    previewTimer = 0;
    previewPending = null;
    previewPreds = null;
  }

  // Wire UI
  const presetSel = $("presetSelect");
  const presets = window.RNANVIL_PRESETS || [];
  presets.forEach((p, idx) => {
    const opt = document.createElement("option");
    opt.value = String(idx);
    // Credit the Eterna puzzle and its author, not just our engine blurb.
    let t = p.label;
    if (p.title) t += " \u2014 " + p.title;
    if (p.author) t += " \u00b7 by " + p.author;
    opt.textContent = t;
    presetSel.appendChild(opt);
  });
  presetSel.onchange = () => {
    const key = presetSel.value;
    const p = presets[Number(key)];
    if (!p) return;
    loadPuzzleObject(p);
    presetSel.value = key;   // loadPuzzleObject cleared it; this is the real source
  };


  // ---- Offline puzzle library -------------------------------------------
  // Two tiers so 28k puzzles cost almost nothing at startup: a small index
  // (id/title/author/folder/length) drives the search box, and the full
  // definitions stay gzipped until the moment someone opens a puzzle.
  const LIB_MAX_ROWS = 40;
  let libIndex = null, libDefs = null, libDefsPromise = null;

  async function gunzipB64(b64) {
    const bin = atob(b64);
    const raw = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) raw[i] = bin.charCodeAt(i);
    if (typeof DecompressionStream !== "function") {
      throw new Error("This browser lacks DecompressionStream('gzip').");
    }
    const st = new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"));
    return new TextDecoder("utf-8").decode(await new Response(st).arrayBuffer());
  }

  async function ensureLibIndex() {
    if (libIndex) return libIndex;
    const L = window.RNANVIL_LIB;
    if (!L || !L.indexBlob) return (libIndex = []);
    libIndex = JSON.parse(await gunzipB64(L.indexBlob));
    return libIndex;
  }

  // Split only - each line is parsed on demand, so we never build 28k objects.
  function ensureLibDefs() {
    if (libDefs) return Promise.resolve(libDefs);
    if (!libDefsPromise) {
      libDefsPromise = gunzipB64(window.RNANVIL_LIB.defsBlob).then((txt) => {
        libDefs = txt.split("\n");
        return libDefs;
      });
    }
    return libDefsPromise;
  }

  // The index is built id-ascending (build_library.py sorts by int(puzzle_id)),
  // so an exact id can be found by bisection without scanning.
  function libFindExactId(idx, idStr) {
    const target = Number(idStr);
    if (!Number.isFinite(target)) return -1;
    let lo = 0, hi = idx.length - 1;
    while (lo <= hi) {
      const mid = (lo + hi) >> 1, v = Number(idx[mid][0]);
      if (v === target) return mid;
      if (v < target) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
  }

  // Scan newest first. The index is id-ascending and the scan stops at
  // LIB_MAX_ROWS, so going forwards filled the results with puzzles from 2013
  // and nothing recent was ever reachable for a common search term.
  function libSearch(q, idx) {
    const s = q.trim().toLowerCase();
    if (!s) return [];
    const digits = /^\d+$/.test(s);
    const out = [];
    for (let i = idx.length - 1; i >= 0; i--) {
      const r = idx[i];
      let hit = false;
      if (digits) hit = String(r[0]).startsWith(s);
      else hit = String(r[1]).toLowerCase().includes(s) || String(r[2]).toLowerCase().includes(s);
      if (hit) out.push(i);
      if (out.length > LIB_MAX_ROWS + 1) break;
    }
    // A full puzzle id must always come first and must never be lost to the row
    // cap, however many newer ids happen to share it as a prefix.
    if (digits) {
      const exact = libFindExactId(idx, s);
      if (exact >= 0) {
        const at = out.indexOf(exact);
        if (at >= 0) out.splice(at, 1);
        out.unshift(exact);
      }
    }
    return out;
  }

  function renderLibResults(hits, idx) {
    const box = $("libResults");
    if (!hits.length) { box.classList.add("hidden"); box.innerHTML = ""; return; }
    box.classList.remove("hidden");
    box.innerHTML = "";
    hits.slice(0, LIB_MAX_ROWS).forEach((i) => {
      const r = idx[i];
      const b = document.createElement("button");
      b.type = "button";
      b.className = "lib-row";
      const t = document.createElement("span");
      t.className = "lib-title";
      t.textContent = r[1] || ("Puzzle " + r[0]);
      const sub = document.createElement("span");
      sub.className = "lib-sub";
      sub.textContent = `${r[0]} \u00b7 by ${r[2] || "?"} \u00b7 ${r[3]} \u00b7 L=${r[4]}`;
      b.appendChild(t); b.appendChild(sub);
      b.onclick = () => openLibPuzzle(i);
      box.appendChild(b);
    });
    if (hits.length > LIB_MAX_ROWS) {
      const m = document.createElement("div");
      m.className = "lib-more";
      m.textContent = `\u2026 more matches, keep typing to narrow`;
      box.appendChild(m);
    }
  }

  // Inverse of pack_def() in build_library.py, which leaves out anything the
  // index row or the structure already determines. The two must change together:
  // a wrong default here would silently alter the puzzle, not fail.
  function unpackLibDef(row, d) {
    const s = d.structure, n = s.length;
    // The two blobs are matched by position only, so check what we can.
    if (n !== row[4]) throw new Error("library index and definitions are out of step");
    return {
      puzzle_id: String(row[0]),
      title: row[1],
      author: row[2],
      folder: row[3],
      structure: s,
      constraints: d.constraints === undefined ? "SHAPE,0" : d.constraints,
      locks: d.locks === undefined ? "o".repeat(n) : d.locks,
      begin_sequence: d.begin_sequence === undefined ? "A".repeat(n) : d.begin_sequence,
      states: d.states === undefined ? ""
        : d.states === 1 ? '[{"type":"pseudoknot","secstruct":"' + s + '","annotations":[]}]'
        : d.states,
    };
  }

  async function openLibPuzzle(i) {
    const msg = $("libMsg");
    try {
      // A definition has no id/title/author/folder of its own, so opening one
      // needs the index too. Ask for it here instead of assuming that the
      // search box has already loaded it.
      const row = (await ensureLibIndex())[i];
      msg.textContent = "Loading \u201c" + (row[1] || row[0]) + "\u201d\u2026";
      const lines = await ensureLibDefs();
      const p = unpackLibDef(row, JSON.parse(lines[i]));
      loadPuzzleObject(p);   // also clears the search box, results and the other sources
      msg.textContent = `Loaded ${p.title || p.puzzle_id} \u00b7 by ${p.author || "?"} \u00b7 no network used.`;
    } catch (e) {
      msg.textContent = "Could not load that puzzle: " + (e && e.message ? e.message : String(e));
    }
  }

  (function wireLibrary() {
    const L = window.RNANVIL_LIB;
    const field = $("libField");
    if (!L || !L.count) { if (field) field.classList.add("hidden"); return; }
    $("libCount").textContent = `\u00b7 ${L.count.toLocaleString()} puzzles, built ${L.built}`;
    let t = 0;
    $("libSearch").oninput = () => {
      clearTimeout(t);
      t = setTimeout(async () => {
        const idx = await ensureLibIndex();
        renderLibResults(libSearch($("libSearch").value, idx), idx);
      }, 90);
    };
  })();

  $("puzzleTitle").oninput = () => updateEternaCredit(null);
  $("btnFetchEterna").onclick = handleEternaFetch;
  if (!ETERNA_CORS_OK) {
    // The API will not answer this origin, so the control can never work here.
    // Hide it rather than show a dead button that fails with an error reading
    // as though the player's browser were at fault.
    $("btnFetchEterna").disabled = true;
    $("eternaMsg").textContent = IS_FILE_URL ? FILE_URL_NOTE : HOSTED_NOTE;
    const ef = $("eternaField");
    if (ef) ef.classList.add("hidden");
    const lm = $("libMsg");
    if (lm) {
      lm.textContent = IS_FILE_URL
        ? "Every puzzle here is built into this page \u2014 no network needed. "
          + "To look up any other puzzle by ID, serve this folder: " + FILE_URL_NOTE
        : "Every puzzle here is built into this page \u2014 no network needed. "
          + "Live lookup of newer puzzles works when served from localhost, eternagame.org or rhiju.github.io.";
    }
  }
  $("eternaId").onkeydown = (e) => {
    if (e.key === "Enter") { e.preventDefault(); handleEternaFetch(); }
  };

  $("engineSelect").onchange = () => {
    $("engineNote").innerHTML = ENGINE_NOTES[$("engineSelect").value] || "";
  };
  $("targetStruct").oninput = () => {
    updateStructMeta();
    if (extraStates.length) extraStates[0].secstruct = $("targetStruct").value.replace(/\s+/g, "");
    refreshDraw();
  };
  $("locksInput").oninput = () => refreshDraw();
  ["maxGC", "minGU", "minAU"].forEach((id) => {
    $(id).oninput = syncConstraintsFromInputs;
  });
  $("btnAddState").onclick = () => {
    if (!extraStates.length) {
      extraStates.push({ type: "single", secstruct: $("targetStruct").value.replace(/\s+/g, ""), site: [], concentration: 10000, fold_version: 2 });
    }
    extraStates.push({ type: "single", secstruct: $("targetStruct").value.replace(/\s+/g, ""), site: [], concentration: 10000, fold_version: 2 });
    renderStatesEditor();
    syncConstraintsFromInputs();
  };
  $("btnClearStates").onclick = () => {
    extraStates = [];
    renderStatesEditor();
    syncConstraintsFromInputs();
  };
  $("drawModeSeg").querySelectorAll("[data-mode]").forEach((b) => {
    b.onclick = () => { if (!b.disabled) { dMode = b.dataset.mode; refreshDraw(); } };
  });
  $("drawLetters").onchange = () => paintColors();
  $("btnDownloadSvg").onclick = () => {
    const svg = $("drawSvg").cloneNode(true);
    svg.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    svg.setAttribute("width", "1000");
    svg.setAttribute("height", "620");
    const blob = new Blob(['<?xml version="1.0" encoding="UTF-8"?>\n' + svg.outerHTML + "\n"], { type: "image/svg+xml" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `rnanvil_${($("puzzleTitle").value || "structure").trim()}_s${dIdx}_${dMode}.svg`;
    a.click();
    URL.revokeObjectURL(a.href);
  };

  $("btnToggleImport").onclick = () => $("importBox").classList.toggle("hidden");
  $("btnApplyImport").onclick = handleImport;

  function finishParallelRun(gen, res, winningWi, totalEvals) {
    if (!running || gen !== runGen) return;
    running = false;
    stopTick();
    setButtonsRunning(false);
    stopExtraWorkers();
    if (poolState && poolState.workers[winningWi]) {
      poolState.workers[winningWi].solved = Boolean(res.solved);
      poolState.workers[winningWi].bp = res.bp;
      poolState.workers[winningWi].stage = res.stage || "done";
      renderWorkerStrip(poolState.workers, winningWi);
    }
    if (winningWi !== 0) {
      spawnWorker();
    }
    const pool = poolState.pool.groups;
    poolState = null;
    const out = Object.assign({}, res, {
      pool,
      evals: totalEvals,
      // res.elapsed_s is the winning worker's own clock; after a relay wave that
      // starts at the handoff, not at the start of the run. Report wall time.
      elapsed_s: (performance.now() - solveStart) / 1000,
    });
    renderResult(out, true);
  }

  class ClassifiedSeedPool {
    constructor() {
      this.groups = { feasible: [], infeasible: [], surrogate: [], switch: [] };
    }

    merge(res) {
      const key = res.reasons?.length ? "infeasible" : "feasible";
      const incoming = res.pool || { [key]: [res] };
      for (const [name, group] of Object.entries(this.groups)) {
        group.push(...(incoming[name] || []).filter(x => x.sequence));
        group.sort((a, b) => a.bp - b.bp ||
          (name === "infeasible" && a.n_reasons - b.n_reasons) ||
          a.gap - b.gap ||
          (name === "switch" && a.worst_state_gap - b.worst_state_gap) ||
          a.sequence.localeCompare(b.sequence));
        this.groups[name] = group.filter((x, i) =>
          group.findIndex(y => y.sequence === x.sequence) === i).slice(0, 8);
      }
    }

    portfolio(offset, best) {
      const seeds = new Set(best ? [best] : []);
      for (let i = 0; i < 8; ++i) {
        for (const group of Object.values(this.groups)) {
          if (i < group.length) seeds.add(group[(offset + i) % group.length].sequence);
        }
      }
      return [...seeds].slice(0, 12);
    }
  }

  function launchWave(gen, puzzle, remaining) {
    const state = poolState;
    const { nWorkers, waves } = state;
    state.wave++;
    state.done = 0;
    state.waveBaseEvals += state.evals.reduce((a, b) => a + b, 0);
    state.evals.fill(0);
    state.latestStage = state.wave === 1 ? "starting" : "relay";
    const seconds = remaining / (waves - state.wave + 1);
    [worker, ...extraWorkers].forEach((w, wi) => {
      const seed = state.baseSeed + (state.wave - 1) * nWorkers + wi;
      const init = state.pool.portfolio(wi, state.bestRes?.sequence || state.initSeq);
      Object.assign(state.workers[wi], {
        seed, stage: state.latestStage, done: false, solved: false, evals: 0, bp: null, gap: null,
      });
      attachPoolHandlers(w, wi, gen, puzzle);
      w.postMessage({ type: "solve", puzzle, seconds, seed, worker_id: wi,
        initSeq: init[0] || "", init_seqs: init, polish_only: state.polish,
        run_finishers: state.wave === waves });
    });
    updatePoolHud();
  }

  function updatePoolHud() {
    if (!poolState) return;
    let totalEvals = Number(poolState.waveBaseEvals || 0);
    let bestWi = -1;
    let bestBp = Infinity;
    let bestGap = Infinity;
    for (let i = 0; i < poolState.workers.length; i++) {
      const ws = poolState.workers[i];
      totalEvals += Number(ws.evals || 0);
      if (ws.bp !== null && ws.bp !== undefined) {
        if (ws.bp < bestBp || (ws.bp === bestBp && Number(ws.gap || 0) < bestGap)) {
          bestBp = ws.bp;
          bestGap = Number(ws.gap || 0);
          bestWi = i;
        }
      }
    }
    $("mEvals").textContent = String(totalEvals);
    if (poolState.best) {
      $("mBp").textContent = String(poolState.best.bp);
      $("mGap").textContent = Number(poolState.best.gap || 0).toFixed(2);
      const liveStg = poolState.latestStage || poolState.best.stage || "search";
      const waveTag = ` wave ${poolState.wave}/${poolState.waves}`;
      setStage(`${liveStg} (${poolState.nWorkers}w${waveTag})`);
      if (poolState.best.best_seq) {
        $("outputSeq").value = poolState.best.best_seq;
        updateCopyButtons(true);
        drawSetSequence(poolState.best.best_seq);
      }
    } else if (poolState.latestStage) {
      setStage(`${poolState.latestStage} (${poolState.nWorkers}w)`);
    }
    renderWorkerStrip(poolState.workers, bestWi);
  }

  function attachPoolHandlers(w, wi, gen, puzzle) {
    w.onmessage = (ev) => {
      if (gen !== runGen || !running || !poolState) return;
      const msg = ev.data || {};
      if (msg.type === "ready") {
        if (wi === 0) {
          $("wasmStatus").textContent = formatWasmStatus(msg.info);
        }
        poolState.workers[wi].stage = "init";
        updatePoolHud();
        return;
      }
      if (msg.type === "status") {
        poolState.workers[wi].stage = msg.text;
        if (!poolState.latestStage) poolState.latestStage = msg.text;
        updatePoolHud();
        return;
      }
      if (msg.type === "progress") {
        const ws = poolState.workers[wi];
        ws.evals = Number(msg.evals || 0);
        ws.bp = Number(msg.bp);
        ws.gap = Number(msg.gap || 0);
        ws.stage = msg.stage || "search";
        poolState.evals[wi] = ws.evals;
        poolState.latestStage = ws.stage;
        const cur = { bp: ws.bp, gap: ws.gap, stage: ws.stage, best_seq: msg.best_seq || "" };
        if (!poolState.best || cur.bp < poolState.best.bp || (cur.bp === poolState.best.bp && cur.gap < poolState.best.gap)) {
          poolState.best = cur;
        }
        updatePoolHud();
        return;
      }
      if (msg.type === "solve_result") {
        const res = msg.result || {};
        const ws = poolState.workers[wi];
        ws.evals = Number(res.evals || ws.evals || 0);
        ws.bp = res.bp;
        ws.gap = Number(res.gap || 0);
        ws.stage = res.stage || "done";
        ws.done = true;
        ws.solved = Boolean(res.solved);
        poolState.evals[wi] = ws.evals;
        poolState.done += 1;
        let totalEvals = Number(poolState.waveBaseEvals || 0);
        for (const v of poolState.evals) totalEvals += v;
        poolState.pool.merge(res);
        if (res.solved) {
          finishParallelRun(gen, res, wi, totalEvals);
          return;
        }
        const prior = poolState.bestRes;
        if (!prior || (res.sequence && (!prior.sequence || res.bp < prior.bp ||
            (res.bp === prior.bp && (res.gap < prior.gap ||
             (res.gap === prior.gap && res.sequence < prior.sequence)))))) {
          poolState.bestRes = res;
        }
        if (poolState.done >= poolState.nWorkers) {
          const elapsedS = (performance.now() - solveStart) / 1000;
          const remS = solveBudget - elapsedS;
          if (poolState.wave < poolState.waves && remS >= 0.5 && !poolState.failed) {
            if (remS < 0.5 * (poolState.waves - poolState.wave)) poolState.waves = poolState.wave + 1;
            launchWave(gen, puzzle, remS);
          } else {
            finishParallelRun(gen, poolState.bestRes, 0, totalEvals);
          }
        } else {
          updatePoolHud();
        }
        return;
      }
      if (msg.type === "error") {
        poolState.failed = true;
        poolState.workers[wi].stage = "err";
        poolState.workers[wi].done = true;
        poolState.done += 1;
        if (poolState.done >= poolState.nWorkers) {
          let totalEvals = poolState.waveBaseEvals;
          for (const v of poolState.evals) totalEvals += v;
          if (poolState.bestRes) {
            finishParallelRun(gen, poolState.bestRes, 0, totalEvals);
          } else {
            running = false;
            stopTick();
            setButtonsRunning(false);
            stopExtraWorkers();
            poolState = null;
            setStatusPill("Error", "status-err");
            showReasons([msg.error || "Unknown error"]);
          }
        } else {
          updatePoolHud();
        }
      }
    };
    w.onerror = (err) => w.onmessage({ data: { type: "error", error: err.message } });
  }

  if ($("btnNextSeed")) {
    $("btnNextSeed").onclick = () => {
      const nW = Math.max(1, Number($("workersSelect").value || 1));
      $("seedInput").value = String(Number($("seedInput").value || 0) + nW);
    };
  }

  $("btnSolve").onclick = () => {
    try {
      const puzzle = buildPuzzlePayload();
      solveBudget = Math.max(1, Math.min(600, Number($("secondsInput").value || 20)));
      const seed = Number($("seedInput").value || 0);
      const initSeq = ($("initSeqInput").value || "").replace(/\s+/g, "").toUpperCase();
      const nWorkers = Math.max(1, Math.min(hw, Number($("workersSelect").value || 1)));
      stopExtraWorkers();
      runGen += 1;
      const gen = runGen;
      running = true;
      solveStart = performance.now();
      setButtonsRunning(true);
      setStatusPill("Running", "status-run");
      $("progressFill").classList.remove("done");
      $("progressFill").style.width = "2%";
      showReasons([]);
      $("mBp").textContent = "…";
      $("mGap").textContent = "…";
      $("mEvals").textContent = "0";
      setStage(nWorkers > 1 ? `starting (${nWorkers}w)` : "starting", true);
      startTick();
      const workersMeta = Array.from({ length: nWorkers }, (_, wi) => ({
        seed: seed + wi, stage: "starting", bp: null, gap: null, evals: 0, done: false, solved: false,
      }));
      const auto = solveBudget < 16 ? 1 : solveBudget <= 60 ? 2 : solveBudget <= 180 ? 3 : 4;
      const waves = Math.min(Math.floor(solveBudget * 2), Number($("wavesSelect").value) || auto);
      poolState = {
        nWorkers, done: 0, evals: new Array(nWorkers).fill(0), waveBaseEvals: 0,
        wave: 0, waves, baseSeed: seed, initSeq, polish: !!initSeq && $("polishOnly").checked,
        pool: new ClassifiedSeedPool(),
        best: null, bestRes: null, latestStage: "", workers: workersMeta,
      };
      for (let wi = 1; wi < nWorkers; wi++) extraWorkers.push(createRNAnvilWorker());
      launchWave(gen, puzzle, solveBudget);
    } catch (err) {
      setStatusPill("Invalid", "status-err");
      showReasons([err.message || String(err)]);
    }
  };

  $("btnEval").onclick = () => {
    try {
      const puzzle = buildPuzzlePayload();
      const seq = ($("initSeqInput").value || $("outputSeq").value || "").replace(/\s+/g, "").toUpperCase();
      if (!seq) throw new Error("Enter a sequence in Warm-start / Eval seq (or solve first).");
      setStatusPill("Evaluating…", "status-run");
      worker.onmessage = handleWorkerMessage;
      worker.postMessage({ type: "eval", puzzle, seq });
    } catch (err) {
      setStatusPill("Invalid", "status-err");
      showReasons([err.message || String(err)]);
    }
  };

  $("btnStop").onclick = () => {
    runGen += 1;
    running = false;
    cancelPreview();
    poolState = null;
    stopTick();
    stopExtraWorkers();
    setButtonsRunning(false);
    setStatusPill("Stopped", "");
    setStage("stopped", true);
    spawnWorker();
  };

  $("btnCopySeq").onclick = async () => {
    try {
      await navigator.clipboard.writeText($("outputSeq").value);
      $("copyMsg").textContent = "Copied sequence!";
      setTimeout(() => ($("copyMsg").textContent = ""), 1800);
    } catch (_) {
      $("outputSeq").select();
      document.execCommand("copy");
    }
  };

  $("btnCopyFasta").onclick = async () => {
    const id = ($("puzzleTitle").value || "rnanvil_design").trim();
    const fasta = `>${id}\n${$("outputSeq").value}\n`;
    try {
      await navigator.clipboard.writeText(fasta);
      $("copyMsg").textContent = "Copied FASTA!";
      setTimeout(() => ($("copyMsg").textContent = ""), 1800);
    } catch (_) {}
  };

  $("btnDownloadJson").onclick = () => {
    if (!lastResult) return;
    const blob = new Blob([JSON.stringify(lastResult, null, 2) + "\n"], { type: "application/json" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `rnanvil_${lastResult.puzzle_id || "result"}.json`;
    a.click();
    URL.revokeObjectURL(a.href);
  };

  const hw = Math.min(16, navigator.hardwareConcurrency || 8);
  for (let i = 1; i <= hw; i++) $("workersSelect").add(new Option(i, i));
  $("workersSelect").value = hw >= 4 ? "4" : (hw >= 2 ? "2" : "1");
  function syncPolish() {
    const box = $("polishOnly");
    box.disabled = !$("initSeqInput").value.trim();
    if (box.disabled) box.checked = false;
  }
  $("initSeqInput").addEventListener("input", syncPolish);
  syncPolish();
  if (presets.length) {
    loadPuzzleObject(presets[0]);
    presetSel.value = "0";   // the boot puzzle is preset 0; say so in the dropdown
  }
  spawnWorker();
})();
