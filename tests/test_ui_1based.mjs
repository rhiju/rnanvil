#!/usr/bin/env node
// Automated regression test for 1-based UI display vs 0-based wire/JSON parity.
// Exercises app.js directly (loading presets, reading/editing state cards, re-serializing
// to the worker payload, and rendering Per-State Evaluation & Alignment views).
// Pass --live to also fetch a real aptamer puzzle (16663785) from eternagame.org.

import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import vm from "node:vm";
import { fileURLToPath } from "node:url";

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");

class MockEl {
  constructor(id = "") {
    this.id = id;
    this.value = "";
    this.textContent = "";
    this._innerHTML = "";
    this.children = [];
    this.dataset = {};
    this.style = {};
    this.disabled = false;
    this.options = [];
    this.classList = { add() {}, remove() {}, toggle() {} };
  }
  get childNodes() { return this.children; }
  get firstChild() { return this.children[0] || null; }
  get lastChild() { return this.children[this.children.length - 1] || null; }
  get innerHTML() { return this._innerHTML; }
  set innerHTML(v) {
    this._innerHTML = String(v);
    if (v === "") this.children = [];
  }
  appendChild(ch) {
    if (ch && ch.id === "frag") { this.children.push(...ch.children); ch.children = []; }
    else this.children.push(ch);
    return ch;
  }
  append(...xs) { for (const x of xs) this.appendChild(x); }
  replaceChildren(...xs) { this.children = []; this.append(...xs); }
  add(opt) { this.options.push(opt); }
  addEventListener() {}
  setAttribute() {}
  removeAttribute() {}
  getBoundingClientRect() { return { width: 400, height: 400, left: 0, top: 0 }; }
  querySelector() { return new MockEl(); }
  querySelectorAll(sel) {
    const out = [];
    const scan = (el) => {
      if (sel === "[data-field]" && el._innerHTML) {
        const re = /<(select|input)[^>]*data-field="([^"]+)"[^>]*data-idx="(\d+)"[^>]*>/g;
        let m;
        while ((m = re.exec(el._innerHTML))) {
          const inp = new MockEl();
          inp.dataset = { field: m[2], idx: m[3] };
          const vmMatch = m[0].match(/value="([^"]*)"/);
          if (vmMatch) inp.value = vmMatch[1];
          (el._fieldEls ||= []).push(inp);
          out.push(inp);
        }
      } else if (sel === "[data-rm]" && el._innerHTML) {
        const re = /data-rm="(\d+)"/g;
        let m;
        while ((m = re.exec(el._innerHTML))) {
          const btn = new MockEl();
          btn.dataset = { rm: m[1] };
          out.push(btn);
        }
      }
      for (const c of el.children) scan(c);
    };
    scan(this);
    return out;
  }
}

const fields = {};
const getEl = (id) => (fields[id] ??= new MockEl(id));
getEl("engineSelect").options = ["Vienna", "Vienna2", "EternaFold", "EternaFoldThreshknot", "LinearFoldE"].map((v) => ({ value: v }));
const createdWorkers = [];
let lastPosted = null;
class Worker {
  constructor() { createdWorkers.push(this); }
  postMessage(msg) { lastPosted = msg; }
  terminate() {}
}

const ctx = {
  document: {
    getElementById: getEl,
    createElement: (tag) => new MockEl(tag),
    createElementNS: (ns, tag) => new MockEl(tag),
    createDocumentFragment: () => new MockEl("frag"),
  },
  window: {},
  navigator: { hardwareConcurrency: 2 },
  location: { protocol: "http:", origin: "http://localhost:8000", hostname: "localhost" },
  performance: { now: () => 1000 },
  Option: class { constructor(t, v) { this.text = t; this.value = v; } },
  Worker,
  URL,
  fetch: globalThis.fetch,
  requestAnimationFrame: () => 0,
  cancelAnimationFrame: () => {},
  setInterval: () => 0, clearInterval: () => {},
  setTimeout: () => 0, clearTimeout: () => {},
  console,
};
ctx.window = ctx;

vm.runInNewContext(fs.readFileSync(path.join(ROOT, "web/presets.js"), "utf8"), ctx);
vm.runInNewContext(fs.readFileSync(path.join(ROOT, "web/app.js"), "utf8"), ctx);

const presets = ctx.RNANVIL_PRESETS;
const parseStates = (p) => {
  if (Array.isArray(p.states)) return p.states;
  if (typeof p.states === "string" && p.states.trim()) return JSON.parse(p.states);
  return [];
};
const aptPresets = presets.filter((p) => parseStates(p).some((s) => s.type === "aptamer"));
assert.ok(aptPresets.length >= 2, "expected bundled aptamer presets");

// 1. Round-trip every bundled aptamer preset with zero drift.
for (const p of aptPresets) {
  const states = parseStates(p);
  getEl("presetSelect").value = String(presets.indexOf(p));
  getEl("presetSelect").onchange();
  const cards = getEl("statesContainer").children;
  assert.equal(cards.length, states.length);

  cards.forEach((card, si) => {
    assert.ok(card.innerHTML.includes(`<span>State ${si + 1}</span>`));
    assert.ok(!card.innerHTML.includes(`<span>State 0</span>`));
    assert.ok(card.innerHTML.includes(`Site (nt positions, 1-based)`));
    assert.ok(card.innerHTML.includes(`placeholder="e.g. 6,7,8,21,22,23"`));
    const expectedDisp = (Array.isArray(states[si].site) ? states[si].site : []).map((x) => x + 1).join(",");
    const siteInp = (card._fieldEls || []).find((e) => e.dataset.field === "site");
    assert.ok(siteInp);
    assert.equal(siteInp.value, expectedDisp);
    siteInp.oninput(); // re-parse unchanged displayed string
  });

  lastPosted = null;
  getEl("workersSelect").value = "1";
  getEl("secondsInput").value = "5";
  getEl("btnSolve").onclick();
  assert.ok(lastPosted && lastPosted.puzzle);
  const wireStates = parseStates(lastPosted.puzzle);
  assert.equal(wireStates.length, states.length);
  for (let si = 0; si < states.length; si++) {
    const orig = Array.isArray(states[si].site) ? states[si].site : [];
    assert.deepEqual(wireStates[si].site || [], orig, `Preset ${p.puzzle_id} state ${si} round-trip drift`);
  }
  getEl("btnStop").onclick();
}

// 2. Typed 1-based input -> typed - 1 on wire; 0 and negatives rejected (never -1).
const swPreset = aptPresets.find((p) => parseStates(p).length >= 2);
assert.ok(swPreset);
const swStates = parseStates(swPreset);
const aptSi = swStates.findIndex((s) => s.type === "aptamer");
getEl("presetSelect").value = String(presets.indexOf(swPreset));
getEl("presetSelect").onchange();
assert.ok(getEl("drawStateSeg").innerHTML.includes("State 1"));
assert.ok(getEl("drawStateSeg").innerHTML.includes("State 2"));
assert.ok(!getEl("drawStateSeg").innerHTML.includes("State 0"));

const siteInp = getEl("statesContainer").children[aptSi]._fieldEls.find((e) => e.dataset.field === "site");
siteInp.value = "6,7,8,21,22,23";
siteInp.oninput();
lastPosted = null;
getEl("btnSolve").onclick();
assert.deepEqual(parseStates(lastPosted.puzzle)[aptSi].site, [5, 6, 7, 20, 21, 22]);
getEl("btnStop").onclick();

siteInp.value = "0, -5, 1, 14";
siteInp.oninput();
lastPosted = null;
getEl("btnSolve").onclick();
assert.deepEqual(parseStates(lastPosted.puzzle)[aptSi].site, [0, 13]);
assert.ok(!parseStates(lastPosted.puzzle)[aptSi].site.includes(-1));
getEl("btnStop").onclick();

// 3. Per-State Evaluation table and Alignment headers show 1-based State labels.
createdWorkers[createdWorkers.length - 1].onmessage({
  data: {
    type: "solve_result",
    result: {
      solved: true, bp: 0, gap: 0, evals: 2, elapsed_s: 0.01, stage: "ms20_open_sw",
      sequence: "A".repeat(swPreset.structure.length),
      preds: swStates.map((s) => s.secstruct),
      state_bps: swStates.map(() => 0),
      e_targets: swStates.map(() => -5.0),
      e_preds: swStates.map(() => -5.0),
    },
  },
});
const rows = getEl("statesTableBody").children.map((r) => r.innerHTML);
assert.ok(rows[0].startsWith("<td>1</td>"));
assert.ok(rows[1].startsWith("<td>2</td>"));
assert.ok(getEl("alignmentView").innerHTML.includes("State 1"));
assert.ok(getEl("alignmentView").innerHTML.includes("State 2"));
assert.ok(!getEl("alignmentView").innerHTML.includes("State 0"));

if (process.argv.includes("--live")) {
  const resp = await fetch("https://eternagame.org/get/?type=puzzle&nid=16663785");
  assert.ok(resp.ok);
  const apiJson = await resp.json();
  const rawObj = apiJson.data.puzzle.objective;
  const objectives = typeof rawObj === "string" ? JSON.parse(rawObj) : rawObj;
  const aptObj = objectives.find((o) => Array.isArray(o.site) && o.site.length > 0);
  const apiSite0 = aptObj.site.map(Number);
  getEl("eternaId").value = "16663785";
  await getEl("btnFetchEterna").onclick();
  const cards = getEl("statesContainer").children;
  const ci = cards.findIndex((c) => ((c._fieldEls || []).find((e) => e.dataset.field === "site")?.value || "").length > 0);
  assert.ok(ci >= 0);
  assert.equal(cards[ci]._fieldEls.find((e) => e.dataset.field === "site").value, apiSite0.map((x) => x + 1).join(","));
  lastPosted = null;
  getEl("btnSolve").onclick();
  assert.deepEqual(parseStates(lastPosted.puzzle)[ci].site, apiSite0);
  getEl("btnStop").onclick();
}

console.log(`UI_1BASED_OK (${aptPresets.length} aptamer presets round-tripped, 0-rejection + labels verified)`);
