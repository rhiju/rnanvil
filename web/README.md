# RNAnvil Web (WebAssembly)

This directory is a self-contained static web application wrapping **RNAnvil** in WebAssembly (`rnanvil.wasm` + lazy `rnanvil_v2.wasm`) using a classic Web Worker for non-blocking execution and live progress streaming.

## Included Browser Engines

| Module | Engines | Notes |
|---|---|---|
| `wasm/rnanvil.{js,wasm}` | `Vienna` (1.8.5 + EternaJS aptamer switch patch), `EternaFold`, `EternaFoldThreshknot`, `LinearFoldE` | Loaded on startup; `EternaFoldParams.v1` embedded in MEMFS |
| `wasm/rnanvil_v2.{js,wasm}` | `Vienna2` (ViennaRNA 2.4.9, single-state + aptamer switches) | Loaded lazily when `Vienna2` is selected |

Both modules bundle the full C++17 **RNAnvil Omni** solver pipeline (`solve_omni_worker`, `rnanvil-wasm-2.0-omni`):
- **Multi-state switches (`Vienna`, `Vienna2`):** fast `ms20_switch` opening → `solver_switch_omni.hpp` (C++17 port of `v2_8710065_agent_g01.py`: bipartite union-graph components, local competitor tests, lazy branch-and-bound `helix_search` with `closest_seq` preservation, decoy-pool `local_search`, `misfold_pin_escape`, `pair_polish`, 2-hop zero-fold `motif_lns_escape`, and diverse elite ILS).
- **`LinearFoldE`:** `ef_surr` (fast in-process EternaFold surrogate certified on real LinearFoldE) → `lfe_polish` (beam-aware quota-preserving repair + LNS).
- **Single-state (`Vienna`, `Vienna2`, `EternaFold`):** `ms20` + `u1` polisher (with EternaFold `stack_table` DP + quota-preserving 2-pair kind swaps) → `solver_single_omni.hpp` (`solver_c` phenotype-guided subtree crossover, `solver_d` topology-first quota restitution, rival-cut bank screening).
- **`EternaFoldThreshknot` (pseudoknots):** posterior-margin ascent + quota-preserving swaps.
- **Parallel Web Workers (`1/2/4/8`, default up to `4`):** each worker owns an isolated WASM linear memory (thread-safe on `Vienna`/`Vienna2`, zero `SharedArrayBuffer` / COOP / COEP headers required — works directly on GitHub Pages!). For tough 3-state switches like `16666893`, pick `4`–`8` workers and `60–120 s` (or re-run with a different seed).

## Verified WASM Results (`FP=0` vs Independent `Judge` + `check_design.py`)

- `wasm/rnanvil.wasm`: `1.8 MB` (`1,812,416` bytes; `rnanvil.js` `61 KB`) · `wasm/rnanvil_v2.wasm`: `1.8 MB` (`1,859,833` bytes; `rnanvil_v2.js` `61 KB`)
- **10/11 standard presets solved (`bp=0`)** in `0.001–20.535 s` (including `16644129` in `0.001 s`, `16663785` Vienna2 2-state aptamer switch in `0.002 s`, `9679831` Vienna2 2-state aptamer switch in `0.002 s`, `14254559` LinearFoldE in `0.013 s`, `9038405` Vienna 2-state switch in `1.678 s`, and `16664098` constrained EternaFold in `20.535 s`).
- **6/6 extra `Vienna2` cases solved (`bp=0`)** on unpatched ViennaRNA 2.4.9, including `16666739` (*Is Frosty Melting?*, `L=1350`, `GC<=2`) in `3.275 s` and 5 aptamer switches (`9663681`, `9685130`, `9703256`, `9663715`, `9663978`) in `0.002–0.011 s`.
- **`16666893` (3-state overlapping-aptamer stress benchmark, `L=139`):** improved from `bp=53` (v1.0) → `bp=3, gap=3.9` (`[(1,1.3),(1,1.3),(1,1.3)]`, exact Judge parity) in `89.806 s` × 4 WASM workers, and solved `bp=0` in `52.525 s` natively (`4w s=3`) with the exact same C++17 code.
- **Independent cross-audit:** `autokit_switch` `Judge` `16/16 solved PASS + 1/1 near_parity (FP=0)` and `validator/check_design.py` `13/13 PASS (fail=0)`.

> **Note:** `NuPACK` 3.0.6 requires a separate academic license and is available only in the native CLI (`rnanvil-omni`).

### Why the Vienna2 module is ViennaRNA 2.4.9

Eterna applies a ligand bonus to the one interior loop forming an aptamer site. On
ViennaRNA 2.4+ that is a soft constraint and needs no patched ViennaRNA, which is what
[`eterna-validator`](https://github.com/eternagame/eterna-validator) recommends. Natively
RNAnvil reaches it by piping to a separate `vienna2_site` process, because ViennaRNA 2.1.9
and 2.4.x cannot be linked into one address space. Emscripten has no subprocesses, so
`fold_site()` used to return `false` and **every Vienna2 aptamer state was unsolvable in
the browser** - the solver reported `UNSOLVED` with zero evaluations, which looked like a
bad design rather than a missing engine.

Building this module from 2.4.9 gives both paths in one module, with the soft constraint
linked in (`engine_src/vienna_site_sc.c` compiled with `-DVIENNA_SITE_SC_LIB`).

2.4.9 rather than 2.4.18 because `eterna-validator/engines/README.md` records that 2.4.18
"returns a different structure from the game on at least one sequence where 2.1.9, 2.4.3
and 2.4.9 agree with it". Checked before switching: 2.4.9 is identical to stock 2.1.9 on
4000 random folds (plain and ligand) and on every state of the published Vienna2 switches
16666585, 16667398 and 16663785; and the built module reproduces native ViennaRNA 2.4.9 on
400 random plain folds. `examples/sample_puzzles.csv` now carries a Vienna2 switch
(16663785) so `web/test_wasm.mjs` guards this.

## Local Preview

```bash
cd web
python3 -m http.server 8000
# Open http://localhost:8000 in any modern browser
```

## Self-Contained Single-File HTML (`rnanvil_standalone.html`)

For emailing, Slack, or offline double-clicking without a local server, **`web/rnanvil_standalone.html`** (`1.44 MiB` / `1,506,205` bytes) bundles the entire UI, presets, `rnanvil.wasm` (`Vienna` 1.8.5, `EternaFold`, `EternaFoldThreshknot`, `LinearFoldE`), and lazy `rnanvil_v2.wasm` (unpatched `ViennaRNA 2.4.9`) into a single HTML file:

- **Zero external requests / zero `fetch()`:** gzip+base64 payloads are decompressed natively via `DecompressionStream("gzip")` (Chrome 80+, Safari 16.4+, Firefox 113+) and instantiated via Emscripten's `instantiateWasm` hook — works over both `http(s)://` and `file://`.
- **Parallel Web Workers via `Blob` URLs** (with automatic single-threaded main-thread fallback if a strict `file://` policy blocks `Blob` workers).
- **Live solver visibility:** the status badge prints the exact runtime version (`rnanvil-wasm-2.0-omni`), assets are cache-busted (`?v=2.0-omni-2`), the stage-agnostic per-worker strip streams live `stage`/`bp`/`evals` heartbeats across `ms20_switch → sw_omni_init → sw_omni_helix → sw_omni_ls → sw_omni_pin → sw_omni_ils`, and **`+N`** next to Seed advances to the next non-overlapping seed batch.
- **Regenerate:** `python3 web/bundle_single_html.py` (also run automatically at the end of `bash web/build_wasm.sh` whenever both `.wasm` modules exist).
- Review `../THIRD_PARTY_LICENSES.md` before redistributing publicly.

## Loading a Live Puzzle from Eterna

The **Load a live puzzle from eternagame.org** field takes a puzzle ID or any Eterna
puzzle URL, and fills the whole form from the live record:

```
16667375
https://eternagame.org/puzzles/16667375
https://eternagame.org/puzzles/16667375/play
https://eternagame.org/get/?type=puzzle&nid=16667375
```

It reads Eterna's public `get/?type=puzzle&nid=...` endpoint directly from the browser
with `credentials: "omit"`, so no sign-in happens and the player's Eterna session cookie
is never sent. Target structure, engine (`folder`), constraints, locks, `beginseq` and
the full per-state `objective` JSON — including aptamer binding sites and
concentrations — are all mapped onto the form, so multi-state switches arrive with their
switch editor already populated.

Two cases are flagged in the status line rather than failing silently:

- **Engine not in this build.** NuPACK and LinearFoldC/V are native-CLI only; the app
  falls back to Vienna and says the result will not match Eterna.
- **Multi-state switch on a non-Vienna engine.** Only `Vienna` 1.8.5 and `Vienna2` 2.4.9 solve
  multi-state switches in the browser, so a switch on another engine would otherwise report
  `UNSOLVED` as though the design were bad. Use the native CLI or `validator/check_switch.py` for those.

## Deploying to `rnanvil.github.io` (with `rnanvil.stanford.edu`)

1. Publish the contents of `web/` to the `rnanvil/rnanvil.github.io` repository (or enable **GitHub Pages → GitHub Actions** using `.github/workflows/pages.yml` in the root repo).
2. To attach the Stanford vanity domain `rnanvil.stanford.edu`:
   - Rename `CNAME.example` to `CNAME` (containing `rnanvil.stanford.edu`).
   - Add a DNS `CNAME` record pointing `rnanvil.stanford.edu` → `rnanvil.github.io` with Stanford IT / NetDB.
   - Enable **Enforce HTTPS** in GitHub Pages settings once DNS propagates.

## Rebuilding the WebAssembly Modules

```bash
# Full build (both rnanvil.wasm and rnanvil_v2.wasm)
bash web/build_wasm.sh

# Permissive-only build (EternaFold + EternaFoldThreshknot + LinearFoldE, omitting ViennaRNA)
bash web/build_wasm.sh --permissive-only
```

Before deploying publicly, review `../THIRD_PARTY_LICENSES.md` for ViennaRNA and LinearFold non-fee research/educational redistribution terms.
