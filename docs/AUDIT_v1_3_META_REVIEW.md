# Meta-review of the v1.3 port-completeness audit

Reviews `docs/AUDIT_v1_3_PORT_COMPLETENESS.md` (Codex, gpt-6.3-astra) for what it missed,
mis-weighted or left uncovered. Written 2026-12-29 against `rnanvil-v1.3-thresholds`
(`1380df8`); main is `720df77`.

The audit's substantive conclusion holds: the browser port is incomplete beyond NuPACK, and
no licence evidence explains the missing non-NuPACK dispatch combinations. Nothing below
overturns that. What follows are four corrections and four uncovered areas.

---

## 1. Correction: Tier 2 is not dead code, and I previously said it was

`rnanvil_omni.py:1728` defaults `--tier2-s` to `0.0`, and `:1691` gates `_tier2_plan`
behind `tier2_s > 0`. From the CLI alone, tier 2 never runs. The audit says so once, at
its line 11: "optional concurrent Tier 2 (off by default)".

**But production overrides it.** The two Sherlock runners are mutually exclusive regimes:

| Runner | Scope | Tier 0 | Tier 1 | Tier 2 |
|---|---|---|---|---|
| `rnanvil_omni_pass1.sbatch` | all ~28K puzzles | 15 s | 150 s | **off** |
| `rnanvil_omni_pass2.sbatch` | pass-1 survivors only (140 shards) | 30 s | **`--tier1-s 0`** | **480 s** |

Pass 2 passes `--tier1-s 0 --tier2-s 480` explicitly. So tier 2 is not an unused branch —
it is *the* regime for the hard puzzles, which is precisely the population RNAnvil in the
browser is aimed at. Tier 1 is the broad first sweep; tier 2 is the deep escalation, and
neither ever runs in the same invocation as the other.

**Consequence for this repo.** I earlier concluded the audit's "V P94 on lengths ≤120" row
(audit line 100) was a phantom because p94 is scheduled only at `rnanvil_omni.py:699`,
inside `_tier2_plan`. That reasoning was wrong: pass 2 runs it. **That row is a real gap in
the pass-2 regime.** The comment I committed in `1380df8` at `src/solver_omni.hpp:396–399`
states the opposite and must be corrected (done below); the *code* change in that commit —
`solver_b` reachable over L=121–399 — is unaffected and still right, since it comes from
`_tier1_plan:465`, which pass 1 runs.

**Recommendation.** Label every audit row with the regime that justifies it, because the
browser has one dispatch table and must choose. A tier-2-only gap costs nothing on easy
puzzles and everything on hard ones.

## 2. The audit never carries the tier distinction into its own rows

Census of its Python citations (80 total, 70 distinct lines):

| Region of `rnanvil_omni.py` | Lines | Citations |
|---|---|---|
| helpers / metadata, before the plans | <429 | 9 |
| `_tier1_plan` — pass 1 | 429–513 | **24** |
| `_tier2_plan` — pass 2 only | 514–797 | **33** |
| `solve_puzzle_tiers` / `main` | >797 | 14 |

All seven lanes wired in `558cd2c` (audit rows 92–98: V2 P97, EF full D, EF P99, LF A, LF D,
LF C, LF p100b) are justified **exclusively** by tier-2 citations — P:710, 727, 735, 751,
753, 754, 756. The audit presents them as "Python does this, C++ does not" with no note that
the Python side is pass-2 behaviour. Wiring them was still correct on independent grounds:
those solver/engine pairings had no path at all in C++, and the v1.3 functional proofs show
`invc_pop` and `efc_build` actually executing. But the priority ordering imp inherits from
that list is not regime-aware, and should be.

Row 101 ("Broader low-GC starts") is the only mixed row: P:435 and P:462 are tier 1, P:696–697
and P:721–722 are tier 2.

## 3. Reachability sweep: clean

Mechanical check the audit did not run. Extracted all 37 `inline void solve_*(` entry points
from `src/solver_*.hpp` and `src/polisher_*.hpp` and grepped each against `src/solver_omni.hpp`.
Three are unreferenced, all benignly:

- `solve_nupack_pk`, `solve_nupack_switch` — dispatched internally by `solve_nupack`
  (`src/solver_nupack.hpp:2444,2448`), reached from `src/main.cpp:82`.
- `solve_rescue` (`src/solver_rescue.hpp`) — test-only scaffolding, used by
  `tests/bench_efsw.cpp:78`, `tests/bench_vquota.cpp:118`, `tests/bench_boltz.cpp:95`,
  `tests/rescue_driver.cpp:26`.

**No dead production code.** After the seven-lane fix, every production solver is reachable
from the omni dispatcher.

## 4. Divergences the audit did not raise

### 4a. `motif_clamp` is gated on the wrong property, not merely the wrong threshold

Python schedules `motif_clamp_solver.py` at `rnanvil_omni.py:666` and `:695`, both inside
`_tier2_plan`, and both gated on `meta["has_lone"]` — whether the target contains isolated
base pairs (counted at `:253–269`). C++ gates its clamp on `pz.n <= 120`.

These are not the same criterion loosened or tightened; they are different properties. A
400-nt structure full of lone pairs is the Python trigger case and is exactly what the C++
gate excludes. **There is no `has_lone` equivalent anywhere in `src/puzzle.hpp`** (zero hits
for `has_lone` or `lone`), so this cannot be fixed by moving a threshold — the metadata has
to be computed first. The audit's row 102 treats this as a length/escalation issue
("V clamp beyond 120 and locked subsolves") and misses the predicate mismatch.

### 4b. `solver_d` above L=400: C++ does more than Python, deliberately

`_tier1_plan:452–467` drops to `solver_c, solver_e, solver_a` at L ≥ 400, omitting
`solver_d`. C++ V1 lane 4 (`src/solver_omni.hpp:391`) runs `invc + invd` at every length.
This is a divergence in RNAnvil's favour and should be left alone — recorded here so that a
future "match Python exactly" pass does not remove it.

## 5. Areas the audit left uncovered

### 5a. `web/worker.js` — zero citations

The audit cites `web/app.js`, `index.html`, `presets.js`, `library.js`, `build_library.py`,
`build_wasm.sh`, `bundle_single_html.py`, `test_wasm.mjs` and `web/wasm`, but **`worker.js`
appears zero times**. That file is 108 lines and is the entire JS↔WASM boundary: the
marshalling of the puzzle object, the seed and budget handoff, and the relay wave protocol
all pass through it. It is unreviewed.

### 5b. Shipped bug: stale `style.css` cache-bust token

`web/index.html:9` requests `style.css?v=2.1.1-ui9` while `app.js` is at `?v=2.1.1-ui11`.
`style.css` gained 10 lines in `cbad5bb` — the `.footer details.licenses` rules for the new
"Licenses & notices" disclosure — but its token was not bumped. A returning visitor to
`rhiju.github.io/rnanvil` with `style.css` in cache therefore gets the new licence block
**unstyled**. This is live in v1.3. `presets.js` and `library.js` are also still on `ui9`.

Fix: bump all four tokens together, or key them off one build constant so they cannot drift.

### 5c. Switch / multi-state path is thinly covered

Four of the audit's 46 UNFINISHED rows concern switches (P4 beyond four states, P4 kick/SA
tail, R6 specialist coverage, named kit switch jobs). Given that multi-state puzzles are
where Eterna players most need help and where the aptamer-site semantics are subtlest, this
is light. The audit's own 13/13 `test_wasm.mjs` run does not break out switch coverage.

### 5d. Clean negative: no external-resource licensing exposure

Checked because the audit did not. `web/index.html` loads no web fonts, no CDN scripts and
no external stylesheets; `web/style.css` contains no `@font-face` and no `url()` or `http`
references. The favicon is an inline self-made SVG data URI. The only outbound links are
hrefs in the footer. Nothing to license, nothing to bundle.

## 6. The audit's self-declared limits, restated

It did not rebuild native code, replay the independent Judge, benchmark individual lanes, or
establish legal ownership, and the full external solver library was unavailable to it. Those
remain open. The lane-benchmark gap matters most for v1.4 planning: the v1.3 proofs show the
seven new lanes *execute*, not that they *win*, and no row in the audit is prioritised by
measured yield.

---

## Suggested queue for v1.4

1. Recompute `has_lone` in `src/puzzle.hpp` and gate the clamp on it (§4a). — **Done in v1.4** (`Puzzle::n_lone_pairs`, `Puzzle::has_lone` ported verbatim from `rnanvil_omni.py:253–269`; V1 lanes 2/13 and V2 lanes 5/13 gated on `pz.has_lone && pz.n <= 400`).
2. Bump the three stale cache-bust tokens (§5b) — one line, shipped bug. — **Done in `0b89002` and unified to `2.5.0-ui2` across `web/index.html` and `web/worker.js` in v1.4.**
3. Review `web/worker.js` (§5a). — **Done in v1.4 (findings & fixes below).**
4. Re-label the audit's UNFINISHED rows by regime (§1, §2) before ordering the work. — **Done in `docs/AUDIT_v1_3_PORT_COMPLETENESS.md`.**
5. p94 at L ≤ 120 is a real pass-2 gap (§1); it needs a lane, not lane 6, which solver_b now holds below 400. — **Done in v1.4** (V1 lane 2 runs `p94 + solver_f` whenever `!clamp_ok`, and V1 lane 14 runs `p94 + donor_relay` at all lengths; V1 lane 4 `inv_c + inv_d` left untouched per §4b).

---

## 7. `web/worker.js` & standalone worker review (Item 3)

Line-by-line review of `web/worker.js` (109 lines) and its standalone runtime twin in `web/bundle_single_html.py` (`BLOB_WORKER_SRC` + `InlineFallbackWorker`) against `src/wasm_api.cpp`:

1. **Standalone worker ABI gap (FIXED — high impact):** `web/bundle_single_html.py`'s `BLOB_WORKER_SRC` and `InlineFallbackWorker` still dispatched legacy `rnanvil_solve_json` instead of `rnanvil_solve_v2_json`, which would have silently disabled multi-seed arrays, `polish_only`, classified `pool` handoff, and ordered finisher chains inside `rnanvil_standalone.html`. Both paths now match `web/worker.js` (`rnanvil_solve_v2_json` with graceful fallback to `rnanvil_solve_seeded_json` / `rnanvil_solve_json`).
2. **Dropped `msg.pool` field & empty `[""]` init array (FIXED — medium impact):** `web/worker.js` did not forward `msg.pool` into the `opts` JSON consumed by `src/wasm_api.cpp:324`, and turned an omitted `initSeq` into `[""]` instead of `[]`. Both `web/worker.js` and `bundle_single_html.py` now normalize `init_seqs` via `.map(String).filter(Boolean).slice(0, 12)` and forward `msg.pool` when provided.
3. **Sticky rejected module promise (FIXED — medium impact):** If `createRNAnvilModule` or `createRNAnvilV2Module` rejected once (e.g., transient network failure when lazy-loading `rnanvil_v2.wasm`), `initPromiseV1` / `initPromiseV2` remained cached as a permanently rejected promise. Added `.catch()` cleanup in both `web/worker.js` and `BLOB_WORKER_SRC`.
4. **Stale `ASSET_VER` token (FIXED — low impact):** `web/worker.js` was pinned to `2.5.0-ui1` while `web/index.html` moved to `2.5.0-ui2`. Synchronized `ASSET_VER` with `web/index.html`.
5. **Verified clean:** `installProgressHook()` forwards `(evals, bp, gap, elapsed_s, stage, best_seq)` matching `js_rnanvil_progress` in `src/wasm_api.cpp:41–50`; `Vienna2` routes cleanly to `rnanvil_v2.js` and all other engines to `rnanvil.js`; zero-based puzzle JSON crosses `postMessage` unmodified.
