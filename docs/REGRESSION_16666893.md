# RNAnvil WASM: 16666893 regressed — `sw_omni_helix` is never scheduled

*Filed 2026-12-28, against `main` @ `a61820a`. Browser build `rnanvil-wasm-2.1-omni-adjoint`.*

## TL;DR

On `f3cac59` the browser build solved Eterna puzzle **16666893** in 175 s by entering
the `sw_omni_helix` stage at ~133 s. On current `main` (`a61820a`) it fails in 3/3
runs across 8 seeds, and **never enters `sw_omni_helix` at all** — every worker stays
in `sw_omni_ls` until the deadline. This is not a time-budget effect: one run was
given 205 s of wall clock, more than the 175 s the winning run actually used.

## Puzzle

`16666893` — "[switch2.5][3 states] 4 zigzags 3way" by Astromon.
L=139, 3 states, folder `Vienna`, `fold_version: 2`.
States 0 and 1 are aptamer (sites `[62-66, 72-76]` and `[4-7, 73-76]`, both valid
2-run interior loops, so this does **not** touch the `old_site_fold` fallback path).
State 2 is single. 0 clears on Eterna.

## Reference: the run that worked (build `f3cac59`)

Settings: 120 s budget, seed 1, 4 parallel workers, browser, Vienna.

| t | stage | bp | evals |
|---|---|---|---|
| 29 s | `sw_omni_ls` | 3 | 27,965 |
| 65 s | `sw_omni_ls` | 3 | 60,159 |
| 109 s | `sw_omni_ls` | 3 (gap 1.20) | 97,169 |
| 133 s | **`sw_omni_helix`** | 15 | 4,436 |
| 175 s | — | **SOLVED** | — |

Budget was not enforced then: 120 s requested, 175 s actual. The found sequence was
verified natively with `vienna1_site`: `-37.66 / -39.76 / -37.50`, all 3 MATCH.

## Current build (`a61820a`), same puzzle, same browser path

Fetched live via the puzzle-ID box, so the payload is identical in all runs.

| Run | Budget | Seeds | Actual | Result | bp | gap | Evals | Final stage |
|-----|--------|-------|--------|--------|----|-----|-------|-------------|
| 1 | 120 s | 1–4 | 122.7 s | UNSOLVED | 3 | 1.20 | 106,475 | `sw_omni_ls` |
| 2 | 180 s | 1–4 | 205.4 s | UNSOLVED | 3 | 1.20 | 151,330 | `sw_omni_ls` |
| 3 | 180 s | 5–8 | 206.4 s | UNSOLVED | 5 | 2.40 | 148,740 | `sw_omni_ls` |

Per-worker chips, run 2 — all four stuck in the same stage, barely moving over 45 s:

```
t=125.5s  w0 s=1: sw_omni_ls bp=19 27.5k   w1 s=2: sw_omni_ls bp=12 27.1k
          w2 s=3: sw_omni_ls bp=3  28.2k   w3 s=4: sw_omni_ls bp=14 26.2k
t=169.5s  w0 s=1: sw_omni_ls bp=18 36.3k   w1 s=2: sw_omni_ls bp=12 34.9k
          w2 s=3: sw_omni_ls bp=3  37.2k   w3 s=4: sw_omni_ls bp=14 35.0k
```

Run 2 final per-state evaluation — 1 bp wrong in each of the 3 states:

```
state 0  aptamer  bp=1  E(target) -39.46  E(pred) -39.86
state 1  aptamer  bp=1  E(target) -41.26  E(pred) -41.66
state 2  single   bp=1  E(target) -38.40  E(pred) -38.80
reasons: SHAPE,0: pred != target · SHAPE,1: pred != target · SHAPE,2: pred != target
```

## What I think is going on

`sw_omni_helix` is still present and reachable in the source — it is not a deleted
stage:

```
public/rnanvil/src/solver_switch_omni.hpp:1335   register_if_best(cand, r, "sw_omni_helix")
public/rnanvil/src/solver_switch_omni.hpp:1505   if (register_if_best(best_s, br, "sw_omni_helix")) return {best_s, br};
public/rnanvil/src/solver_switch_omni.hpp:1509   if (register_if_best(closest_seq, nr, "sw_omni_helix")) return {closest_seq, nr};
```

So the phase exists but is never entered within 180 s on this puzzle. That points at
the **stage scheduler / phase-budget allocation in the omni port**, not at the helix
code itself. Two candidate causes worth checking:

1. The time or evaluation budget allotted to `sw_omni_ls` grew (or its exit condition
   got stricter), so `ls` consumes the whole run and the helix phase is never
   reached. On `f3cac59` the handoff happened at 133 s with ~97k evals already spent;
   now 150k evals go by without a handoff.
2. The helix phase is gated behind a predicate that the new code no longer satisfies
   on 3-state aptamer switches.

A related observation, not a bug: **the budget is now honored** (122.7 s for a 120 s
ask, versus the old 175 s overrun). That is the right behaviour and nobody is asking
for it back — but it does mean the old build was only winning this puzzle by
overrunning, and any stage schedule tuned against the old wall clock needs
re-checking against the enforced one.

## Repro

```
git checkout a61820a
cd public/rnanvil/web && python3 -m http.server 8010
# open http://127.0.0.1:8010/
# puzzle ID box: 16666893  → Fetch
# Time 180, Seed 1, Workers 4 → Solve in Browser
```

## Ask

Why does `sw_omni_helix` never get scheduled here? If the `ls` phase budget changed
in the omni port, 16666893 is a good regression case to tune against — it sits at
bp=3 (1 bp per state, gap 1.20) for the entire run, and the helix phase was exactly
what closed that last pair.

Worth also re-running the other previously-solving switch cases against the enforced
time budget, in case this one is not alone.

---

## Root Cause & Resolution

*Resolved 2026-12-28 in browser build `rnanvil-wasm-2.1.1-omni-adjoint`.*

### 1. Forensic comparison: `f3cac59` vs `a61820a`

Zero search or scheduler lines changed in `src/solver_switch_omni.hpp` between
`f3cac59` and `a61820a` (`5dd776d`); the only diff was the 7 `heartbeat(...)`
calls added in `1642cad`. Side-by-side 45 s WASM runs on `16666893` (seeds
1–4, `f3cac59` vs `5dd776d`) produced bit-for-bit identical sequences, `bp`,
`gap`, `preds`, and wall times (`44.69–44.71 s`). In the original `f3cac59`
table, the jump at `t=133 s` (`sw_omni_ls bp=3 evals=97,169` →
`sw_omni_helix bp=15 evals=4,436`) reflects a separate run started with a
different seed (~5 s in), not a deleted or broken phase handoff.

### 2. Four real bugs uncovered and fixed

1. **Missing 1-nt bulge-slip local competitor rivals in `motif_lns_escape`.**
   The existing local competitor `tests` covered maximal stack deletions and
   unpaired-loop extensions, missing 1-nt bulge slips (`(i,j)` → `(i±1,j)` or
   `(i,j±1)` onto an adjacent unpaired base). On zigzag `31..60`, `refine_region`
   selected `52=C`, hiding a `-4.0 kcal/mol` `(40,53)→(40,52)` slip.
   Bulge-slip rivals are now stored in a separate `slip_tests` vector evaluated
   only by `motif_local_loss()` inside `motif_lns_escape`, leaving
   `helix_search`'s proven trajectories untouched.
2. **Unpinned 2-hop `motif_lns_escape` could not close the `bp=3` zigzag trap.**
   Position `52` lies 3 hops from `(36,55)`, outside the old 2-hop region cap;
   closing `31..60` also triggers a cross-hairpin decoy with `81..102` unless
   the repaired motif stays pinned while the partner stem rebalances.
   `motif_lns_escape` now covers 3 hops (cap 18), runs outside-in reverse-pass
   ordering (`pass 0/2` reverse, `pass 1` forward) inside `refine_region`, runs
   before `misfold_pin_escape` when `bp <= 12`, and pins modified components
   (`reg_pin`) during Sweep 0 of `local_search`.
3. **`sw_omni_helix` starvation in the main ILS loop.**
   On 90 s baseline WASM traces (`seeds 1–8`), `0/8` seeds entered
   `sw_omni_helix` after startup (`t=39 s`): unbounded `local_search` calls
   inside `misfold_pin_escape` (up to 10 probes) and `stag_lim = 10` ILS steps
   consumed the budget, and restarts chose `helix_search` only 35% of the time.
   We replaced unbounded calls with deterministic eval-based budgets
   (`misfold_pin_escape`: 6 probes / 4,000 evals; `motif_lns_escape`: 3,500
   evals; `local_search`: 3,000–6,000 evals; `stag_evals = 6,000`) and
   deterministic 2-of-3 `sw_omni_helix` rotation (`restart_idx % 3 in {0, 1}`),
   added inner loop deadline guards, and preserved near-solved `--init-seq`
   inputs instead of overwriting them in `helix_search(0)`.
4. **Live stage visibility and cache-busting.**
   `emit_wasm_progress()` (`src/solver_mfe.hpp`) now tracks `last_stage` so
   stage transitions emit after 0.05 s rather than being dropped by the 0.25 s
   throttle, and `helix_search` emits immediately on entry. Version and asset
   cache-buster strings were bumped to `2.1.1-omni-adjoint`.

### 3. Verification summary (`rnanvil-wasm-2.1.1-omni-adjoint`)

| Check | Before (`a61820a` / `5dd776d`) | After (`2.1.1-omni-adjoint`) |
|---|---|---|
| `16666893` `bp=3` traps (`--init-seq`, 15 s native) | `SEED3` blew up to `bp=21`; `S120` stuck | **3/3 SOLVED** via `sw_omni_motif`: `SEED3` `3.43 s` (739 ev), `S120` `1.60 s` (320 ev), `S210` `4.98 s` (1,098 ev) |
| `tests/test_smoke.py` (native, `ZMM=0`) | `16666893` `52.53 s` `[4w s=3]` | **18/18 PASS** (`16666893` **`32.42 s`** `[4w s=1]`, 8-seed 60 s native `1/8 → 2/8`) |
| `web/test_wasm.mjs` | `12/13` solved (`16666893` near-parity) | **`13/13` solved, `near_parity=0`, `reg=5/5`, `fails=0`** (`16666893` **`28.80 s`** `[4w s=3]`) |
| `16666893` WASM `seeds 1–4` @ `120 s` | UNSOLVED (`bp=3, gap=1.20`, `122.7 s`) | **SOLVED (2/4 workers)**: `s=3` **`28.63 s`** (6,260 ev), `s=2` **`118.15 s`** (24,322 ev, `sw_omni_motif`) |
| `16666893` WASM `seeds 5–8` @ `120 s` | UNSOLVED (`bp=5, gap=2.40`, `206.4 s` @ `180 s`) | UNSOLVED (`best s=8 bp=10, gap=6.50`, `119.57 s`, all 4 workers rotated `sw_omni_helix`) |
| `16666893` WASM `seeds 9–12` @ `120 s` | — | UNSOLVED (`best s=11 bp=10, gap=2.70`, `119.53–119.57 s`, `s=9/10/12` rotated `sw_omni_helix`) |
| 5 extra 3- and 4-state aptamer switches (`eterna_all_supported_v2.csv`, WASM 30 s) | — | **5/5 SOLVED**: `13384099` (V2 3-st) `3.21 s`, `16499513` (V1 3-st) `0.34 s`, `14250371` (V1 4-st) `6.49 s`, `13312703` (V1 4-st) `0.01 s`, `14161410` (V1 3-st) `0.03 s` |
| Bundle sizes & zero-fetch standalone check | — | `rnanvil.wasm` `2.02 MiB` (< 3 MiB), `rnanvil_v2.wasm` `1.78 MiB` (< 3 MiB), `rnanvil_standalone.html` `1.60 MiB` (< 2 MiB); zero-fetch PASS (`9038405`, `16663785`, `9679831`) |
| Independent `FP=0` audit | — | `autokit_switch` `Judge`: **11/11 switches `FP=0`** (`16666893` `s=2` `-36.56/-38.66/-36.20`, `s=3` `-35.16/-37.26/-34.80`); `validator/check_design.py`: **19/19 PASS (`FP=0`)** across all `Vienna`, `Vienna2`, `EternaFold`, `LinearFoldE`, `13182779`, and `13220994` designs |

*Unrelated note:* untouched upstream `ef_adjoint` preset `13223914` passed
`rnanvil_eval_json` (`bp=0`) and `tests/test_smoke.py`, but
`validator/check_design.py` reported `SHAPE: MFE != target` (likely a minor
posterior rounding discrepancy near `theta=0.15`). Left out of scope for this
fix.

---

## Status: RESOLVED

**Confirmed in the browser on 2026-12-28**, laptop Chrome against
`public/rnanvil/web` served from `http://127.0.0.1:8010/`, build
`rnanvil-wasm-2.1.1-omni-adjoint` (`main` @ `2b6a165`). This is an independent
check of the fix above, run from the live web app rather than from the native
or headless-WASM harnesses.

Puzzle fetched live from the Eterna API (`L=139`, 48 pairs, 10 aptamer-site nt,
engine `Vienna`), then solved with the UI defaults asked for: **120 s budget,
seed 1, 4 workers.**

| Run | Result | Wall clock | bp | Energy gap | Evaluations |
|---|---|---|---|---|---|
| 1 | **SOLVED** | **32.3 s** | 0 | 0.00 | 24,899 |
| 2 | **SOLVED** | **23.9 s** | 0 | 0.00 | — |

Per-state verification in the app (run 1), all three states matching with no
energy gap:

| State | Type | bp | MFE | Target |
|---|---|---|---|---|
| 0 | aptamer | 0 | -35.16 | -35.16 |
| 1 | aptamer | 0 | -37.26 | -37.26 |
| 2 | single | 0 | -34.80 | -34.80 |

Composition `GC 37 / GU 2 / AU 9`.

**`sw_omni_helix` is being scheduled again, and the heartbeats make it
visible.** Observed stage trajectory for run 1:

```
opening -> search -> sw_omni_helix   bp 59 -> 12   (t = 4.0 .. 12.8 s)
          sw_omni_ls <-> sw_omni_helix <-> sw_omni_pin
                                   bp 10, gap 3.80 (t = 13 .. 30 s)
          sw_omni_ls               bp  9, gap 2.10 (t = 30.5 s)
          sw_omni_ls               bp  0, gap 0.00 (t = 32.5 s)
```

Compare the pre-fix build in the table at the top of this file: three runs of
120-206 s that never left `sw_omni_ls` and never got below `bp=3`.

Seed sensitivity from the section above still holds - seeds 5-8 and 9-12 do not
solve inside 120 s - but the default seed 1 / 4-worker configuration the app
ships now solves this puzzle in roughly a quarter of its budget.
