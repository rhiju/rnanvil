# `rnanvil-omni` Full 28K Eterna Zero-Token Sweep Report

**Date:** 2026-12-26  
**Compute:** Sherlock Slurm CPU arrays — Pass 1 (`56955033`, `280/280 COMPLETED`) + Pass 2 (`56965826`, `140/140 COMPLETED`) + Pass 3 (`57090996`, `120/120 COMPLETED`) + **Pass 4 (`57149186`, `100/100 COMPLETED`, `0` FAILED / `0` TIMEOUT, `0` LLM tokens)**.  
**Independent Audits (`FP=0` everywhere):**
- **100% of Pass-4 rescues audited:** **`558/558 PASS | FP=0`** (all non-NuPACK Pass-4 rescues via stock `validator/check_design.py`) + **`26/26 PASS | FP=0`** (all NuPACK Pass-4 rescues via fork-isolated `Judge`).
- **Global merged sample:** **`300/300 PASS | FP=0`** (`--sample 300 --seed 456` of `25,474` non-NuPACK solved in `omni_28k_merged.jsonl`).
- Prior Pass 1–3 audits: `397/397` Pass-3 non-NuPACK + `77/77` Pass-3 NuPACK + `300/300` global (`seed 123`) + `250/250` Pass-2 rescues + `300/300` global (`FP=0`).

---

## Executive Summary

| Metric | Pass 1 (`u0`, 15 s + 150 s) | Pass 2 (`u1`–`u4`, 30 s + 480 s) | Pass 3 (45 s + 600 s) | **Pass 4 (45 s + 720 s, Warm-Started)** | **Combined Zero-Token Total** |
|---|---:|---:|---:|---:|---:|
| Total unique Eterna puzzles | `28,085` | — | — | — | `28,085` |
| Invalid / unsupported excluded (`invalid_puzzle`) | `332` | — | — | — | `332` |
| **Valid puzzles** | **`27,753`** | `5,583` entered | `2,372` entered | `1,898` entered | **`27,753`** (`27,741` Judge-valid*) |
| **Solved** | `22,170` (`79.88%`) | `3,211 / 5,583` (`57.51%`) | `474 / 2,372` (`19.98%`) | **`584 / 1,898` (`30.77%`)** | **`26,439 / 27,753` (`95.27%`)** |
| **Remaining survivors** | `5,583` | `2,372` | `1,898` | — | **`1,314` (`4.73%`)** |
| **`num_cleared >= 6`** | `20,554 / 23,665` (`86.85%`) | `22,776` (`96.24%`) | `23,048` (`97.39%`) | `+270` rescued | **`23,318 / 23,665` (`98.53%`)** |
| **`num_cleared >= 50`** | `6,979 / 7,151` (`97.59%`) | `7,133` (`99.75%`) | `7,136` (`99.79%`) | `+1` (`1498408`) | **`7,137 / 7,151` (`99.80%`)** — only **`6` Judge-valid** left (`99.92%`!) |

*\*`12` of the `1,314` survivors are rejected by stock `Judge` (`8` NuPACK `PSEUDOKNOT,0`/`structure_constrained_bases`, `4` two-state `structure_constrained_bases`), giving **`26,439 / 27,741 = 95.31%`** of Judge-valid puzzles.*

> **Key takeaway:** Pass 4 **cleared the `>= 95%` milestone with `0` LLM tokens and `FP=0`**, rescuing **`584 / 1,898` (`30.77%` — even higher than Pass 3's `19.98%`!)** to reach **`26,439 / 27,753 = 95.27%` (`95.31%` Judge-valid)**. Every engine gained sharply: **`EternaFold` `94.40% → 97.55%` (`+67/119 = 56.30%`!)**, **`LinearFoldE` `72.58% → 84.49%` (`+43/99 = 43.43%`!)**, **`NuPACK` `92.97% → 95.54%` (`+26/71 = 36.62%`!)**, **`Vienna` `93.35% → 95.25%` (`+434/1,520 = 28.55%`!)**, **`EternaFoldThreshknot` `98.34% → 98.67%` (`4` left)**, and **`Vienna2` `92.38% → 93.56%`**. Multi-state switches reached **`99.48%` (`7,819 / 7,860`)**.

---

## Results by Folding Engine

| Engine | Valid | P1 % | P2 % | P3 % | Pass 4 Rescued | P4 % of P3 Miss | **Combined Solved** | **Combined %** | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Vienna` | `22,853` | `80.89%` | `92.13%` | `93.35%` | **`434`** | `28.55%` | **`21,767`** | **`95.25%`** | `1,086` |
| `EternaFold` | `2,126` | `79.02%` | `91.49%` | `94.40%` | **`67`** | **`56.30%`** | **`2,074`** | **`97.55%`** | `52` |
| `Vienna2` | `1,102` | `75.41%` | `90.11%` | `92.38%` | **`13`** | `15.48%` | **`1,031`** | **`93.56%`** | `71` |
| `NuPACK` | `1,010` | `78.61%` | `85.35%` | `92.97%` | **`26`** | **`36.62%`** | **`965`** | **`95.54%`** | `45` |
| `LinearFoldE` | `361` | `41.83%` | `64.27%` | `72.58%` | **`43`** | **`43.43%`** | **`305`** | **`84.49%`** | `56` |
| `EternaFoldThreshknot` | `301` | `75.75%` | `98.01%` | `98.34%` | **`1`** | `20.00%` | **`297`** | **`98.67%`** | **`4`** |
| **Total** | **`27,753`** | **`79.88%`** | **`91.45%`** | **`93.16%`** | **`584`** | **`30.77%`** | **`26,439`** | **`95.27%`** | **`1,314`** |

### Single-State vs. Multi-State Switches

| Mode / Engine | Valid | P1 % | P2 % | P3 % | Pass 4 Rescued | **Combined Solved** | **Combined %** | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **All Single-State** | `19,893` | `73.24%` | `88.48%` | `90.74%` | `569` | **`18,620`** | **`93.60%`** | `1,273` |
| **All Multi-State Switches** | `7,860` | `96.69%` | `98.98%` | `99.29%` | `15` | **`7,819`** | **`99.48%`** | **`41`** |
| `Vienna:single` | `15,863` | `73.80%` | `89.07%` | `90.70%` | `421` | `14,808` | `93.35%` | `1,055` |
| `Vienna:switch` | `6,990` | `96.98%` | `99.07%` | `99.37%` | `13` | `6,959` | **`99.56%`** | `31` |
| `Vienna2:single` | `687` | `64.63%` | `85.15%` | `88.50%` | `13` | `621` | `90.39%` | `66` |
| `Vienna2:switch` | `415` | `93.25%` | `98.31%` | `98.80%` | `0` | `410` | **`98.80%`** | `5` |
| `NuPACK:single` | `555` | `64.86%` | `74.77%` | `88.47%` | `24` | `515` | **`92.79%`** | `40` |
| `NuPACK:switch` | `455` | `95.38%` | `98.24%` | `98.46%` | `2` | `450` | **`98.90%`** | `5` |
| `EternaFold:single` | `2,126` | `79.02%` | `91.49%` | `94.40%` | `67` | `2,074` | **`97.55%`** | `52` |
| `LinearFoldE:single` | `361` | `41.83%` | `64.27%` | `72.58%` | `43` | `305` | `84.49%` | `56` |
| `EternaFoldThreshknot:single` | `301` | `75.75%` | `98.01%` | `98.34%` | `1` | `297` | **`98.67%`** | `4` |

---

## Breakdown by Community Clears (`num_cleared`), Length & Locks

| `num_cleared` | Valid | P1 % | P2 % | P3 % | Pass 4 Rescued | **Combined Solved** | **Combined %** | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `41` | `4.88%` | `12.20%` | `14.63%` | `0` | `6` | `14.63%` | `35` |
| `1–5` | `4,047` | `39.88%` | `64.25%` | `69.21%` | `314` | `3,115` | `76.97%` | `932` |
| `6–19` | `9,003` | `75.10%` | `91.47%` | `93.95%` | `245` | `8,703` | **`96.67%`** | `300` |
| `20–49` | `7,511` | `90.72%` | `98.63%` | `99.24%` | `24` | `7,478` | **`99.56%`** | `33` |
| `50+` | `7,151` | `97.59%` | `99.75%` | `99.79%` | `1` | `7,137` | **`99.80%`** | **`14`** (`6` valid) |

| Length (nt) | Valid | P1 % | P2 % | P3 % | Pass 4 Rescued | **Combined Solved** | **Combined %** | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `<= 100` | `15,239` | `93.18%` | `97.70%` | `98.40%` | `92` | `15,087` | **`99.00%`** | `152` |
| `101–200` | `6,170` | `78.22%` | `90.50%` | `92.17%` | `156` | `5,843` | **`94.70%`** | `327` |
| `201–400` | `5,276` | `50.89%` | `79.44%` | `82.87%` | `243` | `4,615` | `87.47%` | `661` |
| `401–800` | `507` | `46.75%` | `73.18%` | `80.47%` | `42` | `450` | `88.76%` | `57` |
| `801–1,500` | `459` | `45.10%` | `65.36%` | `74.29%` | `42` | `383` | `83.44%` | `76` |
| `> 1,500` | `102` | `15.69%` | `46.08%` | `50.98%` | `9` | `61` | `59.80%` | `41` |

| Locks | Valid | P1 % | P2 % | P3 % | Pass 4 Rescued | **Combined Solved** | **Combined %** | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Unlocked | `19,159` | `75.87%` | `89.57%` | `91.51%` | `489` | `18,022` | `94.07%` | `1,137` |
| Locked | `8,594` | `88.84%` | `95.66%` | `96.84%` | `95` | `8,417` | **`97.94%`** | `177` |

---

## Pass-4 Rescue Attribution (`584` Rescues)

| Attribution Family | Pass-4 Rescues | Share of `584` |
|---|---:|---:|
| `p4_repro_v1` (`solver_d_warm`: `59`, `p99_quota`: `57`, `solver_c_warm`: `16`, `p97_quota`: `14`, `p100b_quota`: `10`, ...) | **`157`** | `26.9%` |
| `p4_p1_16648752` (multi-seed fresh `s20`/`s21`, incl. NuPACK & Vienna2 routing) | **`155`** | `26.5%` |
| `p4_inv_efold` (`libefold_fast.so` native `solver_d`: `18`, `solver_c`: `17`, `solver_e`: `8`, `p100b`: `6`, ...) | **`53`** | `9.1%` |
| `p3_unused_p1_lib` (distinct-seed fix across `p1_1597352`, `p1_1614287`, `p1_16646614`, `p1_16531553`, `p1_13532337`, ...) | **`51`** | `8.7%` |
| `p4_inv_lfe` (native LFE `solver_d`: `18`, `solver_a`: `8`, ...) | **`28`** | `4.8%` |
| `p4_relay_repro` (donor-swap + `rnanvil` + warm repro relay) | **`23`** | `3.9%` |
| `u1_polisher` (`u1_seed_u1_p2_donor`: `10`, `u1_seed_u1_p1_1pos`: `7`) | **`17`** | `2.9%` |
| `p4_lns_cpsat` (OR-Tools CP-SAT LNS main + finish) | **`13`** | `2.2%` |
| `switch_lib_other` | `13` | `2.2%` |
| `p3_lfe_polish` (with fixed `L>=650` `NameError` crash) | **`11`** | `1.9%` |
| `p3_solver_f_quota` (warm-started finish) | `9` | `1.5%` |
| `p4_r6_8691831` (promoted switch specialist) | **`7`** | `1.2%` |
| `rnanvil_NuPACK` (`6`) + `rnanvil_EternaFold` (`6`) + `rnanvil_Vienna` (`4`) + `rnanvil_EFTK` (`1`) | `17` | `2.9%` |
| `p3_ef_hybrid` (`5`), `p4_repro_v2` (`4`), `p4_nupack_qr` (`4`), `p4_ef_cegar_sat` (`4`) | `17` | `2.9%` |
| `p3_switch_v2_r7` (`3`), `p3_lfe_handoff` (`3`), `p4_u1_bp0` (`2`), `p3_motif_clamp_cegar` (`2`), `p4_switch_polish_p4` (`2`), `p4_boltz_bpp` (`1`) | `13` | `2.2%` |

*(Pass-4 runtime percentiles: rescued `p50 = 220.0 s`, `p90 = 616.8 s`, `p95 = 769.8 s`, `mean = 287.8 s`; unsolved `p50 = 891.2 s`, `p95 = 982.8 s`, `max = 1,039.4 s`.)*

---

## Remaining Survivor Anatomy (`1,314` Puzzles — `4.73%`)

- **`bp` distance buckets (non-unsupported):** `bp=0`: **`75`** · **`bp=1`: `612` (`46.6%`!)** · **`bp=2`: `142`** · `bp=3–5`: `175` · `bp=6–15`: `150` · `bp>15`: `148` · `unsupported_by_judge`: `12`.
- **Saved warm-start seeds for any Pass 5:** **`1,005 / 1,314`** have `best_feas_seq` and **`1,147 / 1,314`** have `best_near_seq`.
- **Remaining `6` Judge-valid `num_cleared >= 50` puzzles** (all `Vienna` single-state, `L=340–400`; **`1498408` `nc=51` was solved in Pass 4!**): `414857` (`bp=1, gap=0.1`), `908660` (`bp=1, gap=0.4`), `911841` (`bp=1, gap=0.3`), `944766` (`bp=6, gap=7.0`), `726696` (`bp=15, gap=12.7`, down from `59`!), `1632102` (`bp=20, gap=7.3`). The other `8` of `14` are `unsupported_by_judge` (`2337429`, `2337593`, `2339057`, `11328190`, `11335385`, `11336455`, `11346664`, `11367240`).

---

## Verification & Output Artifacts

- **Pass-4 non-NuPACK audit (`verify_omni_audit.py --sample 0`):** **`558/558 PASS | FP=0`**
- **Pass-4 NuPACK audit (fork-isolated `Judge`):** **`26/26 PASS | FP=0`**
- **Global merged sample (`verify_omni_audit.py --sample 300 --seed 456`):** **`300/300 PASS | FP=0`**
- **Build portability:** `SHERLOCK_ZMM_COUNT=0`, `SHERLOCK_EF_ZMM_COUNT=0`, `tests/test_parity.py` **`21/21 EXACT MATCH`**.
- **Data files.** These are sweep outputs, too large to ship here; they are not part of this repository. On the cluster they live under `rnanvil/omni_28k_results/` of the working checkout:
  - `omni_28k_summary.json` — summary JSON
  - `omni_final_survivors.csv` — remaining survivors (`1,314` rows)
  - `omni_28k_merged.jsonl` — merged results for all `27,753` valid puzzles
  - `pass1/` (`280` shards) · `pass2/` (`140`) · `pass3/` (`120`) · `pass4/` (`100`)
  - `rnanvil/work/recent12_1cpu_merged.jsonl` — the unseen Dec 25–26 1-CPU benchmark (`7/12` solved, `7/7 PASS | FP=0`)
