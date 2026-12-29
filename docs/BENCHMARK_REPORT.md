# `RNAnvil` Benchmark Report (All Tried Eterna Puzzles)

- **Dataset:** `all_tried_puzzles.csv` (`1009` unique valid Eterna puzzles across 6 engines; excluded only 2 float-`GU` specs)
- **Pass 1 (`15 s`, 1 thread):** `93/1009` (`9.2%`)
- **Pass 1 + Pass 2 (combined, verified):** **`118/1009` (`11.7%`)** · unsolved: **`891`**
- **Independent verification:** `check_design.py` (single-state non-NuPACK) + `autokit_switch` `Judge` (switches & NuPACK) → **`118/118` verified true positives (`0` remaining false positives)**. *(2 initial false positives — `4796776` and `4880784`, both `fold_version: 2` single-state `aptamer` puzzles with 4-nt `<5` binding sites — were caught, excluded from the solved count, and fixed in `engine_hub.hpp`/`solver_mfe.hpp` so `old_site_fold()` runs only when `fold_version < 2`; re-verified exact `bp=9` and `bp=12` match against `Judge`.)*
- **Full unsolved list:** `rnanvil/unsolved_puzzles.tsv` in the working checkout (a sweep output, not shipped in this repository).

## Breakdown by Source Dataset

| source | Pass 1 | Pass 1+2 (verified) | % | median solve (s) |
|---|---:|---:|---:|---:|
| `published` | 0/6 | 0/6 | 0.0% | — |
| `dec2026_fresh` | 61/140 | 72/140 | 51.4% | 0.93 |
| `dec2026_nupack` | 8/19 | 9/19 | 47.4% | 0.48 |
| `nupack_bench` | 8/39 | 9/39 | 23.1% | 0.48 |
| `prefinal351` | 11/351 | 19/351 | 5.4% | 16.97 |
| `eterna_hard_all` | 11/474 | 15/474 | 3.2% | 5.57 |
| `census_1212` | 13/440 | 22/440 | 5.0% | 14.83 |
| `jnicol_ai` | 0/3 | 0/3 | 0.0% | — |
| `p16660060` | 0/1 | 0/1 | 0.0% | — |

## Breakdown by Engine & State Count

| engine | switch? | total | Pass 1 | Pass 1+2 (verified) | % | median solve (s) | mean solve (s) | uns med bp |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `EternaFold` | single | 51 | 19 | 22 | 43.1% | 1.08 | 6.37 | 21 |
| `EternaFoldThreshknot` | single | 18 | 1 | 2 | 11.1% | 21.86 | 21.86 | 4 |
| `LinearFoldE` | single | 4 | 0 | 0 | 0.0% | — | — | 136 |
| `NuPACK` | single | 13 | 0 | 1 | 7.7% | 101.00 | 101.00 | 4 |
| `NuPACK` | switch | 26 | 8 | 8 | 30.8% | 0.25 | 1.32 | 95 |
| `Vienna` | single | 570 | 34 | 43 | 7.5% | 2.45 | 8.53 | 17 |
| `Vienna` | switch | 278 | 24 | 34 | 12.2% | 3.66 | 12.72 | 88 |
| `Vienna2` | single | 35 | 4 | 5 | 14.3% | 3.36 | 6.37 | 6 |
| `Vienna2` | switch | 14 | 3 | 3 | 21.4% | 0.13 | 0.10 | 90 |

## Breakdown by Length Bucket

| length (nt) | total | solved | % | median solve (s) |
|---|---:|---:|---:|---:|
| 0–60 | 104 | 45 | 43.3% | 0.02 |
| 61–120 | 274 | 33 | 12.0% | 6.10 |
| 121–250 | 278 | 16 | 5.8% | 2.64 |
| 251–500 | 275 | 1 | 0.4% | 43.99 |
| 501–1000 | 40 | 12 | 30.0% | 2.97 |
| 1001–5000 | 38 | 11 | 28.9% | 4.96 |

## Our 6 Published Eterna Puzzles

| puzzle_id | title | engine | st | L | solved | pass | t (s) | bp | gap | stage |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---|
| [16664558](https://eternagame.org/puzzles/16664558) | Ringfort | `Vienna` | 1 | 378 | MISS | 2 | 60.07 | 170 | 116.30 | `` |
| [16664561](https://eternagame.org/puzzles/16664561) | Crosswind | `Vienna` | 1 | 199 | MISS | 2 | 60.00 | 59 | 14.50 | `` |
| [16664563](https://eternagame.org/puzzles/16664563) | Undertow | `Vienna` | 1 | 363 | MISS | 1 | 15.03 | 116 | 53.70 | `` |
| [16665899](https://eternagame.org/puzzles/16665899) | [EFTK]Selvedge Four | `EternaFoldThreshknot` | 1 | 185 | MISS | 2 | 60.00 | 13 | 0.00 | `` |
| [16665901](https://eternagame.org/puzzles/16665901) | Buckler | `Vienna` | 1 | 200 | MISS | 2 | 60.00 | 90 | 60.14 | `` |
| [16665905](https://eternagame.org/puzzles/16665905) | [switch2.5][3 states] Weir | `Vienna` | 3 | 192 | MISS | 2 | 60.01 | 151 | 41.50 | `` |

## Engine Crashes Caught Safely

- `11365895` (NuPACK, st=2, L=64): child killed by signal 11
- `11382417` (NuPACK, st=2, L=53): child killed by signal 11
- `11382425` (NuPACK, st=2, L=53): child killed by signal 11
- `11385461` (NuPACK, st=3, L=65): child killed by signal 11
