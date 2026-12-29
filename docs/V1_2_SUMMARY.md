# RNAnvil v1.2 (`rnanvil-v1.2`) — Near-Complete Non-NuPACK Omni Portfolio in C++17 & WebAssembly

Branch `rnanvil-v1.2` (built on `origin/main` `d1fb2b6`, version `rnanvil-wasm-2.3.0-v1.2-omni`) closes the remaining portable algorithmic gaps between the offline `rnanvil-omni` Python portfolio and the unified C++17 / WebAssembly core (`web/rnanvil_standalone.html`, **`4.29 MiB`**).

## What Was Added in v1.2

| Component | Source(s) | Key Capabilities | Isolated Benchmark vs. v1.1 (`15 s`, `FP=0`) |
|---|---|---|---|
| [src/solver_hairpin_grow.hpp](../src/solver_hairpin_grow.hpp) | `p1_16648752_agent_g02.py` (`autokit_switch`, #1 Pass 4 winner) | Rooted loop/helix tree, quota-budgeted bottom-up hairpin & junction growth verified by fast local Vienna folds, subtree regrowth + donor reconciliation (`hg_*`) | [PORT_HAIRPIN_GROW.md](PORT_HAIRPIN_GROW.md): **10/29** vs 1/29 v1.1 (**4/5** vs 0/5 cold-start from scratch), ASan+UBSan clean |
| [src/solver_inv_de.hpp](../src/solver_inv_de.hpp) | Autokit `inv_rna` `solver_d_warm.py` & `solver_e.py` (MIT, © 2026 Amit Kohli) | Full `solver_d` (reversible exact stability domains, conditional missing-pair enumeration, bidirectional quota relaxation + boundary-locked walk + exhaustive external restitution: `invd_*`) and `solver_e` (hierarchical stem-module backbone + Chow-Liu maximum-weight spanning-tree linkage learning + interface reconciliation: `inve_*`) | [PORT_INV_DE.md](PORT_INV_DE.md): **12/40** (**+11 missed by v1.1**, union 17/40 vs 6/40; EternaFold `1/12 → 7/12`), ASan+UBSan clean |
| [src/solver_ef_construct.hpp](../src/solver_ef_construct.hpp) | `ef_long900_16664185_g01.py`, `ef_short_16649417_g01.py`, `ef_locked_16664488_g01.py` (`autokit_switch`) | Exact-parameter EternaFold v1 1D stem DP + joint loop enumeration + 5-mer anti-coalescence + rival-screened repair & LinearFoldE surrogate in `O(L)` auxiliary memory through `L = 4,000` (closing the `L > 800` WASM gap: `efc_*`) | [PORT_EF_CONSTRUCT.md](PORT_EF_CONSTRUCT.md): **18/36** vs 7/36 v1.1 (0 lost; EternaFold `6/17 → 13/17`, LinearFoldE `1/19 → 5/19`, total bp **`721 → 108`**, `L > 800` bp **`63 → 8`**) |
| [src/solver_motif_clamp.hpp](../src/solver_motif_clamp.hpp) | `motif_clamp_solver.py` + `lns_clamp_redesign.py` (zero OR-Tools) | Self-folding GC-clamped motif B&B + local Vienna folding + exact alternative-subfold separation (`≥ 0.5 kcal/mol` clamp gap) + external donor swaps (`mclamp_*`) | [PORT_R6_CLAMP.md](PORT_R6_CLAMP.md): **3/14** vs 0/14 v1.1 on `motif_clamp_p34` cold starts (`1006862` `0.82 s`, `7489895` `1.53 s`, `7251398` `5.14 s`) |
| [src/solver_switch_r6.hpp](../src/solver_switch_r6.hpp) | `r6_7285611_agent_g02.py` + `r6_7324092_agent_g03.py` (`autokit_switch`) | Conserved-stack init, joint multi-state loop annealing, best-first conflict repair with progressive single-state filtering, elite bipartite-component crossover (`sw_r6_*`) | [PORT_R6_CLAMP.md](PORT_R6_CLAMP.md): **8/16** vs 5/16 v1.1 on `r6_sw_p234` (5–20× faster on 3/4-state switches; L=339 `11321910` `250 bp → 0 bp`) |
| [web/app.js](../web/app.js) + [src/solver_omni.hpp](../src/solver_omni.hpp) | `relay_repro.py` equivalent + 8-lane unified dispatcher | Two-wave cross-worker browser elite relay (`≥ 2` workers, budget `≥ 16 s`: Wave 1 runs 60% on lanes `seed..seed+W-1`, relays global best sequence into Wave 2 on shifted lanes `seed+W..seed+2W-1`) + updated [README.md](../README.md) Option 1 vs Options 2/3 guide & [SOLVERS.md](SOLVERS.md) | Live 8-lane coverage across all 16 C++17 solvers without `SharedArrayBuffer` |

## End-to-End Verification

| Check | Result |
|---|---|
| **4-worker E2E head-to-head on 40 hard survivors** (`4 × 10 s`, spanning all 4 v1.2 strata) | `v1.1` (`d1fb2b6`): **5/40**, `total_bp = 247` → **`v1.2`: 12/40 (2.4×), `total_bp = 58` (-76.5%!)** — **+9 new solves** including `L = 861` LinearFoldE `14306429`, `L = 757` `13509691`, `L = 729` `14123141` & `16538987`, `L = 609` `14061860`, `11466020`, `10680411`, `5038574`, and `7251398` (`mclamp_cegar`) |
| **Independent stock-engine audit** (`verify_omni_audit.py --sample 0` / `check_design.py`) | **`AUDIT_RESULT: 12/12 PASS \| FP=0`** (plus `FP=0` across all 4 isolated benchmarks) |
| **Native portable build (`make portable`)** | **0 warnings**, **`ZMM = 0`**, `tests/test_smoke.py` **18/18 PASS** (`16666893` `30.3 s`, `16664098` `9.9 s`, `13220994` `18.9 s`) |
| **WebAssembly (`node web/test_wasm.mjs`)** | **`solved=13/13 parity_pass=13/13 reg=5/5 (fails=0)`** (`16666893` `28.8 s`, `16664098` `16.8 s`, `13223914` `12.2 s`, `13220994` `1.0 s`) |
| **Standalone HTML (`python3 tests/test_standalone.py`)** | **`solved=5/5 parity_pass=5/5 reg=5/5 (fails=0)`** from exact embedded blobs |
| **Ensemble PF parity (`tests/test_ensemble.cpp`)** | **PASS** native, Emscripten V1, and Emscripten V2 |
| **Artifact sizes** | `rnanvil.wasm` `3.0 MiB`, `rnanvil_v2.wasm` `2.7 MiB`, [web/rnanvil_standalone.html](../web/rnanvil_standalone.html) **`4.29 MiB`** (`4,503,577` bytes; +0.42 MiB over v1.1) |
