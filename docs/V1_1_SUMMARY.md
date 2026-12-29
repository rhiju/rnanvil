# RNAnvil v1.1 (`rnanvil-v1.1`) — Near-Complete Omni Portfolio in C++17 & WebAssembly

Branch `rnanvil-v1.1` (rebased onto `main` at `f43efce`, version `rnanvil-wasm-2.2.0-v1.1-omni`) ports all non-NuPACK solver families from the offline `rnanvil-omni` Python portfolio into the unified C++17 core and browser standalone HTML — including both Vienna partition-function/BPP engines **and** a pure-C++17 dependency-free replacement for the OR-Tools CP-SAT/CEGAR family. NuPACK remains native-only due to Caltech licensing and `fork()`-isolated pseudoknot execution.

## What Was Added

### 1. Shared Vienna 1.8.5 & 2.4.9 Partition-Function / BPP Layer
- [src/ensemble.hpp](../src/ensemble.hpp), [src/engine_v1.hpp](../src/engine_v1.hpp), [src/engine_v2.hpp](../src/engine_v2.hpp), [web/build_wasm.sh](../web/build_wasm.sh), [scripts/install_engines.sh](../scripts/install_engines.sh)
- Exposes owned, mutex-serialized base-pair probability matrices (`Ensemble::probability(i, j)`), unpaired marginals, and ensemble free energies in both native (`libRNA_eterna.so` with `part_func.c`; `libRNA_pf249.so` alongside native 2.1.9 MFE) and WebAssembly (`rnanvil.wasm` + `rnanvil_v2.wasm`).
- Regression-tested to `< 1e-5` against Python (`BoltzmannVienna1.safe_partition` & `vienna2_backend.partition`) across alternating sequence lengths `9 → 12 → 9` in native, Emscripten V1, and Emscripten V2 builds ([tests/test_ensemble.cpp](../tests/test_ensemble.cpp)).

### 2. Ten Dedicated C++17 Solvers (Native + WebAssembly)
| Header | Python Origin(s) | Core Capabilities | Isolated Benchmark Report |
|---|---|---|---|
| [src/solver_p97.hpp](../src/solver_p97.hpp) | `p97_quota.py` | Stem-deletion adversary pool, loop-scoped unit sensitivity landscape, protected external quota projection, tie-aware pressure finish (`p97_*`) | [PORT_VQUOTA.md](PORT_VQUOTA.md): **9/39** vs 3/39 baseline (5/10 vs 3/10 Python on `p97_rescue`) |
| [src/solver_p100b.hpp](../src/solver_p100b.hpp) | `p100b_quota.py` | Per-helix 2–6 bp pattern library, 16-elite learned helix+flank template archive, arc-difference rival screening across V1/V2/EF/LFE (`p100b_*`) | [PORT_VQUOTA.md](PORT_VQUOTA.md): **11/39** vs 5/39 baseline |
| [src/solver_f.hpp](../src/solver_f.hpp) | `solver_f_quota.py` | Smart quota openings, nested capped-subtree SA (`L_sub ≤ 65` with locked 10-nt GAAA caps & directed GC/AU/GU donor transfers), K=6 crossover + slack-tunnelling (`sf_*`) | [PORT_VQUOTA.md](PORT_VQUOTA.md): **3/39** vs 2/39 baseline (union across P97/P100b/Solver F: **12/39** vs 7/39) |
| [src/solver_cegar_lns.hpp](../src/solver_cegar_lns.hpp) | `p99_quota.py`, `motif_clamp_solver.py`, `lns_cpsat_polish.py`, `ef_cegar_sat.py` | Pure-C++17 dependency-free Branch-and-Bound + forward-checking + iterative CEGAR rival cuts over 9–15 unit local windows + external donor pairing (`cegar_*`, `p99_*`) | [PORT_CEGAR.md](PORT_CEGAR.md): **8/28** (`p99`) / **7/28** (`motif`) vs 3/28 baseline (5/8 on `lns_cpsat_rescue`), 64/64 exhaustive feasibility checks |
| [src/solver_boltz_v1.hpp](../src/solver_boltz_v1.hpp) | `boltz_bpp_polish.py` | Multi-scale `pf_scale` retry (`1.07..1.40`), dangles=2 NLL + dangles=1 MFE, NED/LFD/competitor moves, alternating smooth/mixed phases (`boltz_v1_*`) | [PORT_BOLTZ.md](PORT_BOLTZ.md): 2/2 quota controls, `2907354` `53 → 24 bp` |
| [src/solver_boltz_v2.hpp](../src/solver_boltz_v2.hpp) | `v2_boltz_repair.py` | Dedicated width-6 BPP-guided `bp=0` quota-downgrade beam (`boltz_v2_down`) + defect-weighted Vienna2 NED repair (`boltz_v2_ned`, `boltz_v2_esc`) | [PORT_BOLTZ.md](PORT_BOLTZ.md): 2/2 quota controls, `11018581` `18/16 → 12 bp` |
| [src/solver_ef_polish.hpp](../src/solver_ef_polish.hpp) | `ef_fast_polish.py`, `ef_sa_bp1.py` | 64-rival CEGAR surgical polisher with LinearFoldE CG/UA stack correction + radius-2/3/5 SA with dual `by_bp`/`by_gap` restarts and exact certification (`ef_fast_*`, `ef_sa_*`) | [PORT_EFSW.md](PORT_EFSW.md): aggregate bp **1,176 (Python) / 686 (Rescue) → 409**; LFE `585 → 324 bp`; EF fast `50 → 29 bp` |
| [src/solver_switch_polish.hpp](../src/solver_switch_polish.hpp) | `switch_polish.py` | Union-component enumeration (`≤ 24` nt, 256 cap), component+donor swaps, pairwise merges, per-state 64-rival banks with aptamer ligand bonuses (`sw_pol_*`) | [PORT_EFSW.md](PORT_EFSW.md): ASan+UBSan clean to 2,048-node 4-state components; switch bp `66 → 57` |

### 3. Worker-Strided Unified Dispatcher (`src/solver_omni.hpp`)
- Short runs (`< 4 s`), pseudoknots, and NuPACK stay 100% on the proven primary pipeline.
- Longer eligible runs reserve the final 15%–25% and dispatch across `(seed + worker_id)` lanes so multi-worker browser and CLI runs give substantial contiguous time to distinct complementary heavy-hitters (with live Stage heartbeats on entry and monotonic incumbent tracking).

## End-to-End Verification

| Check | Result |
|---|---|
| **Head-to-head on 52 real Pass 3/4 hard survivors** (`2 × 12 s`, warm-started from Pass 2/3 seeds) | `main` (`f43efce`): **3/52** → **`rnanvil-v1.1`: 12/52 (4.0×)**, **+9 new solves, 0 regressions** (`p100b`: 4, `ef_fast`: 4, `p97`: 1, `u1`: 3) |
| **Independent stock-engine audit** (`verify_omni_audit.py --sample 0` / `check_design.py`) | **`AUDIT_RESULT: 12/12 PASS \| FP=0`** (plus `FP=0` across all isolated benchmarks: 0/36 `vquota`, 0/20 `efsw`, 0/18 `cegar`, 0/95 `boltz`) |
| **Native portable build** (`make portable`) | **0 warnings**, **`ZMM = 0`** |
| **WASM suite** (`node web/test_wasm.mjs`) | **`solved=13/13 near_parity=0 parity_pass=13/13 reg=5/5 (fails=0)`** (`16666893` `28.8 s`, `16664098` `27.0 s`, `13223914` `12.2 s`, `13220994` `1.0 s`) |
| **Standalone HTML check** (`python3 tests/test_standalone.py`) | **`solved=5/5 parity_pass=5/5 reg=5/5 (fails=0)`** from byte-verified embedded blobs |
| **Ensemble PF parity** (`tests/test_ensemble.cpp`) | **PASS** native, Emscripten V1, and Emscripten V2 |
| **Artifact sizes** | `rnanvil.wasm` `2.6 MiB`, `rnanvil_v2.wasm` `2.3 MiB`, [web/rnanvil_standalone.html](../web/rnanvil_standalone.html) **`3.87 MiB`** (`4,060,035` bytes; +0.50 MiB over `3.37 MiB` for all 10 solvers + both PF engines) |
