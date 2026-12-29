# RNAnvil v1.4 Summary (`rnanvil-wasm-2.5.0-v1.4-omni`)

`rnanvil-v1.4` closes the major remaining web-parity items identified in [`AUDIT_v1_3_PORT_COMPLETENESS.md`](AUDIT_v1_3_PORT_COMPLETENESS.md) (while intentionally leaving the two Vienna `L=120` lane-6 threshold lines untouched per user scope), adds Apple clang / macOS OpenMP auto-detection in `Makefile`, and ships a separate presentation-only 1-based UI display layer per Eterna forum feedback.

## 1. Ported Capabilities (Zero External Dependencies, `FP = 0`)

| Track | Files | Highlights & Benchmarks |
|---|---|---|
| **A. LinearFoldE Repair Suite** ([`PORT_LFE_REPAIR.md`](PORT_LFE_REPAIR.md)) | `src/solver_lfe_repair.hpp`, `src/solver_lfe.hpp`, `tests/bench_lfe_repair.cpp` | Bulge-layout stack DP, subdomain prepolish, explicit multi-candidate LinearFoldE repair beam (`solve_lfe_repair_beam`), and surrogate-off schedule (`solve_lfe_surr_off`). On 20 hard LinearFoldE survivors (`5 s` each): mean bp `151.85 → 136.70`, total bp `3,037 → 2,734`, `FP = 0`, ASan/UBSan & Emscripten V1/V2 clean. |
| **B. Coupled Block CP & Rival-Cut LNS** ([`PORT_COUPLED_CP.md`](PORT_COUPLED_CP.md)) | `src/solver_coupled_cp.hpp`, `src/solver_cegar_lns.hpp`, `tests/bench_coupled_cp.cpp` | Pure-C++17 branch-and-bound + domain/quota/run propagation + iterative rival-cut LNS (`solve_lns_rival_cuts`, scaling 12→56 coupled positions) plus upgraded `solve_p99_cegar`, `solve_motif_cegar` (whole-unlocked `L ≤ 55`), and `solve_ef_cegar_sat` (`capped_worst_margin - 120 * edits`). 100 exhaustive CP models + 288 EF/LF score checks passed under ASan/UBSan; 24 hard 4-engine puzzles total bp `872 → 815`, `FP = 0`. |
| **C. Specialist Upgrades & Donor Relay** ([`PORT_SPECIALISTS_V14.md`](PORT_SPECIALISTS_V14.md)) | `src/solver_p94_p100a.hpp`, `src/solver_motif_clamp.hpp`, `src/solver_boltz_v2.hpp`, `src/solver_switch_polish.hpp`, `src/solver_donor_relay.hpp`, `tests/bench_specialists_v14.cpp` | Broader low-GC starts (`max_gc ≤ 40` & `< L/6`), `motif_clamp` lifted `L ≤ 120 → L ≤ 400` + locked subsolves, `v2_boltz_repair` PF-off & aptamer-safe downgrade (`3/3` vs `0/3` v1.3), `switch_polish_p4` lifted beyond 4 states (`1/4` vs `0/4`), and `solve_donor_relay`. Combined specialist suite: `9/22` vs `5/22` v1.3, `FP = 0`. |
| **D. WASM Multi-Seed ABI, Classified Pools, Finishers & Makefile** ([`PORT_WASM_POOLS_V14.md`](PORT_WASM_POOLS_V14.md)) | `Makefile`, `src/seed_pool.hpp`, `src/wasm_api.cpp`, `web/build_wasm.sh`, `web/app.js`, `web/worker.js`, `web/index.html`, `web/style.css`, `tests/test_wasm_v14.mjs` | Apple clang / `OPENMP=0` auto-detect in `Makefile` (`ZMM=0` on both `OPENMP=0` and `OPENMP=1`), `rnanvil_solve_v2_json` accepting `init_seqs[<=12]` + `polish_only` + `run_finishers` + `relay_waves`, `ClassifiedSeedPool` (`feasible`/`infeasible`/`surrogate`/`switch`), ordered finisher chains, 1–4 wave browser coordinator (up to 16 workers / 600 s), and dynamic 240 MiB `ef_adjoint` WASM memory gate (`L ≲ 1,070`). |

## 2. Verification Summary (`FP = 0`)

- **Native builds:** `make OPENMP=0 portable` (`0` warnings, `ZMM = 0`) and `make portable` (`0` warnings, `ZMM = 0`).
- **Dual WASM + Standalone:** `web/wasm/rnanvil.wasm` (`3.6 MiB`), `web/wasm/rnanvil_v2.wasm` (`3.2 MiB`), `web/rnanvil_standalone.html` (`5.03 MiB`). Confirmed all new stage labels (`donor_init`, `ef_sat_init`, `lfe_beam_init`, `lfe_soff_init`, `lns_cp_init`, `p97_init`) in compiled WASM.
- **Test suites:**
  - `node web/test_wasm.mjs`: `solved=13/13 near_parity=0 parity_pass=13/13 reg=5/5 (fails=0)`
  - `node tests/test_wasm_v14.mjs`: `WASM_V14_OK` (multi-seed, `polish_only`, classified pool round-trip, upgraded finishers, 4-wave wall-clock `4.000s` coordinator)
  - `python3 tests/test_standalone.py`: `solved=5/5 near_parity=0 parity_pass=5/5 reg=5/5 (fails=0)`
  - `python3 tests/test_smoke.py`: `18/18 SMOKE_TEST: OK`
