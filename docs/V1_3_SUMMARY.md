# RNAnvil v1.3 (`rnanvil-v1.3`) — Complete Non-NuPACK Portable Portfolio in C++17 & WebAssembly

Branch `rnanvil-v1.3` (built on `rnanvil-v1.2` `e164ba9`, version `rnanvil-wasm-2.4.0-v1.3-omni`) completes **all remaining portable non-NuPACK solvers** from `rnanvil-omni`, `omni_plugins/`, `autokit_switch`, and Autokit `inv_rna` (`solver_a`–`solver_e`), adds native + WASM ViennaRNA `RNAinverse` (`inverse_fold`), adds `--relay W` to the native CLI, and refreshes the offline puzzle library with the **9 newest Eterna puzzles** posted through `2026-12-29` (`27,115` puzzles total, up through `16668983`).

## What Was Added in v1.3

| Component | Source(s) | Key Capabilities | Isolated Benchmark & Verification (`FP=0`) |
|---|---|---|---|
| [src/solver_inv_ab.hpp](../src/solver_inv_ab.hpp) | Autokit `inv_rna` `solver_a.py` & `solver_b.py` (MIT, © 2026 Amit Kohli) | `solve_solver_a_factors` (annealed canonical search + exact inclusion-exclusion Vienna loop-factor CEGAR B&B, zero OR-Tools: `inva_*`) + `solve_solver_b_pyramid` (18-level donor pyramids + sparse-folding reduced-alphabet DP + deterministic double-mutant scan + resumable BFS: `invb_*`) | [PORT_INV_AB.md](PORT_INV_AB.md): 35/35 exhaustive factor checks, 500/500 sparse-MFE matches, +2 hard rescues missed by v1.2 (`7965575`, `9471475`), `FP=0/21` |
| [src/engine_v1.hpp](../src/engine_v1.hpp), [src/engine_v2.hpp](../src/engine_v2.hpp), [src/solver_inv_c.hpp](../src/solver_inv_c.hpp), [tests/test_inverse.cpp](../tests/test_inverse.cpp) | ViennaRNA 1.8.5 & 2.4.9 `inverse.c` + Autokit `solver_c_warm.py` (MIT) | Safe mutex-guarded `has_inverse()` / `inverse_fold()` in Vienna 1.8.5 & 2.4.9 natively & in WASM (`+9.2 KB` V1 / `+9.5 KB` V2 WASM) with full global save/restore + full `solve_solver_c_full` capped-subtree `RNAinverse` transplants & inheritable blocks (`invc_*`) | [PORT_INV_C.md](PORT_INV_C.md): `test_inverse.cpp` + `test_ensemble.cpp` PASS natively, Node V1, and Node V2 with byte-identical MFE/PF before/after `inverse_fold`, `FP=0` |
| [src/solver_p94_p100a.hpp](../src/solver_p94_p100a.hpp) | `p94_quota.py`, `p100a_quota.py`, `au_lowgc_v12.py` | Completes all five `p94`/`p97`/`p99`/`p100a`/`p100b` quota solvers (zero OR-Tools: `p94_*`, `p100a_*`) + `au_lowgc` omit-G / AU-only opening & repair for `GC=0` / ultra-low-GC puzzles (`aulow_*`) | [PORT_P94_100A_AU.md](PORT_P94_100A_AU.md): `p100a` **3/14** vs 2/14 v1.2 (rescued `970283` & `912112`), `au_lowgc` solved `Glider` cold in `1.50 s`, `FP=0/56` |
| [src/solver_long_splice.hpp](../src/solver_long_splice.hpp) | `p1_16648752_agent_g02.py` (LongGrowth), `r2_lowlyworm_agent_g08.py` (`FragmentDesigner`), `pk_13191723_agent_g05.py` | `solve_cut_splice` (`≤ 80`-nt GC-capped domain cuts + boundary stack DP: `cs_*`), `solve_fragment_switch` (cached fragment duplex/junction stitching: `fsw_*`), `solve_pk_orient` (crossing-helix component orientation + double-precision BPP ascent: `pko_*`) | [PORT_LONG_PK.md](PORT_LONG_PK.md): **16/34** vs 12/34 v1.2 (`r2_lowlyworm` `2/12 → 5/12`, `long_p1` `0/12 → 1/12`, `pk_tk` `10/10` in `11–55 ms`), ASan+UBSan clean, `FP=0/28` |
| [src/main.cpp](../src/main.cpp), [src/solver_omni.hpp](../src/solver_omni.hpp), [web/library.js](../web/library.js) | CLI `--relay W`, unified 26-solver v1.3 dispatcher, 24h Eterna sync | Added `--relay W` to native CLI (mirroring `web/app.js` 2-wave relay), wired all 26 C++17 solver algorithms, and added the 9 new `2026-12-29` Eterna puzzles (`16668668`..`16668983`) to `web/library.js` (**27,115 puzzles**, exact Python & Node `app.js` round-trip verified) | Updated [README.md](../README.md) Option 1 vs Options 2/3 table & [SOLVERS.md](SOLVERS.md) |

## End-to-End Verification

| Check | Result |
|---|---|
| **Native portable build (`make portable`)** | **0 warnings**, **`ZMM = 0`**, `tests/test_smoke.py` **18/18 PASS** (`16666893` `30.5 s`, `16664098` `9.7 s`, `13220994` `19.2 s`) |
| **WebAssembly (`node web/test_wasm.mjs`)** | **`solved=13/13 parity_pass=13/13 reg=5/5 (fails=0)`** (`rnanvil-wasm-2.4.0-v1.3-omni`) |
| **Standalone HTML (`python3 tests/test_standalone.py`)** | **`solved=5/5 parity_pass=5/5 reg=5/5 (fails=0)`** from exact embedded blobs |
| **Vienna PF & `RNAinverse` (`test_ensemble.cpp`, `test_inverse.cpp`)** | **PASS** natively, Emscripten V1, and Emscripten V2 (6/6 runs) |
| **Offline library (`web/verify_library.py`)** | **`python: 27115/27115 EXACT`**, **`app.js: 27115/27115 EXACT`** (0 mismatches) |
| **E2E `v1.3` (`--relay 2`) vs `v1.2` (`4 × 10 s`, 32 hard survivors)** | `total_bp` **`83 → 70`**, solved `3596794` & `3831213`, independent stock `check_design.py`: **`AUDIT_RESULT: 4/4 PASS \| FP=0`** |
| **Live 10 s 1-CPU check on 9 brand-new `2026-12-29` puzzles** | Solved `16668930` (`EH3`) in `3.53 s` (`AUDIT_RESULT: 1/1 PASS \| FP=0`), `16668932` (`EH4`) `bp=1`, `16668928` (`EH2`) `bp=2`, three `L=1350` puzzles `bp=3–4` |
| **Artifact sizes** | `rnanvil.wasm` `3.5 MiB`, `rnanvil_v2.wasm` `3.1 MiB`, `web/library.js` `2.0 MiB` (`27,115` puzzles), [web/rnanvil_standalone.html](../web/rnanvil_standalone.html) **`4.87 MiB`** (`5,102,529` bytes) |
