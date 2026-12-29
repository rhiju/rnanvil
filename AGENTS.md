# AGENTS.md — RNAnvil Installation, Build & Verification Guide

This file is written for automated coding agents installing, building, running, testing, or modifying **RNAnvil**. Follow every step and invariant exactly.

---

## 1. Prerequisites

Required system packages (Debian/Ubuntu):
```bash
sudo apt-get update && sudo apt-get install -y \
  build-essential gcc g++ make curl git python3 binutils patch
```

Verify compilers support C++17, OpenMP, and C89 compatibility flags (`-fcommon -std=gnu89`):
```bash
g++ --version && gcc --version && python3 --version
```

Optional Python packages (only needed for `rnanvil-omni` Tier 1/2 plugins and `verify_omni_audit.py`):
```bash
python3 -m pip install numpy scipy numba ortools
```

---

## 2. Install Folding Engine Backends

Run the idempotent installer to compile all 5 open/research folding engines into `./engines/`:

```bash
bash scripts/install_engines.sh --prefix ./engines --jobs 4
```

You can also install a subset (e.g., `--engines v1,efold,lfe`). Built artifacts in `./engines/`:

| Engine flag | Artifact(s) | Upstream source & key flags |
|---|---|---|
| `v1` | `libRNA_eterna.so` | `ViennaRNA-1.8.5.tar.gz` + `engine_src/vienna1-eterna.patch`; `sed -i 's/binding_site_bonus = NULL;/binding_site_bonus = 0;/g' lib/fold.c`; `-O3 -fPIC -w -fcommon -fgnu89-inline -std=gnu89` |
| `v2` | `libRNA_v2_eterna.so`, `RNAfold_v2`, `RNAeval_v2` | `ViennaRNA-2.1.9.tar.gz`; exclude `findpath.c\|move_set.c\|Lfold.c\|svm_utils.c\|aliLfold.c`; `-O3 -fPIC -w -fcommon -std=gnu89` |
| `v2site` | `vienna2_site` | `ViennaRNA-2.4.9.tar.gz` (not 2.4.18; see eterna-validator engines/README.md) + `engine_src/vienna_site_sc.c` linked with `libRNA.a`. Override with `RNANVIL_V2SITE_VERSION`. |
| `efold` | `contrafold`, `EternaFoldParams.v1` | `https://github.com/eternagame/EternaFold` + bundled `engine_src/EternaFoldParams.v1` (BSD-3) |
| `lfe` | `linearfold_e` | `https://github.com/LinearFold/LinearFold` @ `05c9803ae700fc528c82e63cec12ec7c9d3b498a` + `engine_src/feature_weight_e.h` -> `src/Utils/feature_weight.h`; `-std=c++11 -O3 -Dis_cube_pruning -Dis_candidate_list` |

**Optional licensed engine (`NuPACK` 3.0.6):**
Do NOT attempt to download NUPACK automatically. If the user has an academic license from https://www.nupack.org/, build `libnupack_eterna.so` and export:
```bash
export RNANVIL_LIBNP=/path/to/libnupack_eterna.so
export NUPACKHOME=/path/to/nupack3.0.6
```

---

## 3. Build RNAnvil

```bash
# Portable x86-64 binary (AVX2 + FMA, zero AVX-512 ZMM — recommended for clusters/HPC)
make clean && make portable
# Verify zero AVX-512 instructions:
test "$(objdump -d ./rnanvil | grep -c zmm || true)" -eq 0 && echo "ZMM=0 OK"

# Or host-tuned native build (single workstation):
make clean && make native

# Optional fast EternaFold shared library used by some rnanvil-omni plugins:
make efold_fast
```

`src/engine_hub.hpp` automatically checks `$RNANVIL_ENGINES_DIR` and `./engines/` before falling back to `$HOME/src/...`. If engines live elsewhere, export:
```bash
export RNANVIL_ENGINES_DIR=/path/to/engines
# or individual overrides:
# RNANVIL_LIBV1, RNANVIL_LIBV2, RNANVIL_V2SITE, RNANVIL_EFPARAMS, RNANVIL_CFBIN, RNANVIL_LFE
```

---

## 4. Mandatory Thread-Safety & Correctness Invariants

1. **ALWAYS pass `--threads 1` to `./rnanvil` on `Vienna`, `Vienna2`, and `NuPACK` puzzles.**
   Their underlying C libraries use mutable process-global state (`dangles`, `temperature`, DP arrays, NUPACK globals) and are **NOT** thread-safe across OpenMP threads.
   - To parallelize across multiple puzzles: use `--jobs N` (uses `fork()`, safe across all engines).
   - To parallelize across seeds for one puzzle: spawn separate processes with distinct `--seed K`.
2. **Never trust `RNAfold -p` or `RNAsubopt` for ViennaRNA 1.8.5 verdicts.**
   In 1.8.5, `-p` and `RNAsubopt` force `dangles=2`, while Eterna uses `dangles=1`. RNAnvil evaluates against `libRNA_eterna.so` directly with `dangles=1`.
3. **Never parse `AU` or `GU` constraints as upper bounds.**
   In Eterna constraints (`src/puzzle.hpp`): `GC` = **max** GC pairs, `GU` = **min** GU pairs, `AU` = **min** AU pairs.
4. **Target `FP=0` always.**
   Re-verify any reported solution with `--eval-only --seq SEQ` (and, when available, `tests/test_parity.py` or `verify_omni_audit.py`).

---

## 5. Verification Commands

```bash
# 1. Self-contained smoke test across examples/sample_puzzles.csv (exits 0 iff all installed engines solve with bp=0)
python3 tests/test_smoke.py

# 2. Optional external parity check against eterna-validator / autokit_switch Judge
CHECK_DESIGN_PY=/path/to/check_design.py \
AUTOKIT_SWITCH_KIT=/path/to/autokit_switch/kit \
  python3 tests/test_parity.py

# 3. Audit JSONL output from rnanvil or rnanvil-omni (non-NuPACK)
python3 verify_omni_audit.py --csv puzzles.csv --jsonl out.jsonl --sample 0
```

Expected `test_smoke.py` output: all 11 puzzles across `Vienna` (single, locked/constrained, 2-state aptamer switch, 3-state switch `16666893`), `Vienna2` (single + 2-state aptamer switches `16663785`, `9679831`), `EternaFold` (incl. `16664098`), `EternaFoldThreshknot` (pseudoknot), and `LinearFoldE` print `[PASS]` and `SMOKE_TEST: OK`.

---

## 6. WebAssembly Build & Deployment (`web/`)

To rebuild `web/wasm/rnanvil.{js,wasm}` and `web/wasm/rnanvil_v2.{js,wasm}`:

```bash
# Install Emscripten SDK if not already on PATH (example: local dir)
git clone --depth 1 https://github.com/emscripten-core/emsdk.git work/emsdk
(cd work/emsdk && ./emsdk install latest && ./emsdk activate latest)
source work/emsdk/emsdk_env.sh

# Build both WASM modules (or pass --permissive-only to omit ViennaRNA)
bash web/build_wasm.sh

# Smoke-test both WASM modules in Node.js (if web/test_wasm.mjs is present)
node web/test_wasm.mjs
```

WASM architecture notes:
- **Two separate modules** avoid C symbol collisions between ViennaRNA 1.8.5 and 2.4.9:
  - `web/wasm/rnanvil.{js,wasm}`: patched Vienna 1.8.5 + EternaFold + EFTK (`EternaFoldParams.v1` embedded in MEMFS) + in-process LinearFoldE (`src/lfe_inproc.cpp`).
  - `web/wasm/rnanvil_v2.{js,wasm}`: ViennaRNA 2.4.9 (lazy-loaded by `web/worker.js` when `folder === "Vienna2"`).
    Built from 2.4.x so aptamer states work in the browser: the ligand bonus is a soft constraint,
    linked in via `engine_src/vienna_site_sc.c -DVIENNA_SITE_SC_LIB` (no subprocess under Emscripten,
    and no patched ViennaRNA). 2.4.9, not 2.4.18, per `eterna-validator/engines/README.md`.
    Rebuild just this module with `bash web/build_wasm.sh --v2-only`.
- **Guard platform-specific code** with `#ifdef __EMSCRIPTEN__`, `RNANVIL_WASM_V1`, `RNANVIL_WASM_V2`, and `RNANVIL_WASM_LFE`. Native x86 builds must remain unaffected.
- **Keep `web/wasm/*.{js,wasm}` tracked** when deploying via `.github/workflows/pages.yml` to `rnanvil.github.io` (optional `web/CNAME` = `rnanvil.stanford.edu`).

---

## 7. Quick Troubleshooting

- **`ld: binding_site_bonus` int-conversion error (Vienna 1.8.5):** Clang/GCC 14+ rejects `int x = NULL;`. Run `sed -i 's/binding_site_bonus = NULL;/binding_site_bonus = 0;/g' lib/fold.c` (already handled in `scripts/install_engines.sh` and `web/build_wasm.sh`).
- **Missing `vienna2_site` or `NuPACK`:** `rnanvil` degrades gracefully (`supports(pz)` returns `false`, `stage="unsupported_engine"`).
- **High CPU / HPC clusters:** Never run sweeps on login nodes. For `rnanvil-omni`, pass `--workers W --sub-workers 1` and `--resume`.
- **Clean tree before committing:** Run `make clean` and ensure `engines/`, `work/`, `*.so`, and `*.jsonl` stay gitignored (`.gitignore`). Do not remove `web/wasm/*.{js,wasm}`.
