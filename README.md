# RNAnvil

**Fast, zero-token C++17 RNA inverse-folding and multi-state switch solver across all 6 Eterna folding engines — native CLI & client-side WebAssembly.**

RNAnvil combines a portable SIMD-accelerated C++17 solver (`rnanvil`), an engine-routed Python portfolio (`rnanvil-omni`), exact in-process validator parity (`FP=0`), and a zero-dependency WebAssembly browser app (`web/`) ready for **rnanvil.github.io** / **rnanvil.stanford.edu**.

---

## Verified Benchmark Results (`0` LLM Tokens, `FP=0`)

Across the **full 28,085-puzzle Eterna archive** (`27,753` valid, `27,741` Judge-valid) on Sherlock CPU arrays — **4 passes, 0 LLM tokens, 100% Pass-4 rescues audited independently with `FP=0`**:

| Folding Engine | Valid | Solved | Solve Rate | Remaining |
|---|---:|---:|---:|---:|
| `EternaFoldThreshknot` (incl. pseudoknots) | 301 | 297 | **98.67%** | 4 |
| `EternaFold` (single-state) | 2,126 | 2,074 | **97.55%** | 52 |
| `NuPACK` (single + switch + PK, local CLI) | 1,010 | 965 | **95.54%** | 45 |
| `Vienna` 1.8.5 (single + aptamer switch) | 22,853 | 21,767 | **95.25%** | 1,086 |
| `Vienna2` 2.1.9 (single + aptamer switch) | 1,102 | 1,031 | **93.56%** | 71 |
| `LinearFoldE` (beam=100) | 361 | 305 | **84.49%** | 56 |
| **Total (all valid)** | **27,753** | **26,439** | **95.27%** | **1,314** |
| **Multi-state switches** | **7,860** | **7,819** | **99.48%** | **41** |
| **`num_cleared >= 50`** | **7,151** | **7,137** | **99.80%** | **14** (`6` valid) |

*(Full breakdown, rescue attribution, and audit proof: [`docs/OMNI_28K_REPORT.md`](docs/OMNI_28K_REPORT.md).)*

*(What each solver actually does, how a puzzle is routed between them, and how to read the live `Stage` field: [`docs/SOLVERS.md`](docs/SOLVERS.md).)*

### Live 1-CPU Timing (12 Unseen Dec 25–26, 2026 Eterna Player Puzzles)
- **7/12 solved on strictly 1 CPU/puzzle** (`7/7 PASS | FP=0`) — all 7 single-state `Vienna2`/`EternaFold` puzzles solved in **`0.10–232.43 s` (median `0.54 s`)**.
- **9/12 solved** by RNAnvil after a 16-CPU deep push on the 5 misses (`16666893` `L=139` 3-state switch in `38.6 s`, `16666954` `L=1822` 2-state switch in `27.1 min`).

---

## Option 1: Open the single file (easiest — no install, no server)

Download **[`web/rnanvil_standalone.html`](web/rnanvil_standalone.html)** (`4.29 MiB`) and double-click it. That is the whole install. It is one HTML file you can email or put on a USB stick, it makes **zero network requests of any kind**, and nothing you type ever leaves your machine.

Inside that one file:

- **All 5 open/research folding engines** — `Vienna` 1.8.5 (with the EternaJS `-4.86 kcal/mol` aptamer patch + partition function), `Vienna2` 2.4.9 (single-state, aptamer switches, + partition function), `EternaFold`, `EternaFoldThreshknot` (pseudoknots), `LinearFoldE`.
- **The unified C++17 RNAnvil v1.2 Omni portfolio (16 specialized solvers)** compiled to WebAssembly, running in `1/2/4/8` parallel Web Workers with automatic **two-wave cross-worker elite relay** (no `SharedArrayBuffer` needed): `solver_mfe`, `solver_switch_omni`, `solver_switch_r6`, `solver_switch_polish`, `solver_single_omni`, `solver_hairpin_grow`, `solver_inv_de` (Autokit `solver_d` + `solver_e` linkage tree), `solver_p97`, `solver_p100b`, `solver_f`, `solver_cegar_lns` (dependency-free C++ B&B CEGAR/LNS/P99), `solver_motif_clamp`, `solver_boltz_v1`, `solver_boltz_v2`, `solver_ef_adjoint`, `solver_ef_construct`, `solver_ef_polish`, `solver_lfe`, and `solver_tk`. See [`docs/SOLVERS.md`](docs/SOLVERS.md).
- **An offline library of 27,106 Eterna puzzles** (built 2026-12-28), searchable by puzzle ID, title or player, plus 13 worked presets.
- Live `bp`/`gap`/`evals` streaming, a multi-state switch editor, a mismatch viewer, CSV/JSON import, and Copy Sequence / FASTA / JSON export.

### What Option 1 is missing vs. Options 2 and 3

Option 1 (`rnanvil_standalone.html`) now includes almost all non-NuPACK solver algorithms from `rnanvil-omni` in C++17/WASM. What remains exclusive to [Option 2](#option-2-serve-the-web-app-locally-adds-live-eterna-fetch) or [Option 3](#option-3-native-c17-cli-full-portfolio):

| Missing in Option 1 (standalone HTML) | Why | Where to go |
|---|---|---|
| **Live Eterna puzzle fetch** (including puzzles published after the offline library snapshot) | A `file://` page sends `Origin: null`, which the Eterna API's CORS allowlist rejects (`localhost` is allowed). | **[Option 2](#option-2-serve-the-web-app-locally-adds-live-eterna-fetch)** (`python3 -m http.server`) — or paste the structure by hand |
| **`NuPACK` engine** (965 archive solves) and **4 unsupported archive engines** (`RibonanzaNet-SS`, `LinearFoldV`, `LinearFoldC`, `ContraFold`) | NuPACK 3.0.6 cannot be redistributed in public WASM (Caltech license) and its complexity-5 pseudoknot path needs per-call `fork()`. The other 4 engines are not implemented in RNAnvil. | **[Option 3](#option-3-native-c17-cli-full-portfolio)** (locally licensed NuPACK CLI) |
| **External `contrafold` certification & `L > 800` `ef_adjoint`** | WASM has no subprocesses (EternaFold certifies via in-process `float64` Viterbi) and caps `O(L²)` `ef_adjoint` at `L ≤ 800` in 32-bit linear memory (`solver_ef_construct` covers `L > 800` in `O(L)` memory). | **[Option 3](#option-3-native-c17-cli-full-portfolio)** |
| **Full Python/OR-Tools `rnanvil-omni` Tier 1/2 sweep** (large global OR-Tools CP-SAT models in `solver_a`/`p94`/`p100a`, `RNAinverse` subprocesses, multi-pass Slurm relays) | Option 1 replaces local CP-SAT/CEGAR/motif-clamping with pure C++17 B&B and uses a 2-wave browser relay; very large global CP-SAT models and multi-hour HPC sweeps remain native Python. | **[Option 3](#option-3-native-c17-cli-full-portfolio)** (`./rnanvil-omni`) |
| **Batch CSV→JSONL solving, `--resume`, OpenMP/fork `--jobs`, > 8 cores** | Browser solves one puzzle at a time on up to 8 local Web Workers. | **[Option 3](#option-3-native-c17-cli-full-portfolio)** |

Regenerate the file after any change with `python3 web/bundle_single_html.py` (or `bash web/build_wasm.sh`, which does it automatically).

---

## Option 2: Serve the web app locally (adds live Eterna fetch)

```bash
cd web
python3 -m http.server 8000
# open http://localhost:8000
```

Same app, same solvers — the one thing it adds is that the page now has a real `http://localhost` origin, which **is** on the Eterna API's CORS allowlist. So the "load from eternagame.org" box works, by puzzle ID or by pasting a puzzle URL, including for puzzles published after the offline library was built.

This is also the mode to use when editing `app.js` / `style.css` / `index.html`. To rebuild the WebAssembly itself: `bash web/build_wasm.sh` (or `--permissive-only` to omit ViennaRNA). See [`web/README.md`](web/README.md) for `rnanvil.github.io` / `rnanvil.stanford.edu` deployment.

---

## Option 3: Native C++17 CLI (full portfolio)

> **For AI coding agents:** follow [`AGENTS.md`](AGENTS.md) for exact step-by-step installation, environment variables, thread-safety rules, and parity checks.

```bash
# 1. Build open/research folding engine backends into ./engines/
bash scripts/install_engines.sh

# 2. Build portable C++17 binary (AVX2+FMA, no AVX-512) — or `make native`
make portable

# 3. Smoke-test all installed engines on examples/sample_puzzles.csv
python3 tests/test_smoke.py
```

### Core CLI (`./rnanvil`)

```bash
# Solve all puzzles in a CSV (ALWAYS pass --threads 1 on Vienna/Vienna2/NuPACK!)
./rnanvil --csv examples/sample_puzzles.csv --seconds 15 --threads 1 --out out.jsonl

# Solve specific puzzle IDs with a warm-start sequence
./rnanvil --csv puzzles.csv --ids 16622408 --init-seq ACGU... --seconds 60 --threads 1

# Exact evaluation / parity check of a sequence
./rnanvil --csv examples/sample_puzzles.csv --ids 9038405 --eval-only --seq ACGU...
```

| Flag | Default | Description |
|---|---|---|
| `--csv FILE` | *(required)* | Input puzzle CSV (`puzzle_id,title,folder,structure,constraints,locks,begin_sequence,states`) |
| `--out FILE` | stdout | Output JSONL path |
| `--ids ID1,ID2` | all | Comma-separated puzzle ID subset |
| `--seconds S` | `15` | Per-puzzle wall-clock budget (seconds) |
| `--jobs N` | `1` | Fork-parallel puzzle workers (safe across all engines) |
| `--threads T` | `1` | OpenMP threads per puzzle (**use `1` on `Vienna`/`Vienna2`/`NuPACK`!**) |
| `--seed K` | `0` | Deterministic RNG seed |
| `--init-seq SEQ` | — | Optional warm-start sequence (single puzzle) |
| `--init-tsv FILE` | — | Optional TSV of warm-start seeds (`puzzle_id<TAB>sequence`) |
| `--polish-only` | off | Run focused local repair on warm-start seeds |
| `--eval-only --seq SEQ` | off | Evaluate one sequence without searching |

### Full Multi-Tier Portfolio (`./rnanvil-omni`)

```bash
./rnanvil-omni --csv puzzles.csv --out results.jsonl \
  --workers 4 --tier0-s 15 --tier1-s 90 --tier2-s 0 --resume
```

`rnanvil-omni` layers C++17 `rnanvil` (`Tier 0`) with Python engine specialists in `omni_plugins/` (`Tier 1`/`Tier 2`, optional companion `autokit_switch` and `inv_rna` kits, and optional OR-Tools CP-SAT / `libefold_fast.so`).

---

## Environment Variables

`rnanvil` automatically checks `$RNANVIL_ENGINES_DIR` and `./engines/` before falling back to `$HOME/src/...`:

| Variable | Default / Purpose |
|---|---|
| `RNANVIL_ENGINES_DIR` | `./engines` (directory containing engine `.so` / binaries) |
| `RNANVIL_LIBV1` | `engines/libRNA_eterna.so` (patched ViennaRNA 1.8.5) |
| `RNANVIL_LIBV2` | `engines/libRNA_v2_eterna.so` (ViennaRNA 2.1.9) |
| `RNANVIL_V2SITE` | `engines/vienna2_site` (ViennaRNA 2.4.18 aptamer driver) |
| `RNANVIL_EFPARAMS` | `engines/EternaFoldParams.v1` (or `engine_src/EternaFoldParams.v1`) |
| `RNANVIL_CFBIN` | `engines/contrafold` (EternaFold binary for external certification) |
| `RNANVIL_LFE` | `engines/linearfold_e` (LinearFoldE binary) |
| `RNANVIL_LIBNP` / `NUPACKHOME` | Optional licensed NUPACK 3.0.6 (`libnupack_eterna.so` + data dir) |
| `RNANVIL_PYTHON` | Python interpreter used by `rnanvil-omni` wrapper |

---

## Input CSV Format

Columns match [`eterna-validator`](https://github.com/eternagame/eterna-validator):
`puzzle_id,title,folder,structure,constraints,locks,begin_sequence,states`

- `folder`: `Vienna`, `Vienna2`, `EternaFold`, `EternaFoldThreshknot`, `LinearFoldE`, or `NuPACK`
- `structure`: dot-bracket target (`()` standard, `[]{}<>` / letters for pseudoknots)
- `constraints`: e.g. `SHAPE,0`, `SHAPE,0,GC,10,GU,5,AU,20`, or `SHAPE,0,SHAPE,1`
- `locks`: `x` = locked base (identity from `begin_sequence`), `o` = designable
- `states`: optional JSON array for multi-state / aptamer switches (`type`, `secstruct`, `site`, `concentration`, `fold_version`)

---

## Repository Layout

```text
├── README.md                 Human-readable overview & quickstart
├── AGENTS.md                 Step-by-step installation & invariants for coding agents
├── Makefile                  native / portable / efold_fast / wasm / test targets
├── src/                      C++17 solver core, engine bindings, and WASM API
├── engine_src/               vienna1-eterna.patch, vienna_site_sc.c, feature_weight_e.h, EternaFoldParams.v1
├── scripts/install_engines.sh Idempotent builder for V1, V2, V2-site, EternaFold, LinearFoldE
├── rnanvil-omni              Unified multi-tier zero-token Python CLI wrapper
├── rnanvil_omni.py           Engine-routed Tier 0/1/2 solver orchestrator
├── omni_plugins/             Specialized Python & C++ polishers / plugins
├── examples/sample_puzzles.csv 7 fast verified puzzles across 5 engines
├── tests/                    test_smoke.py & optional external test_parity.py
├── web/                      Zero-dependency HTML/JS/Web Worker + WASM app for rnanvil.github.io
├── docs/                     SOLVERS.md, OMNI_28K_REPORT.md & BENCHMARK_REPORT.md
├── LICENSE                   MIT License (RNAnvil original code)
└── THIRD_PARTY_LICENSES.md   Upstream licenses & citations
```

---

> ### If RNAnvil cannot solve your puzzle, a coding agent probably can
>
> RNAnvil solves 95.27% of the Eterna archive with zero LLM tokens, and the `4.73%` it misses are not a wall. In our campaigns, **most of what the automated solvers could not solve fell to a single direct coding-agent session** — Codex (`gpt-6.3-astra`, `xhigh`) given three things: a link to this repository, the eternagame.org link for the puzzle, and enough token budget to work.
>
> Sessions typically run **tens of minutes**, not days. The two hardest cases we have recorded, both of which beat weeks of automated solver evolution:
>
> | Puzzle | Automated solver evolution | One direct agent session |
> |---|---|---|
> | Untangled Mess `8392366` (400 nt, 2 states) | 71 generations, 7.4 M tokens, **unsolved** (7 pairs off) | **solved in 19 min**, 189 k tokens |
> | Bejeweled Switch `8593007` (398 nt, 3 states) | 48 generations, 6.5 M tokens, **unsolved** (1 pair off) | **solved in 83 min**, 658 k tokens |
>
> Across the 474-puzzle Eterna Hard set, **63 puzzles were solved only this way**, at roughly `108 k` tokens per session. Both designs above pass the official [eterna-validator](https://github.com/eternagame/eterna-validator).
>
> The strongest evidence is the **[351-puzzle Eterna Hard pre-final list](https://github.com/eternagame/eterna-hard/blob/main/hard_puzzles_prefinal351_2026-12-13_fixed.csv) — the hardest puzzles we could assemble, now solved in full**. At least `119` of those `351` were still unsolved by RNAnvil's own automated passes at its Pass-2 checkpoint. Every one of them has since been solved, and the designs pass the validator. There is no puzzle on that list that an agent could not eventually crack.
>
> What makes the difference is that an agent stops treating the folding engine as a black box: it writes code against the engine's own library, screens millions of candidates against a growing list of rival folds, and sends only survivors to a full fold. Point it at [`docs/SOLVERS.md`](docs/SOLVERS.md) and let it build on what is here rather than starting over.
>
> *Caveats: token counts are as logged per session; CPU inside agent sessions was not metered; each comparison is a single run. These campaigns ran agents wielding the companion `autokit` kit; the same approach applies to RNAnvil. The `119` figure is measured against RNAnvil's Pass-2 survivor snapshot, so the overlap with its final `1,314` survivors is smaller and has not been recomputed.*

---

## Licenses & Citations

RNAnvil's own code is licensed under the **MIT License** ([`LICENSE`](LICENSE)). Third-party folding engines (`EternaFold`, `LinearFold`, `ViennaRNA`, and optional `NUPACK`) retain their upstream licenses — see [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) for full details and citations.

### Acknowledgment: Autokit

Several RNAnvil solvers build directly on **[Autokit](https://github.com/apsk14/autokit)** (MIT, Copyright (c) 2026 Amit Kohli), the auto-evolved `inv_rna` solver kit of Kohli, Dave, Sodhi, Agrawal, Sankhe, Elmaaroufi, Fu & Zaharia, *Auto-evolved Kits for Nucleic Acid Design* ([arXiv:2612.13014](https://arxiv.org/abs/2612.13014)).

- The single-state escalations `solver_c` (elite population + phenotype-guided subtree crossover) and `solver_d` (topology-first quota restitution) in [`src/solver_single_omni.hpp`](src/solver_single_omni.hpp), and their Python originals [`omni_plugins/solver_c_warm.py`](omni_plugins/solver_c_warm.py) and [`omni_plugins/solver_d_warm.py`](omni_plugins/solver_d_warm.py), are **ports of Autokit's `inv_rna` solvers**.
- The `omni_plugins/run_inv_*.py` runners execute an installed Autokit checkout unmodified; Autokit is not bundled here.
- Separately, the companion kit `autokit_switch` — the source of the ports in `src/solver_switch_omni.hpp` and `src/solver_mfe.hpp` — is our own code, but its evolution driver **follows the Autokit recipe** (Kohli et al. § 3.1).

See [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) § 5 for the MIT notice.
