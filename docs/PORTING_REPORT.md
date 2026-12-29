# Eight Omni rescues in the C++ and browser portfolio

## Measured results

The isolated searches reproduced **39 of 39 Python wins** and solved eight
additional cases in this run. A case is a solver and puzzle combination.
The 75 cases cover 38 distinct puzzles. Every starting sequence failed a
fresh validation before search. A fresh process ran `--threads 1 --eval-only
--seq` on every claimed solution using EngineHub and `validator.hpp`.
All 47 C++ and 39 Python claims had `solved=true` and `bp=0`. FP = 0.
These are warm-start results. The test does not establish cold-start parity,
parity over the full archive or an improvement in total portfolio solve rate.

| Python source | Cases | Python solved | C++ solved | Python wins missed | Verified C++ | FP | Marginal WASM bytes |
|---|---:|---:|---:|---:|---:|---:|---:|
| ef_fast_polish.py | 11 | 9 | 9 | 0 | 9 | 0 | 34 |
| ef_sa_bp1.py | 6 | 4 | 5 | 0 | 5 | 0 | 15,776 |
| p97_quota.py | 6 | 3 | 4 | 0 | 4 | 0 | 2,418 |
| p100b_quota.py | 6 | 3 | 4 | 0 | 4 | 0 | 1,703 |
| solver_f_quota.py | 19 | 8 | 10 | 0 | 10 | 0 | 4,413 |
| switch_polish.py | 8 | 6 | 6 | 0 | 6 | 0 | 12,383 |
| boltz_bpp_polish.py | 6 | 3 | 4 | 0 | 4 | 0 | 29,683 |
| v2_boltz_repair.py | 13 | 3 | 5 | 0 | 5 | 0 | 101,923 |

C++ gained 16644129 for annealing, 16657292 for both P97 and P100b,
7558174 and 14100733 for Subtree, 16563373 for Boltz, and 7558174 and
9801565 for V2. The other paired results were agreements.

## Method and scope

[The fixture](../tests/rescue_seeds.tsv) fixes the IDs and sequences.
Ten applicable rows came from `examples/sample_puzzles.csv`. The three
ThreshKnot cases are in smoke coverage. Archive sampling used
`eterna_all_supported_v2.csv`, taking the first two eligible rows per
engine, switch status and presence of pair quotas, with four per Vienna2
single-state stratum. Filters were 20–65 bases, nested structure, five or
more target pairs, and no fractional constraint values. The first draw
included invalid row 11535287 with GU 6.6, which was replaced before scoring.
The initial Vienna2 sample contained many difficult misses. To also exercise
successful repairs, four high-clearance Vienna2 rows of 20–50 bases were
added (9801565, 6141785, 10094563, 6158732). All original valid cases stayed in.

The pre-port binary ran for up to 20 seconds per puzzle with seed 0.
For baseline solves, the driver tried single target-unit changes in position
order until a legal edit broke the fold. Other cases used the best available
sequence. This favors local repair. Each implementation received the same
unsolved sequence, seed 17 and a five-second budget. Python setup and
certification time vary by plugin. Up to 28 subprocess jobs ran concurrently
with one thread each. The harness invoked P97 and P100b via the existing
Autokit runner, and the other six by their own entry points. The staged
`ef_sa_bp1.py` unpacks two values from a backend that returns a single
structure string. The test process wraps that call as `(structure, None)`.
The unused score has no role in certification. All originals remain unchanged.

## Translation choices and remaining differences

These are compact adaptations. They share legality checks, quota repair,
openings, folding, rival storage and deadlines in [solver_rescue.hpp](../src/solver_rescue.hpp).
The dispatcher gives them the final 15% on eligible runs of at least four
seconds. The test driver bypasses that allocation and runs one method at a
time. Differences from the reference implementations include the following.

* **Fast** ranks surgical edits against eight recent competitors and adjusts
  CG/UA stack scores on LinearFoldE. It uses the existing engine interface
  for individual folds in place of Python's subprocess pool and batch cache.
* **Anneal** samples missing and extra pair neighborhoods and uses gap plus
  0.08 times distance. It tests legal single edits first, then cools every
  4,096 evaluated moves for repeatability under varying CPU load. Native
  certification uses the configured contrafold executable. Browser workers
  use the existing in-process Viterbi implementation.
* **P97** seeds adversaries with stem deletions and uses the soft rival bound
  and tie-aware pressure finish. Direct rescoring and bounded batches replace
  NumPy factor landscapes, protected projections and the inverse-fold finish.
  This omits some cooperative search paths on large puzzles.
* **P100b** combines helix changes with loop mismatches and a noisy rival
  shortlist. It generates short patterns on demand up to four pairs long.
  It omits the Python learned template population and term cache.
* **Subtree** uses U1 repair, local capped folds and tunnelling. The capped
  region supplies an edit ranking instead of running a separate nested
  annealer. Capping is skipped for ligand sites. Temporary compound edits
  remain private until legal, so the full search never accepts a quota or
  consecutive-run violation. This differs from Python's slack trajectory.
* **Switch** enumerates assignments in required-state union components,
  sometimes joining two, and rescores rivals including state bonuses.
  The enumeration has a per-batch cap and uses single edits for components
  above 64 bases to bound recursion in WASM.
* **Boltz** uses normalized ensemble defect, local failure defect, negative
  log target probability, gap and distance. It uses the mixed objective
  throughout and omits Python's smooth-only alternation and scaling retries.
* **V2** targets likely incorrect partners with defect-weighted mutations
  and scores NED plus 0.008 times the target-to-ensemble energy difference.
  The existing U1 beam implements topology-perfect quota downgrades in
  place of duplicating the Python beam. No separate downgrade-only
  success rate was measured.

## Partition functions and build

Both engines expose `partition(seq, mfe, result)` and `has_partition()`.
[Ensemble](../src/ensemble.hpp) owns a symmetric matrix, unpaired marginals
and ensemble free energy. Calls copy the packed triangular data and release
the Vienna workspace while holding the engine mutex. Keep Vienna runs at
one thread per process. Vienna 1.8.5 needs `part_func.c` in the shared
library. MFE and partition calls use dangles 1. Scaling and target likelihood
use double-dangle energies as in Python. The native Vienna2 MFE backend stays
at 2.1.9. The site installer also links `libRNA_pf249.so` for the 2.4.9
partition API, overridable with `RNANVIL_LIBPF2`. Without it the engine
can use the loaded 2.1.9 partition functions. The browser links 2.4.9
directly. The dispatcher skips missing partition APIs, aptamers and lengths
above 800 for the ensemble methods.

The offline build used the cached patched Vienna 1.8.5 sources and cached
2.4.9 tarball. The network installer was syntax-checked. The local compile
and link commands were exercised separately. The probability regression
checks repeated lengths 9, 12 and 9, folding before and after each call,
matrix symmetry, row sums, and Python reference energies and outer pair
probabilities within 1e-5. Both native Vienna2 versions and both Emscripten
builds passed.

| Artifact | Before bytes | After bytes | Change |
|---|---:|---:|---:|
| rnanvil.wasm | 2,115,626 | 2,192,889 | +77,263 |
| rnanvil_v2.wasm | 1,864,259 | 2,015,369 | +151,110 |
| Standalone HTML | 3,532,280 | 3,711,500 | +179,220 |

The standalone grew from 3.37 to 3.54 MiB. The per-method column measures
the reduction in raw module bytes when compiling out each method's specific
branches, summed over both builds. For ensemble methods the relevant PF
linkage was removed too. The controls reproduced the production sizes.
These figures exclude shared code and are nonadditive. In particular,
almost all of Fast uses common code. Vienna2 costs about 102 KB because
linking the 2.4.9 partition and probability routines pulls in additional
dynamic programming code. That cost supplies the reusable ensemble API and
is confined to the lazy-loaded module.

## Verification and reproduction

The portable OpenMP binary had zero ZMM instructions. Native smoke and
`node web/test_wasm.mjs` each passed 13/13 examples and five regression
guards. [The standalone check](../tests/test_standalone.py) extracted and
decompressed both embedded modules and glue files, confirmed byte identity
and ran solve plus evaluation under Node on 7324441, 7558174, 16644129,
13182779 and 14254559. All five passed. This exercises the bundled code
without a graphical browser. Six-second WASM dispatcher probes on 7985026,
9705961, 16666893 and 10219900 emitted all eight new stage names.

With the engines installed, the SDK environment active and the Autokit paths
set, the following commands reproduce the checks. Timed search counts can vary.

```bash
make clean && make portable && make efold_fast
mkdir -p work
export INV_RNA_WORK="$HOME/src/autokit/evolved_kits/inv_rna/external/work"
export INV_RNA_PY="$INV_RNA_WORK/../venv/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export RNANVIL_ENGINES_DIR="$PWD/engines"
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/rescue_driver.cpp -ldl -o work/driver
python3 tests/differential_rescue.py
python3 tests/test_smoke.py
bash web/build_wasm.sh
python3 web/bundle_single_html.py
node web/test_wasm.mjs
python3 tests/test_standalone.py
g++ -O2 -Isrc tests/test_ensemble.cpp -ldl -o work/check
work/check engines/libRNA_eterna.so engines/libRNA_v2_eterna.so engines/libRNA_pf249.so
b=web/build_tmp
em++ -O2 -Isrc -DRNANVIL_WASM_V1 tests/test_ensemble.cpp "$b"/v1_*.o -o work/check1.js
node work/check1.js
em++ -O2 -Isrc -DRNANVIL_WASM_V2 tests/test_ensemble.cpp "$b/v2_site_sc.o" "$b/ViennaRNA-2.4.9/src/ViennaRNA/libRNA.a" -o work/check2.js
node work/check2.js
```
