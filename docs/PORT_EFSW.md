# EternaFold, LinearFoldE and switch polishing

The dedicated C++17 ports solved **8 of 38 distinct puzzles**, compared with **9** for `solver_rescue.hpp` and **2** for the original Python plugins. All solves were EternaFold. The new methods solved three puzzles that rescue missed (16536619, 13830731 and 11520512). Rescue alone solved four (13353712, 13520397, 14290155 and 11320668). **FP = 0** across all 20 solve claims.

## Pass 3/4 hard survivors

Each method had a 15-second budget per applicable puzzle with seed 17. EternaFold had two independent attempts per implementation. Each other puzzle had one. The first table counts a puzzle once per implementation and sums the best exact bp distance per puzzle. Lower bp is better.

| Starts | N | Initial bp | Port solves | Rescue solves | Python solves | Port bp | Rescue bp | Python bp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Supplied sequences | 23 | 90 | 6 | 8 | 0 | 67 | 72 | 83 |
| Shared generated openings | 15 | 1,581 | 2 | 1 | 2 | 342 | 614 | 1,093 |
| All | 38 | 1,671 | 8 | 9 | 2 | 409 | 686 | 1,176 |

Only 23 rows of `/tmp/v1_1_bench/hard_ef_lfe_switch_seeds.tsv` contained sequences. Six EternaFold and nine LinearFoldE rows had empty sequence fields. For those 15, the driver seeded `std::mt19937_64` with 17 per puzzle and used the first feasible `make_quota_opening` variant with the EternaFold stack table. All three implementations received identical starting sequences. The improvement in total bp comes primarily from these generated openings. On the only supplied LinearFoldE start, rescue got closer to the target.

Each cell below gives **solves / sum of final bp / total search seconds**. Seconds are summed across runs, including misses.

| Method | N | Port | Rescue | Python |
|---|---:|---:|---:|---:|
| EternaFold fast | 18 | 7 / 29 / 175.32 | 8 / 50 / 187.71 | 1 / 68 / 53.78 |
| EternaFold SA | 18 | 2 / 105 / 253.13 | 1 / 63 / 255.83 | 1 / 74 / 255.98 |
| LinearFoldE fast | 10 | 0 / 324 / 150.39 | 0 / 585 / 150.34 | 0 / 1,056 / 167.47 |
| Switch | 10 | 0 / 57 / 54.73 | 0 / 66 / 138.24 | 0 / 63 / 59.23 |

The ported SA solved the length-310 warm start 16536619. It also left larger errors on some generated openings than rescue or Python. The switch port improved four starts, including 16665905 from 10 to 5 bp. This was a single-seed comparison. The fast solver's sideways search was refined on this set after early runs exhausted local neighborhoods. The table uses the final search, with no selection of the best result across revisions.

## What the headers implement

- **Fast polish** in [solver_ef_polish.hpp](../src/solver_ef_polish.hpp) uses missing and extra pair endpoints, radius-two flanks, whole-stem flips, half-locked wobbles, bulge edits, both inner and outer mismatch tables, triloop GC plus GA edits, low-leverage donors, and GU → GC → AU → GU rotations. Coupled edits are checked as a unit against pair counts and consecutive runs. Up to 64 distinct recent non-target folds rank moves by the worst compatible rival margin, then the current competitor and target energy. The five-sequence beam reserves donor trials and refocuses on improvements. Stalled beams can follow a longer sideways search using both low-gap and low-bp starting points. Stages are `ef_fast_cegar` and `ef_fast_2opt`.
- **Scoring** uses `-hub.ef.target_score_ws`, the workspace form of the energy calculation in this checkout. LinearFoldE adds `0.4696145329 - hub.ef.stack[1][2][3][0]` to the score for each outer CG, immediately nested UA stack before negation. Only the real engine supplies the predicted fold. The LinearFoldE beam can miss a lower-energy structure, so the extra bound used to prune sideways EternaFold batches is disabled for LinearFoldE.
- **SA** in the same header first tries every legal one-unit change within five bases of the initial defects (`ef_sa_sweep`). It then samples radii 2, 3 and 5 for loop changes, extra-pair disruption, pair flips and substitutions, donor swaps, global changes and coordinated kicks (`ef_sa_cool`). Metropolis cost is gap + 0.08 × bp. Temperature falls geometrically from 0.65 to 0.04 over 4,096 evaluated moves. Restarts alternate between the best bp and gap incumbents with two to four kicks. At bp ≤ 4, 12% of proposals bypass the rival screen. This schedule replaces the Python wall-clock cycle.
- **Switch polish** in [solver_switch_polish.hpp](../src/solver_switch_polish.hpp) uses the required-state union graph. It enumerates up to 256 lock-compatible assignments per component of at most 24 bases. Larger components use compatible G/U backbones and bounded two-edge walks with fixed polarity. Each required state has a separate bank of up to 64 non-target folds. Both target and compatible rival energies go through `hub.state_energy` in the same state, including legacy and version-2 ligand bonuses. Candidates sort by summed positive gaps, then the summed shortfall from a 0.10 kcal/mol lead. The search tries single components, simultaneous component and quota-donor changes, pairwise products prioritized by backbone and rival contacts, then a second sweep from near-plateau states. Stages are `sw_pol_comp`, `sw_pol_pair` and `sw_pol_lns`.
- **Certification** repeats every zero-bp hit with `hub.evaluate(pz, seq, true)` and requires both `solved` and zero bp. Native EternaFold also requires a successful stock CONTRAfold prediction because the hub can silently fall back to float. WASM checks float64 Viterbi explicitly because the hub disables subprocesses there. The three entry points accept multiple seeds. The benchmark used `polish_only=true`, worker 0. The existing dispatchers, hybrid seed collector and deployed browser bundles are unchanged.

## Per-puzzle results

The input was `/tmp/v1_1_bench/hard_ef_lfe_switch.csv`. Cells give **final bp (change from start) / elapsed seconds**. Bold marks a certified solve. † marks a generated opening. Negative changes are improvements. Start and final bp use exact evaluation, including all required switch states. The TSV labeled 12294884 as bp 2, but the supplied sequence folded at bp 5 here. The Python fast miss for 10653586 reported 13 bp internally and measured 17 on stock re-evaluation.

### EternaFold fast search

| Puzzle | L | Start | Port | Rescue | Python |
|---|---:|---:|---:|---:|---:|
| 13353712 | 72 | 1 | 1 (0) / 15.00 | **0 (-1) / 1.71** | 1 (0) / 0.10 |
| 13356965 | 105 | 1 | **0 (-1) / 5.92** | **0 (-1) / 14.30** | 1 (0) / 0.57 |
| 16536619 | 310 | 1 | 1 (0) / 15.01 | 1 (0) / 15.01 | 1 (0) / 3.47 |
| 13520397 | 390 | 3 | 1 (-2) / 15.01 | **0 (-3) / 13.11** | 2 (-1) / 9.03 |
| 11694388 † | 46 | 7 | **0 (-7) / 1.66** | 1 (-6) / 8.55 | 1 (-6) / 0.05 |
| 10283500 † | 64 | 7 | 1 (-6) / 15.00 | 1 (-6) / 15.00 | 1 (-6) / 0.17 |
| 13827799 † | 109 | 47 | 2 (-45) / 15.00 | 3 (-44) / 15.00 | 3 (-44) / 2.86 |
| 10653586 † | 235 | 60 | 18 (-42) / 15.00 | 38 (-22) / 15.00 | 17 (-43) / 8.07 |
| 13830731 † | 244 | 88 | **0 (-88) / 2.15** | 1 (-87) / 15.00 | **0 (-88) / 8.90** |
| 11587800 † | 257 | 79 | 1 (-78) / 15.00 | 2 (-77) / 15.00 | 30 (-49) / 14.54 |
| 10207509 | 52 | 1 | **0 (-1) / 4.60** | **0 (-1) / 2.39** | 1 (0) / 0.00 |
| 14290155 | 69 | 1 | 1 (0) / 6.08 | **0 (-1) / 4.12** | 4 (+3) / 0.41 |
| 16490930 | 82 | 1 | 1 (0) / 0.62 | 1 (0) / 1.22 | 1 (0) / 0.07 |
| 10130576 | 90 | 1 | **0 (-1) / 5.90** | **0 (-1) / 6.61** | 1 (0) / 0.17 |
| 11320668 | 103 | 1 | 1 (0) / 15.00 | **0 (-1) / 10.63** | 1 (0) / 0.28 |
| 10305038 | 159 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 1.29 |
| 16661860 | 183 | 1 | **0 (-1) / 4.64** | **0 (-1) / 5.06** | 1 (0) / 1.83 |
| 11520512 | 204 | 1 | **0 (-1) / 8.73** | 1 (0) / 15.00 | 1 (0) / 1.98 |

### EternaFold annealing

| Puzzle | L | Start | Port | Rescue | Python |
|---|---:|---:|---:|---:|---:|
| 13353712 | 72 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 13356965 | 105 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 16536619 | 310 | 1 | **0 (-1) / 12.25** | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 13520397 | 390 | 3 | 3 (0) / 15.00 | 3 (0) / 15.01 | 3 (0) / 15.00 |
| 11694388 † | 46 | 7 | **0 (-7) / 0.86** | **0 (-7) / 0.81** | **0 (-7) / 0.97** |
| 10283500 † | 64 | 7 | 1 (-6) / 15.00 | 1 (-6) / 15.00 | 1 (-6) / 15.00 |
| 13827799 † | 109 | 47 | 3 (-44) / 15.00 | 4 (-43) / 15.00 | 2 (-45) / 15.00 |
| 10653586 † | 235 | 60 | 44 (-16) / 15.00 | 24 (-36) / 15.00 | 24 (-36) / 15.00 |
| 13830731 † | 244 | 88 | 8 (-80) / 15.00 | 10 (-78) / 15.00 | 9 (-79) / 15.00 |
| 11587800 † | 257 | 79 | 36 (-43) / 15.00 | 10 (-69) / 15.00 | 24 (-55) / 15.00 |
| 10207509 | 52 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 14290155 | 69 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 16490930 | 82 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 10130576 | 90 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 11320668 | 103 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 10305038 | 159 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 16661860 | 183 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |
| 11520512 | 204 | 1 | 1 (0) / 15.00 | 1 (0) / 15.00 | 1 (0) / 15.00 |

### LinearFoldE fast search

| Puzzle | L | Start | Port | Rescue | Python |
|---|---:|---:|---:|---:|---:|
| 12294884 | 626 | 5 | 4 (-1) / 15.18 | 2 (-3) / 15.05 | 7 (+2) / 21.30 |
| 10658910 † | 180 | 48 | 16 (-32) / 15.01 | 20 (-28) / 15.01 | 9 (-39) / 15.08 |
| 13375276 † | 284 | 141 | 3 (-138) / 15.03 | 6 (-135) / 15.02 | 153 (+12) / 15.21 |
| 13527051 † | 285 | 165 | 68 (-97) / 15.02 | 77 (-88) / 15.00 | 147 (-18) / 15.60 |
| 13419757 † | 292 | 91 | 23 (-68) / 15.02 | 28 (-63) / 15.01 | 52 (-39) / 15.96 |
| 14245949 † | 382 | 133 | 10 (-123) / 15.00 | 54 (-79) / 15.00 | 62 (-71) / 15.74 |
| 13549097 † | 396 | 183 | 8 (-175) / 15.04 | 131 (-52) / 15.07 | 174 (-9) / 15.64 |
| 13524975 † | 427 | 226 | 39 (-187) / 15.00 | 54 (-172) / 15.10 | 141 (-85) / 21.60 |
| 14311541 † | 428 | 114 | 114 (0) / 15.04 | 102 (-12) / 15.02 | 114 (0) / 16.24 |
| 13538370 † | 438 | 192 | 39 (-153) / 15.04 | 111 (-81) / 15.05 | 197 (+5) / 15.11 |

### Vienna and Vienna2 switches

| Puzzle | L | Start | Port | Rescue | Python |
|---|---:|---:|---:|---:|---:|
| 2247421 (2 states) | 38 | 3 | 3 (0) / 0.87 | 3 (0) / 3.16 | 3 (0) / 0.12 |
| 5289724 (2 states) | 83 | 1 | 1 (0) / 0.29 | 1 (0) / 14.99 | 1 (0) / 0.41 |
| 5281205 (2 states) | 112 | 4 | 4 (0) / 3.16 | 4 (0) / 15.00 | 4 (0) / 4.46 |
| 5289754 (2 states) | 112 | 14 | 12 (-2) / 5.27 | 14 (0) / 15.00 | 13 (-1) / 1.84 |
| 5307425 (3 states) | 148 | 2 | 2 (0) / 6.10 | 2 (0) / 15.00 | 2 (0) / 5.87 |
| 7230964 (2 states) | 168 | 4 | 4 (0) / 6.10 | 4 (0) / 15.01 | 4 (0) / 3.44 |
| 5300598 (3 states) | 181 | 14 | 11 (-3) / 3.84 | 11 (-3) / 15.00 | 11 (-3) / 8.30 |
| 16665905 (3 states) | 192 | 10 | 5 (-5) / 5.36 | 9 (-1) / 15.01 | 10 (0) / 6.83 |
| 9529043 (V2, 2 states) | 200 | 1 | 1 (0) / 8.75 | 1 (0) / 15.03 | 1 (0) / 10.80 |
| 7274261 (3 states) | 284 | 18 | 14 (-4) / 15.00 | 17 (-1) / 15.04 | 14 (-4) / 17.15 |

## Reproduction and verification

The native build used GCC 13.3. Up to eight independent one-thread solver processes ran concurrently. Engine initialization, generating shared starts, and post-run audits were outside the timed C++ call. Python times are the solvers' own elapsed times. The budget is cooperative. Some searches exhausted their neighborhoods early. In-flight work sometimes ran over, especially Python LinearFoldE batches (maximum 21.60 s).

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines"
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
b=/tmp/v1_1_bench/hard_ef_lfe_switch
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_efsw.cpp -ldl -o /tmp/bench_efsw
/tmp/bench_efsw "$b.csv" "${b}_seeds.tsv" 13356965 fast 15 17
```

[bench_efsw.cpp](../tests/bench_efsw.cpp) takes CSV, TSV, puzzle ID, method, seconds and seed. Use `fast` / `Fast` for EternaFold or LinearFoldE, `sa` / `Anneal` for EternaFold, and `switch` / `Switch` for Vienna switches. Lowercase selects the new code. The output fields are puzzle ID, method, length, start bp, audited final bp, claimed solve, audited solve, seconds, search evaluations, stage and sequence. Method `seed` emits the common starting sequence. To audit a Python result use `/tmp/bench_efsw "$b.csv" "$sequence" "$id" eval`.

For each Python attempt a fresh interpreter imported the unmodified plugins from `omni_plugins` with the same CSV row and field 11 of the driver's `seed` output. The interpreter was `~/src/autokit/evolved_kits/inv_rna/external/venv/bin/python` with `RNANVIL_LIBEF=$PWD/engines/libefold_fast.so`. The hub and plugins used the installed CONTRAfold, LinearFoldE and Vienna2 fallbacks under `~/src/eterna_engines` and the switch kit under `~/src/autokit_switch/kit`.

- Fast used `ef_fast_polish.polish_one(row, [seq], ef, pool, seconds=15, seed=17)` with `ef_backend.EternaFoldLib()` and a single-worker `LinearFoldEPool` for LinearFoldE, or `None` for EternaFold.
- SA used `ef_sa_bp1.solve_one(row, seq, ef, 15, random.Random(17))`. On 11694388 the Python plugin tried to unpack the backend's structure string as a tuple. That case was rerun with an in-memory return-shape adapter, `original = ef.contrafold_viterbi` followed by `ef.contrafold_viterbi = lambda s: (original(s), None)`. The original prediction was preserved.
- Switch used `switch_polish._setup_env()` and `switch_polish.polish_switch(row, seq, 15, 17)`.

**Audit.** A portable build of `src/main.cpp` (zero ZMM instructions) re-evaluated all 168 outputs with `--threads 1 --eval-only --seq`. All 9 port, 9 rescue and 2 Python claims passed. Separate per-method runs of `verify_omni_audit.py --sample 0` against stock `check_design.py` confirmed all 20, including repeated IDs across methods. The unchanged main binary passed `tests/test_smoke.py` on 13 sample puzzles and five site-dispatch checks.

A separate native AddressSanitizer and UndefinedBehaviorSanitizer harness checked four-state fixtures, locked and unlocked components of 4 through 2,048 nodes, the 256-assignment limit at 24 nodes, canonical sampled assignments, quota-donor moves, run constraints and the CG/UA correction. The survivor set itself contains six two-state and four three-state switches.

**Emscripten.** Both header-only translation units below passed with zero errors. This verifies compilation only. Browser runtime and deployment were outside this change.

```bash
em=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for mod in V1 V2; do
printf '#include "solver_ef_polish.hpp"\n#include "solver_switch_polish.hpp"\n' | "$em" -x c++ -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_$mod -fsyntax-only - && echo "$mod OK"
done
```
