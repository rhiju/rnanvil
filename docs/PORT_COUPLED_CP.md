# Coupled constraint search and rival cuts

## Scope

`coupled_cp::solve_lns_rival_cuts` accepts the same arguments as the CEGAR entry points. It supports nested single-state Vienna, Vienna2, EternaFold and LinearFoldE puzzles. The new `cegar_lns::solve_ef_cegar_sat` selects the EF/LF path. The existing P99 and motif entry points spend 45% of the time remaining after initialization on coupled rounds, then continue their local search. Shared seed, cut and evaluation code lives in `cegar_lns::RivalSearch`. There are no dispatcher changes.

The search uses the existing EngineHub. It adds no dependency, worker, process launch or parallel region. EngineHub's native defaults can themselves invoke external programs. The benchmark links the in-process LF wrapper and uses EF Viterbi in process. A candidate reaching zero BP must pass a fresh default `hub.evaluate(p,s)` before publication. Each benchmark solve gets another independent call with the same hub configuration.

## Model and bounds

Construct `CoupledBlockCP(p,g,seq,positions)` with zero-based positions. Selecting either endpoint activates the pair. The domain contains canonical words compatible with both locks. Inactive units contribute fixed counts. The seven entries of `lo` and `hi` represent GC, AU, GU, A, C, G and U in that order. Set entries 3 through 6 before solving to impose nucleotide composition bounds. The shared Puzzle parser has no MIN/MAX nucleotide fields, so those bounds are available through the model API only. GC is a maximum, AU and GU are minima, and the explicit opposite bounds also apply. A CONSECUTIVE threshold of n forbids runs of length n.

Each propagation pass computes the lower and upper contributions of every domain. It removes a word if fixing it would put a count outside the remaining reachable interval. A forbidden run becomes a clause requiring a different nucleotide somewhere in the window. A single remaining possible witness restricts that unit's domain. Propagation repeats to a fixed point. The warm start uses the parent words. Branching uses minimum domain size, then highest cut degree. The sum of term maxima bounds each margin from above and thus bounds the required slack from below. Combined with minimum remaining edits this gives an optimistic objective bound. At singleton domains the bound is the model score.

`add_cut(offset,rhs,hard)` returns a cut with indexed `coef[unit][word]` rows. Its margin is offset plus the selected entries and any joint table values. Hard cuts require margin at least rhs. Soft cuts charge the positive shortfall. The objective maximizes the capped minimum margin minus per-base edit cost and total slack cost. The default search retains six candidates. A truncated run gives no infeasibility proof.

## Rival construction and limits

* Defects, rival partners, neighboring stem positions and quota donors fill blocks of 12, 24, 40 and 56 mutable positions. Improvement resets the expansion schedule. P99 doubles those budgets and uses soft slack with randomized edit costs. Motif activates all unlocked positions at length up to 55. Its clamp pass optimizes a single strict rival margin and reranks the proposals by joint energy differences.
* The cut bank retains up to 64 learned structures including local splices. A round uses the current MFE and up to 11 other rivals. Every fourth round also scores single-pair deletions of the MFE and retains up to five within one energy or score unit. This is a restricted suboptimal neighborhood. It does not enumerate k-best folds.
* Vienna uses indexed single-unit changes in rival minus target energy. A noncanonical rival pair discharges its conditional cut. Joint edits can have nonlinear effects, so this linearization can miss candidates. Strict rounds require positive margin, with periodic relaxation for tied or distant parents.
* EF and LF cancel matching score terms, then tabulate the remaining pair, stack, hairpin, bulge, internal, multiloop and exterior terms over the incident units. Each term is rounded to milli-units. LF uses 0.4696145329 for the CGUA stack. The dedicated objective is `min(500, worst_margin) - 120 * changed_bases`. Strict rounds require at least one milli-unit. Every third round permits ties and relaxes the margin floor for parents above two BP. P99 separately applies its slack objective.
* Each CP call has a 12,000-node ceiling and a wall budget of 10 ms plus one ms per requested position, clipped to the remaining slice. The seed controls choices, but elapsed-time cutoffs can change the last explored node. Stop and time checks are cooperative. An ongoing engine call or inherited seed repair cannot be interrupted. The limits are not hard real-time guarantees for the complete solver. WASM was syntax checked only. Browser timings remain unmeasured.

## Verification

GCC 13.3, C++17, one thread. ASan and UBSan passed 100 exhaustive model comparisons (67 feasible, 33 infeasible), five run/budget/stop checks, four propagation sizes, one conditional breaker test and 288 EF/LF table comparisons against direct scoring. The score comparison allows less than five milli-units for per-term rounding. LeakSanitizer was disabled because this sandbox traces the process. Both Emscripten syntax checks passed, including the existing WASM API translation unit.

### Native benchmark

Baseline is commit `720df7715070654d1e364ca139aa522ffaca8dc7`. Each arm used seed 17, worker 0 and 500 ms per puzzle with no supplied seed sequence. The harness merges all_tried_puzzles and survivors_nonnp by ID and selects the shortest eligible single-state puzzles in each folder. Nineteen have quota or run rules. The five others have historical best BP at most six in omni_final_survivors. That historical result is a selection criterion only. There were four distinct LF puzzles in the input structure files.

The first two arms call P99 on constrained puzzles and motif on the remaining puzzles. The third uses standalone LNS including the dedicated EF/LF entry point. Each cell shows verified solves and the sum of final BP distances, lower distance being better.

| Engine | Cases | v1.3 solves / BP | Upgraded solves / BP | Standalone solves / BP |
|---|---:|---:|---:|---:|
| Vienna | 7 | 1 / 30 | 1 / 23 | 1 / 34 |
| Vienna2 | 7 | 0 / 46 | 0 / 48 | 0 / 44 |
| EternaFold | 6 | 3 / 46 | 3 / 47 | 1 / 66 |
| LinearFoldE | 4 | 0 / 750 | 0 / 697 | 0 / 676 |
| Total | 24 | 4 / 872 | 4 / 815 | 2 / 820 |

All 10 reported solves across 72 runs passed re-evaluation, **FP = 0**. Relative to v1.3 the upgraded arm improved/tied/regressed on 7/13/4 puzzles and standalone on 7/8/9. The upgraded arm's BP reduction came mainly from one long LF puzzle. Solve count was unchanged. Two upgraded LF runs took 618 and 592 ms against the 500 ms budget. The slowest baseline took 1,027 ms and the slowest standalone run took 500 ms at integer-ms resolution. These single-seed results do not establish general solve-rate parity.

| Puzzle IDs in run order | v1.3 BP | Upgraded BP | Standalone BP |
|---|---|---|---|
| 16660541, 8718936, 5366377, 3263351, 3618845, 6166391, 6497019 | 0,4,6,8,2,4,6 | 0,2,5,6,2,5,3 | 0,9,3,9,6,5,2 |
| 9705988, 9705961, 8970444, 9705957, 9705965, 9705950, 10105484 | 1,7,12,1,8,2,15 | 1,7,11,1,8,2,18 | 1,7,10,1,8,2,15 |
| 16645489, 16648776, 16665063, 16664098, 16664571, 16660651 | 0,0,0,15,21,10 | 0,0,0,28,8,11 | 5,0,1,20,20,20 |
| 14248637, 14312344, 14312356, 16584256 | 172,272,269,37 | 172,219,269,37 | 153,224,211,88 |

### Reproduction from the RNAnvil directory

The benchmark injects the historical header from Git under a separate namespace. The local LF source used here has the same feature weights as engine_src/feature_weight_e.h.

```bash
export TMPDIR="$PWD"
data=$HOME/src/eterna_hard_setup/rnanvil
lf=$HOME/src/eterna_engines/LinearFold/src
g++ -Isrc -std=c++17 -O0 -fsanitize=address,undefined -fno-omit-frame-pointer \
  tests/bench_coupled_cp.cpp -o bench_cp_san
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 ./bench_cp_san
g++ -std=c++17 -O2 -Dis_cube_pruning -Dis_candidate_list -I"$lf" \
  -c src/lfe_inproc.cpp -o bench_cp_lf.o
{
  echo 'extern "C" int rnanvil_lfe_fold_inproc(const char*,char*,double*);'
  git show 720df77:public/rnanvil/src/solver_cegar_lns.hpp | sed '1d;s/cegar_lns/baseline/g'
  cat tests/bench_coupled_cp.cpp
} | g++ -Isrc -std=c++17 -O2 -DWITH_BASELINE -DRNANVIL_WASM_LFE \
  -x c++ - -x none bench_cp_lf.o -o bench_cp
./bench_cp "$data" .50
source "$data/work/emsdk/emsdk_env.sh"
export EMCC_FROZEN_CACHE=1
for flag in '' '-DRNANVIL_WASM_V2'; do
  em++ -std=c++17 -Isrc -DRNANVIL_WASM $flag -fsyntax-only \
    tests/bench_coupled_cp.cpp src/wasm_api.cpp
done
```
