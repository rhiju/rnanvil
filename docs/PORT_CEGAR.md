# C++17 local CEGAR benchmark

On the supplied 28 hard survivors, **P99 solved 8, motif search solved 7, and baseline solved 3**. The new entry points together covered 8 distinct puzzles. They added 5 over baseline (1612131, 3342289, 466157, 5151909, 6201691). The union counts two separate runs per puzzle.

## Hard-survivor results

The CSV contained 26 Vienna and two EternaFold puzzles, lengths 31–427. The seed TSV supplied 21 sequences and seven empty fields. A separate evaluation found 19 warm starts at bp 1 and two at bp 2. All methods used seed 17, a 15-second wall budget per puzzle, one thread per process, and the same warm starts. One run per method on this selected sample does not establish a general speedup.

| Original rescue stratum | Puzzles | Baseline | Motif | P99 | Either new solver |
|---|---:|---:|---:|---:|---:|
| p99_rescue | 10 | 1 | 1 | 2 | 2 |
| motif_clamp_rescue | 8 | 0 | 0 | 0 | 0 |
| lns_cpsat_rescue | 8 | 1 | 5 | 5 | 5 |
| ef_cegar_rescue | 2 | 1 | 1 | 1 | 1 |
| Total | 28 | 3 | 7 | 8 | 8 |

The biggest improvement was on the LNS stratum. All eight motif-clamp puzzles remained one pair away, including the six cold starts. The cold EternaFold puzzle 11571207 retained many defects.

Each result gives **final bp / elapsed seconds**. The two delta columns subtract baseline bp from the corresponding final bp. Negative values indicate improvement. Times include search and initial certification. A fold in progress can finish just after the deadline.

### `p99_rescue`

| Puzzle | Length | Baseline | Motif | Δ bp | P99 | Δ bp |
|---|---:|---:|---:|---:|---:|---:|
| 4782306 | 89 | 1 / 15.002 | 1 / 15.001 | 0 | 1 / 15.002 | 0 |
| 8211490 | 50 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 6201691 | 59 | 1 / 15.000 | **0 / 5.165** | -1 | **0 / 2.246** | -1 |
| 5980965 | 64 | 1 / 15.001 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 4733568 | 72 | **0 / 0.682** | 1 / 15.000 | 1 | **0 / 0.889** | 0 |
| 3184969 | 75 | 1 / 15.001 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 4678864 | 98 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.001 | 0 |
| 4180191 | 109 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 5420566 | 109 | 1 / 15.001 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 6704484 | 119 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.004 | 0 |

### `motif_clamp_rescue`

| Puzzle | Length | Baseline | Motif | Δ bp | P99 | Δ bp |
|---|---:|---:|---:|---:|---:|---:|
| 7928522 | 49 | 1 / 15.000 | 1 / 15.001 | 0 | 1 / 15.002 | 0 |
| 8906486 | 49 | 1 / 15.001 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 2462164 | 31 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 7930423 | 34 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.001 | 0 |
| 7489895 | 36 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 5072969 | 37 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 7251398 | 40 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 1006862 | 41 | 1 / 15.000 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |

### `lns_cpsat_rescue`

| Puzzle | Length | Baseline | Motif | Δ bp | P99 | Δ bp |
|---|---:|---:|---:|---:|---:|---:|
| 6272692 | 87 | 1 / 15.001 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 908772 | 134 | 1 / 15.006 | 1 / 15.000 | 0 | 1 / 15.000 | 0 |
| 466157 | 265 | 1 / 15.012 | **0 / 1.375** | -1 | **0 / 0.779** | -1 |
| 1612131 | 342 | 1 / 15.058 | **0 / 4.431** | -1 | **0 / 8.284** | -1 |
| 2366528 | 394 | **0 / 11.181** | **0 / 1.328** | 0 | **0 / 1.442** | 0 |
| 5151909 | 400 | 1 / 15.010 | **0 / 1.527** | -1 | **0 / 1.412** | -1 |
| 3342289 | 317 | 1 / 15.056 | **0 / 0.222** | -1 | **0 / 0.655** | -1 |
| 564942 | 397 | 2 / 15.057 | 1 / 15.000 | -1 | 1 / 15.000 | -1 |

### `ef_cegar_rescue`

| Puzzle | Length | Baseline | Motif | Δ bp | P99 | Δ bp |
|---|---:|---:|---:|---:|---:|---:|
| 13325958 | 313 | **0 / 9.536** | **0 / 0.573** | 0 | **0 / 0.607** | 0 |
| 11571207 | 427 | 68 / 15.007 | 58 / 15.007 | -10 | 60 / 15.001 | -8 |

## Independent checks

**FP = 0 across 18 claims** (3 baseline, 7 motif, 8 P99). Each of the 84 reported sequences was evaluated again in a fresh baseline process with `--ids ID --threads 1 --eval-only --seq SEQ`. Every final bp matched, and each claimed solve returned both `solved=true` and `bp=0`. Counts include repeated puzzle IDs across methods.

A temporary exhaustive test compared the full feasible sequence sets for a five-unit window across four folders, two quota modes and eight margins. All 64 comparisons matched. It included a half lock, run thresholds of three, GC/GU/AU bounds, a missing-pair cut and an alternative pair that can be broken. The baseline also passed all 13 examples and the aptamer dispatch regressions in `tests/test_smoke.py`.

## Search and certification

Both public functions in `src/solver_cegar_lns.hpp` use the caller's engine, stop flag, and absolute `now_sec()` deadline. The header adds no library, worker, or process launcher. Native EngineHub can itself invoke external backends for LinearFoldE, Vienna2 sites and EternaFold certification. WASM uses the existing in-process paths. The port is callable directly. This change leaves production dispatch, the standalone page and the shipped modules unchanged.

* **Feasibility.** Each target pair is one variable with six oriented canonical words. Each unpaired position has four choices. Filtering by the two locks preserves both legal partners of a half-locked G or U. U1's effective quota bounds propagate the fixed counts and complementary totals. GC is a maximum, GU and AU are minima. The search subtracts active pairs from the fixed counts, then checks reachable counts using the mandatory and possible classes of the remaining units. Unassigned positions break runs temporarily. Each placement checks both endpoints against assigned neighbors and fixed flanks, rejecting a run when it reaches the validator's threshold.
* **Windows and donors.** A seed is repaired if necessary. The search draws parents from up to 20 elites and follows target and predicted partners from a defect. One and two hops add sequence neighbors and touching loop boundaries. A third pass samples a compact stem and loop block. The first two passes cap the active list at 9 and 15 units. On alternate constrained passes a single external donor joins the window and all three totals are fixed to the parent's counts. The donor can offset exactly one local class exchange. Other passes use all available quota slack.
* **Branch and bound.** Static minimum remaining values and incident cut counts determine the order, with reversed passes to vary which variables are explored most thoroughly. The objective combines full target energy differences for individual substitutions, mixed differences for adjacent stacked pairs, an edit penalty, seeded jitter and a capped worst-rival penalty. Conditional minima and maxima bound the individual terms as variables are assigned. This treats stack interactions exactly in the ranking model. Higher-order loop interactions can change the true energy, so the ranking model alone never decides a rival comparison or a solve.
* **Cuts.** A bank of up to 64 distinct structures includes the returned fold and local splices split at common enclosing pairs and disjoint change intervals. Only the affected loop boundaries can change the energy difference. A broken off-target pair discharges the cut. Otherwise the search checks `E(target) - E(rival) < margin_cut` using Vienna pair-table energies with state bonuses, or negated EternaFold structure scores for EF and LinearFoldE. For a primary cut with at most 1,024 projected assignments the search tabulates exact prefix minima and maxima. Other cuts are tested when their last relevant unit is assigned. The solver alternates strict improvements and ties, with occasional slack for intermediate repairs. The LinearFoldE screen uses EngineHub's EF scoring convention. LinearFoldE itself decides the fold.
* **Refinement.** Each pass keeps up to six candidates, or eight for a fixed tetraloop cap, and screens again after each new counterexample. The explicit Vienna clamp tests one-base bulges against deletion, slip and helix-extension alternatives while changing adjacent junction bases. Empty or exhausted searches change window, parent or donor. The 40,000-node limit bounds each search, so failure to find a candidate does not prove infeasibility. There is no fixed per-iteration wall-time guarantee.
* **P99.** The first pass limits jumps to two or three edited units. P99 also gives the existing U1 polisher one bounded near-miss sweep on supported Vienna and EF inputs and imports its rival structures. The remaining passes use the shared B&B. Stage labels are `p99_cuts` and `p99_bnb` for P99 and `cegar_bnb`, `cegar_lns` and `cegar_clamp` for motif search.
* **Verdict.** Before a candidate enters the common fold path the full sequence must pass lock, canonical-pair, quota and run checks. A zero-distance fast evaluation triggers `hub.evaluate(pz, seq, true)`. Only `ev.solved && ev.bp == 0` sets the solved flag. The benchmark driver repeats that check outside the timed interval.

## Reproduction

The baseline was built from unchanged `efe4130` with the same portable flags, with zero ZMM instructions. The driver accepts the six-field seed TSV directly. The baseline reads only the first two fields, so its input was projected to ID and sequence. The optional last driver argument selects a single ID. The measured run launched one driver process per puzzle with up to eight concurrent processes and ran the two entry points separately.

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines"
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export OMP_NUM_THREADS=1
export B=/tmp/v1_1_bench/hard_cegar_lns
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj src/main.cpp -ldl -o /tmp/rnanvil_base
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_cegar.cpp -ldl -o /tmp/bench_cegar
awk -F'\t' 'length($6) {print $1 "\t" $6}' "${B}_seeds.tsv" >/tmp/cegar_init.tsv
/tmp/rnanvil_base --csv "$B.csv" --init-tsv /tmp/cegar_init.tsv --threads 1 --jobs 8 \
  --seconds 15 --seed 17 --out /tmp/cegar_base.jsonl
for mode in motif p99; do
  mkdir -p "/tmp/cegar_$mode"
  cut -f1 "${B}_seeds.tsv" | xargs -P8 -n1 sh -c \
    '/tmp/bench_cegar "$0" "$B.csv" "${B}_seeds.tsv" 15 17 "$1" >"/tmp/cegar_$0/$1.json"' "$mode"
done
```

## WASM and cross-engine verification

Emscripten 7.0.5 passed both syntax checks with zero errors. The check translation unit consisted of `#include "solver_cegar_lns.hpp"`.

```bash
EM=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for v in 1 2; do
  echo '#include "solver_cegar_lns.hpp"' |
    "$EM" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_V$v -fsyntax-only -x c++ -
done
```

The raw V1 object from `em++ -O3 -c` was 726,511 bytes. At `-Oz` it was 786,623 bytes. These relocatable objects include engine, U1 and standard library instantiations, symbols and relocations. To estimate the incremental WASM cost, I compiled `src/wasm_api.cpp` with `RNANVIL_WASM_V1` and measured the difference when adding a second translation unit exporting one runtime selector for both entry points. The selector forwards all arguments, including the seed list and polish flag.

| API / solver / wasm-opt | API alone, bytes | With selector, bytes | Added bytes |
|---|---:|---:|---:|
| `-Oz / -Oz / -Oz` | 563,245 | 589,610 | 26,365 |
| `-O3 / -Oz / -O3` | 1,451,658 | 1,485,942 | 34,284 |
| `-O3 / -O3 / -O3` | 1,451,658 | 1,515,517 | 63,859 |

The separate `-Oz` solver object keeps the optimized increment below 35 KB even with the API compiled at `-O3`. The all-`-O3` increment exceeds 50 KB. The estimate uses `wasm-ld --no-entry --allow-undefined --strip-all` with the three existing JSON exports, plus the selector export in the second link, followed by `wasm-opt --all-features` at the indicated level. Both links leave external engine symbols unresolved. These are size probes only. No browser runtime or standalone deployment was tested.

Additional native two-second trials used one example each for Vienna (16622408), Vienna2 (7558174), EternaFold (16644129) and LinearFoldE (14254559). Motif solved all four. P99 solved three, ending at bp 1 on Vienna2. All seven claims passed separate single-threaded CLI evaluation. These trials are excluded from the 28-puzzle totals.
