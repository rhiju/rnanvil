# Motif clamping and R6 switches

## Benchmark

The standalone ports solved **11/35** rows at seed 17, compared with **5/35** for v1.1. Motif clamping solved 3/14 and R6 solved 8/21. All **16/16** solve claims across both arms passed independent evaluation with **FP = 0**.

The ports added seven wins over baseline. The three motif wins were cold starts (`7489895`, `7251398`, `1006862`). The four additional switch wins were `3418073`, `6310893`, `9312784` and `11321910`. Baseline alone solved `10179484`, where R6 finished at bp 107. Neither method solved any of the five `hard_sw_other` rows. All 11 unresolved motif trials ended at bp 1. The 339-base switch `11321910` finished close to the deadline, so timing variation can affect this count.

The supplied CSV has 35 trials and 34 distinct IDs. Rows 32 and 33 are byte-identical puzzle records for `8602480`. I ran them separately and included the eight-state puzzle `8613490`. The 14 single-state Vienna puzzles span 31–72 bases. Only `7928522` and `8906486` had warm starts, both at bp 1. The other 12 motif trials and all 21 switch trials started cold. Switches span 53–400 bases and include Vienna2. This is a single seed on a selected hard set. It does not measure general solve rates.

| Stratum | Trials | v1.1 | Motif clamp | R6 |
|---|---:|---:|---:|---:|
| `motif_clamp_p34` | 14 | 0 | 3 | — |
| `r6_sw_p234` | 16 | 5 | — | 8 |
| `hard_sw_other` | 5 | 0 | — | 0 |

Each result shows **bp / elapsed seconds**. Bold marks an independently verified solve. A zero energy gap by itself can still mean the engine returned a different structure. Timing includes the in-solver certification. An in-progress fold can finish beyond the deadline.

### `motif_clamp_p34`

| Row | ID | Engine | Bases | States | v1.1 | `solve_motif_clamp` | Port gap (kcal/mol) |
|---:|---:|---|---:|---:|---:|---:|---:|
| 0 | 7928522 | Vienna | 49 | 1 | 1 / 15.001 | 1 / 15.002 | 0.00 |
| 1 | 8906486 | Vienna | 49 | 1 | 1 / 15.001 | 1 / 15.001 | 0.30 |
| 2 | 2462164 | Vienna | 31 | 1 | 1 / 15.002 | 1 / 15.001 | 0.00 |
| 3 | 7930423 | Vienna | 34 | 1 | 1 / 15.001 | 1 / 15.002 | 0.00 |
| 4 | 7489895 | Vienna | 36 | 1 | 1 / 15.001 | **0 / 1.534** | 0.00 |
| 5 | 5072969 | Vienna | 37 | 1 | 1 / 15.001 | 1 / 15.003 | 0.00 |
| 6 | 7251398 | Vienna | 40 | 1 | 1 / 15.001 | **0 / 5.140** | 0.00 |
| 7 | 1006862 | Vienna | 41 | 1 | 1 / 15.001 | **0 / 0.820** | 0.00 |
| 8 | 5404194 | Vienna | 47 | 1 | 1 / 15.001 | 1 / 15.001 | 0.20 |
| 9 | 2518098 | Vienna | 49 | 1 | 1 / 15.001 | 1 / 15.001 | 0.00 |
| 10 | 7306936 | Vienna | 51 | 1 | 1 / 15.002 | 1 / 15.003 | 0.60 |
| 11 | 2477684 | Vienna | 53 | 1 | 1 / 15.001 | 1 / 15.002 | 0.00 |
| 12 | 5994288 | Vienna | 69 | 1 | 1 / 15.001 | 1 / 15.003 | 0.50 |
| 13 | 4186652 | Vienna | 72 | 1 | 1 / 15.001 | 1 / 15.002 | 0.50 |

### `r6_sw_p234`

| Row | ID | Engine | Bases | States | v1.1 | `solve_switch_r6` | Port gap (kcal/mol) |
|---:|---:|---|---:|---:|---:|---:|---:|
| 14 | 13337805 | Vienna2 | 53 | 4 | **0 / 6.942** | **0 / 1.299** | 0.00 |
| 15 | 9487584 | Vienna2 | 70 | 2 | 2 / 15.003 | 2 / 15.002 | 0.90 |
| 16 | 3418073 | Vienna | 80 | 3 | 1 / 13.185 | **0 / 10.268** | 0.00 |
| 17 | 3453927 | Vienna | 80 | 3 | **0 / 4.768** | **0 / 0.692** | 0.00 |
| 18 | 6310893 | Vienna | 81 | 3 | 3 / 13.129 | **0 / 1.461** | 0.00 |
| 19 | 8774758 | Vienna | 136 | 3 | **0 / 10.728** | **0 / 0.501** | 0.00 |
| 20 | 9312784 | Vienna | 136 | 3 | 19 / 15.012 | **0 / 3.248** | 0.00 |
| 21 | 9376401 | Vienna | 136 | 3 | 5 / 15.001 | 1 / 15.002 | 1.00 |
| 22 | 8606504 | Vienna | 174 | 3 | 7 / 15.000 | 6 / 15.006 | 2.80 |
| 23 | 11903188 | Vienna | 180 | 2 | 6 / 15.008 | 1 / 15.002 | 0.00 |
| 24 | 10179484 | Vienna | 257 | 2 | **0 / 14.058** | 107 / 15.016 | 7.24 |
| 25 | 10693462 | Vienna | 300 | 2 | 6 / 15.019 | 27 / 15.006 | 4.24 |
| 26 | 11321910 | Vienna | 339 | 2 | 250 / 15.027 | **0 / 14.800** | 0.00 |
| 27 | 3410938 | Vienna | 350 | 2 | 41 / 15.020 | 44 / 15.020 | 3.20 |
| 28 | 7438220 | Vienna | 384 | 2 | **0 / 7.772** | **0 / 4.789** | 0.00 |
| 29 | 7782772 | Vienna | 391 | 2 | 12 / 15.000 | 99 / 15.003 | 17.19 |

### `hard_sw_other`

| Row | ID | Engine | Bases | States | v1.1 | `solve_switch_r6` | Port gap (kcal/mol) |
|---:|---:|---|---:|---:|---:|---:|---:|
| 30 | 4769633 | Vienna | 265 | 2 | 3 / 15.006 | 33 / 15.013 | 6.50 |
| 31 | 8842353 | Vienna | 361 | 3 | 263 / 15.042 | 180 / 15.039 | 32.80 |
| 32 | 8602480 | Vienna2 | 400 | 2 | 128 / 15.006 | 120 / 15.016 | 14.70 |
| 33 | 8602480 | Vienna2 | 400 | 2 | 128 / 15.060 | 120 / 15.037 | 14.70 |
| 34 | 8613490 | Vienna2 | 400 | 8 | 1802 / 15.829 | 1816 / 15.061 | 406.46 |

## What the headers implement

### `rnanvil::motif_clamp::solve_motif_clamp`

* The search uses the lock-filtered base and canonical pair domains from `solver_cegar_lns.hpp` and U1 quota checks. A cold pass assembles fragments from leaves toward the root. Later passes start at missing pairs or near extra pairs and vary the enclosing radius from zero to three. Small hairpins stay intact. A fixed GC stem and tetraloop stand in for distant child subtrees.
* The strict search adds two fixed GC pairs around the fragment. It branches on up to nine units and prunes by partial run lengths and suffix bounds on the three pair-count changes. Each change lies in −1 through +1. It checks deletions, one-arm slips and extensions, shortlists assignments by local energy, then calls the matching Vienna fold on the actual fragment.
* A matching traceback alone is insufficient for a strong clamp. For shortlisted matches the solver enumerates nested canonical alternatives with at least three intervening bases, computing Vienna structure energies with the same dangle setting. An alternative less than 0.5 kcal/mol above target becomes a new cut. The search retains inequalities by fragment shape and separately learns full-strand MFE counterexamples. A truncated separation search (180,000 nodes or deadline) cannot certify a margin. The strict pass skips fragments over 40 bases.
* For quota-bound puzzles a nonzero class change can be offset by one outside pair of the opposite change. The solver tries each legal donor word and checks the complete sequence before rival screening. Direct patches are also eligible when the quotas already permit them. GC is an upper bound, GU and AU are lower bounds. Explicit minima, maxima, locks and forbidden runs still apply.
* The Python solvers also use exterior dangles and weaker fallbacks. A separate search tests open-ended fragments, including tetraloop substitutions and capped internal loops, and freezes promising assignments during full-strand redesign. It allows ties on some passes. Learned cuts guide annealing and full-strand repairs. The 0.5 margin applies to **strict local clamps**, not to the final strand or to these fallback proposals. The search is bounded and incomplete.
* Progress uses `mclamp_sub`, `mclamp_cegar` and `mclamp_donor`.

### `rnanvil::sw_r6::solve_switch_r6`

* The union graph includes only required states. The port reuses `sw_omni::OmniComponent` for legal polarities, lock propagation, enumeration and neighbors. It favors GC on conserved stacks and uses a weaker bias on switching paths. At 150 bases and above, the first opening gets three coordinate passes over joint target stability, cross-state deficits and maximal-stack deletions.
* Joint annealing explores unpaired sites on hairpins, bulges, internal loops and multiloops. It also proposes coordinated triloop, tetraloop, 1×1 and 2×2 words. Each structural energy is evaluated once per candidate and adjusted for the site bonus in each state. The search includes competing targets, ligand-site openings, isolated-pair deletions, closures, slides and MFE rivals. Independent changes inside shared pairs yield additional rivals.
* A priority queue ranks complete candidates by summed positive state gaps, 0.35 times the worst gap and a length-scaled pair-defect penalty. A second queue ranks one- and two-component proposals on conflicting pairs and their adjacent loop faces. It rechecks proposals after learning new folds. Progressive probing starts with the highest-cost state, using `state_energy`, ordinary folds, legacy site selection or loop-site folding as appropriate. If a rival bound is violated, an unimproved conflict or excessive partial cost can stop the remaining folds.
* Up to ten diverse elites exchange whole components, favoring the parent with fewer wrong partners. Repair uses legal component words and rechecks quotas and runs, with parental reversion available. Progress uses `sw_r6_init`, `sw_r6_loop`, `sw_r6_bfs` and `sw_r6_xover`.
* These are ports of the requested mechanisms. The C++ search uses its own bounded scheduling and energy evaluation. It does not reproduce the Python agents' full portfolio of specialized repeat and branch solvers.

## Build and verification

The two entry points are standalone. No dispatcher or deployed WebAssembly artifact changed. Neither header launches threads or subprocesses or links a new library. The existing native EngineHub uses its persistent `vienna2_site` helper for Vienna2 loop-site folds, including during required certification. The WASM V2 engine links the site evaluator in process.

The baseline came from unmodified `d1fb2b6` with the portable Makefile flags and a temporary output path. Disassembly found **zero ZMM references**. GCC 13.3 compiled the driver. The supplied Emscripten `em++` accepted a translation unit including both headers with **zero errors under V1 and V2**. These were syntax checks only. Small native assertion tests also exercised warm-seed certification, stop and deadline guards, legacy aptamer handling, donor orientation and run checks, strong-gap separation and crossover repair on both backends.

```bash
export RNANVIL_ENGINES_DIR=$PWD/engines
export RNANVIL_EFPARAMS=$PWD/engine_src/EternaFoldParams.v1
export RNANVIL_LIBV2=$HOME/src/eterna_engines/libRNA_v2_eterna.so
export OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -fopenmp -Isrc -Isrc/efadj -mavx2 -mfma \
  -o /tmp/rnanvil_v11_base_r6 src/main.cpp -ldl -lpthread -lm -fopenmp
test "$(objdump -d /tmp/rnanvil_v11_base_r6 | grep -c zmm || true)" -eq 0
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj \
  tests/bench_r6_clamp.cpp -ldl -o /tmp/bench_r6_clamp
em=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for v in V1 V2; do
  printf '#include "solver_motif_clamp.hpp"\n#include "solver_switch_r6.hpp"\n' |
    "$em" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_$v -fsyntax-only -x c++ -
done

data=/tmp/v1_2_bench/hard_r6_clamp
for row in {0..34}; do
  /tmp/bench_r6_clamp "$data.csv" "${data}_seeds.tsv" "$row" 15 17
done
```

The driver takes a zero-based row to keep duplicates distinct and reads the sequence from TSV column six. The benchmark ran at most six one-thread solver processes concurrently. Both methods had 15 wall seconds per row and seed 17. For baseline and audit, each CSV slice preserved the header and one input row. Baseline received `--threads 1 --seconds 15 --seed 17` plus `--init-seq` for the two nonempty seeds.

Every reported port solve requires `hub.evaluate(pz, seq, true)` with both `solved` and `bp == 0`. The driver rechecks its output after timing. Each solve from either arm was also checked in a fresh process with `/tmp/rnanvil_v11_base_r6 --csv "$slice" --threads 1 --eval-only --seq "$sequence"`. The independent check uses the same engine versions.
