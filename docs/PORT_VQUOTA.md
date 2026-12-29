# Vienna quota solver ports

These are standalone, header-only C++17 entry points. The benchmark calls them directly. The production dispatcher, existing rescue methods, Python plugins and browser bundles are unchanged.

## Search design

All three searches use the lock-compatible domains, quota projection, energy access and certification code in `rnanvil::vquota` in `src/solver_p97.hpp`. The other two headers include it. Each search owns its proposal generator, state and acceptance policy. They accept single-state nested targets with a required shape. A positional unit is either an unpaired nucleotide or both endpoints of a target pair. Its domain includes every orientation compatible with the locks, including half locks.

The quota bounds come from `u1::ExactQuota`. GC is an upper bound and AU and GU are lower bounds, with the opposite bounds supported when specified. Projection ranks external donors by structural leverage, sensitivity when available, change in stack energy and randomized priority. It reduces the count deficit, then repairs prohibited runs with unpaired changes, flips or donor-backed spacers. Protected units cannot be donors. A requested histogram requires all three counts to match. This is a greedy repair that can reject a move even when a more complicated repair exists.

The shared search evaluates only canonical target assignments. Full evaluations use the hub, with a second `hub.evaluate(p, s, true)` on possible solutions. Both `solved` and zero bp are required before a success can be published. A slack trial can teach the rival bank but cannot publish or stop the search. The searches use the caller's stop flag and absolute `now_sec()` deadline. An in-flight engine call may finish after the deadline. Warm starts are repaired before use. Polish-only suppresses new independent openings.

### P97

* `p97::solve_p97` seeds the bank with whole-stem deletions, either terminal break and internal two-pair deletions joining adjacent loops. It retains these competitors and up to 48 dynamic counterexamples. It ranks them at the current sequence and includes the current MFE.
* The landscape tabulates all mutable unit assignments. A periodic sweep also exchanges the oriented values of each pair of mutable target pairs. Loop scopes include both helix ends and all directly exposed bases. Entire junctions stay together for dangles=1. Disjoint scopes allow exact addition of independent energy deltas. Shared terms and changes involving incompatible rival pairs use joint scoring. Common target and rival terms cancel in the cached margin key.
* Candidate repair freezes the edits and a two-base neighborhood around mismatched endpoints. The search combines high-sensitivity units, stored short-stem patterns and exact enumeration of bounded local Cartesian products. The latter rotates through broken closing pairs and their loop flanks. It also enumerates doubles across the most relevant units.
* Ordinary ranking uses the positive worst rival gap plus a soft maximum at scale 0.30. At bp ≤ 2 or gap ≤ 0.5, the finish uses clipped pressure and a tie count. Equal-energy assignments remain eligible for traceback. New counterexamples rescreen the queue between folds. Diversified elite and near-miss archives supply alternate starting points. Stages are `p97_adv`, `p97_proj` and `p97_tie`.

### P100b

* `p100b::solve_p100b` builds a per-helix library of pair patterns with up to 512 mismatch and dangle assignments per pattern. It retains low-energy and sampled nearby variants and expands the library around stubborn helices. Pattern sampling uses a Boltzmann weight with scale 0.75.
* An archive of up to 16 distinct elites teaches each helix up to 24 successful joint assignments of its pairs and flanks. These persist across restarts. Extra MFE pairs link helices for joint moves. Other proposals include 2–6-pair GC/AU/GU blocks, tandem wobbles, shuffled inventories, swaps, and loop-specific closing changes. The loop routines in `solver_single_v2.hpp` supply GA, UU, GG, tetraloop, bulge, internal-loop and junction variants. Illegal proposals need an external repair before scoring.
* The search learns whole MFE competitors and local components of the arc difference separated by common enclosing pairs. It ranks against critical helix deletions, dynamic competitors and recent structures. Vienna uses a cache keyed by changed loop scopes. EternaFold and LinearFoldE use the negated EternaFold structure score with reusable scratch space. Incompatible extra pairs remove a competitor from consideration.
* A noisy bound, target-energy penalty, 64-entry shortlist, Hamming diversity filter and biased random picks reduce repeated decoys. Annealing reheats during plateaus and shakes elite parents. Stages are `p100b_helix`, `p100b_tmpl` and `p100b_polish`.

### Solver F

* `solver_f::solve_solver_f` uses up to six opening variants. It redistributes free GC pairs in order of triloop, singleton, two-pair stem, junction, other closing pair and interior. It reserves AU spacers between GU blocks. A per-stem dynamic program tracks orientation and both arm run lengths, with Turner stack costs, sibling polarity bias and a large penalty on alternating wobble seams. Full-strand repair checks runs across joins too.
* A defect selects an enclosing pair and up to seven ancestors. Correctly folded child subtrees of at least 14 bases become locked `GUCGAAAGAC` / `(((....)))` caps. Synthetic indices map to −1 and never transfer. Regions touching a ligand site are skipped. On a 12–65-base local problem, the annealer tries unchanged counts and all six directed single-pair transfers among GC, AU and GU, subject to inventory and time. Up to 180 local steps per trial exchange kinds, flip orientations or edit unpaired bases. Local cost is gap + 0.08 × bp.
* Transplants protect the entire original interval, including the omitted children. They first seek the previous full histogram using well-folded external donors. A final attempt may use available legal slack. Full-strand `state_energy` screens against a 96-entry LRU bank before a full fold. A separate screened boundary search handles interference from outside the isolated problem.
* A six-member population uses closed-subtree crossover with external repair. The full annealer uses gap + 0.01 × bp. Stagnation triggers an 18-step excursion allowing one or two excess or missing pairs. Snapback protects the new local edits while sampling external repairs. If none work, the search returns to a feasible point. Stages are `sf_cap`, `sf_xover`, `sf_tunnel` and `sf_sa`.

### Differences from Python

The ports preserve the search mechanisms with different random streams and time allocation. P97 uses scope-based incremental updates and bounded local inverse search in place of NumPy factor broadcasting and the optional external inverse-fold callback. P100b uses RNAnvil's quota openings and an incremental helix library in place of the optional Python minimum-energy sequence oracle. Solver F extends the GC trials to AU/GU exchanges and conservatively skips caps overlapping aptamer sites. The local and full folds both contribute to its evaluation counter. Fold counts across methods are therefore not directly comparable.

## Reproduction

The driver takes a CSV, six-column seed TSV, method, ID, seconds and seed. Each invocation handles one row in one process. The last output field contains the full witness. The fields are ID, length, method, measured initial bp, final bp, claimed, verified, elapsed seconds, evaluations, stage and sequence.

```bash
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_vquota.cpp -ldl -o /tmp/bench_vquota
export RNANVIL_ENGINES_DIR="$PWD/engines" RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export RNANVIL_LIBV1="$PWD/engines/libRNA_eterna.so" SWITCH_LIBRNA="$PWD/engines/libRNA_eterna.so"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export d=/tmp/v1_1_bench/hard_vienna_quota
/tmp/bench_vquota --self-test
cut -f1 "${d}_seeds.tsv" | xargs -n1 -P8 bash -c '
  for method in P97 P100b Subtree p97 p100b solver_f; do
    /tmp/bench_vquota "$d.csv" "${d}_seeds.tsv" "$method" "$1" 15 17
  done' _
/tmp/bench_vquota "$d.csv" "${d}_seeds.tsv" --eval-only "$id" "$sequence"
```

Python ran with the same budgets and primary sequence on each matching rescue row. The following loop reproduces the selection serially.

```bash
py=~/src/autokit/evolved_kits/inv_rna/external/venv/bin/python
while read -r id folder length group bp seq; do
  case "$group" in
    p97_rescue|p100b_rescue) args=(omni_plugins/run_repro_solver.py --solver "${group%_rescue}_quota") ;;
    solver_f_rescue) args=(omni_plugins/solver_f_quota.py) ;;
    *) continue ;;
  esac
  "$py" "${args[@]}" --csv "$d.csv" --puzzle-id "$id" --seconds 15 --seed 17 --init-seq "$seq" --json
done < "${d}_seeds.tsv"
```

Both syntax-only translation units passed with zero errors. This check does not link or run a browser bundle.

```bash
em=~/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for version in V1 V2; do
  printf '#include "solver_p97.hpp"\n#include "solver_p100b.hpp"\n#include "solver_f.hpp"\n' |
    "$em" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_$version -fsyntax-only -x c++ -
done
```

## Survivor results

The supplied `/tmp/v1_1_bench/hard_vienna_quota.csv` and `hard_vienna_quota_seeds.tsv` contained 39 Vienna rows, lengths 60–522, with 32 warm starts and seven empty sequence fields. Each C++ method ran on all 39. The three Python methods ran on their designated 10, 9 and 10 rows. All runs used seed 17 and a 15-second wall-clock budget, with at most eight concurrent single-threaded solver processes. The Python runners have their own early stopping margins. A single timed run per combination measures this configuration only.

| Method | Python on own stratum | Baseline on own stratum | Port on own stratum | Baseline on all 39 | Port on all 39 |
|---|---:|---:|---:|---:|---:|
| P97 → p97 | 3/10 | 2/10 | 5/10 | 3/39 | 9/39 |
| P100b → p100b | 0/9 | 0/9 | 0/9 | 5/39 | 11/39 |
| Subtree → solver_f | 0/10 | 0/10 | 0/10 | 2/39 | 3/39 |

The union of new solves covered **12 distinct puzzles**, compared with **7** for the baselines. Six IDs were gained and 3029801 was lost. The strongest evidence on the matching strata is P97, with five successes including all three Python successes. No method solved any of the nine P100b or ten Solver F rescue rows. The overall gains for those two ports came from other strata. These results do not establish recovery of the historical long-budget rescues.

**Audit** — 234 C++ results plus 29 Python results were re-evaluated in fresh single-threaded driver processes. All final bp distances agreed. All 36 positive claims (10 baseline, 23 port, 3 Python) passed exact evaluation with zero bp and all constraints, giving **FP = 0/36**. The ports' winning stages were nine `p97_tie`, three `p100b_helix`, three `p100b_tmpl`, five `p100b_polish`, two `sf_cap` and one `sf_sa`.

### Puzzle-level comparisons

The seed column gives the measured initial bp distance. Method cells show **solve time in seconds** on success. Otherwise they give final bp with the change from the measured seed in parentheses when it changed. Negative changes are improvements. A dash marks a cold start. The Python column refers to the original for that section only. The final two groups have no requested Python comparison.

The TSV's historical distance differs from a fresh fold on some rows. In particular, 13478845 starts at 1 bp but has only 34 target AU pairs against a minimum of 45. Repairing that inventory can make the structure much worse. Starting bp alone does not establish eligibility.

#### `p97_rescue`

| ID | L | Seed | Python | P97 | p97 | P100b | p100b | Subtree | solver_f |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 998183 | 130 | 1 | 2 (+1) | 1 | **13.016 s** | 1 | **2.210 s** | 1 | 1 |
| 1380636 | 133 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 5987653 | 149 | 1 | 3 (+2) | 1 | 1 | 1 | 1 | 1 | 1 |
| 10148902 | 164 | 1 | 1 | 1 | 1 | **3.000 s** | **14.263 s** | **11.923 s** | 1 |
| 11359025 | 167 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 7974099 | 168 | 1 | 1 | 1 | **11.978 s** | 1 | 1 | 1 | 1 |
| 11408017 | 218 | 2 | 2 | 1 (-1) | 2 | 1 (-1) | **4.535 s** | 1 (-1) | 1 (-1) |
| 16532303 | 315 | 1 | **4.539 s** | **6.772 s** | **1.879 s** | 1 | **14.088 s** | 1 | **10.441 s** |
| 3668075 | 342 | 1 | **8.088 s** | 1 | **7.982 s** | **3.188 s** | **6.420 s** | 1 | **13.937 s** |
| 10189305 | 400 | 1 | **1.431 s** | **1.147 s** | **1.670 s** | **1.713 s** | **0.566 s** | 1 | **11.282 s** |

#### `p100b_rescue`

| ID | L | Seed | Python | P97 | p97 | P100b | p100b | Subtree | solver_f |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13476002 | 106 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 3696908 | 112 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 1718107 | 125 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 8038880 | 139 | 1 | 2 (+1) | 1 | 1 | 1 | 1 | 1 | 1 |
| 2994796 | 152 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 3154446 | 94 | 2 | 5 (+3) | 2 | 2 | 1 (-1) | 2 | 2 | 2 |
| 3047567 | 120 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| 977898 | 199 | 3 | 3 | 2 (-1) | 3 | 3 | 3 | 2 (-1) | 3 |
| 10191553 | 319 | — | 77 | 60 | 39 | 35 | 47 | 55 | 46 |

#### `solver_f_rescue`

| ID | L | Seed | Python | P97 | p97 | P100b | p100b | Subtree | solver_f |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10705610 | 350 | 3 | 3 | 3 | 3 | 1 (-2) | 3 | 3 | 3 |
| 11492147 | 522 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 4 |
| 3264643 | 272 | 8 | 7 (-1) | 8 | 8 | 7 (-1) | 8 | 8 | 8 |
| 13478845 | 395 | 1 | 82 (+81) | 82 (+81) | 73 (+72) | 62 (+61) | 86 (+85) | 155 (+154) | 120 (+119) |
| 5572810 | 70 | — | 3 | 2 | 3 | 2 | 2 | 2 | 3 |
| 2443794 | 89 | — | 15 | 14 | 11 | 13 | 3 | 12 | 13 |
| 2624571 | 92 | — | 5 | 2 | 1 | 3 | 1 | 6 | 4 |
| 4077473 | 135 | — | 21 | 39 | 18 | 12 | 11 | 35 | 29 |
| 10743829 | 163 | — | 12 | 8 | 26 | 2 | 7 | 14 | 16 |
| 5037502 | 206 | — | 43 | 32 | 36 | 9 | 40 | 13 | 39 |

#### `solver_d_warm`

| ID | L | Seed | P97 | p97 | P100b | p100b | Subtree | solver_f |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 3458633 | 326 | 3 | 3 | 3 | 3 | 3 | 3 | 3 |
| 3203925 | 380 | 12 | 5 (-7) | 4 (-8) | 3 (-9) | 1 (-11) | 8 (-4) | 6 (-6) |
| 6422543 | 60 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 6042356 | 62 | 1 | 1 | 1 | 1 | **2.090 s** | 1 | 1 |
| 6008396 | 73 | 1 | **3.385 s** | **1.045 s** | **8.858 s** | **11.136 s** | 1 | 1 |
| 3649592 | 102 | 1 | 1 | **8.435 s** | 1 | **9.091 s** | 1 | 1 |

#### `solver_c_warm`

| ID | L | Seed | P97 | p97 | P100b | p100b | Subtree | solver_f |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 951321 | 71 | 1 | 1 | **2.787 s** | 1 | **3.305 s** | 1 | 1 |
| 5477763 | 91 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 5367414 | 92 | 1 | 1 | **9.887 s** | **0.827 s** | **1.481 s** | 1 | 1 |
| 3029801 | 128 | 2 | 2 | 2 | 2 | 2 | **13.614 s** | 2 |

### Additional checks

`--self-test` passed on Vienna and Vienna2. It exercises an exact GC/AU/GU inventory with a half lock and run constraints, synthetic-cap locking and index mapping, exclusion of a ligand region, private slack evaluation, protected donor repair and cached margins against public state energies.

Eight additional native smoke runs used seed 17 and two seconds each. All three ports solved Vienna2 sample 7558174. P100b solved EternaFold 16644129 and 16664098 and LinearFoldE 14254559. Solver F solved the first fv=2 aptamer state of 16663785 in isolation on both Vienna and Vienna2, with only SHAPE,0 required. This was a single-state test. All eight witnesses passed fresh exact re-evaluation and are excluded from the survivor totals.
