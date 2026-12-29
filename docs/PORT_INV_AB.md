# Autokit inverse folding A and B

At 15 seconds per puzzle, v1.2 solved **7/32**, solver A **5/32** and solver B **3/32**. Across the three runs, 9 distinct puzzles were solved. All 15 claims passed independent evaluation.

## Scope and verification

These C++17 ports derive from Amit Kohli’s MIT-licensed Autokit `inv_rna` solvers A and B. The entry points live in `src/solver_inv_ab.hpp` under `rnanvil::inv_ab`. They accept a single nested state, an absolute `now_sec()` deadline and optional starting sequences. With `polish_only`, the search requires a usable start and suppresses fresh founders. The header adds no solver registration or deployed assets.

Both searches reuse RNAnvil’s lock-filtered pair and single-base domains, quota repair, energy workspaces and recent rival bank. A half-lock fixes only one endpoint. GC is a ceiling, GU and AU are floors, and a run reaching its `CONSECUTIVE_*` threshold is illegal. The search computes actual counts, including fixed pairs. It also honors complementary bounds when specified.

Only `hub.evaluate(p,s,true)` with `solved && bp == 0` can set the shared stop flag. EternaFold first checks the float64 `viterbi_fold_exact` prediction, including in WASM. Vienna scoring uses pair tables with a state-energy fallback. EF and LinearFoldE use the negative EternaFold workspace target score for ranking. This is a heuristic for the LinearFoldE beam search. The shared EF guard excludes single-child interior loops beyond the score table’s 30-base limit.

The solvers run serially without third-party optimization libraries or process management. Existing native EngineHub backends may invoke CONTRAfold for certification, LinearFoldE for folding or the Vienna2 site helper. Browser backends run in process. The tests below check Emscripten syntax only.

### Solver A — `solve_solver_a_factors`

- `inva_sa` uses three annealed walkers with base-pair weights 0.16, 0.40 and 0.85. Canonical founders, hairpin motifs, target-energy sweeps, stem flips, local edits and subtree transfers feed a diverse archive. Rival scoring removes incompatible contacts for proposal ranking. Stalled lanes restart from perturbed elites or fresh founders.
- `inva_factor` selects broken contacts, bases and closing pairs on incident loops, and external pair donors under quotas. It constructs loop scopes for the target and up to four competitors, including the exterior and whole junctions. Each scope table varies only its own units against a fixed parent. Inclusion-exclusion over scope intersections cancels repeated contributions. For instance, two overlapping scopes contribute their two energy evaluations minus the energy with just the intersection varied. Incompatible rival contacts are locally canonicalized for the energy call and each carries a large additive penalty that discharges the corresponding cut.
- Branch and bound uses exact table minima conditional on each assigned prefix. Suffix counts bound possible and mandatory pairs of each class. Unknown positions split partial runs. The objective prioritizes the worst target-minus-rival gap, saturated at −0.25, then balances edit count and target energy. Blocks allow at most 10 units, 8 changes, 4,096 rows per scope and 180,000 assignments. Exactness applies to the selected domains and cuts when the traversal completes. The deadline can interrupt a block.
- `inva_cegar` folds up to three complete assignments per block. Every new eligible counterexample enters a rolling bank of 32 structures for future cuts. There are no intermediate folds or quota repairs inside branch and bound.

### Solver B — `solve_solver_b_pyramid`

- `invb_pyr` interleaves local improvement with two 18-level donor pyramids ranked by gap or gap plus 0.03 times bp distance. Each level stores up to 224 members. Linkage combines physical stems and loop neighborhoods with average-link clustering of normalized mutual information. Large instances sample up to 128 units for the learned matrix. Accepted neutral moves stay in the walk. Strict improvement promotes the resulting assembly.
- For unlocked, unconstrained, sparse Vienna 1 targets up to 300 bases, the reduced alphabet makes A inert. A min-plus folding grammar over C/G positions handles hairpins, interiors, multibranch chains and exterior traceback. Isolated engine probes supply loop and dangle parameters. Common closing pairs yield rival interiors whose disjoint energy gains combine by interval scheduling. The full alphabet takes over after 1510/1800 of the budget, or earlier on a measured gap disagreement. Other inputs use the supplied engine throughout.
- `invb_dbl` schedules near misses at bp ≤ 6. It enumerates singles followed by distinct unit pairs in deterministic defect order, including remote donors and pair plus loop edits. Only complete edits face quota, run and intact-rival margin tests.
- `invb_bfs` orders implicated blocks of up to eight units by parent merit and block rank. Each burst advances a mixed-radix cursor over full domains, skipping the zero-, one- and two-edit cases covered elsewhere. Improving parents can take priority. Queues retain interrupted cursors and share exact sequence deduplication. The wall-clock budget limits how much of each neighborhood is visited.

### Differences from the Python searches

The native searches use serial batches, RNAnvil openings and energy sweeps in place of Autokit’s Vienna-specific inverse-fold and minimum-energy sequence helpers. A replaces CP-SAT with bounded enumeration and prefix bounds. B uses engine-derived sparse loop tables, runs the scans on all four engines, and uses full lock-compatible domains for redesign. Search trajectories and solve counts can therefore differ from Python.

## Hard survivors

Each run used seed 17 and a 15-second deadline per puzzle. The supplied set contains 24 Vienna and 8 Vienna2 targets. The TSV labels describe the historical Autokit rescue stratum. Each column is a separate run. Union counts describe coverage across those budgets.

| Stratum | Cases | v1.2 | A | B | A or B | Any |
|---|---:|---:|---:|---:|---:|---:|
| solver_a_v1_p34 | 14 | 0 | 1 | 0 | 1 | 1 |
| solver_a_other | 8 | 4 | 4 | 1 | 4 | 5 |
| solver_b_p2 | 10 | 3 | 0 | 2 | 2 | 3 |
| Total | 32 | 7 | 5 | 3 | 7 | 9 |

A solved two puzzles missed by the baseline, 7965575 and 9471475. All five A wins finished in `inva_sa`. B finished 7560730 in `invb_dbl` and its other two wins in `invb_pyr`. There were no final-stage `inva_cegar` or `invb_bfs` wins on this set. These stage names identify the final successful proposal and do not measure the contribution of earlier phases.

**FP = 0 across 15 hard-set claims.** Independent v1.2 evaluation confirmed 7 baseline, 5 A and 3 B claims. The preliminary runs also passed independent evaluation. Calls check the deadline cooperatively. The longest elapsed time including teardown was 15.40 seconds on an unsolved B row.

### Per-puzzle results

A check mark means an independently verified solve. Other cells show the best remaining bp distance, where lower is better. Rows follow TSV order.

| Puzzle ID | Engine | Length | Stratum | v1.2 | A | B |
|---|---|---:|---|---:|---:|---:|
| 6268472 | Vienna | 73 | solver_a_v1_p34 | 1 | 1 | 1 |
| 1845103 | Vienna | 74 | solver_a_v1_p34 | 1 | 1 | 1 |
| 2696099 | Vienna | 79 | solver_a_v1_p34 | 1 | 1 | 1 |
| 7965575 | Vienna | 81 | solver_a_v1_p34 | 1 | ✓ | 2 |
| 4737521 | Vienna | 90 | solver_a_v1_p34 | 2 | 2 | 5 |
| 6359925 | Vienna | 95 | solver_a_v1_p34 | 1 | 2 | 3 |
| 9461038 | Vienna | 116 | solver_a_v1_p34 | 1 | 1 | 8 |
| 3596794 | Vienna | 117 | solver_a_v1_p34 | 1 | 1 | 10 |
| 7133213 | Vienna | 119 | solver_a_v1_p34 | 5 | 7 | 10 |
| 13483859 | Vienna | 122 | solver_a_v1_p34 | 1 | 1 | 1 |
| 5423472 | Vienna | 125 | solver_a_v1_p34 | 1 | 1 | 2 |
| 8885389 | Vienna | 125 | solver_a_v1_p34 | 2 | 4 | 3 |
| 8885391 | Vienna | 125 | solver_a_v1_p34 | 2 | 4 | 3 |
| 5583838 | Vienna | 136 | solver_a_v1_p34 | 2 | 2 | 3 |
| 9485851 | Vienna2 | 35 | solver_a_other | 1 | 1 | 1 |
| 7560730 | Vienna2 | 36 | solver_a_other | ✓ | ✓ | ✓ |
| 6712495 | Vienna2 | 41 | solver_a_other | 2 | 1 | 2 |
| 8935206 | Vienna2 | 50 | solver_a_other | ✓ | 1 | 1 |
| 9471475 | Vienna2 | 59 | solver_a_other | 1 | ✓ | 2 |
| 6362238 | Vienna2 | 79 | solver_a_other | ✓ | ✓ | 1 |
| 8935232 | Vienna2 | 88 | solver_a_other | 1 | 1 | 1 |
| 8909997 | Vienna2 | 101 | solver_a_other | ✓ | ✓ | 1 |
| 9311040 | Vienna | 27 | solver_b_p2 | ✓ | 1 | ✓ |
| 8501060 | Vienna | 43 | solver_b_p2 | 1 | 1 | 1 |
| 1565116 | Vienna | 48 | solver_b_p2 | 1 | 1 | 1 |
| 6688605 | Vienna | 61 | solver_b_p2 | 1 | 2 | 1 |
| 426084 | Vienna | 66 | solver_b_p2 | ✓ | 1 | 2 |
| 5906046 | Vienna | 76 | solver_b_p2 | 1 | 1 | 1 |
| 2853855 | Vienna | 77 | solver_b_p2 | ✓ | 1 | ✓ |
| 4314460 | Vienna | 78 | solver_b_p2 | 1 | 1 | 1 |
| 3578619 | Vienna | 122 | solver_b_p2 | 3 | 4 | 9 |
| 6129650 | Vienna | 133 | solver_b_p2 | 2 | 1 | 1 |

### Additional single-state samples

Both ports solved all three of these `examples/sample_puzzles.csv` rows at the same budget and seed. All six claims passed independent baseline evaluation with zero false positives. These rows are separate from the hard-survivor counts.

| Puzzle ID | Engine | A finish | B finish |
|---|---|---|---|
| 16644129 | EternaFold | inva_sa | invb_pyr |
| 16664098 | EternaFold | inva_sa | invb_pyr |
| 14254559 | LinearFoldE | inva_cegar | invb_dbl |

## Reproduction

The supplied CSV and TSV were in `/tmp/v1_3_bench`. Each TSV row contains ID, folder, length, stratum, −1 and an empty sequence. All runs started cold. The baseline was built from the unmodified `e164ba9` main with the portable Makefile flags redirected to `/tmp`. Disassembly contained zero ZMM references. The two port benchmarks ran sequentially, each with up to eight separate one-thread processes. An earlier exploratory pair of runs overlapped briefly and is excluded from these tables.

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines"
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export RNANVIL_LIBV2="$HOME/src/eterna_engines/libRNA_v2_eterna.so"
export OMP_NUM_THREADS=1
export csv=/tmp/v1_3_bench/hard_inv_ab.csv
export tsv=/tmp/v1_3_bench/hard_inv_ab_seeds.tsv
g++ -O3 -std=c++17 -fopenmp -Isrc -Isrc/efadj -mavx2 -mfma \
    -o /tmp/rnanvil_v12_base_ab src/main.cpp -ldl -lpthread -lm -fopenmp
test "$(objdump -d /tmp/rnanvil_v12_base_ab | grep -c zmm || true)" -eq 0
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_inv_ab.cpp -ldl -o /tmp/bench_inv_ab
/tmp/bench_inv_ab selftest
cut -f1 "$tsv" | xargs -n1 sh -c '/tmp/bench_inv_ab check "$csv" - "$1" 1 17' sh
cut -f1 "$tsv" | xargs -n1 -P8 sh -c '
    /tmp/rnanvil_v12_base_ab --threads 1 --seconds 15 --seed 17 --csv "$csv" --ids "$1"
' sh > /tmp/ab_base.jsonl
for mode in a b; do
    cut -f1 "$tsv" | xargs -n1 -P8 sh -c '
        /tmp/bench_inv_ab "$1" "$csv" "$tsv" "$2" 15 17
    ' sh "$mode" > "/tmp/ab_final_$mode.jsonl"
done
em=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for flags in "-DRNANVIL_WASM_V1 -DRNANVIL_WASM_LFE" "-DRNANVIL_WASM_V2"; do
echo '#include "solver_inv_ab.hpp"' | "$em" -std=c++17 -Isrc -Isrc/efadj $flags -x c++ -fsyntax-only - && echo "$flags OK" || exit 1
done
```

Both Emscripten invocations passed with zero errors. The native driver’s `check` mode compares factor sums with direct energies and the three best bounded costs with exhaustive enumeration on up to five movable units. All 32 benchmark and three additional sample checks passed.

Each claimed solve was independently checked by invoking the baseline with `--csv FILE --ids ID --threads 1 --eval-only --seq SEQUENCE`. A pass required exit status zero, `solved=true`, `bp=0` and no reasons.

The driver's `selftest` also passed. On 500 deterministic random A/C/G sequences, the sparse optimum and the Vienna energy of its traceback both matched the engine MFE. A half-locked test with a GC ceiling, AU and GU floors and an A-run limit checked 512 block assignments. The deterministic scans and resumed block enumeration covered all 971 legal non-parent sequences in the full test neighborhood, including a quota exchange infeasible as either single edit.
