# LinearFoldE repair suite

Include `solver_lfe_repair.hpp`. The two entry points live in
`rnanvil::lfe_repair` and accept an absolute `now_sec()` deadline. Integration
with the omni dispatcher is separate. Vienna2 WASM gets no-op stubs.

* Layout seeds follow single-child arms, reverse exposed ends, cap leaves
  and distribute weaker pairs by depth. Lock masks and remaining capacities
  determine feasible GC, AU and GU counts. The Viterbi state records AU, GU
  and the oriented last pair. Backtracking restores pairs and bulge letters.
  Unlike the Python per-stack packer, the recurrence spans single-base bulges.
  Optimality applies within an arm for its allocated counts, fixed flanks and
  reserved triloop closure. Allocation across arms is heuristic.
* Prepolish selects disjoint outermost 35–240 nt windows, reserves pair
  counts outside each window, and tries up to six local rounds on one seed.
  Splices are checked for full-length quota and run violations, then refolded.
  Local folds cannot signal global success.
* Each beam layer ranks distinct children by violations, bp and gap.
  Width is six through 1400 nt and five above. The next generation may
  temporarily worsen bp. Edits include flips, half-locked donor exchanges,
  stem-end changes and loop mutations. The surrogate-off job follows a short
  beam with targeted annealing and elite restarts. Neither entry point
  launches an EternaFold solver. Both use its weight tables for target scoring.
  These are ports of the search mechanisms, without identical Python move
  ordering or every compound move.
* Only full-puzzle `hub.evaluate` results with `solved && bp == 0` signal
  success. A fold already executing cannot be interrupted. Fixed seeds
  reproduce proposal order given the same budget cutoffs.

## Native benchmark

Use the pinned LinearFold tree prepared as in `web/build_wasm.sh`, including
the EternaFold weight header. The existing default native hub forks for LFE.
Compile all hub users consistently with `RNANVIL_WASM_LFE` for in-process
operation and include the wrapper declaration before engine headers.

```sh
g++ -O3 -std=c++17 -Dis_cube_pruning -Dis_candidate_list -I"$LFE_SRC/src" \
    -c src/lfe_inproc.cpp -o tests/lfe_inproc.o
g++ -O3 -std=c++17 -Wall -Wextra -Isrc -Isrc/efadj -DRNANVIL_WASM_LFE \
    tests/bench_lfe_repair.cpp tests/lfe_inproc.o -o tests/bench_lfe_repair
tests/bench_lfe_repair puzzles.csv 5 both 20
tests/bench_lfe_repair examples/sample_puzzles.csv 1 sa
```

For the native self-test alone omit the macro and object and pass
`--self-test`. GCC 13 passed at -O3 and with ASan/UBSan. Locked and unlocked
bulge optima matched exhaustive enumeration. Generated edits preserved
locks and quotas. Stop and expired deadline checks passed. Both Emscripten
header configurations passed syntax checks.

## Survivor comparison

The two supplied puzzle CSVs contain the same four LFE puzzles. The final
survivor CSV lists IDs without structures. All 56 LFE IDs matched definitions
decoded from `web/library.js` with `web/verify_library.py`. We selected the
shortest 20 by (length, numeric ID), seed 42, five seconds per method.

The installed engine supplied an executable only. The measured benchmark
ran under Node with the benchmark compiled by em++ -O2. An in-memory
adapter called the shipped `web/wasm/rnanvil.js` module's
`rnanvil_eval_json` with a dots-only target and passed its prediction and
negated predicted energy to the benchmark hub. Both methods used the same
adapter. Native throughput remains unmeasured.
The benchmark independently calls the same hub again on each returned
sequence and checks bp and solve status. No external judge was used.

Both methods solved 0/20. All 40 rechecks agreed, with zero false positives.
The repair beam reduced bp on 12 and increased it on 8. Mean bp went
from 151.85 to 136.7. Observed beam wall times were 5.01–5.54 seconds.
On sample 14254559 both baseline and beam solved and passed re-evaluation.
The surrogate-off run reached bp 1 in its one-second budget.

| Puzzle | v1.3 bp | v1.4 beam bp |
|---|---:|---:|
| 10693141 | 42 | 130 |
| 13683389 | 31 | 99 |
| 14246032 | 51 | 68 |
| 14248637 | 41 | 96 |
| 11488421 | 5 | 3 |
| 14311166 | 143 | 63 |
| 14208817 | 149 | 144 |
| 14325551 | 128 | 140 |
| 16618751 | 132 | 120 |
| 14149269 | 306 | 89 |
| 14150061 | 268 | 217 |
| 13590170 | 135 | 163 |
| 14332457 | 215 | 114 |
| 14178065 | 149 | 96 |
| 16535400 | 253 | 103 |
| 14124283 | 211 | 139 |
| 14307690 | 101 | 89 |
| 13514783 | 141 | 188 |
| 13520171 | 363 | 307 |
| 13807458 | 173 | 366 |
| Total | 3037 | 2734 |
