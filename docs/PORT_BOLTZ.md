# Boltzmann solver ports

The standalone C++17 entry points are `rnanvil::boltz_v1::solve_boltz_v1` and
`rnanvil::boltz_v2::solve_boltz_v2`. The portfolio and deployed WASM files are unchanged.
Both solvers use the caller's absolute `now_sec()` deadline and cancellation flag.
They handle single, nested targets of 1–800 bases with an available partition
function. Vienna 1 also supports a single loop-site aptamer with fold version ≥ 2.
Unsupported inputs return without starting a search. `polish_only` suppresses
fresh openings and keeps restarts near supplied or incumbent sequences.

## Vienna 1

[solver_boltz_v1.hpp](../src/solver_boltz_v1.hpp) ports
[boltz_bpp_polish.py](../omni_plugins/boltz_bpp_polish.py).

- The exact fold, target gap and archived rival energies use dangles 1.
  The partition scale reference is the minimum of −0.5 and the two dangles 2
  energies of the predicted and target structures. The port uses
  `ensemble_energy` for both. The likelihood uses the unbound ensemble, including
  for aptamer puzzles where the exact MFE check applies the binding bonus.
- The scale factors are 1.07, 1.15, 1.25 and 1.40. The port adjusts the hint to
  compensate for the fixed 1.07 multiplier inside `PartitionFunctions::run`.
  Each attempt initializes fresh PF arrays and scaling parameters. The engine
  already frees them and restores the global scale on invalid energy, probability
  or row sum. Retry covers errors returned to the caller. It cannot intercept
  a fatal exit inside the C library. No change to `ensemble.hpp` was needed.
- Each successful PF call retains the target defect per base, its mean (NED), the mean on
  wrong positions and immediate neighbors (LFD), and the strongest off-target
  partner and probability. Unpaired targets use the unpaired probability.
  NLL is `max(0, (E_d2(target) − G_ens) / kT)`.
- `boltz_v1_smooth` uses `NED + 0.14 NLL/n + 0.10 LFD`.
  `boltz_v1_mix` uses `NED + 0.12 NLL/n + 0.10 LFD + 0.004 (gap + bp)`.
  Both include a 0.50 penalty per violation. The initial repair ranks by
  remaining violations, bp, gap and NED. The Python source defines both
  objectives but leaves smooth mode on in its main loop. Here the objective
  switches every six iterations and the incumbent is rescored on the same
  scale. Python averages LFD over wrong positions alone.
- Initial quota repair uses target energy and neighboring pair support to
  shortlist six edits at each step. The main search interleaves competitor
  disruption, high-defect flips and upgrades, stable donors and nearby swaps,
  half-lock wobbles, loop and closing-pair edits, tandem mismatches,
  three-kind cycles and coordinated perturbations. Every complete proposal
  must satisfy locks, canonical target pairs, pair bounds and run limits.
- U1's packed pair-table screen compares each candidate with up to 24 recent
  compatible MFE rivals. A batch of 3–5 top candidates plus one diversity
  sample gets PF evaluations. Additional near-zero rival gaps get bounded
  exact MFE probes. The archive holds ten legal near misses at most.
  `boltz_v1_esc` uses multi-edit kicks and fresh quota-aware openings with
  tetraloops. The C++ port can also generate an opening without an input seed.

## Vienna 2

[solver_boltz_v2.hpp](../src/solver_boltz_v2.hpp) ports
[v2_boltz_repair.py](../omni_plugins/v2_boltz_repair.py). It includes the
first header for shared diagnostics, edits and exact evaluation. Both use
`u1::ExactQuota` for lock-aware count bounds. GC is a maximum and GU and AU
are minima. A run reaching the specified consecutive limit fails.

- `boltz_v2_down` searches a width-six beam for infeasible seeds and for
  topology-perfect relaxed states encountered during repair. Each step
  decreases count or run violations. The Python stem-length, depth, end and
  triloop priorities are augmented with actual pair and flanking BPP support,
  target energy loss and tandem GU/UG placement. Edits include paired
  spacers and unpaired run breaks. Exact bp, gap and remaining violations
  rank children. A short local search at wrong positions and their flanks
  tries to restore topology immediately. Parents get PF evaluations, and
  the per-parent MFE budget falls from 24 to 4 with length. A single parent
  gets up to 24 trials through 300 bases. Conversions that fill a deficit
  directly get priority over shifts between excess kinds. This beam does
  not call U1's repair solver.
- `boltz_v2_ned` samples positions by defect plus 0.02. It targets competitors,
  flips adjacent stem pairs, exchanges pair kinds with stable donors and
  tunes loops. On distant folds, some steps screen several such proposals
  against the current rival. Acceptance uses NED plus 0.008 times the
  nonnegative target-to-ensemble energy difference, or improved MFE
  (bp, gap). Uphill acceptance starts at temperature 0.04 with 0.985 cooling.
  Relaxed walks allow at most two pair changes of quota debt, penalized by
  0.012 per change. Only legal sequences can update the public incumbent.
- `boltz_v2_esc` restarts from ranked seeds, fresh diverse assignments or
  two to four edits to the best legal sequence. Cold starts also try the
  repository's thermodynamic openings. The Python solver uses MFE alone
  above 420 bases. The port uses PF through 800 bases.
- Native MFE uses ViennaRNA 2.1.9 and PF uses the separate 2.4.9
  `libRNA_pf249.so`. The Python original uses its stock 2.1.9 backend.
  The WASM V2 engine uses 2.4.9 for both. C++ uses MT19937-64 and RNAnvil's
  symmetric pair distance. Python V1 internally halves the number of
  mismatched positions, which can give a different bp count.

## Verification

The native build, `--self-test`, and the existing alternating-length ensemble
regression test passed. The self-test forces a failed PF call and two NaN
returns before success, checks diagnostics, then tests both solvers on a
16-base topology-perfect seed with two excess GC pairs, missing AU and GU,
a half-lock and a forbidden A run. Both returned exact solutions, verified
again with `hub.evaluate(p, seq, true)` (2/2, FP = 0). Each header also passed
its own Emscripten C++17 syntax check with zero errors. WASM linking and
browser runtime were outside this check.

```bash
export RNANVIL_ENGINES_DIR=$PWD/engines RNANVIL_EFPARAMS=$PWD/engine_src/EternaFoldParams.v1
export RNANVIL_LIBV2=$HOME/src/eterna_engines/libRNA_v2_eterna.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_boltz.cpp -ldl -o /tmp/bench_boltz
/tmp/bench_boltz --self-test
g++ -O3 -std=c++17 -Isrc -Isrc/efadj tests/test_ensemble.cpp -ldl -o /tmp/test_ensemble
/tmp/test_ensemble engines/libRNA_eterna.so "$RNANVIL_LIBV2" engines/libRNA_pf249.so
em=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for v in 1 2; do
    echo "#include \"solver_boltz_v$v.hpp\"" | "$em" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_V$v -x c++ -fsyntax-only -
done
```

## Pass 3 / Pass 4 hard survivors

The run used `/tmp/v1_1_bench/hard_boltz_v2.csv` and column six of
`hard_boltz_v2_seeds.tsv` with 15 seconds per puzzle, seed 17, worker 0,
and up to eight independent single-threaded processes. Both C++ methods
allowed fresh openings. Five rows had empty seeds. Python V1 returned
`boltz_no_seed` for 2907354. The other four cold starts used Vienna 2.

The driver accepts `CSV ID baseline|port|eval SEQ SECONDS SEED`. It prints
ID, claim, exact verdict, exact bp, gap, elapsed seconds, fold count, stage
and sequence as TSV. The baseline selects `rescue::Boltz` or `rescue::V2`.
For Python, the interpreter was
`~/src/autokit/evolved_kits/inv_rna/external/venv/bin/python` with the
matching plugin and `--csv "$csv" --puzzle-id "$id" --init-seq "$seq" --seconds 15 --seed 17 --json`.
The table uses the solver's elapsed time, excluding the separate audit.
A fold or PF call already in progress can finish after the deadline.

All three methods solved **0/32**. In fresh single-threaded processes,
the driver re-evaluated all 95 nonempty outputs (31 Python, 32 baseline,
32 port) and 27 nonempty seeds. There were **0 false positives** and
no hard-set claims. The two positive controls above exercise the success path.

Compared with Rescue, the ports finished closer to the target on 2 puzzles,
tied on 27, and finished farther away on 3. Against Python the counts were
3 closer, 26 tied and 2 farther across 31 comparable rows. The largest
gain over Rescue was the cold start on 2907354 (53 → 24 bp). The largest
loss was 9787587 (15 → 28 bp), where the seed had 75 of 78 required AU
pairs. Neither topology-perfect over-GC seed retained its fold after
repair. These are single-seed observations. The benchmark was also used
to tune the long-target beam budget and proposal screening. The table
reports the final run for each engine, without selecting per-puzzle bests.

Each result shows **exact bp (change from seed) / elapsed seconds**.
All times here are unsuccessful search durations. A dash means no sequence.
The seed column uses re-evaluated distances. Five TSV labels differed
from the exact folds, namely 6709628 (1 → 6), 11033209 (0 → 6),
9787587 (0 → 9), 9471743 (1 → 0) and 8952039 (1 → 2). Both exact
zero-distance seeds violate GC constraints. A positive delta can reflect
the cost of restoring legal target pair counts.

| Engine | Puzzle | nt | Seed bp | Python | Rescue | Port |
|---|---:|---:|---:|---:|---:|---:|
| Vienna | 2907354 | 344 | — | — / 0.016 | 53 / 15.065 | 24 / 15.032 |
| Vienna | 1898509 | 60 | 1 | 2 (+1) / 15.001 | 1 (+0) / 12.794 | 1 (+0) / 15.001 |
| Vienna | 1941209 | 60 | 1 | 1 (+0) / 15.000 | 1 (+0) / 15.001 | 1 (+0) / 15.001 |
| Vienna | 5698977 | 60 | 1 | 1 (+0) / 15.000 | 1 (+0) / 15.001 | 1 (+0) / 15.001 |
| Vienna | 6422543 | 60 | 1 | 1 (+0) / 15.000 | 1 (+0) / 15.001 | 1 (+0) / 15.003 |
| Vienna | 907892 | 60 | 1 | 1 (+0) / 15.002 | 1 (+0) / 15.001 | 1 (+0) / 15.002 |
| Vienna | 2319187 | 61 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.001 | 1 (+0) / 15.002 |
| Vienna | 5576495 | 61 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.002 | 1 (+0) / 15.002 |
| Vienna | 2382043 | 62 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.002 | 1 (+0) / 15.001 |
| Vienna | 5279262 | 62 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.001 | 1 (+0) / 15.002 |
| Vienna | 6042356 | 62 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.001 | 1 (+0) / 15.002 |
| Vienna2 | 7637390 | 94 | 1 | 1 (+0) / 15.005 | 1 (+0) / 15.000 | 1 (+0) / 15.000 |
| Vienna2 | 6709628 | 400 | 6 | 6 (+0) / 15.028 | 6 (+0) / 15.042 | 6 (+0) / 15.070 |
| Vienna2 | 6401996 | 116 | 2 | 2 (+0) / 15.004 | 2 (+0) / 15.002 | 2 (+0) / 15.000 |
| Vienna2 | 10188898 | 382 | 2 | 2 (+0) / 15.165 | 2 (+0) / 15.033 | 2 (+0) / 15.018 |
| Vienna2 | 9477381 | 398 | 2 | 2 (+0) / 15.154 | 2 (+0) / 15.024 | 2 (+0) / 15.129 |
| Vienna2 | 6398739 | 169 | 4 | 4 (+0) / 15.020 | 4 (+0) / 15.007 | 4 (+0) / 15.004 |
| Vienna2 | 6391247 | 44 | — | 1 / 15.000 | 1 / 15.001 | 2 / 15.001 |
| Vienna2 | 6400486 | 53 | — | 2 / 15.001 | 2 / 15.001 | 2 / 15.001 |
| Vienna2 | 6404844 | 54 | — | 3 / 15.001 | 3 / 15.000 | 3 / 15.002 |
| Vienna2 | 8935232 | 88 | — | 5 / 15.002 | 2 / 15.001 | 2 / 15.001 |
| Vienna2 | 11018581 | 108 | 0 | 18 (+18) / 15.011 | 16 (+16) / 15.004 | 12 (+12) / 15.001 |
| Vienna2 | 11033209 | 197 | 6 | 6 (+0) / 15.040 | 6 (+0) / 15.027 | 6 (+0) / 15.003 |
| Vienna2 | 9787587 | 242 | 9 | 24 (+15) / 15.000 | 15 (+6) / 15.005 | 28 (+19) / 15.011 |
| Vienna2 | 6363585 | 56 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.001 | 1 (+0) / 15.001 |
| Vienna2 | 7617615 | 56 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.001 | 1 (+0) / 15.001 |
| Vienna2 | 9705957 | 61 | 1 | 1 (+0) / 15.000 | 1 (+0) / 15.001 | 1 (+0) / 15.003 |
| Vienna2 | 9471743 | 63 | 0 | 3 (+3) / 15.002 | 1 (+1) / 15.002 | 3 (+3) / 15.001 |
| Vienna2 | 7628582 | 70 | 1 | 1 (+0) / 15.002 | 1 (+0) / 15.001 | 1 (+0) / 15.002 |
| Vienna2 | 6394970 | 71 | 1 | 1 (+0) / 15.001 | 1 (+0) / 15.001 | 1 (+0) / 15.000 |
| Vienna2 | 7909765 | 75 | 1 | 1 (+0) / 15.002 | 1 (+0) / 15.001 | 1 (+0) / 15.001 |
| Vienna2 | 8952039 | 83 | 2 | 2 (+0) / 15.005 | 2 (+0) / 15.003 | 2 (+0) / 15.001 |
