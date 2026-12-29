# P94, P100a and AU low-GC ports

The three C++17 entry points live in [solver_p94_p100a.hpp](../src/solver_p94_p100a.hpp) under `rnanvil::p94_100a`. The [benchmark](../tests/bench_p94_au.cpp) calls them directly. The production dispatcher and deployed WASM binaries are unchanged.

## Hard survivors

**P100a solved 3/14, P94 solved 1/14, AU low-GC solved 1/14, and the e164ba9 baseline solved 2/14.** P100a added Multi Big Loops + and Tetracross relative to the baseline. Only the baseline solved Trophy. These are single runs with seed 17 and a 15-second wall-clock limit per puzzle. Search trajectories and timing can vary by host.

The cells show the final base-pair distance. **0** marks an independently verified solve. V1 means Vienna and V2 means Vienna2. All four single-state aptamers used their supplied site definitions.

| Puzzle ID | Puzzle | Engine | Baseline | P94 | P100a | AU low-GC |
|---|---|---|---:|---:|---:|---:|
| 970283 | Multi Big Loops + | V1 | 1 | 1 | **0** | 1 |
| 14318811 | Glider | V1 | **0** | **0** | **0** | **0** |
| 5119846 | Kwmartin · Small Powers of Bob | V1 | 1 | 1 | 1 | 1 |
| 11018581 | Mister Squiggly | V2 | 14 | 9 | 5 | 37 |
| 3831213 | Ibis Diabitis | V1 | 24 | 14 | 16 | 54 |
| 4976847 | Brourd's Small Limit 5 + Bob | V1 | 1 | 1 | 1 | 1 |
| 4871621 | Angel Flower Star Fish | V1 | 1 | 1 | 1 | 1 |
| 5366377 | Easier Late Goodnight | V1 | 1 | 1 | 1 | 1 |
| 912112 | Tetracross | V1 | 1 | 1 | **0** | 1 |
| 1836448 | Trophy | V1 | **0** | 1 | 1 | 1 |
| 13509757 | Broken Cross mod-lock | V1 | 3 | 1 | 1 | 3 |
| 6057679 | Broken Cross mod. | V1 | 3 | 1 | 3 | 3 |
| 6266428 | Malcolm's 843rd mod | V1 | 5 | 5 | 5 | 5 |
| 9471743 | Loop | V2 | 1 | 1 | 1 | 3 |

**FP = 0.** All 56 output sequences were re-evaluated in separate processes using the portable baseline with `--threads 1 --eval-only --seq`. Solve status and bp matched for every row. All seven reported solves passed with `solved=true` and `bp=0`. None of the 13 nonempty input sequences passed independent evaluation, including those marked 0 in the TSV. The fifth TSV field was ignored for judging.

Glider was the only row tagged `au_lowgc`. Its sixth TSV field was empty. An additional run explicitly omitting the TSV produced four more verified solves, with **0 false positives**. These repeats are excluded from the 56-run table.

| Glider cold start | Time (s) | Stage |
|---|---:|---|
| Baseline | 3.105 | `u1_p1_1pos` |
| P94 | 4.723 | `p94_polish` |
| P100a | 4.760 | `p100a_adv` |
| AU low-GC | 1.503 | `aulow_repair` |

## Search methods

All three solvers work on a single required, nested target. P94 and P100a support Vienna and Vienna2. AU low-GC also supports EternaFold. The ports reuse `vquota::Context` from `solver_p97.hpp` for canonical pair domains, locks, pair counts, consecutive-base validation and the full-puzzle fold. A prospective solve goes through `hub.evaluate(p, s, true)` and requires both `ev.solved` and `ev.bp == 0`. Local motifs cannot publish solves. With `polish_only`, the solvers use the incoming outcome and supplied seeds and skip fresh full-puzzle openings.

### P94

`solve_p94` learns the structures of failed folds and generates deletion rivals from short stems and chains of stems. It ranks compatible rivals by target energy minus rival energy, retaining recent alternatives. The search combines sweeps, annealed pair and loop mutations, neighboring units, helix segments, orientation flips and two- or three-pair donor exchanges. It scores the largest positive violation at a 0.06 kcal/mol margin plus 0.08 times their sum and a small target-energy bias. Folded candidates use gap + 0.035 × bp. Regional repair ranks substructures by defect coverage, size and previous visits. It subtracts the exterior pair counts from the quotas, searches the fragment and tests splices in the full target. Single and double edits provide final polishing. Stages are `p94_adv`, `p94_bnb` and `p94_polish`.

### P100a

`solve_p100a` maintains four temperature-cycled chains. It changes whole stems, single pairs, stems linked by extra pairs, or unpaired bases in affected motifs. It samples nearby mismatches and dangles by target energy. Screening uses the last 24 dynamic rivals, the current fold, the unfolded structure and permanent deletions of stems up to five pairs long. Incompatible extra pairs disable their cuts. Prediction uses the maximum of target energy and compatible gaps, a 0.012-weighted Euclidean penalty with a 0.15 margin, and 0.001 times target energy. Folded candidates use gap + 0.065 × bp. Stages are `p100a_adv`, `p100a_bnb` and `p100a_polish`.

### Bounded local search

Both ports replace OR-Tools with a depth-first search over at most seven lock-filtered units and 12,000 nodes per block. Suffix counts bound the minimum and maximum remaining contribution of each pair type. Unknown bases break partial runs until assigned. The engine supplies exact structure energies, including coupled loop terms. Shared loop contributions cancel, so a cut can be scored when all units in its differing loops have been assigned. P94 minimizes the worst signed gap and breaks ties by edit count. P100a rejects violated cuts and minimizes the weighted shortfall from a 0.25 margin, breaking ties by target energy. Up to eight assignments go back to the folding engine.

This is a bounded port. The node cap can interrupt enumeration. Coordinate descent replaces the Python plugins' optional minimum-energy and native inverse-fold helpers. The C++ random generator, local windows and restart schedule differ from the Python implementations. The benchmark measures the C++ implementations and provides no claim of identical Python trajectories or global optimality.

### AU low-GC

`solve_au_lowgc` uses the ten flip probabilities from `au_lowgc_v12.py`, C spacers, A dangles and U mismatches on asymmetric or larger two-sided interior loops. It scores ACU tetraloops under the selected engine. The first attempt uses a fixed seed of zero. The opening starts with AU/UA, preserves locks, places required wobble pairs inside stems and tries scarce GC clamps on high-leverage ends, especially triloops. It reserves GC slack for repair when possible. A lock can force a G. The solver skips an opening if the interior sites cannot satisfy the GU minimum or a forbidden run cannot be repaired.

Repair uses a four-base neighborhood around missing and extra pairs and up to 12 rounds for candidates within 30 bp. It tests clamps and transfers, breaks extra pairs, flips AU/UA pairs or stems, edits ACU spacers and tries paired swaps and flips. It stops when no move improves the best bp and gap. Stages are `aulow_open` and `aulow_repair`. Support for locks, explicit quotas, run limits, EternaFold and single-state aptamers extends the original script.

## Reproduction and checks

Run from the repository root at e164ba9 with the three new files present. The original main program does not include the new header. The portable build used GCC 13.3 and had zero ZMM instructions.

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines" RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export RNANVIL_LIBV2="$HOME/src/eterna_engines/libRNA_v2_eterna.so" OMP_NUM_THREADS=1
base=/tmp/rnanvil_v12_base_p94
g++ -O3 -std=c++17 -fopenmp -Isrc -Isrc/efadj -mavx2 -mfma -o "$base" src/main.cpp -ldl -lpthread -lm
test "$(objdump -d "$base" | grep -c zmm || true)" -eq 0
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_p94_au.cpp -ldl -o /tmp/bench_p94_au
```

The benchmark used at most eight independent one-thread processes. The following driver reruns the table and verifies each result. To repeat the cold run, pass `-` instead of the TSV and omit `--init-seq` for Glider. The optional last harness argument is `--polish-only`.

```bash
python3 - <<'PY'
import csv, json, subprocess
from concurrent.futures import ThreadPoolExecutor

data = "/tmp/v1_3_bench/hard_p94_au"
table, seeds = data + ".csv", data + "_seeds.tsv"
with open(seeds) as f:
    rows = list(csv.reader(f, delimiter="\t"))

def run(row):
    pid, _, _, _, _, seq = row
    base = ["/tmp/rnanvil_v12_base_p94", "--csv", table, "--ids", pid, "--threads", "1"]
    if solver == "baseline":
        cmd = base + ["--seconds", "15", "--seed", "17"]
        if seq:
            cmd += ["--init-seq", seq]
    else:
        cmd = ["/tmp/bench_p94_au", solver, table, pid, "15", "17", seeds]
    x = json.loads(subprocess.check_output(cmd))
    check = base + ["--eval-only", "--seq", x["sequence"]]
    y = json.loads(subprocess.run(check, capture_output=True).stdout)
    assert (x["solved"], x["bp"]) == (y["solved"], y["bp"])
    assert not x["solved"] or y["bp"] == 0
    return pid, x["bp"], x["solved"], x["stage"], x["elapsed_s"]

with ThreadPoolExecutor(8) as pool:
    for solver in ("baseline", "p94", "p100a", "au_lowgc"):
        for result in pool.map(run, rows):
            print(solver, *result)
PY
```

Both Emscripten syntax checks passed with zero errors. No WASM link, browser execution or deployment was performed.

```bash
em=$HOME/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for flags in '-DRNANVIL_WASM_V1 -DRNANVIL_WASM_LFE' '-DRNANVIL_WASM_V2'; do
    echo '#include "solver_p94_p100a.hpp"' | "$em" -x c++ -std=c++17 -Isrc -Isrc/efadj $flags -fsyntax-only - && echo "$flags OK" || exit 1
done
```

The baseline passed the 13-sample smoke suite and aptamer dispatch guards. External parity matched on 13/13 sample verdicts. Separate direct tests of the ports used a locked 10-pair hairpin with GC capped at zero, AU at least eight, GU at least two, and consecutive A, U and C limits. All seven applicable solver/engine combinations produced verified solves and rejected a GU minimum of eleven. AU low-GC also solved the locked EternaFold sample 16644129 with independent verification.
