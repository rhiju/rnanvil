# Bottom-up hairpin growth and quota reconciliation

`src/solver_hairpin_grow.hpp` provides `rnanvil::hairpin_grow::solve_hairpin_grow`.
The standalone driver calls it directly. The v1.1 dispatcher and distributed WASM artifacts are unchanged.

## Method

The reference is the single-state path in `p1_16648752_agent_g02.py`. This port combines the pair tree, conditional energy beam, sparse branch assembly and rival-guided refinement in one search. It omits the Python multistate fallback and the separate long-strand cut-and-splice scheduler. Long stacks use the same quota beam as short arms, with fewer intermediate tracebacks. The port uses bounded pools and a C++ random stream, so search trajectories differ from Python.

* **Tree and budgets.** The exterior is the root. Each opening pair owns its directly enclosed unpaired bases and child helices. Reverse opening order gives a postorder traversal. Pair domains incorporate both endpoint locks. Each subtree inherits a budget from a feasible whole-strand assignment that prioritizes short stems, triloops and junctions for GC and leaves deep stack positions for GU. The beam checks each proposed subtree against the forced and possible counts in its complement. With three pair classes, singleton bounds and their complements cover all proper subsets. GC is a maximum, GU and AU are minima. The code also checks the inverse bounds and rejects runs that reach a `CONSECUTIVE_*` limit.
* **Growth.** `hg_grow` enumerates short hairpin and mismatch words, caches loop energies by closing pairs and extends an inside-out beam grouped by GC, GU and outer orientation. AU is implied by the number of pairs. Junctions sample child pools with a preference for different polarities and distinct sequences. Deleting a closing pair gives a cheap competing structure. Isolated Vienna folds test the actual branch, including optional dangles. An exterior cap also tests whether an interrupted stem can survive with its outer pair supported.
* **Context-dependent branches.** Some lone pairs and short hairpins cannot fold alone. When no isolated variant survives, the solver retains conditional or near-miss variants to test inside a larger junction. An empty beam can fall back to the allocated fragment. Those cases still require full-strand verification. Slices touching ligand positions bypass local folding and go through the full state evaluator. Native Vienna2 loop sites use EngineHub's existing site worker. The solver itself creates no processes or threads. WASM V2 uses the linked site routine.
* **Reconciliation.** `hg_reconcile` maps missing and extra pairs to their smallest enclosing target intervals. It regrows affected branches, tests alternative budgets, jointly redesigns the loops flanking a missing pair, and tries exchanges with external donors. A two-donor relay handles half-locks when a direct exchange is impossible. Some trials preserve the full GC/AU/GU count vector, others use any slack allowed by the bounds. Whole-sequence run checks cover both graft boundaries. Rival screening projects away incompatible extra pairs, compares energies including ligand bonuses, then sends the best proposals to the full engine.
* **Polishing.** `hg_polish` reduces the weight on pair distance relative to the energy gap. The solver retains an elite set and allows small uphill steps. With starts, the initial phase uses their budgets and defects. A fresh cold pass has its own history and random stream while retaining the incumbent in the output. `polish_only` skips cold construction. Only `hub.evaluate(pz, s, true)` with `ev.solved && ev.bp == 0` records a solve.

## Benchmark protocol

The input was `/tmp/v1_2_bench/hard_p1_hairpin.csv` with the matching six-column `hard_p1_hairpin_seeds.tsv`. The manifest labels 20 rows `p1_v1_p34`, one `p1_v2_p34` and eight `s1_s2_p2`. The tables preserve these labels. The nine rows with empty sequence fields were cold starts in both main runs. The additional cold comparison removes the start from five selected Vienna rows. It is a diagnostic sample and is excluded from the main totals.

Both binaries had 15 wall seconds per puzzle, seed 17, one thread per process and at most eight simultaneous puzzle processes. A fold in progress can finish slightly beyond the deadline. The baseline is the portable build of `d1fb2b662d92ff2264ba537eb57259b77ec7ef0b`, compiled to a temporary path using the Makefile's portable flags. Disassembly contained zero ZMM references. Only the baseline reads the converted two-column TSV. The driver reads the sequence from the final column of either format.

## Results

| Manifest stratum | Start | Length | Rows | v1.1 solved | Hairpin solved |
|---|---|---:|---:|---:|---:|
| `p1_v1_p34` | Seeded | 35–383 | 20 | 0 | 6 |
| `p1_v2_p34` | Cold | 592 | 1 | 0 | 0 |
| `s1_s2_p2` | Cold | 33–47 | 8 | 1 | 4 |
| **All** | Mixed | 33–592 | **29** | **1** | **10** |

The result columns show either a certified solve or the best reported base-pair distance. Times are seconds. The stage identifies the source of the returned candidate, which can be the initial seed. A small distance does not imply that the predicted fold satisfies the quotas.

| ID | Engine | Length | Start | v1.1 | v1.1 s | Hairpin | Hairpin s | Stage |
|---|---|---:|---|---:|---:|---:|---:|---|
| 5038574 | Vienna | 136 | Seeded | 1 | 15.00 | Solved | 1.42 | `hg_reconcile` |
| 3157928 | Vienna | 373 | Seeded | 3 | 15.06 | 3 | 15.06 | `hg_reconcile` |
| 3463204 | Vienna | 383 | Seeded | 56 | 15.05 | 21 | 15.07 | `hg_reconcile` |
| 8330099 | Vienna | 35 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 1418373 | Vienna | 41 | Seeded | 1 | 15.00 | Solved | 2.39 | `hg_reconcile` |
| 6281061 | Vienna | 43 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 3618845 | Vienna | 49 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 1005809 | Vienna | 50 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 912112 | Vienna | 50 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 1836448 | Vienna | 55 | Seeded | 1 | 15.00 | Solved | 3.93 | `hg_reconcile` |
| 3359840 | Vienna | 58 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 5698977 | Vienna | 60 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 5576495 | Vienna | 61 | Seeded | 1 | 15.00 | Solved | 4.96 | `hg_reconcile` |
| 5905773 | Vienna | 65 | Seeded | 4 | 15.00 | Solved | 5.32 | `hg_polish` |
| 1006532 | Vienna | 67 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 4198709 | Vienna | 68 | Seeded | 1 | 15.00 | Solved | 13.34 | `hg_reconcile` |
| 4629274 | Vienna | 68 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 3697953 | Vienna | 71 | Seeded | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 3581294 | Vienna | 73 | Seeded | 4 | 15.00 | 4 | 15.00 | `hg_reconcile` |
| 5718362 | Vienna | 73 | Seeded | 4 | 15.00 | 4 | 15.00 | `hg_reconcile` |
| 11296814 | Vienna2 | 592 | Cold | 82 | 15.16 | 36 | 15.01 | `hg_reconcile` |
| 7223155 | Vienna | 33 | Cold | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 931388 | Vienna | 39 | Cold | 1 | 15.00 | Solved | 4.53 | `hg_polish` |
| 8849276 | Vienna | 40 | Cold | 1 | 15.00 | 1 | 15.00 | `hg_reconcile` |
| 3508904 | Vienna | 42 | Cold | 1 | 15.00 | Solved | 1.28 | `hg_reconcile` |
| 5241207 | Vienna | 44 | Cold | 2 | 15.00 | 2 | 15.00 | `hg_reconcile` |
| 1718036 | Vienna | 45 | Cold | Solved | 10.96 | Solved | 0.25 | `hg_reconcile` |
| 1859464 | Vienna | 45 | Cold | 1 | 15.00 | Solved | 10.63 | `hg_reconcile` |
| 5299042 | Vienna | 47 | Cold | 2 | 15.00 | 1 | 15.00 | `hg_polish` |

### Additional cold starts

| ID | v1.1 | Hairpin | Hairpin s |
|---|---:|---:|---:|
| 5038574 | 4 | 2 | 15.00 |
| 1418373 | 1 | Solved | 7.59 |
| 5576495 | 1 | Solved | 1.68 |
| 5905773 | 4 | Solved | 2.02 |
| 4198709 | 3 | Solved | 10.02 |

## Verification

**FP = 0.** In a separate invocation for every claimed solution, the v1.1 evaluator returned `solved=true`, `bp=0` and an empty reasons list. This covered 1 baseline and 10 hairpin claims in the main run, plus 0 baseline and 4 hairpin claims in the extra cold sample. A repeated ID with a different start counts as a separate check.

The main comparison yielded nine additional solves and retained the one puzzle solved by v1.1. The seeded Vienna aptamer `5038574` solved in 1.42 seconds. The longest three targets remained open. The sole Vienna2 benchmark row improved from 82 to 36 pair errors. One run on a selected rescue set gives limited evidence about general solve rates or the relative performance of the two Vienna versions.

The portable baseline passed all 13 sample puzzles and five site-dispatch regression checks in `tests/test_smoke.py`. The standalone native driver also solved sample rows `7324441`, `16622408` and `7558174` cold. Four additional cold checks used each engine on a 20-base single-state version-2 aptamer and on a 16-base hairpin with two half-locks, GC ≤ 3, GU ≥ 1, AU ≥ 2 and all four run limits set to 3. The baseline independently confirmed all seven solves. A no-seed polish-only run made zero evaluations. A seeded polish-only run entered reconciliation. A short AddressSanitizer and UndefinedBehaviorSanitizer pass exercised all 29 benchmark rows without diagnostics, with leak detection disabled because LeakSanitizer could not inspect threads in the sandbox.

Emscripten accepted a translation unit including only the new header in both V1 and V2 configurations with zero errors. These were syntax checks. No WASM binaries were rebuilt or run.

## Reproduction

Run from the repository root at the baseline revision with the three new files present. The build outputs and result files go to `/tmp`.

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines"
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export RNANVIL_LIBV2="$HOME/src/eterna_engines/libRNA_v2_eterna.so"
export OMP_NUM_THREADS=1
p=/tmp/v1_2_bench/hard_p1_hairpin
awk -F '\t' 'length($6)>0 { print $1 "\t" $6 }' "${p}_seeds.tsv" >/tmp/hginit.tsv

g++ -O3 -std=c++17 -fopenmp -Wall -Wno-unused-function -Wno-sign-compare \
  -Wno-missing-field-initializers -Isrc -Isrc/efadj -mavx2 -mfma \
  -o /tmp/rnanvil_v11_base_hg src/main.cpp -ldl -lpthread -lm -fopenmp
test "$(objdump -d /tmp/rnanvil_v11_base_hg | grep -c zmm || true)" -eq 0
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj \
  tests/bench_hairpin.cpp -ldl -o /tmp/bench_hairpin

em="$HOME/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++"
for v in V1 V2; do
  echo '#include "solver_hairpin_grow.hpp"' | "$em" -std=c++17 \
    -DRNANVIL_WASM_"$v" -Isrc -Isrc/efadj -fsyntax-only -x c++ - || exit 1
done

/tmp/rnanvil_v11_base_hg --csv "$p.csv" --threads 1 --jobs 8 --seconds 15 \
  --seed 17 --init-tsv /tmp/hginit.tsv --out /tmp/hgbase.jsonl
cut -f1 "${p}_seeds.tsv" | xargs -P8 -n1 /tmp/bench_hairpin --threads 1 \
  --csv "$p.csv" --seed 17 --init-tsv "${p}_seeds.tsv" --seconds 15 \
  --ids >/tmp/hgindependent.jsonl

ids=5038574,1418373,5576495,5905773,4198709
/tmp/rnanvil_v11_base_hg --csv "$p.csv" --threads 1 --jobs 5 --seconds 15 \
  --seed 17 --ids "$ids" --out /tmp/hgcoldbase.jsonl
echo "$ids" | tr ',' '\n' | xargs -P5 -n1 /tmp/bench_hairpin --threads 1 \
  --csv "$p.csv" --seed 17 --seconds 15 --ids >/tmp/hgindcold.jsonl

python3 - <<'PY'
import json, subprocess
csv = "/tmp/v1_2_bench/hard_p1_hairpin.csv"
for run, expected in [("base",29), ("independent",29), ("coldbase",5), ("indcold",5)]:
    with open("/tmp/hg"+run+".jsonl") as f:
        rows = list(map(json.loads, f))
    assert len(rows) == len({r["puzzle_id"] for r in rows}) == expected
    for r in rows:
        if r["solved"]:
            v = json.loads(subprocess.check_output([
                "/tmp/rnanvil_v11_base_hg", "--threads", "1", "--csv", csv,
                "--ids", r["puzzle_id"], "--eval-only", "--seq", r["sequence"]]))
            assert v["puzzle_id"] == r["puzzle_id"]
            assert v["solved"] and v["bp"] == r["bp"] == 0 and not v["reasons"]
    print(run, sum(r["solved"] for r in rows), "verified")
PY
```
