# Long strands, switch fragments and crossing helices

The three C++17 entry points live in `src/solver_long_splice.hpp` under
`rnanvil::long_splice`. They take the worker arguments used by the other
solvers, including an absolute `now_sec()` deadline, a shared stop flag,
optional starting sequences and `polish_only`. They are directly callable
from the benchmark. The v1.2 dispatcher and deployed browser builds are unchanged.

## Methods

### Cut and splice

`solve_cut_splice` applies the LongGrowth strategy from
`p1_16648752_agent_g02.py` to nested Vienna and Vienna2 targets of at least
120 nt. The scheduler contracts the pair tree in postorder. When a parent
would exceed 80 slots, the largest remaining branch gets its own local fold.
Its parent gets a GC stem capped with GAAA, represented by ten synthetic
positions. Very wide faces split between branches or within unpaired runs.
The real indices of the cuts partition the strand. A binding loop can be
scored locally when the entire site survives.

* `cs_cut` reserves pair types against remaining lock domains. GC is an upper
  bound, GU and AU are lower bounds. Short and interrupted stems get priority.
  Local annealing targets wrong partners and adjacent bases, penalizes repeated
  stem words, and retains alternative allocations by GC/AU/GU count. A clamp
  can move from a donor cut after checking the donor's new fold.
* `cs_splice` copies only real positions. A dynamic program compares orientations
  across cut boundaries using Vienna stacking increments and fixed distal
  pairs. Both the direct assembly and a changed join get whole-strand tests.
* `cs_repair` separates observed rivals at common enclosing pairs, screens
  edits by target and compatible rival energies, and revisits defective cuts.
  Proposals include external donors, both orientations of displaced pairs and
  simultaneous edits. A small archive preserves alternatives to a stalled walk.

The bounded scheduler generalizes the Python long-neck cuts. It uses local
annealing and a limited budget pool in place of the Python exhaustive branch
combinations. A cut that runs out of time can contribute its best partial
fold. The full-strand evaluation decides whether the assembly succeeds.

### Fragment switches

`solve_fragment_switch` ports `FragmentDesigner` and `_TargetEnergies` from
`r2_lowlyworm_agent_g08.py`. It reuses the R6 component domains, polarity
propagation, face rivals, archive and certified multi-state probe. The same
code handles the five-state row included with the two- to four-state cases.

* `fsw_frag` builds overlapping duplex windows, bulge flanks, hairpins and
  junctions with up to four real pairs per branch. Local probes pin the
  exterior pair with a synthetic bonus or remap a retained ligand site.
  A bounded beam extends lock-rich windows by assigning whole components.
* `fsw_stitch` anneals shared components against fragment defects and the
  bonus-adjusted energy balance across states. Each loop term includes
  child pairs capped with AAAA and subtracts its own artificial closing
  hairpin. Terms use integer hundredths of a kcal/mol. Only terms touched
  by an edit are recomputed. A second pass suppresses complementary
  five-base runs outside the union without worsening any touched window.
* `fsw_repair` uses actual wrong partners and incident loop faces to select
  components. The first screen tests target, structural and learned rivals.
  Cached fragment folds rerank the shortlist before whole-state probes.

### Crossing helices

`solve_pk_orient` draws on `pk_13191723_agent_g05.py` and
`pk_13203013_agent_g04.py`. The Vienna2 WASM module gets a no-op stub.

* `pko_orient` uses the parsed pair table, including bracket and letter
  alphabets. It groups maximal stacks by connected components of the
  crossing graph and includes the nearest available enclosing stem.
  Orientation trials use the loaded EternaFold v1 stack, base-pair, helix
  closing and terminal mismatch weights. They reward the weakest contested
  stem and penalize complementary registers between helices.
* `pko_bpp` uses v1.2's `hub.ef.posteriors_impl<double>` with reusable
  workspace. This revision has no `bpp_fold` method. The loss combines
  logarithmic target deficits, per-helix margins, competing posteriors and
  actual ThreshKnot errors. The threshold is 0.15. Off-target probabilities
  above threshold are penalized even if they lose a mutual-maximum test.
* `pko_polish` tries single units, simultaneous two-unit changes and pair
  class exchanges with donors. The search checks target complementarity,
  locks, quotas and forbidden runs before computing posteriors.

Posterior margins guide search. The exact ThreshKnot rule includes mutual
maxima and a minimum helix length, so a certified solve need not have every
off-target posterior below 0.15. All three solvers require
`hub.evaluate(pz, seq, true)` with `ev.solved && ev.bp == 0` for a solve.

## Survivor benchmark

Using every available starting sequence, the three entry points solved
**16 of 34 rows**. The v1.2 baseline solved **12 of 34**. The new solves
were `9067432` from its supplied start and switches `9495715`, `3474132`
and `9382045` from scratch. All baseline solves were retained.

| TSV stratum | Length | Rows | v1.2 supplied | Port supplied | v1.2 cold | Port cold |
|---|---:|---:|---:|---:|---:|---:|
| `long_p1_v12` | 202–514 | 12 | 0 | 1 | 0 | 0 |
| `r2_lowlyworm` | 42–105 | 12 | 2 | 5 | 2 | 5 |
| `pk_tk` | 25–35 | 10 | 10 | 10 | 10 | 10 |
| **Total** | | **34** | **12** | **16** | **12** | **15** |

The supplied TSV has sequences only for the first 12 rows. Both programs
ran once cold on all 34 rows and again with starts on those 12. The switch
and knot results are shared between columns. The input contains 31 distinct
IDs. Rows 1–2, 3–4 and 25–26 are identical pairs of records, retained in
file order. Counting each ID once gives 15 vs 11 solves using available starts.
The budget was 15 wall seconds per row, seed 17, with at most eight concurrent
single-threaded puzzle processes. A fold can finish just past its deadline.
Time-dependent search budgets can produce different distances on duplicate
rows with the same seed.

Numbers in the result columns are returned base-pair distances on misses.
They do not measure other constraint violations. The two cold columns show
the additional comparison for long strands. The stage and seconds refer to
the port using the available starts.

| Row | Puzzle | nt | v1.2 | Port | v1.2 cold | Port cold | Stage | Port s |
|---:|---|---:|---:|---:|---:|---:|---|---:|
| 1 | 3157928 | 373 | 3 | 3 | 21 | 72 | `cs_repair` | 15.032 |
| 2 | 3157928 | 373 | 3 | 3 | 21 | 106 | `cs_repair` | 15.019 |
| 3 | 3463204 | 383 | 49 | 90 | 67 | 147 | `cs_repair` | 15.034 |
| 4 | 3463204 | 383 | 49 | 84 | 67 | 159 | `cs_repair` | 15.001 |
| 5 | 11325034 | 514 | 1 | 1 | 60 | 80 | `cs_repair` | 15.085 |
| 6 | 9035285 | 202 | 1 | 1 | 7 | 5 | `cs_repair` | 15.000 |
| 7 | 5128640 | 208 | 1 | 1 | 13 | 18 | `cs_repair` | 15.008 |
| 8 | 2461937 | 215 | 5 | 5 | 13 | 14 | `cs_repair` | 15.011 |
| 9 | 894173 | 231 | 1 | 1 | 5 | 9 | `cs_repair` | 15.008 |
| 10 | 9067432 | 232 | 1 | **Solved** | 11 | 22 | `cs_repair` | 2.404 |
| 11 | 3303150 | 244 | 8 | 8 | 25 | 26 | `cs_repair` | 15.018 |
| 12 | 5699275 | 249 | 7 | 6 | 21 | 40 | `cs_repair` | 15.001 |
| 13 | 9495715 | 42 | 1 | **Solved** | — | — | `fsw_repair` | 2.875 |
| 14 | 2348814 | 55 | **Solved** | **Solved** | — | — | `fsw_repair` | 1.222 |
| 15 | 2261549 | 71 | **Solved** | **Solved** | — | — | `fsw_repair` | 5.888 |
| 16 | 5694304 | 74 | 5 | 8 | — | — | `fsw_repair` | 15.010 |
| 17 | 5321543 | 79 | 15 | 27 | — | — | `fsw_repair` | 15.010 |
| 18 | 3474132 | 80 | 1 | **Solved** | — | — | `fsw_repair` | 0.712 |
| 19 | 5376077 | 92 | 7 | 23 | — | — | `fsw_repair` | 15.010 |
| 20 | 5261977 | 94 | 6 | 23 | — | — | `fsw_repair` | 15.010 |
| 21 | 13597728 | 100 | 4 | 7 | — | — | `fsw_repair` | 15.012 |
| 22 | 8682895 | 100 | 6 | 14 | — | — | `fsw_repair` | 15.007 |
| 23 | 8684928 | 100 | 23 | 41 | — | — | `fsw_repair` | 15.011 |
| 24 | 9382045 | 105 | 2 | **Solved** | — | — | `fsw_repair` | 6.024 |
| 25 | 13182779 | 25 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.019 |
| 26 | 13182779 | 25 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.016 |
| 27 | 13183087 | 28 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.011 |
| 28 | 13183089 | 30 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.021 |
| 29 | 13372694 | 30 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.016 |
| 30 | 13182837 | 31 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.015 |
| 31 | 14005512 | 31 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.048 |
| 32 | 14150705 | 34 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.055 |
| 33 | 14151672 | 34 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.026 |
| 34 | 13185379 | 35 | **Solved** | **Solved** | — | — | `pko_bpp` | 0.017 |

### Long-strand limitations

Neither binary solved a long survivor cold. The new scheduler returned a
higher cold distance than v1.2 on 11 of the 12 long rows. In particular,
`3157928` stayed at three errors with its start, and `3463204` had a higher
distance than v1.2 even with its start. The latter start misses the GC bound.
The closest structural match can still violate quotas on the predicted fold.

The supplied CSV does not contain `11296814`. A separate cold run using
the 592-nt Vienna2 row from `/tmp/v1_2_bench/hard_p1_hairpin.csv` returned
48 pair errors in 15.065 seconds for the port and 56 in 15.039 seconds for
v1.2. It is excluded from the tables. All three long targets highlighted
in the v1.2 report remain open.

## Verification

**FP = 0 across 28 independently replayed claims.** Each positive result
from the 34 cold runs per binary and 12 additional seeded runs per binary
was evaluated in a fresh invocation of `/tmp/rnanvil_v12_base_lpk` with
`--threads 1 --eval-only --seq`. All 12 baseline claims and all 16 port
claims returned `solved=true` and `bp=0`. The duplicate rows are identical
in all CSV fields, so ID-based replay selects an equivalent target.

The native driver compiled with GCC 13.3.0. The portable baseline was
built from `e164ba96efd63f18e3e52e50ac2607982c786868` with the Makefile's
portable flags. Its disassembly had zero ZMM references. Emscripten accepted
the standalone header with zero errors in both V1 plus LFE and V2.
These checks covered syntax only. The browser modules were neither rebuilt
nor run.

Additional local checks established that every real index occurred exactly
once with its original partner and no cut exceeded 80 positions on all
12 long rows and four synthetic cases (long loop, long stem, wide junction
and all dots). On 198 switch state/sequence combinations, summed cached
loop energies agreed with Vienna whole-target energies to the centi-kcal.
A constrained 120-nt synthetic hairpin solved cold on both Vienna and Vienna2.
Both solves passed separate baseline replay.

The portable baseline passed all 13 sample rows and five site-dispatch
checks in `tests/test_smoke.py`. A short cold pass of the new driver over
all 34 survivor rows with AddressSanitizer, UndefinedBehaviorSanitizer
and libstdc++ assertions produced no diagnostics. Leak detection was disabled.
The ten solves in that pass also passed independent replay and are excluded
from the timed benchmark totals.

## Reproduction

Use the repository root at the indicated revision with the new files present.
The driver reads the original six-column manifest by one-based row number.
Its default mode is `warm`, using the last column if populated. `cold` drops
that column and `polish` restricts the solver to supplied starts.

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines"
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export RNANVIL_LIBV2="$HOME/src/eterna_engines/libRNA_v2_eterna.so"
export OMP_NUM_THREADS=1
csv=/tmp/v1_3_bench/hard_long_pk.csv
tsv=/tmp/v1_3_bench/hard_long_pk_seeds.tsv
dir=$(mktemp -d)
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj \
    src/main.cpp -ldl -lpthread -lm -o /tmp/rnanvil_v12_base_lpk
test "$(objdump -d /tmp/rnanvil_v12_base_lpk | grep -c zmm || true)" -eq 0
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj \
    tests/bench_long_pk.cpp -ldl -o /tmp/bench_long_pk

awk -F '\t' 'length($6)>0 {print $1 "\t" $6}' "$tsv" | uniq > "$dir/start.tsv"
ids=$(cut -f1 "$dir/start.tsv" | paste -sd,)
/tmp/rnanvil_v12_base_lpk --csv "$csv" --threads 1 --jobs 8 --seconds 15 \
    --seed 17 --out "$dir/base.jsonl"
/tmp/rnanvil_v12_base_lpk --csv "$csv" --threads 1 --jobs 8 --seconds 15 \
    --seed 17 --ids "$ids" --init-tsv "$dir/start.tsv" --out "$dir/wbase.jsonl"
seq 1 34 | xargs -P 8 -I% /tmp/bench_long_pk "$csv" "$tsv" % 15 17 cold > "$dir/new.jsonl"
seq 1 12 | xargs -P 8 -I% /tmp/bench_long_pk "$csv" "$tsv" % 15 17 warm > "$dir/wnew.jsonl"

python3 - "$csv" "$dir" <<'PY'
import json, pathlib, subprocess, sys
csv, directory = sys.argv[1:]
count = 0
for name, expected in [('base',34), ('wbase',12), ('new',34), ('wnew',12)]:
    path = pathlib.Path(directory) / (name + '.jsonl')
    records = [json.loads(line) for line in path.read_text().splitlines()]
    assert len(records) == expected
    for r in records:
        if r['solved']:
            args = ['/tmp/rnanvil_v12_base_lpk', '--csv', csv, '--threads', '1',
                    '--ids', r['puzzle_id'], '--eval-only', '--seq', r['sequence']]
            ev = json.loads(subprocess.check_output(args))
            assert ev['solved'] and ev['bp'] == r['bp'] == 0
            count += 1
print(count, 'verified')
PY

em=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
echo '#include "solver_long_splice.hpp"' > "$dir/check.cpp"
"$em" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_V1 -DRNANVIL_WASM_LFE \
    -fsyntax-only "$dir/check.cpp"
"$em" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_V2 -fsyntax-only "$dir/check.cpp"
```
