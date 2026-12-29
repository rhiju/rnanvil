# EternaFold constructive stem builder

The standalone C++17 port solved **18 of 36** hard survivors versus **7 of 36** for portable v1.1 at `d1fb2b6`. It retained all seven baseline solves and added eleven. Independent exact evaluation confirmed **18/18 constructor claims and 7/7 baseline claims, FP = 0**.

LinearFoldE improved from 1 to 5 solves. On the four LinearFoldE targets above 800 bases, total bp distance fell from 63 to 8. Both methods solved the same warm-started 1,058-base puzzle. Neither solved the other three. The constructor reduced bp from 46 to 3 at L = 861 and from 16 to 2 on one L = 893 target. It regressed from 1 to 3 on the locked L = 893 target. The other regressions were 11529429 and 13510338.

## Scope and algorithm

`src/solver_ef_construct.hpp` exposes `rnanvil::ef_construct::solve_ef_construct` for single-state, nested EternaFold and LinearFoldE targets. It leaves the dispatchers and deployed WASM files unchanged. The V2 build has a no-op entry point. The driver accepts either the six-column survivor TSV or two-column ID/sequence rows. Warm starts must respect target pairing, locks, quotas and run limits. Polish-only mode repairs the best valid input without constructing new starts.

* **Opening.** The port follows the exact-parameter solver in `ef_long900_16664185_g01.py` with softer GC restarts and triloop protection from the short and locked family. It enumerates lock-compatible orientations, accounts for forced classes, assigns G and U half-locks before unrestricted pairs, then exchanges classes between stems using the Python concave margin objective. The stem scores are tabulated on demand. GC is a maximum and GU and AU are minima. A donor swap preserves the counts, while individual class changes can use genuine slack.
* **Stem DP.** An explicit stack evaluates suffix states keyed by remaining GC and GU, previous orientation and the two run lengths. Remaining AU follows from length. Suffix bounds reject unreachable classes. The recurrence uses the loaded base-pair and stack weights and the best compatible closing plus mismatch or dangle terms at both ends. The inner mismatch accounts for run continuation. Stems are built shortest first with random tie order. A second pass penalizes positions implicated in repeated or reverse-complementary five-mers on either arm. Noise, run penalties, protection against fraying and extra-contact penalties are fixed for each DP pass.
* **Loops.** With stem identities fixed, the builder jointly enumerates up to four distinct terminal positions of a hairpin, bulge or internal loop, including the bulge and 1×1 nucleotide terms. This covers shared sites in 1×2 and 2×2 loops. Each junction base receives the sum of its incident dangles. Some restarts add guards against shifted pairs and unintended extensions. Unscored filler and cross-boundary runs are handled separately. Invalid candidates are discarded.
* **Repair.** Missing target pairs and extra predicted contacts identify stems and nearby bases. The search reruns the DP, refits flanks, breaks cross-contacts, draws donors from intact stems and tests joint edits. It ranks proposals by the target score against the current fold and up to five close rivals from a 16-fold bank. It strips broken contacts before rescoring with `hub.ef.target_score_ws`. LinearFoldE adds `0.4696145329 - hub.ef.stack[1][2][3][0]` for each outer CG / inner UA stack. Up to three proposals per round reach a fold. The optional EternaFold surrogate uses at most two seconds per early pass through L = 1,200. Only a real LinearFoldE evaluation can update its incumbent.
* **Certification.** A solve requires `hub.evaluate(pz, seq, true)` with both `solved` and zero bp. Because the hub can fall back to float, EternaFold additionally requires an explicit native CONTRAfold prediction or the WASM double-precision `viterbi_fold_exact` result to match the target. Progress stages are `efc_build`, `efc_repair` and `efc_surr`.

Exactness applies to the local scoring recurrence for fixed per-stem quotas and to enumeration of loop terms. Global quota allocation and search are heuristic. This port uses bounded exchanges and restarts in place of the full short-chain knapsack, Python subdomain search and switch fallbacks. It skips unsupported single-child loops with more than 30 unpaired bases.

### Memory and verification limits

Construction and repair use **O(L) auxiliary memory**. Each stem position caches at most 1,024 DP states. Eviction causes recomputation and can be expensive for very broad quotas. The per-stem quota cache, proposal queue, seen hashes and rival bank have fixed limits. Workspace scoring scans the structure in linear time. Total search time depends on quota ranges, proposals and folds.

The existing EternaFold engine allocates **O(L²)** Viterbi workspace for a fold, including surrogate folds and exact WASM certification. The linear bound covers the constructor and search data structures. End-to-end EternaFold memory still includes the engine. The L = 4,000 tests below exercise construction only.

## Survivor benchmark

Each run used the same 36 CSV rows, seed 17, 15 seconds per puzzle and up to eight single-thread workers. A fold already in progress can finish beyond the deadline. The TSV supplied warm starts only for 12294884 and 13513939. Both methods received those sequences. Stratum labels come from TSV column four and include mixed engines. The engine and length rows overlap the strata. Bp counts missing plus extra pairs, summed across puzzles. The final column counts lower, equal and higher bp for the constructor.

| Group | N | v1.1 solved | Construct solved | v1.1 bp | Construct bp | Lower / equal / higher |
|---|---:|---:|---:|---:|---:|---:|
| `ef_long_p34` | 12 | 0 | 3 | 223 | 30 | 10 / 0 / 2 |
| `ef_long_p2` | 8 | 0 | 4 | 280 | 31 | 6 / 1 / 1 |
| `ef_short_p234` | 10 | 6 | 10 | 7 | 0 | 4 / 6 / 0 |
| `lfe_long_p34` | 6 | 1 | 1 | 211 | 47 | 4 / 2 / 0 |
| **All** | 36 | 7 | 18 | 721 | 108 | 24 / 9 / 3 |
| EternaFold | 17 | 6 | 13 | 295 | 13 | 11 / 6 / 0 |
| LinearFoldE | 19 | 1 | 5 | 426 | 95 | 13 / 3 / 3 |
| **L > 800** | 4 | 1 | 1 | 63 | 8 | 2 / 1 / 1 |

### Per puzzle

A zero indicates a certified solve. Positive Δ means fewer incorrect pairs with the constructor. Bold IDs mark L > 800. The stage and seconds columns refer to the constructor.

| Puzzle | Engine | L | v1.1 bp | Construct bp | Δ bp | Stage | Seconds |
|---|---|---:|---:|---:|---:|---|---:|
| 11466020 | EternaFold | 231 | 2 | 1 | +1 | `efc_repair` | 15.00 |
| 10680411 | EternaFold | 305 | 7 | 1 | +6 | `efc_repair` | 15.00 |
| 11529429 | LinearFoldE | 311 | 1 | 2 | -1 | `efc_repair` | 15.04 |
| 14334595 | LinearFoldE | 393 | 33 | 0 | +33 | `efc_repair` | 13.10 |
| 13467920 | EternaFold | 563 | 21 | 0 | +21 | `efc_repair` | 3.01 |
| 14061860 | LinearFoldE | 609 | 12 | 8 | +4 | `efc_repair` | 15.14 |
| 14123141 | LinearFoldE | 729 | 16 | 5 | +11 | `efc_repair` | 15.13 |
| 16538987 | LinearFoldE | 729 | 16 | 5 | +11 | `efc_repair` | 15.08 |
| 13509691 | LinearFoldE | 757 | 52 | 0 | +52 | `efc_repair` | 5.36 |
| **14306429** | LinearFoldE | 861 | 46 | 3 | +43 | `efc_repair` | 15.27 |
| **14025644** | LinearFoldE | 893 | 16 | 2 | +14 | `efc_repair` | 15.15 |
| **14026509** | LinearFoldE | 893 | 1 | 3 | -2 | `efc_surr` | 15.26 |
| 13563495 | EternaFold | 525 | 30 | 0 | +30 | `efc_repair` | 1.67 |
| 14195873 | EternaFold | 536 | 40 | 1 | +39 | `efc_repair` | 15.00 |
| 13941076 | LinearFoldE | 561 | 3 | 0 | +3 | `efc_surr` | 1.00 |
| 14264290 | EternaFold | 565 | 48 | 0 | +48 | `efc_repair` | 13.86 |
| 13356205 | LinearFoldE | 594 | 10 | 0 | +10 | `efc_repair` | 2.39 |
| 13510338 | LinearFoldE | 594 | 8 | 19 | -11 | `efc_repair` | 15.10 |
| 14224915 | LinearFoldE | 605 | 1 | 1 | 0 | `efc_repair` | 15.16 |
| 13807026 | EternaFold | 637 | 140 | 10 | +130 | `efc_repair` | 15.02 |
| 10668370 | EternaFold | 40 | 0 | 0 | 0 | `efc_repair` | 2.70 |
| 14289033 | EternaFold | 69 | 0 | 0 | 0 | `efc_repair` | 6.18 |
| 16582446 | EternaFold | 69 | 0 | 0 | 0 | `efc_repair` | 0.40 |
| 13925859 | EternaFold | 90 | 1 | 0 | +1 | `efc_repair` | 0.06 |
| 14244518 | EternaFold | 93 | 2 | 0 | +2 | `efc_repair` | 1.41 |
| 10172092 | EternaFold | 97 | 0 | 0 | 0 | `efc_repair` | 8.79 |
| 14063180 | EternaFold | 102 | 2 | 0 | +2 | `efc_repair` | 2.18 |
| 10691585 | EternaFold | 113 | 0 | 0 | 0 | `efc_repair` | 0.44 |
| 10645428 | EternaFold | 119 | 2 | 0 | +2 | `efc_repair` | 0.59 |
| 10650845 | EternaFold | 136 | 0 | 0 | 0 | `efc_repair` | 0.81 |
| 12294884 | LinearFoldE | 626 | 1 | 1 | 0 | `efc_repair` | 15.17 |
| **13513939** | LinearFoldE | 1058 | 0 | 0 | 0 | `efc_repair` | 0.81 |
| 14245949 | LinearFoldE | 382 | 24 | 4 | +20 | `efc_surr` | 15.05 |
| 13549097 | LinearFoldE | 396 | 21 | 1 | +20 | `efc_repair` | 15.04 |
| 14311541 | LinearFoldE | 428 | 114 | 23 | +91 | `efc_repair` | 15.03 |
| 13538370 | LinearFoldE | 438 | 51 | 18 | +33 | `efc_repair` | 15.09 |

## Reproduction and checks

The baseline was compiled directly into `/tmp` with the portable Makefile flags. Disassembly showed **ZMM = 0**. The existing engines directory and EngineHub's installed fallback binaries provided CONTRAfold and LinearFoldE.

```bash
export RNANVIL_ENGINES_DIR=$PWD/engines RNANVIL_EFPARAMS=$PWD/engine_src/EternaFoldParams.v1 OMP_NUM_THREADS=1
export CSV=/tmp/v1_2_bench/hard_ef_long.csv TSV=/tmp/v1_2_bench/hard_ef_long_seeds.tsv
awk -F'\t' 'length($6)==$3 {print $1"\t"$6}' "$TSV" >/tmp/efc_seeds.tsv

g++ -O3 -std=c++17 -fopenmp -Isrc -Isrc/efadj -mavx2 -mfma \
  -o /tmp/rnanvil_v11_base_ef src/main.cpp -ldl -lpthread -lm -fopenmp
objdump -d /tmp/rnanvil_v11_base_ef | grep -c zmm || true
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_ef_construct.cpp -ldl -o /tmp/bench_ef_construct
/tmp/bench_ef_construct --self-test

/tmp/rnanvil_v11_base_ef --csv "$CSV" --seconds 15 --seed 17 --threads 1 \
  --jobs 8 --init-tsv /tmp/efc_seeds.tsv --out /tmp/efc_base.jsonl
cut -f1 "$TSV" | xargs -P8 -n1 sh -c '/tmp/bench_ef_construct --csv "$CSV" --init-tsv "$TSV" --ids "$1" --seconds 15 --seed 17' sh > /tmp/efc_new.jsonl
```

For each solved row in each output, the independent check ran the following command and required exit code zero, the same ID, `solved=true` and `bp=0`.

```bash
/tmp/rnanvil_v11_base_ef --csv "$CSV" --ids "$id" --threads 1 --eval-only --seq "$sequence"
```

The header passed both Emscripten syntax checks with zero errors.

```bash
EM=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for flags in '-DRNANVIL_WASM_V1 -DRNANVIL_WASM_LFE' '-DRNANVIL_WASM_V2'; do
echo '#include "solver_ef_construct.hpp"' | "$EM" -x c++ -std=c++17 -Isrc -Isrc/efadj $flags -fsyntax-only - && echo "$flags OK"
done
```

The native driver self-test exhaustively checks ten small loop layouts and all 6⁵ orientations of a five-pair stem under both scoring models, with run limits and with or without half-locks. It also builds single long stems and many repeated stems at lengths 1,058, 2,000 and 4,000. These checks passed natively and in a temporary Node.js WASM harness built from the same self-test with embedded v1 parameters, 4 MiB stack and 64 MiB initial memory. The harness tested construction and scoring only. The survivor runs and independent re-evaluations were native.
