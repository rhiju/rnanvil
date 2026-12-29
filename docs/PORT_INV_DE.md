# Autokit inverse-folding ports

**D solved 4/40, E solved 10/40 and v1.1 solved 6/40.** D and E together covered 12 distinct puzzles, including 11 missed by v1.1. The union of all three covered 17. Each solver had a separate 15-second budget, so the union describes complementary coverage across runs.

**FP = 0 out of 20 claims.** Independent v1.1 evaluation confirmed all 6 baseline, 4 D and 10 E results with zero base-pair distance and no failure reasons. All four D wins were recorded in `invd_evo` and all ten E wins in `inve_back`. The hard set provides no direct evidence of a win from linkage sampling alone.

## Scope

The header `src/solver_inv_de.hpp` provides the two single-state entry points in `rnanvil::inv_de`. Both take an absolute `now_sec()` deadline. A nonempty warm sequence is projected onto canonical, lock-compatible units. With `polish_only`, search stays seeded by the supplied starts and suppresses fresh openings. No solver registration or deployed assets changed.

The source algorithms are Amit Kohli's MIT-licensed Autokit `inv_rna` solvers, specifically `omni_plugins/solver_d_warm.py` and the external `evolve_solvers/solver_e.py`. The C warm solver's local transplant strategy also informed the handling of fixed patch boundaries.

### Shared search

- Each pair is one variable with up to six orientations. RNAnvil's existing lock-filtered `cegar_lns::Unit` retains all compatible orientations for a half-lock. Singles have one or four choices. The original GC ceiling and AU/GU floors quantify debt, with no double counting from implied bounds. The run validator rejects a run **at** the specified threshold. Repair is heuristic, with an exact acceptance check.
- A bank of 32 recent rivals supplies the source prediction and low-energy alternatives. Scoring removes incompatible extra pairs before comparing target and rival energies. Vienna uses encoded pair tables and the state bonus. EternaFold and LinearFoldE use the EternaFold target score. EF projections outside the engine's internal loop table are skipped.
- Both ports batch and rank proposals in one thread. The solver starts no processes. Existing native EngineHub backends can invoke external executables for exact EternaFold certification, LinearFoldE and Vienna2 site folding. The WebAssembly paths use the existing in-process backends.
- Search uses `hub.evaluate(p, s, false, &ws)`. The only success path calls `hub.evaluate(p, s, true)` and requires both `solved` and `bp == 0` before setting the shared stop flag. A structurally exact design with quota debt can remain in D's temporary search.

### D — `solve_solver_d_full`

`invd_evo` mixes gap-ranked and topology-ranked elites with sequence separation. It enumerates hot single edits, flips stems, exchanges pair types, boosts loops and samples connected edits. For a missing isolated pair, D enumerates a small conditional domain (up to 60,000 assignments, in blocks). The exact test compares the target against the structure with the pair deleted. Reusable patterns are checked again after external repair, so the motif can change whenever its context changes.

D moves over-budget scaffolds toward feasibility in stages. At distances 1–10 on constrained targets, `invd_walk` can temporarily exceed the GC cap or borrow AU/GU pairs. The walk freezes everything outside the initial defect, adjacent bases, incident stems and width-dependent loop neighborhood. It ranks by topology first and retains a best intermediate. In `invd_restit`, the **same motif is frozen** while the search enumerates debt-reducing substitutions on correctly folded external pairs. A one-unit debt gets every admissible substitution, even when rival screening ranks it last, until success or the deadline. For larger debts a three-parent beam folds up to 24 first-step candidates per parent and continues toward the exhaustive final layer.

### E — `solve_solver_e_linkage`

`inve_back` assigns each stem its enclosed loop bases and assigns exterior bases to the nearest stem. It uses nested stem families, repeated subtree transfers, a 48-member population, local defect tests, nearest-neighbor replacement and a persistent archive indexed by the set of intact stems. Lexicase selection and tournaments use different gap and distance weights. Small-loop word libraries are keyed by the closing context.

`inve_tree` ranks at most 128 distinct elites. It weights each by the Boltzmann factor of its gap plus a sampled distance penalty, then estimates categorical mutual information from complete stem words. The edge weights include the reference's finite-sample correction and priors from extra contacts and shared loops. Prim's algorithm fits a maximum-weight spanning tree. Whole-tree and connected partial draws condition child donor probabilities on the selected parent word, with local defect penalties, smoothing and messages from frozen children.

`inve_reconcile` tries external donors, retunes broken loop contexts using inherited words and target energies, checks quotas and runs, then screens projected rivals before a fold. The tree lane has its own RNG, deduplication set and 512-fold cap. Its unsuccessful trials do not enter the backbone population or rival bank.

### Port differences

The Python implementations rely on Autokit model calls for Vienna 1.8.5 inverse folding, minimum-energy completion and partition-function refinement. Here local walks, stack-based openings, conditional energy sweeps and measured fold defects provide cross-engine substitutes. The C capped-subtree mini-fold is not invoked. Search schedules use wall time, smaller serial batches and earlier tree fits. E keeps linkage active under quotas and run constraints as requested, whereas Python skips it there. These choices change search trajectories and do not guarantee Python seed parity.

## Hard-survivor results

| TSV stratum | Cases | Warm | v1.1 | D | E | D or E |
|---|---:|---:|---:|---:|---:|---:|
| solver_d_v1_p34 | 12 | 12 | 1 | 1 | 2 | 3 |
| solver_d_v2_p34 | 6 | 1 | 0 | 1 | 0 | 1 |
| solver_d_ef_p34 | 6 | 6 | 0 | 1 | 3 | 3 |
| solver_e_p234 | 10 | 4 | 3 | 1 | 5 | 5 |
| solver_c_p34 | 6 | 6 | 2 | 0 | 0 | 0 |
| **All** | 40 | 29 | 6 | 4 | 10 | 12 |

| Engine | Cases | Warm | v1.1 | D | E | D or E |
|---|---:|---:|---:|---:|---:|---:|
| Vienna | 16 | 14 | 2 | 1 | 2 | 3 |
| Vienna2 | 12 | 3 | 3 | 2 | 1 | 2 |
| EternaFold | 12 | 12 | 1 | 1 | 7 | 7 |
| **All** | 40 | 29 | 6 | 4 | 10 | 12 |

## Per-puzzle base-pair distance

Each column shows the distance in the returned outcome. **0** denotes an independently certified solve. The warm column indicates a nonempty input sequence. The stratum names come from the TSV and identify the historical rescue group.

| Puzzle | Stratum | Engine | Bases | Warm | v1.1 | D | E |
|---:|---|---|---:|:---:|---:|---:|---:|
| 3458633 | solver_d_v1_p34 | Vienna | 326 | yes | 3 | 3 | 3 |
| 3203925 | solver_d_v1_p34 | Vienna | 380 | yes | 3 | 1 | 2 |
| 6422543 | solver_d_v1_p34 | Vienna | 60 | yes | 1 | 1 | 1 |
| 6042356 | solver_d_v1_p34 | Vienna | 62 | yes | 1 | 1 | **0** |
| 6008396 | solver_d_v1_p34 | Vienna | 73 | yes | **0** | 1 | 1 |
| 3649592 | solver_d_v1_p34 | Vienna | 102 | yes | 1 | 1 | **0** |
| 3679522 | solver_d_v1_p34 | Vienna | 121 | yes | 1 | 1 | 1 |
| 862685 | solver_d_v1_p34 | Vienna | 124 | yes | 1 | **0** | 1 |
| 3266849 | solver_d_v1_p34 | Vienna | 131 | yes | 1 | 1 | 1 |
| 5465107 | solver_d_v1_p34 | Vienna | 140 | yes | 1 | 1 | 1 |
| 3593841 | solver_d_v1_p34 | Vienna | 142 | yes | 1 | 1 | 1 |
| 9509491 | solver_d_v1_p34 | Vienna | 153 | yes | 1 | 1 | 1 |
| 13297015 | solver_d_v2_p34 | Vienna2 | 395 | yes | 35 | 26 | 42 |
| 6404844 | solver_d_v2_p34 | Vienna2 | 54 | no | 2 | 2 | 2 |
| 11022834 | solver_d_v2_p34 | Vienna2 | 182 | no | 20 | 14 | 17 |
| 10186182 | solver_d_v2_p34 | Vienna2 | 297 | no | 5 | 7 | 7 |
| 14316517 | solver_d_v2_p34 | Vienna2 | 322 | no | 20 | 10 | 3 |
| 9474730 | solver_d_v2_p34 | Vienna2 | 378 | no | 37 | **0** | 16 |
| 16661860 | solver_d_ef_p34 | EternaFold | 183 | yes | 1 | 1 | 1 |
| 11520512 | solver_d_ef_p34 | EternaFold | 204 | yes | 1 | 1 | **0** |
| 14259589 | solver_d_ef_p34 | EternaFold | 268 | yes | 1 | 1 | 1 |
| 13541786 | solver_d_ef_p34 | EternaFold | 313 | yes | 3 | 2 | 1 |
| 11559253 | solver_d_ef_p34 | EternaFold | 336 | yes | 1 | **0** | **0** |
| 14304158 | solver_d_ef_p34 | EternaFold | 336 | yes | 1 | 1 | **0** |
| 14301266 | solver_e_p234 | EternaFold | 322 | yes | 1 | 1 | **0** |
| 11627558 | solver_e_p234 | EternaFold | 345 | yes | 1 | 1 | **0** |
| 14332418 | solver_e_p234 | EternaFold | 310 | yes | 2 | 2 | **0** |
| 10221609 | solver_e_p234 | EternaFold | 117 | yes | 2 | 1 | **0** |
| 7858557 | solver_e_p234 | Vienna2 | 22 | no | **0** | 1 | 1 |
| 7561709 | solver_e_p234 | Vienna2 | 23 | no | **0** | 1 | 1 |
| 7559956 | solver_e_p234 | Vienna2 | 28 | no | 1 | 1 | 1 |
| 8826916 | solver_e_p234 | Vienna2 | 29 | no | **0** | **0** | **0** |
| 888971 | solver_e_p234 | Vienna | 30 | no | 1 | 1 | 1 |
| 10146968 | solver_e_p234 | Vienna | 34 | no | 1 | 1 | 1 |
| 11018581 | solver_c_p34 | Vienna2 | 108 | yes | 12 | 4 | 7 |
| 14290155 | solver_c_p34 | EternaFold | 69 | yes | 1 | 1 | 1 |
| 951321 | solver_c_p34 | Vienna | 71 | yes | **0** | 1 | 1 |
| 7909765 | solver_c_p34 | Vienna2 | 75 | yes | 1 | 1 | 1 |
| 10130576 | solver_c_p34 | EternaFold | 90 | yes | **0** | 1 | 1 |
| 5477763 | solver_c_p34 | Vienna | 91 | yes | 1 | 1 | 1 |

## Additional checks

Both ports solved all five single-state examples tested with a two-second budget and seed 17. The examples were Vienna 7324441, Vienna aptamer 16622408, Vienna2 7558174, EternaFold 16644129 and LinearFoldE 14254559. Independent v1.1 checks confirmed all ten claims. Both the aptamer and LinearFoldE examples finished in `invd_restit` for D and `inve_reconcile` for E. These checks are separate from the hard-set counts.

For a separate Vienna2 site-folding check, the driver received a copy of 16622408 on standard input with only the folder changed to Vienna2. Both ports solved this fold-version-2 aptamer within three seconds, and v1.1 verified both against the modified input.

A native AddressSanitizer and UndefinedBehaviorSanitizer test exercised half-locks, quota and run repair, frozen patch boundaries, cancellation and tree sampling. In 32 equally weighted synthetic records with four modules, modules 0 and 2 shared a binary word and the remaining modules varied independently. The fitted tree included the 0–2 edge. In 10,000 whole-tree samples the linked words agreed 9,508 times, consistent with the conditional distribution's 95% match probability.

## Verification and reproduction

Native GCC 13.3.0 built the driver and the portable v1.1 baseline at `d1fb2b662d92ff2264ba537eb57259b77ec7ef0b`. The disassembly contained zero `zmm` references. The header-only translation unit passed both Emscripten syntax checks with zero errors. These checks cover V1 and V2 compilation only. Browser binaries were not linked or deployed.

```bash
export RNANVIL_ENGINES_DIR=$PWD/engines RNANVIL_EFPARAMS=$PWD/engine_src/EternaFoldParams.v1 RNANVIL_LIBV2=$HOME/src/eterna_engines/libRNA_v2_eterna.so OMP_NUM_THREADS=1
b=/tmp/v1_2_bench/hard_inv_de
g++ -O3 -std=c++17 -fopenmp -Isrc -Isrc/efadj -mavx2 -mfma \
    -o /tmp/rnanvil_v11_base_invde src/main.cpp -ldl -lpthread -lm -fopenmp
test "$(objdump -d /tmp/rnanvil_v11_base_invde | grep -c zmm || true)" -eq 0
g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj tests/bench_inv_de.cpp -ldl -o /tmp/bench_inv_de
em=/home/rhiju/src/eterna_hard_setup/rnanvil/work/emsdk/upstream/emscripten/em++
for v in V1 V2; do echo "$v"; echo '#include "solver_inv_de.hpp"' | "$em" -std=c++17 -Isrc -Isrc/efadj -DRNANVIL_WASM_$v -x c++ -fsyntax-only - || exit 1; done
```

The six-column TSV includes 29 nonempty sequences and 11 cold starts. The driver accepts it directly. Baseline `--init-tsv` reads columns one and two, so the baseline received a projection of the same ID and sequence fields. The supplied numeric distance field was unused. Each run used seed 17, a 15-second wall-clock budget per puzzle and a maximum of eight single-threaded workers. Deadlines are cooperative. Maximum observed elapsed times were 17.967 seconds for v1.1, 15.068 for D and 15.047 for E.

```bash
awk -F '\t' 'length($6)>0{print $1"\t"$6}' ${b}_seeds.tsv >/tmp/invde_init.tsv
/tmp/rnanvil_v11_base_invde --csv "$b.csv" --threads 1 --seconds 15 --jobs 8 \
    --seed 17 --init-tsv /tmp/invde_init.tsv --out /tmp/invde_base.jsonl
for mode in d e; do
    cut -f1 "${b}_seeds.tsv" | xargs -n1 -P8 sh -c \
        '/tmp/bench_inv_de "$0" "$1.csv" "${1}_seeds.tsv" "$2" 15 17' "$mode" "$b" \
        > "/tmp/invde_$mode.jsonl"
done
```

A separate v1.1 process checked each solve, including v1.1's own. The ID selects the matching CSV row. Wall-clock limits can change the number of folds across reruns.

```bash
python3 - <<'PY'
import json,csv,subprocess,collections
b='/tmp/v1_2_bench/hard_inv_de'
meta={r[0]:r[1:] for r in csv.reader(open(b+'_seeds.tsv'),delimiter='\t')}
data={}
claims=collections.Counter()
for mode in ['base','d','e']:
 records=list(map(json.loads,open('/tmp/invde_'+mode+'.jsonl')))
 data[mode]={r['puzzle_id']:r for r in records}
 assert len(records)==40 and set(data[mode])==set(meta)
 for row in records:
  pid=row['puzzle_id']
  if mode!='base':
   assert bool(row['warm'])==bool(meta[pid][-1])
   assert row['evals']>0 and row['bp']>=0
  if not row['solved']:continue
  v=json.loads(subprocess.check_output(['/tmp/rnanvil_v11_base_invde','--csv',b+'.csv','--threads','1','--ids',pid,'--eval-only','--seq',row['sequence']]))
  assert v['puzzle_id']==pid and v['solved'] and v['bp']==row['bp']==0 and not v['reasons'],v
  claims[mode]+=1
  print(mode,pid,row['stage'],row['elapsed_s'])
 print(mode,claims[mode],max(r['elapsed_s'] for r in records))
print('checked',sum(claims.values()),'distinct',len(set(pid for d in data.values() for pid,r in d.items() if r['solved'])))
PY
```
