# Solver C and ViennaRNA inverse folding

**Solver C solved 2/27 and v1.2 solved 4/27. FP = 0 across all six claims.** Both Solver C wins were warm EternaFold starts also solved by v1.2. Neither Vienna engine produced a Solver C win in this run, so the benchmark gives no evidence of a gain from the transplants at this budget.

## API and engine isolation

Both engines expose `has_inverse()` and `inverse_fold(start, target, out, distance, max_tries = 1)`. A true return means the library produced a finite proposal with all locks intact. With early exit, the distance can refer to an intermediate substructure. Always judge the complete strand.

- RNAnvil accepts uppercase ACGU locks and lowercase acgu mutable bases. Both local C implementations use `isupper` to select **mutable** bases. The wrapper inverts case for the C call. Their paired move checks only one endpoint and can write both. For a half-lock the wrapper retains a compatible mate or chooses the Watson–Crick complement, then freezes both ends during the walk. This limits the walk's choices for half-locks. The population search can still change the unlocked mate. The wrapper verifies every lock and returns uppercase RNA.
- Reject malformed targets before invoking the C error handlers. Inputs must be nonempty, equal length, at most 120 bases, nested dot-bracket with at least three bases inside each pair, and free of incompatible fully locked pairs. The solver limits reduced strands to 65 bases. Each attempt starts from a fresh writable copy of both arguments. The public headers declare a const target, while both C definitions use a writable pointer.
- Calls hold the engine mutex. Scoped guards set 37 °C, V1/V2 dangles 1/2, `give_up=1`, `final_cost=0`, `inv_verbose=0`, and the AUGC alphabet. They preserve the alphabet pointer, inverse options, backtracking mode and flag, constraint flag, GU and lonely-pair flags, energy set, strand cut, nonstandard pairs, energy debug setting and `xsubi` RNG state. After restoration, `reset_globals()` reinstates normal engine defaults. Scratch arrays remain library-owned. As elsewhere in RNAnvil, use one Vienna thread per process. The API permits up to eight attempts, with early exit on zero. A synchronous C walk cannot be interrupted by the solver deadline.
- Native V1 resolves the function and globals together from the patched 1.8.5 library. Native V2 prefers the 2.4.9 PF handle and falls back to its 2.1.9 handle if the optional binding is unavailable. The MFE verdict stays on 2.1.9. The installer checks both exported functions before skipping a build. V1 adds `lib/inverse.c` and uses `bp_distance` from the existing utilities. Tree distance is disabled. V2 forces both symbols from the PIC archive.
- WASM keeps the versions separate. V1 adds `v1_inverse.o` and V2 pulls the existing object from `libRNA.a`. No new JS export or solver registration is required for C++ callers. The deployed modules, standalone page and main solver schedule were left unchanged.

## Search

`src/solver_inv_c.hpp` is a derivative of Autokit `inv_rna` solver_c, MIT © 2026 Amit Kohli, based on `omni_plugins/solver_c_warm.py`. Call `rnanvil::inv_c::solve_solver_c_full` with an absolute `now_sec()` deadline. It shares the single-state nested-target guard, lock-filtered units, energy workspace, rival bank and judge in `solver_inv_de.hpp`. The supported folders are Vienna, Vienna2, EternaFold and LinearFoldE. With `polish_only`, supplied starts seed the search and fresh openings are suppressed.

1. **`invc_pop`** builds 12, 18 or 30 walkers from warm starts, stem orientations, tetraloops and energy-optimized starts. Pair quotas use the GC ceiling and AU/GU floors. A run at its forbidden length already fails. The archive retains elites under six weights on base-pair distance plus energy gap, distinct predicted structures and random survivors.
2. **`invc_xover`** mixes loop, stem, subtree and adjacent units. It periodically clusters alleles by normalized mutual information with a structural prior. Donor selection favors fewer local errors, with random exploration. Neutral ties favor rare alleles. Stale walkers restart from mixed elites or new seeds.
3. **`invc_rinv`** ascends from a missing pair and keeps its local pair tree, including defective branches. A distant correctly folded child keeps its real boundary pair around a locked `GUCGAAAGAC` / `(((....)))` cap. The mapping marks artificial positions with −1. Overlapping aptamer sites are skipped. Some attempts restart or reverse the local motif. Only real positions are copied back. Both quota and consecutive-run repair exclude the entire transplant and site units. Infeasible repairs are discarded. Candidates are ranked against projected rival folds and judged on the complete strand. A population insertion saves both the block and its donor for subsequent recombination.
4. **`invc_repair`** uses six confined walks with temperatures 0 through 1.15 and radii 1 through 6. They try prioritized singles, pair-type exchanges, reversals and connected edits. EternaFold, LinearFoldE and older installations without inverse support also use these walks before reaching the usual close-candidate threshold.

The port uses RNAnvil target-energy coordinate sweeps for the three optimized starts, serial rival-ranked batches, and the engine-specific inverse library. The Python source uses an Autokit minimum-energy routine, batched workers, a different cap and larger, subprocess-timed 1.8.5 walks. These differences and the tighter outside-only repair rule change search trajectories. The shared judge calls `hub.evaluate(p, s, true)` on prospective hits and requires both `ev.solved` and `ev.bp == 0` before signaling success.

## Verification

Rebuilt the isolated V1 shared library from the patched local sources and linked V2 from the native 2.4.9 PIC archive. Both linked with `--no-undefined`. `nm -g` showed defined text symbols for `inverse_fold` and `pf_fold` in each. The native inverse test also passed with the 2.1.9 fallback alone.

| Check | Native | Node V1 | Node V2 |
|---|---|---|---|
| `tests/test_inverse.cpp` | Pass, both engines | Pass | Pass |
| `tests/test_ensemble.cpp` | Pass, both engines | Pass | Pass |
| Solver header | Built benchmark | Syntax pass with LFE | Syntax pass |

The inverse test alternates lengths 12, 20, 30 and 12. It checks left and right locks, actual mutations, a fully locked cap, invalid inputs, nondefault global settings and byte-for-byte equality of MFE structure, MFE energy, ensemble energy, every pair probability and every unpaired probability before and after inverse calls. A separate native 84-base synthetic check on each engine verified cap mapping, exclusion of an overlapping site, exterior-only quota and run repair and rejection with no available exterior.

A separate Node run of the C++ search reached the transplant and population insertion paths in both modules. A native LinearFoldE check on 14254559 passed independent v1.2 evaluation. The rebuilt portable CLI passed `tests/test_smoke.py` on all 13 sample puzzles and five aptamer regression guards. This CLI smoke test covers the existing schedule. Solver C runs separately in the benchmark.

### WASM size

Emscripten 7.0.5 and Node 24.19.0 were used. Both full `wasm_api.cpp` modules were rebuilt under `/tmp` at `-O3`, once from the archived e164ba9 sources and once with the bindings, using the same core objects and production link settings. The deltas measure the uncompressed linked cost of enabling inverse folding, including binding initialization. Solver C is outside the production call graph.

| Module | Before, bytes | After, bytes | Delta, bytes |
|---|---:|---:|---:|
| V1 with LFE | 3,131,948 | 3,141,178 | +9,230 |
| V2 | 2,765,460 | 2,774,911 | +9,451 |

## Pass 3/4 hard survivors

One run per solver per puzzle, 15 seconds, seed 17, up to eight one-thread puzzle processes. Both received the same 19 nonempty starts from field six of `hard_inv_c_seeds.tsv`. The other eight ran cold. Three starts exceeded their GC ceilings, including 11018581 with zero structural distance. A zero in the table denotes an independently certified solve. Positive numbers are the best reported base-pair distances at timeout. Wall time includes any final synchronous evaluation.

| Puzzle | Engine | Bases | Start | v1.2 bp | C bp | C seconds | C evaluations |
|---|---|---:|---|---:|---:|---:|---:|
| 951321 | Vienna | 71 | warm | 1 | 1 | 15.002 | 13,724 |
| 5477763 | Vienna | 91 | warm | 1 | 1 | 15.001 | 6,822 |
| 5367414 | Vienna | 92 | warm | 1 | 1 | 15.001 | 5,502 |
| 3029801 | Vienna | 128 | warm | 2 | 2 | 15.001 | 2,721 |
| 3497832 | Vienna | 152 | warm | 3 | 3 | 15.006 | 1,966 |
| 3670095 | Vienna | 182 | warm | 1 | 1 | 15.004 | 1,544 |
| 2810668 | Vienna | 328 | warm | 2 | 2 | 15.021 | 281 |
| 11488688 | Vienna | 164 | warm | 1 | 2 | 15.005 | 2,463 |
| 5465298 | Vienna | 194 | warm | 2 | 2 | 15.002 | 1,443 |
| 1913430 | Vienna | 205 | warm | 2 | 2 | 15.006 | 1,855 |
| 9692270 | Vienna | 318 | warm | 3 | 3 | 15.040 | 314 |
| 3157959 | Vienna | 44 | cold | 1 | 3 | 15.009 | 85,015 |
| 5237037 | Vienna | 53 | cold | 0 | 2 | 15.004 | 36,235 |
| 2588006 | Vienna | 59 | cold | 2 | 4 | 15.004 | 29,284 |
| 5267512 | Vienna | 69 | cold | 2 | 2 | 15.003 | 18,505 |
| 4900290 | Vienna | 73 | cold | 1 | 1 | 15.003 | 20,413 |
| 11018581 | Vienna2 | 108 | warm | 14 | 10 | 15.002 | 4,313 |
| 7909765 | Vienna2 | 75 | warm | 1 | 1 | 15.003 | 18,322 |
| 6391247 | Vienna2 | 44 | cold | 1 | 1 | 15.014 | 31,899 |
| 13494744 | Vienna2 | 154 | cold | 19 | 20 | 15.006 | 2,296 |
| 9477929 | Vienna2 | 286 | cold | 34 | 48 | 15.008 | 840 |
| 14290155 | EternaFold | 69 | warm | 1 | 1 | 15.007 | 62,481 |
| 10130576 | EternaFold | 90 | warm | 0 | 0 | 0.267 | 1,015 |
| 11320668 | EternaFold | 103 | warm | 0 | 0 | 7.101 | 18,277 |
| 14185402 | EternaFold | 231 | warm | 1 | 1 | 15.003 | 4,352 |
| 14327066 | EternaFold | 247 | warm | 1 | 1 | 15.002 | 3,830 |
| 14278044 | EternaFold | 300 | warm | 0 | 1 | 15.003 | 2,558 |

### Independent audit

The portable e164ba9 binary at `/tmp/rnanvil_v12_base_invc` was built before the edits with GCC 13.3, AVX2 and FMA. Disassembly contained zero ZMM references. A fresh process of this binary re-evaluated each claimed sequence against its own puzzle ID with `--threads 1 --eval-only --seq`. All six returned success, `solved=true`, `bp=0` and no failure reasons.

| Run | Confirmed IDs | FP |
|---|---|---:|
| v1.2 | 5237037, 10130576, 11320668, 14278044 | 0 |
| Solver C | 10130576 (`invc_repair`), 11320668 (`invc_xover`) | 0 |

### Reproduction

Run from the repository root with the native engines installed and the Emscripten SDK active. The commands assume the prebuilt portable baseline and the local WASM core objects. The original TSV needs projection for v1.2 because its reader expects a sequence in column two.

```bash
export RNANVIL_ENGINES_DIR="$PWD/engines" OMP_NUM_THREADS=1
export RNANVIL_EFPARAMS="$PWD/engine_src/EternaFoldParams.v1"
export RNANVIL_LIBV2="$HOME/src/eterna_engines/libRNA_v2_eterna.so"
export B=/tmp/v1_3_bench D=/tmp/invc_run
mkdir -p "$D"
V=web/build_tmp
S="$V/ViennaRNA-1.8.5"
emcc -O3 -w -fcommon -fgnu89-inline -std=gnu89 -DHAVE_CONFIG_H \
  -I"$S" -I"$S/H" -I"$S/lib" -c "$S/lib/inverse.c" -o "$V/v1_inverse.o"
for t in inverse ensemble; do
  g++ -O2 -std=c++17 -Isrc tests/test_$t.cpp -ldl -o "$D/$t"
  "$D/$t" engines/libRNA_eterna.so "$RNANVIL_LIBV2" engines/libRNA_pf249.so
  for k in 1 2; do
    objects=("$V"/v1_*.o)
    if [ "$k" = 2 ]; then
      objects=("$V/v2_site_sc.o" "$V/ViennaRNA-2.4.9/src/ViennaRNA/libRNA.a")
    fi
    em++ -O2 -std=c++17 -UNDEBUG -DRNANVIL_WASM_V$k -Isrc tests/test_$t.cpp \
      "${objects[@]}" -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=4194304 \
      -sERROR_ON_UNDEFINED_SYMBOLS=1 -o "$D/$t$k.js"
    node "$D/$t$k.js"
  done
done
for flags in "-DRNANVIL_WASM_V1 -DRNANVIL_WASM_LFE" "-DRNANVIL_WASM_V2"; do
  echo '#include "solver_inv_c.hpp"' | em++ -x c++ -std=c++17 $flags -Isrc -Isrc/efadj -fsyntax-only -
done

g++ -O3 -std=c++17 -mavx2 -mfma -fopenmp -Isrc -Isrc/efadj \
  tests/bench_inv_c.cpp -ldl -o "$D/bench"
awk -F'\t' 'length($6){print $1"\t"$6}' "$B/hard_inv_c_seeds.tsv" > "$D/start.tsv"
/tmp/rnanvil_v12_base_invc --csv "$B/hard_inv_c.csv" --threads 1 --jobs 8 \
  --seconds 15 --seed 17 --init-tsv "$D/start.tsv" --out "$D/base.jsonl"
cut -f1 "$B/hard_inv_c_seeds.tsv" | xargs -P8 -n1 bash -c \
  '"$D/bench" "$B/hard_inv_c.csv" "$B/hard_inv_c_seeds.tsv" "$1" 15 17' _ > "$D/port.jsonl"

python3 - <<'PY'
import json, os, pathlib, subprocess
for run in ("base", "port"):
    with (pathlib.Path(os.environ["D"]) / (run + ".jsonl")).open() as f:
        rows = list(map(json.loads, f))
    assert len(rows) == len({r["puzzle_id"] for r in rows}) == 27
    for r in rows:
        if r["solved"]:
            command = ["/tmp/rnanvil_v12_base_invc", "--threads", "1", "--eval-only",
                       "--csv", os.environ["B"] + "/hard_inv_c.csv",
                       "--ids", r["puzzle_id"], "--seq", r["sequence"]]
            ev = json.loads(subprocess.check_output(command))
            assert ev["solved"] and ev["bp"] == r["bp"] == 0 and not ev["reasons"]
            print(run, r["puzzle_id"], "confirmed")
PY
```
