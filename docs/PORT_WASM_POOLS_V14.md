# v1.4 browser relay and seed pools

The two WASM modules export `rnanvil_solve_v2_json(puzzle_json, opts_json)`.
Both arguments and the return value are UTF-8 JSON strings. Copy the result
before another bridge call. The original info, evaluate and four-argument
solve functions keep their signatures.

```js
const result = JSON.parse(module.ccall("rnanvil_solve_v2_json", "string",
  ["string", "string"], [JSON.stringify(puzzle), JSON.stringify({
    seconds: 30, seed: 17, worker_id: 0, init_seqs: ["GGGAAACCC"],
    polish_only: false, run_finishers: true, relay_waves: 2
  })]));
```

Supply well-formed JSON. Defaults are 15 seconds, seed and worker zero, no
starting sequences, full search, finishers enabled and one wave. The bridge
clamps seconds to 0.5–600, worker IDs to 0–15 and waves to 1–4. It accepts
up to 12 unique full-length sequences, normalizes case and T to U, and
ignores malformed seeds. With polish only, at least one valid seed is required.
ThreshKnot has no dedicated polish entry point here. In that mode the
bridge evaluates its seeds and reports `polish_only_unsupported` on a miss.

## Classification and certification

Each pool array holds up to eight unique rows. Each row contains
`sequence`, `bp`, `gap`, `n_reasons` and `worst_state_gap`. Sequence order
breaks ties. The optional input `pool` accepts a previous output pool.
Only its sequences are imported. The target engine evaluates every candidate
considered for the result, and the winning evaluation supplies all verdict
fields. No surrogate score can certify a solution.

| JSON key | Admission | Increasing sort keys |
| --- | --- | --- |
| feasible | No evaluation reasons | bp, gap |
| infeasible | Any failure, including SHAPE or quotas | bp, n_reasons, gap |
| surrogate | EternaFold evaluation of a LinearFoldE candidate | bp, gap |
| switch | Multi-state evaluation | bp, gap, worst_state_gap |

The bridge samples up to 12 distinct recent progress sequences between
searches. It also evaluates initial seeds and stage results. The browser
merges worker pools, keeps the best overall sequence and rotates the
remaining candidates across workers. Auto selects one wave below 16 seconds,
two through 60, three through 180 and four above 180. Manual waves are
limited by the half-second minimum. The browser schedules waves itself and
leaves internal relay at one. Both schedulers enable the ordered chain only
in the final wave. A verified success ends the run early.

## Finisher dispatch

The final wave allocates 65% of remaining time to search and up to another
7% to sample evaluation. Unused time carries forward. Each finisher receives
a share of the remaining time under the absolute deadline, reserving 5% of
its share for evaluation. Stop checks occur between stages. The deadline
is cooperative. Individual synchronous folds, solver calls and final
certification can finish after it. A seed fixes the random streams, while
wall-clock cutoffs and parallel completion order can affect results.

| Puzzle | Ordered stages |
| --- | --- |
| Vienna or Vienna2 single | u1, P99 CEGAR, P100b, Solver F |
| EternaFold single | u1, P99 CEGAR, EF CEGAR SAT slot |
| LinearFoldE | LFE polish, EF CEGAR SAT slot |
| Switch | Switch polish on ranked switch seeds |

The result's `finishers` lists attempted slots. This branch lacks dedicated
EF SAT and switch P4 implementations. The fallback overloads in
`seed_pool.hpp` call motif CEGAR and the existing two-to-four-state Vienna
switch polisher. Matching non-template overloads in the indicated namespaces
take precedence once included. Verify those signatures when merging.

## Build and verification

The Makefile probes the compiler and OpenMP runtime together. Use
`OPENMP=0` for serial builds or `OPENMP=1` to require compiler OpenMP support.
Serial builds filter the unconditional omp.h include from main.cpp in memory.
Portable AVX2 and FMA flags apply only to x86-64 compiler targets.

After rebuilding both modules, run `node tests/test_wasm_v14.mjs`.
Set `RNANVIL_WASM_DIR` to test staged modules. The test requires the new
ABI and checks Vienna and LinearFoldE when available. The hosted worker
falls back to the seeded or original solve export on old glue. The standalone
bundler has its own legacy worker and forwards only the first seed. Rebuilding
the standalone HTML alone does not upgrade that worker to the new ABI.
