# RNAnvil v1.4 specialist parity

These are direct C++17 specialist calls. The dispatcher and browser API are unchanged. In particular, the v1.3 dispatcher still applies its length and GC gates. Callers must opt into the broader specialists and the donor relay.

## Behavior

* `p94_100a::lowgc_eligible` tests the inclusive 0–40 cap and the strict integer length cutoff. The 2–40 opening schedule prioritizes short stems, triloops and multiloop boundaries, varies the GC allocation, and retains an AU start. Repair can change pair class or transfer an existing clamp. Caps 0 and 1 retain the earlier opening schedule and moves.
* `motif_clamp::solve_motif_clamp` accepts up to 400 bases. Above 120 it skips the exhaustive initial pass. Each defect defines a window on both arms, competing partners and adjacent junctions. A copied puzzle keeps original locks, freezes intact helices and restricts CEGAR to the window. A full-length evaluation against the original puzzle feeds the result back into the rival bank and elite pool. Short puzzles also get periodic locked repairs.
* `boltz_v2::solve_boltz_v2` uses MFE prediction errors when PF is missing, fails, exceeds the Python size cutoff of 420, or the state has a binding site. The walk uses 1.5 times the BP change plus the gap change, with an initial temperature of 0.9. Downgrade and proposal scores use state-aware energies. Only EngineHub can certify a candidate. A missing required Vienna2 site engine remains unsupported.
* `sw_polish::solve_switch_polish` and its P4 wrapper use the existing dynamic rival banks and EvalResult vectors for target energies, predicted energies, distances and gaps. There is no four-state cutoff.
* `donor_relay::solve_donor_relay` operates on single-state Vienna and Vienna2 inputs. A wave tries direct substitutions, both orientations of donor exchanges, and neighboring edits. The top 12 are ordered by BP, gap, quota penalty and sequence. Relaxed probes stay private. Up to two U1 rounds run per near-miss wave, followed by rotating warm D, C, P97 and P100b calls. The relay checks warm hits against the original puzzle.

## Comparison method

The benchmark uses seed 17 and a 0.30 s wall budget per call. A fixed seed controls the proposal stream. Cutoffs, completed folds and outcomes vary with CPU load, especially for the 16-state switch. This small coverage test does not establish a population solve rate.

The v1.3 comparison uses headers from 720df77. The GC and motif specialists were already callable directly outside the dispatch thresholds. The switch and aptamer entries returned early. The native Vienna2 engine exposes PF, so the harness explicitly turns PF off in the new search and counts the old mandatory-PF guard as a skip. The relay comparison uses warm P97 on identical seeds because v1.3 had no relay.

Inputs come from all_tried_puzzles.csv and examples/sample_puzzles.csv. The cap-40 row changes the cap of 8601956 from 39. Aptamer rows isolate the first binding state of each switch, with an additional cap-2 downgrade from a GC-rich seed. The 17-state control duplicates a hairpin. Two relay controls start with AU stems, and 7558174 starts with a seeded quota opening. The separate locked-window assertion checks a 122-base two-stem example with one original loop lock.

## Reproduction

Run from the project directory with the native Vienna engines available. Pass a path to all_tried_puzzles.csv as the first argument to override the default. Use `small` to omit that dataset.

```bash
g++ -std=c++17 -O1 -Isrc tests/bench_specialists_v14.cpp -ldl -o bench14
./bench14
(
  for h in p94_p100a motif_clamp boltz_v2 switch_polish; do
    git show 720df77:./src/solver_$h.hpp | sed '/^#pragma once/d'
  done
  cat tests/bench_specialists_v14.cpp
) | g++ -std=c++17 -O1 -Isrc -DBASELINE_V13 -x c++ - -ldl -o bench13
./bench13

g++ -std=c++17 -O0 -Isrc -fsanitize=address,undefined -fno-sanitize-recover=all \
  tests/bench_specialists_v14.cpp -ldl -o benchsan
ASAN_OPTIONS=detect_leaks=0 ./benchsan small

source $HOME/src/eterna_hard_setup/rnanvil/work/emsdk/emsdk_env.sh
em++ -std=c++17 -Isrc -DRNANVIL_WASM -fsyntax-only tests/bench_specialists_v14.cpp
em++ -std=c++17 -Isrc -DRNANVIL_WASM -DRNANVIL_WASM_V2 -fsyntax-only tests/bench_specialists_v14.cpp
```

## Recorded run

The baseline solved 5/22 with 11 skips. The new specialists produced candidates on 22/22 and solved 9/22. Both had zero false positives. Each entry below is the final BP distance in input order. A dash means no candidate. All zeroes passed EngineHub validation.

| Cases | v1.3 BP | v1.4 BP | v1.4 evaluations |
|---|---|---|---|
| GC fixture, 6166391, 2447780, 2608171, 8601956 caps 39 and 40 | 0, 5, 33, 88, –, – | 0, 5, 11, 99, 174, 174 | 2, 184, 108, 12, 4, 4 |
| Clamp fixture, 5031820, 3029524, 3154838 | 0, 16, 33, 113 | 0, 13, 11, 111 | 1, 102, 64, 13 |
| Aptamer 16663785, cap-2 variant, 9679831 | –, –, – | 0, 0, 0 | 1, 19, 1 |
| PF off 7558174, 8970444 | –, – | 1, 11 | 415, 255 |
| Switch 17-state fixture, 4364115, 4390454, 11326443 | –, –, –, – | 0, 178, 382, 2014 | 1, 18, 9, 1 |
| Relay from BP 4, 3, 5 (last is 7558174) | 0, 0, 0 | 0, 0, 0 | 3, 44, 190 |

The four additional solves were the isolated aptamers and the repeated-state control. The three real multi-state switches remained unsolved. The 16-state input allowed just one evaluation. Low-GC performance was mixed, including a regression on 2608171. A repeat under load also left baseline P97 at BP 2 on 7558174. Two final native relay runs returned identical sequences.

All nine v1.4 hits passed an independent CLI invocation with the corresponding single-row CSV, `--eval-only --threads 1 --seq` and the sequence from `SHOW_SOLVED=1`. The CLI was built from unchanged main.cpp with GCC's `-D_OMP_H` to avoid conflicting OpenMP declarations in a serial build. The native hub used the supplied V1 symlink and default V2 and site engine paths. The existing native hub manages the Vienna2 site worker.

ASan and UBSan completed the ten small cases plus the locked-window assertion without diagnostics, with leak checking disabled. Eight cases solved and none were false positives. Both Emscripten syntax checks passed. Browser runtime and dispatcher integration were outside this change.
