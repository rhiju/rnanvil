# RNAnvil solvers: what each one does

RNAnvil is not a single search. It is a set of specialised solvers, each written for one
folding engine and one puzzle shape, plus a dispatcher that picks between them and a shared
repair layer that every one of them calls. This document says what each piece does, when it
runs, and how to recognise it in the live `Stage` readout.

**Provenance.** RNAnvil owes **[Autokit](https://github.com/apsk14/autokit)** (MIT, © 2026 Amit Kohli; Kohli, Dave, Sodhi, Agrawal, Sankhe, Elmaaroufi, Fu & Zaharia, *Auto-evolved Kits for Nucleic Acid Design*, [arXiv:2612.13014](https://arxiv.org/abs/2612.13014)) two separate debts, and they are not the same kind:

- **Code.** The `solver_c` and `solver_d` escalations in `solver_single_omni.hpp` are ports of Autokit's `inv_rna` solvers, and the `run_inv_*.py` drivers execute an installed Autokit checkout unmodified. This is a derivative work under Autokit's MIT licence — see [`../THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) § 5.
- **Method.** `solver_switch_omni.hpp` and `solver_mfe.hpp` are ports of solvers from the companion kit `autokit_switch`, which is our own code but was evolved by a driver that *follows the Autokit recipe* (Kohli et al. § 3.1: one specialist per training puzzle, `design(puzzle, model, run, rng)`, solve + speed bonus else closeness, visible and held-out seeds).

Each section below says which case applies.

There are two layers:

| Layer | Where it runs | What it is |
|---|---|---|
| **C++17 core** (`src/solver_*.hpp`) | the `rnanvil` CLI **and** the browser (WebAssembly) | the solvers that actually search sequence space |
| **`rnanvil-omni` portfolio** (`omni_plugins/*.py`) | Sherlock CPU arrays, native only | engine backends, CP-SAT/CEGAR polishers, and batch drivers used for the 28k archive sweep |

Everything in the browser app is the C++17 core. The Python portfolio is for large offline runs.

---

## 0. Vocabulary

These terms recur in every section below, and in the live readout.

| Term | What it means |
|---|---|
| **`bp`** | Base-pair distance from the predicted fold to the target: how many positions are paired wrongly. `bp = 0` means solved. This is the number the solvers minimise. |
| **`gap`** | Energy margin, in kcal/mol, between the target structure and the best *competing* structure. A design can have `bp = 0` and still be fragile if the gap is small. |
| **rival** / **decoy** | A structure the engine likes *better than*, or nearly as much as, the target — the thing you are designing against. Solvers cache the rivals they meet and reuse them, because the same handful usually keeps winning. |
| **quota** | The puzzle's GC / AU / GU pair budgets (`max_gc`, `min_au`, `min_gu`). Most Eterna Hard puzzles are quota-constrained, which is what makes them hard: you cannot simply pour in GC pairs to stabilise a helix. A **quota-preserving swap** fixes one pair by trading its kind with a distant healthy pair, so the totals never move. |
| **opening** | The starting sequence, constructed rather than random. See `solver_openings.hpp`. |
| **polish** | Small, legality-preserving edits to an almost-correct sequence. See `polisher_u1.hpp`. |
| **near-miss** | A design at `bp` of 1 to about 8 — close enough that targeted repair beats restarting. Several solvers switch strategy at this point. |
| **LNS** | Large Neighbourhood Search: tear out a region of the design and rebuild it optimally, rather than editing one base at a time. |
| **ILS** | Iterated Local Search: run local search to a plateau, kick the solution, run again, keep a diverse set of elites. |
| **CEGAR** | Counterexample-Guided Abstraction Refinement: solve a cheap approximate model, check the answer against the real folding engine, and when the engine produces a counterexample (a rival that beats the target) add it as a constraint and re-solve. Repeat until the exact engine agrees. |

---

## 1. How a puzzle is routed

`src/solver_omni.hpp` is the dispatcher — the same code path for the native CLI and for WASM.
Short runs (`< 4 s`), pseudoknot runs, and NuPACK runs spend 100% of their budget in the primary
pipeline. On longer eligible runs, the final 15%–25% is reserved for **worker-strided v1.1
endgame specialists** (selected by `seed + worker_id`, inheriting Phase 1/2's incumbent so every
worker gives real budget to distinct heavy-hitters instead of tiny equal slices). An exact solve
stops all lanes immediately.

| Puzzle | Primary Lanes (`seed + worker_id`) | v1.4 Endgame Lanes (final 15%–25% when budget ≥ 4 s) |
|---|---|---|
| `NuPACK`, any shape | `solve_nupack` (whole budget) *(native only; WASM reports `unsupported_engine`)* | — |
| `EternaFoldThreshknot` **with a pseudoknot** | Worker 0: `solve_tk` (10%, 0.8 s) → `ef_adjoint`; Lanes 1–2: `ef_adjoint`; Lane 3 & above WASM adjoint memory cap (`L ≳ 1,070`): `pk_orient` → `solve_tk` | — |
| `LinearFoldE` | 4 lanes: `solve_lfe_omni` (`ef_surr` + `lfe_polish`), `solve_ef_construct`, `lfe_repair_beam` (bulge-layout stack DP + subdomain prepolish + repair beam), `lfe_surr_off` | 8 lanes covering `ef_construct`, `ef_fast_polish`, `motif_cegar`, `solver_a/c/d`, `p100b`, `lfe_repair_beam`, `lfe_surr_off`, `ef_cegar_sat`, and `lns_rival_cuts` |
| `Vienna` / `Vienna2` **switch** (≥ 2 states) | Phase 1 `solve_mfe_worker` → Phase 2 alternates `sw_omni` (lanes 0/1/3), `sw_r6` (lane 2), and `fragment_switch` (`r2_lowlyworm` on non-zero lane 0 / Wave 2) | `switch_polish_p4` (arbitrary `≥ 2` states, final 15% when budget ≥ 6 s) |
| `EternaFold` single-state | 4 lanes: `MFE→single_omni` (lane 0), `ef_construct` (lane 1 & above adjoint cap), `ef_adjoint` (lane 2, within 240 MiB WASM cap), `MFE→solver_e_linkage` (lane 3) | 8 lanes covering `ef_fast`, `ef_construct`, `motif_cegar`, `ef_sa`, `au_lowgc` (`max_gc ≤ 40`), `solver_a/c/d/e`, `p99_cegar`, `p100b`, and `ef_cegar_sat` |
| `Vienna` single-state | `MFE→single_omni` (+ broader `au_lowgc` boost on `max_gc ≤ 40` lane 6), and cold/warm `hairpin_grow` (`L < 220`) / `cut_splice` (`L ≥ 220`) on lane 4 | 16 lanes across multi-wave relay covering `p100b`, `p99_cegar`, `lns_rival_cuts`, `donor_relay`, `hairpin_grow`, `cut_splice`, `p97`, `motif_clamp` (`L ≤ 400`), `p100a`, `p94`, `solver_f`, `solver_a`–`e` (incl. `RNAinverse`), `boltz_v1`, `au_lowgc`, `motif_cegar` |
| `Vienna2` single-state | `MFE→single_omni` (+ broader `au_lowgc` boost on `max_gc ≤ 40` lane 6), and cold/warm `hairpin_grow` (`L < 220`) / `cut_splice` (`L ≥ 220`) on lane 4 | 16 lanes covering `p100b`, `motif_cegar`, `lns_rival_cuts`, `donor_relay`, `hairpin_grow`, `cut_splice`, `boltz_v2` (incl. PF-off & aptamer-safe downgrade), `solver_a`–`e` (incl. Vienna 2.4.9 `RNAinverse`), `p97`, `p99_cegar`, `p100a`, `p94`, `motif_clamp` (`L ≤ 400`), `solver_f`, `au_lowgc` |
| non-PK `EternaFoldThreshknot` | `solve_mfe_worker` (40%, capped 12 s) → `single_omni::solve_single_omni` | — |

In multi-worker browser runs (`1–16` workers, budget up to `600 s`), `web/app.js` runs **multi-wave (`1–4` waves) classified seed-pool relay** (`seed_pool.hpp` + `rnanvil_solve_v2_json`) maintaining separate `feasible`, `infeasible`, `surrogate`, and `switch` pools across waves and finishing the final wave with an **ordered finisher chain** (`u1` → `lns_rival_cuts` → `p99_cegar` → `p100b`/`solver_f` on Vienna/Vienna2; `lfe_repair_beam` → `ef_cegar_sat` on LinearFoldE; `switch_polish_p4` on switches).

See the porting & benchmark reports:
[V1_4_SUMMARY.md](V1_4_SUMMARY.md), [PORT_LFE_REPAIR.md](PORT_LFE_REPAIR.md), [PORT_COUPLED_CP.md](PORT_COUPLED_CP.md), [PORT_SPECIALISTS_V14.md](PORT_SPECIALISTS_V14.md), [PORT_WASM_POOLS_V14.md](PORT_WASM_POOLS_V14.md),
[V1_3_SUMMARY.md](V1_3_SUMMARY.md), [V1_2_SUMMARY.md](V1_2_SUMMARY.md), [V1_1_SUMMARY.md](V1_1_SUMMARY.md),
[PORT_INV_AB.md](PORT_INV_AB.md), [PORT_INV_C.md](PORT_INV_C.md), [PORT_P94_100A_AU.md](PORT_P94_100A_AU.md), [PORT_LONG_PK.md](PORT_LONG_PK.md),
[PORT_HAIRPIN_GROW.md](PORT_HAIRPIN_GROW.md), [PORT_INV_DE.md](PORT_INV_DE.md), [PORT_EF_CONSTRUCT.md](PORT_EF_CONSTRUCT.md), [PORT_R6_CLAMP.md](PORT_R6_CLAMP.md),
[PORT_VQUOTA.md](PORT_VQUOTA.md), [PORT_BOLTZ.md](PORT_BOLTZ.md), [PORT_EFSW.md](PORT_EFSW.md), and [PORT_CEGAR.md](PORT_CEGAR.md).

Two details that matter in practice:

- **Workers are not clones.** The dispatcher branches on `seed` and `worker_id`, so a 4-worker
  run deliberately puts different workers on different solvers. That is why the four worker
  chips in the web app often show different stages.
- **Phase 1 never throws away its answer.** If it does not solve, its best sequence is passed
  into phase 2 as a warm start, and the better of the two (lower `bp`, then lower `gap`) is
  what gets reported.
- In the `RNANVIL_WASM_V2` build (the lazy-loaded Vienna2 module) the adjoint solver is
  compiled out, and in WASM generally the adjoint solver uses a dynamic 240 MiB per-worker
  memory gate (`L ≲ 1,070`, replacing the earlier hardcoded `L ≤ 800` cutoff).

---

## 2. The C++17 solvers

### `solver_mfe.hpp` — the general-purpose engine (`solve_mfe_worker`)
The one solver that handles every engine and both puzzle shapes: a unified exact
early-rejection Metropolis simulated annealer. It is a port of `microswitch20_scratch_g02.py`
from the `autokit_switch` kit (our own code, evolved by a driver following the Autokit recipe),
plus a loop-boost endgame and the u1 polisher.

Its distinguishing trick is that most candidates are rejected **without folding anything**.
This is the single biggest speed lever in the whole system: a fold costs milliseconds and a
rival-bank lookup costs microseconds, so rejecting 99% of proposals before folding buys about
two orders of magnitude more proposals per second.
It keeps an LRU bank of rival (non-target) folds seen so far — 16 for switches, 128 for
single-state — and scores a proposal by exact target-minus-rival energy against that bank
first; only the survivors are actually folded, and the fold is aborted state-by-state as soon
as a lower bound proves the candidate cannot win. It also carries an AC-3 union-graph
decomposition so that unlocked bases stay movable even inside components that contain locked
bases, a fading anti-G/U/C loop bias, a structured loop-boost / closing-pair / quota-swap
endgame once `bp ≤ 12`, and an exact local block enumeration around the defect once `bp ≤ 8`.

### `solver_switch_omni.hpp` — multi-state switches (`sw_omni::solve_switch_omni`)
The switch workhorse, a faithful C++17 port of `v2_8710065_agent_g01.py` from the
`autokit_switch` kit (our own code; the evolution driver follows the Autokit recipe). Phase 2 for
every Vienna / Vienna2 puzzle with more than one state.

It decomposes the union of all target states into bipartite components (with 1-hop lock
propagation), enumerates them exactly when there are ≤ 64 solutions and samples
polarity-preserving neighbours otherwise, and then runs a lazy branch-and-bound
priority-queue **helix search** guided by a move-to-front pool of up to 20 decoy structures —
the competitor folds that keep beating the target. Local competitors are generated on purpose
(maximal stack deletions, 1-nt-bulge helix extensions) rather than waited for — the structures
that beat a switch design are usually small perturbations of the target, so it is cheaper to
enumerate those perturbations up front than to discover them one fold at a time.

Why switches need their own solver: a single-state design has one structure to stabilise, but a
switch must make state A the winner under one condition *and* state B the winner under another,
from one sequence. The states compete for the same bases, so a move that fixes state A usually
breaks state B. The component decomposition exists to find the bases where that trade-off can be
made independently, and the cross-state lower bounds exist so a candidate that cannot possibly
satisfy all states is abandoned part-way through folding instead of after. Once the helix
search plateaus it switches to exact branch-and-bound coordinate descent, then
`misfold_pin_escape`, `pair_polish`, a 2-hop motif LNS escape, and a diverse-elite iterated
local search.

### `solver_single_omni.hpp` — single-state escalation (`single_omni::solve_single_omni`)
Phase 2 for ordinary single-state puzzles, after `solve_mfe_worker` has had its 40%. Three
ideas. **`solver_c` and `solver_d` are ports of Amit Kohli's Autokit `inv_rna` solvers**
(MIT, © 2026 Amit Kohli); the Python originals in this repo are `omni_plugins/solver_c_warm.py`
and `omni_plugins/solver_d_warm.py`:

- **`solver_c`** — a diverse elite population with phenotype-guided subtree crossover:
  transplant a low-defect subtree `A[i..j]` into `B` and repair the GC/AU/GU quota strictly
  *outside* `[i..j]`, so the transplanted region is not disturbed.
- **`solver_d`** — topology-first quota restitution. When stuck at a constrained near-miss
  (`bp = 1..8`), temporarily relax the pair quota by ±1–2 pairs to fix the defect motif, then
  run an exhaustive 1-step donor scan over all distant healthy target pairs to pay the quota
  back.
- **`p99`** — rival-cut bank screening before any full fold, finished with
  `u1::polish_near_miss_u1`.

### `solver_ef_adjoint.hpp` — EternaFold by differentiation (`ef_adjoint_omni::solve_ef_adjoint_worker`)

**What "adjoint" means here.** Every other solver in this document is a search: change a base,
refold, see whether `bp` went down. Folding is the expensive step, so the number of candidates
you can test is the budget. This solver avoids most of that by asking a different question —
not *"is this sequence better?"* but *"which direction is better?"* — and answering it with
calculus instead of trial and error.

It works because EternaFold is not a black box; it is an inside-outside dynamic program, and a
dynamic program is a differentiable function. The pieces:

1. **Make the sequence continuous.** Instead of a letter at each position, hold a 4-vector — a
   soft distribution over A/C/G/U (`efadj::Soft`, a `Row = array<double,4>` per base). A real
   sequence is the one-hot corner of that space; locked bases are pinned to their corner.
2. **Fold the soft sequence.** The partition function runs unchanged over those distributions,
   producing base-pair posterior probabilities — for each pair `(i, j)`, how much of the
   Boltzmann ensemble pairs them.
3. **Score it with a differentiable loss** (`efadj/design.hpp`): a smooth squared-positive-part
   penalty on each target pair's margin, a log term so that a target pair still exerts pull even
   when its probability is far below threshold (a hard threshold would give it zero gradient and
   the solver would never learn to form it), and a competition term in which an off-target pair
   is penalised for winning a mutual-best contest against the target.
4. **Differentiate exactly.** Reverse-mode (adjoint) accumulation, with Pearlmutter-style dual
   numbers, gives the derivative of that loss with respect to every position's nucleotide
   distribution — all of them, from one inside-outside pass. Not finite differences: no
   re-folding per probe, and no truncation error.
5. **Turn gradients into ranked moves** (`efadj/search.hpp`). A first-order Taylor expansion
   scores **all `3n` single-base substitutions and all `6P` pair substitutions at once**,
   including a correction term for the two endpoints of a pair moving together. Only the top of
   that ranked list is then actually folded and checked. The header is careful to call this an
   estimate in factor space, *not* a predicted fold — the exact engine still has the last word.
6. **Keep the answer legal.** Quota feasibility is restored by an augmenting-path repair across
   the three pair classes, so a gradient step that would overspend the GC budget gets corrected
   into a swap rather than rejected.

`efadj/repeats.hpp` adds an optional prior: many Eterna targets are built from a repeated motif,
so it looks for a tiling that compresses the target pair list, under the rule that a column of
the tiling should have a consistent partner, and biases those columns to agree. It reads only the
structure — explicitly not the puzzle's name, tier or provenance.

Everything is in-process, with no subprocesses and no filesystem access, so the same code runs
under native OpenMP and under Emscripten. It is the phase-2 solver for pseudoknotted
EternaFoldThreshknot puzzles and for most workers on single-state EternaFold.

### `solver_tk.hpp` — pseudoknots / crossing stems (`solve_tk_worker`)
For `EternaFoldThreshknot`, the engine that predicts **pseudoknots** — crossing stems, which a
nested dot-bracket dynamic program cannot represent at all. Threshknot does not return one MFE
structure; it thresholds the base-pair probability matrix and keeps every pair above θ. That
changes what "solve" means: you are not steering one fold, you are shaping a probability matrix
until the pairs above threshold are exactly the target's.

So this solver ascends the **posterior margin** directly: for each target pair, how far its
probability sits above θ (= 0.15 here), and for each off-target pair, how far it sits below.
Push the weakest target pairs up and the strongest intruders down. That ascent is followed by
quota-preserving swaps to pay for the changes, hard-constraint simulated annealing, and a local
mutation polish (`tk_polish_pair`, `tk_polish_swap`, `tk_polish_loop`, `tk_polish_2opt`).

It is the fast opener before the adjoint solver, and the sole solver when the adjoint solver is
unavailable (the V2 WASM build, or L > 800 in the browser).

### `solver_lfe.hpp` — LinearFoldE (`lfe_omni::solve_lfe_omni`)
Two stages, mirroring `rnanvil-omni`'s `ef_surr` + `lfe_polish`:

1. **`ef_surr`** (~35% of the budget) — solve against the *fast in-process EternaFold*
   surrogate with the u1 polisher, then certify the candidates on exact LinearFoldE.
2. **`lfe_polish`** (the rest) — beam-aware repair directly on LinearFoldE, with exact
   GC/GU/AU/lock/consecutive invariants: extra-pair smashing, missing-stem strengthening,
   quota-preserving paired donor swaps, flanking loop-mismatch tuning, and a multi-edit LNS
   escape.

Two things make LinearFoldE awkward. First, it is the slowest evaluation in the set, which is
why a cheap surrogate carries the early search. Second, it is a **beam** search: it keeps only
the best `b` states per position (here `b = 100`) rather than exploring all of them, so its
answer is not simply "the lowest-energy structure" — a helix can be missed because it fell out
of the beam, not because it was unfavourable. A repair that assumes exact MFE semantics will
chase the wrong defect, so stage 2 is written against what the beam actually keeps.

### `solver_p97.hpp` — tie-aware adversary search (`p97::solve_p97`)
Faithful port of `omni_plugins/p97_quota.py` for Vienna 1.8.5. Seeds its rival bank with
whole-stem deletions, terminal breaks, and internal 2-pair deletions, maintains a loop-scoped
unit sensitivity landscape with exact incremental margin keys, protects the defect neighborhood
during external quota projection, and switches to a tie-aware pressure finish (`bp ≤ 2` or
`gap ≤ 0.5`) keeping exact energy ties eligible for Vienna traceback (`p97_adv`, `p97_proj`, `p97_tie`).

### `solver_p100b.hpp` — coordinated helix & template search (`p100b::solve_p100b`)
Faithful port of `omni_plugins/p100b_quota.py` across Vienna, Vienna2, EternaFold, and
LinearFoldE. Builds a per-helix pattern library (2–6 bp GC/AU/GU blocks, tandem wobbles,
closing/loop mismatches), learns successful helix+flank templates across a 16-elite archive,
and screens against local arc-difference competitors with noisy shortlists (`p100b_helix`,
`p100b_tmpl`, `p100b_polish`).

### `solver_f.hpp` — capped-subtree redesign & tunnelling (`solver_f::solve_solver_f`)
Faithful port of `omni_plugins/solver_f_quota.py` for Vienna and Vienna2. Extracts closed
defect neighborhoods (`L_sub ≤ 65`) with correctly folded child subtrees replaced by locked
10-nt `GUCGAAAGAC` caps, runs nested fast local SA across directed GC/AU/GU pair transfers
paired with external donor swaps, pre-screens against a 96-entry rival bank, and combines a
6-member crossover population with ±1–2 pair slack-tunnelling and snapback (`sf_cap`, `sf_xover`,
`sf_tunnel`, `sf_sa`).

### `solver_cegar_lns.hpp` — dependency-free C++17 CEGAR / LNS / P99 (`cegar_lns::solve_motif_cegar`, `solve_p99_cegar`)
Pure-C++17, zero-dependency replacement for the OR-Tools CP-SAT family (`p99_quota.py`,
`motif_clamp_solver.py`, `lns_cpsat_polish.py`, `ef_cegar_sat.py`) running natively and in
WebAssembly across Vienna, Vienna2, EternaFold, and LinearFoldE. Uses branch-and-bound with
forward-checking over 9–15 unit local windows + external donor pairing, enforces exact locks,
quotas, `CONSECUTIVE_*`, and pairwise stack bounds, and iteratively adds counterexample MFE
folds and local splices as CEGAR rival cuts (`cegar_bnb`, `cegar_clamp`, `cegar_lns`,
`p99_cuts`, `p99_bnb`).

### `solver_boltz_v1.hpp` & `solver_boltz_v2.hpp` — Boltzmann BPP / NED polishers (`boltz_v1::solve_boltz_v1`, `boltz_v2::solve_boltz_v2`)
Faithful ports of `omni_plugins/boltz_bpp_polish.py` (Vienna 1.8.5) and
`omni_plugins/v2_boltz_repair.py` (Vienna 2.4.9 PF + 2.1.9/2.4.9 MFE), built on the shared
`Ensemble` partition-function facility (`src/ensemble.hpp`). Vienna 1 uses multi-factor
`pf_scale` retry (`1.07..1.40`), dangles=2 ensemble likelihood with dangles=1 MFE validation,
NED/LFD/NLL diagnostics, and alternating smooth-only vs mixed phases (`boltz_v1_smooth`,
`boltz_v1_mix`, `boltz_v1_esc`). Vienna 2 adds a dedicated width-6 BPP-guided quota-downgrade
beam (`boltz_v2_down`) for topology-perfect over-quota states alongside defect-weighted NED
repair (`boltz_v2_ned`, `boltz_v2_esc`).

### `solver_ef_polish.hpp` — EternaFold & LinearFoldE surgical polish and SA (`ef_polish::solve_ef_fast_polish`, `solve_ef_sa_bp1`)
Faithful ports of `omni_plugins/ef_fast_polish.py` (64-rival CEGAR surgical polisher with
exact LinearFoldE outer-CG/inner-UA stack correction, 5-sequence beam, and sideways search:
`ef_fast_cegar`, `ef_fast_2opt`) and `omni_plugins/ef_sa_bp1.py` (exhaustive 1-unit sweep +
defect-focused radius-2/3/5 SA with dual `by_bp`/`by_gap` restarts and exact contrafold
certification: `ef_sa_sweep`, `ef_sa_cool`).

### `solver_switch_polish.hpp` — exact-rival multi-state switch polisher (`sw_polish::solve_switch_polish`)
Faithful port of `omni_plugins/switch_polish.py` for 2–4 state Vienna and Vienna2 switches
(including legacy and `fold_version ≥ 2` aptamers). Enumerates up to 256 lock-compatible
assignments per union component (`≤ 24` nt, with bounded walks on larger components),
combines component + quota-donor swaps and pairwise component merges, and screens against
per-state 64-rival banks using exact `state_energy` with ligand bonuses (`sw_pol_comp`,
`sw_pol_pair`, `sw_pol_lns`).

### `solver_hairpin_grow.hpp` — bottom-up hairpin growth & quota reconciliation (`hairpin_grow::solve_hairpin_grow`)
Faithful port of `p1_16648752_agent_g02.py` from `autokit_switch` (the #1 Pass 4 rescue solver)
for Vienna and Vienna2 single-state puzzles. Parses the target into a rooted helix/loop tree,
allocates GC/GU/AU budgets bottom-up, grows self-folding leaf hairpins and junctions verified
by fast local Vienna folds, and reconciles full-strand defects via subtree regrowth + donor
relays (`hg_grow`, `hg_reconcile`, `hg_polish`).

### `solver_inv_de.hpp` — full Autokit `solver_d` & `solver_e` linkage-tree recombination (`inv_de::solve_solver_d_full`, `solve_solver_e_linkage`)
Faithful C++17 ports of Amit Kohli's MIT-licensed Autokit `inv_rna` solvers (`solver_d_warm.py`
and `solver_e.py`) across Vienna, Vienna2, EternaFold, and LinearFoldE:
- **`solve_solver_d_full`**: reversible exact stability domains, conditional missing-pair
  enumeration, bidirectional quota relaxation with boundary-locked local walks, and exhaustive
  external 1-step/beam quota restitution (`invd_evo`, `invd_walk`, `invd_restit`).
- **`solve_solver_e_linkage`**: hierarchical stem-module population paired with a Chow-Liu
  maximum-weight spanning-tree linkage model fit over elite stem words, sampling coherent
  whole-design recombinations and reconciling thermodynamic interfaces before folding
  (`inve_back`, `inve_tree`, `inve_reconcile`).

### `solver_ef_construct.hpp` — exact-parameter EternaFold/LinearFoldE constructive stem builder (`ef_construct::solve_ef_construct`)
Faithful port of `ef_long900_16664185_g01.py` / `ef_short_16649417_g01.py` / `ef_locked_16664488_g01.py`
from `autokit_switch`. Uses `O(L)` auxiliary memory (working cleanly through `L = 4,000`, closing
the `L > 800` WASM gap where `ef_adjoint` is disabled) to build stems by exact EternaFold v1
stack/closing/mismatch DP, jointly enumerate hairpin/bulge/internal loop bases, prevent 5-mer
repeat coalescence, and run rival-screened stem repair + optional EternaFold surrogate passes
for LinearFoldE (`efc_build`, `efc_repair`, `efc_surr`).

### `solver_motif_clamp.hpp` — self-folding negative-design motif clamping (`motif_clamp::solve_motif_clamp`)
Pure-C++17, zero-OR-Tools port of `omni_plugins/motif_clamp_solver.py` + `lns_clamp_redesign.py`
for Vienna and Vienna2. Wraps stubborn broken motifs in fixed GC clamps, runs B&B + local
Vienna folding + exact alternative-subfold separation to enforce a strong local energy gap
(≥ 0.5 kcal/mol), and pairs nonzero quota shifts with external donors (`mclamp_sub`,
`mclamp_cegar`, `mclamp_donor`).

### `solver_switch_r6.hpp` — conserved-stack, joint-loop & BFS switch solver (`sw_r6::solve_switch_r6`)
Faithful port of `r6_7285611_agent_g02.py` + `r6_7324092_agent_g03.py` from `autokit_switch`
for 2–4 state Vienna and Vienna2 switches. Adds conserved-stack initialization, joint
multi-state loop-energy annealing, best-first conflict repair with progressive single-state
fold filtering, and elite bipartite-component crossover (`sw_r6_init`, `sw_r6_loop`,
`sw_r6_bfs`, `sw_r6_xover`).

### `solver_inv_ab.hpp` & `solver_inv_c.hpp` — completing Autokit `inv_rna` (`solver_a`, `solver_b`, `solver_c` with `RNAinverse`)
Faithful pure-C++17 ports of the remaining three MIT-licensed Autokit `inv_rna` solvers:
- **`solve_solver_a_factors`**: annealed canonical search + exact inclusion-exclusion Vienna
  loop-factor decomposition + bounded B&B jointly choosing paired bases, loop bases, and
  quota donors against CEGAR rival cuts (`inva_sa`, `inva_factor`, `inva_cegar`).
- **`solve_solver_b_pyramid`**: 18-level donor pyramids + sparse-folding reduced-alphabet DP +
  deterministic double-mutant scanning + resumable best-first small-block redesign (`invb_pyr`,
  `invb_dbl`, `invb_bfs`).
- **`solve_solver_c_full`**: rule-balanced population + NMI-clustered crossover + **capped-subtree
  `RNAinverse` (`inverse_fold`) transplants** backed by compiled ViennaRNA 1.8.5 & 2.4.9
  `inverse.c` natively and in WASM, with exterior-only quota/run repair and inheritable
  transplant blocks (`invc_pop`, `invc_xover`, `invc_rinv`, `invc_repair`).

### `solver_p94_p100a.hpp` — `p94`, `p100a`, and `au_lowgc` (`p94_100a::solve_p94`, `solve_p100a`, `solve_au_lowgc`)
Completes all five `p94`/`p97`/`p99`/`p100a`/`p100b` Vienna quota solvers (using pure-C++17
bounded B&B in place of OR-Tools: `p94_*`, `p100a_*`) plus `au_lowgc_v12.py`'s omit-G / AU-only
opening and targeted repair for `GC=0` / ultra-low-GC Vienna, Vienna2, and EternaFold puzzles
(`aulow_open`, `aulow_repair`).

### `solver_long_splice.hpp` — long cut-and-splice, `FragmentDesigner`, and PK crossing-helix orientation (`long_splice::solve_cut_splice`, `solve_fragment_switch`, `solve_pk_orient`)
Ports the final three `autokit_switch` specialists:
- **`solve_cut_splice`**: `p1_16648752` LongGrowth cut-and-splice scheduler partitioning long
  Vienna/Vienna2 targets into `≤ 80`-nt GC-capped cuts and stitching via boundary stack DP
  (`cs_cut`, `cs_splice`, `cs_repair`).
- **`solve_fragment_switch`**: `r2_lowlyworm` `FragmentDesigner` folding short capped switch
  duplexes/junctions with incremental loop-energy stitching (`fsw_frag`, `fsw_stitch`, `fsw_repair`).
- **`solve_pk_orient`**: `pk_13191723` crossing-helix component orientation + double-precision
  posterior-margin ascent on `EternaFoldThreshknot` pseudoknots (`pko_orient`, `pko_bpp`, `pko_polish`).

### `solver_nupack.hpp` — NuPACK 3.0.6 (`solve_nupack`) — **native only**
Not available in the browser; the WASM build returns `unsupported_engine`. Two things make
NuPACK its own solver:

- **An energy rule nothing else has.** With `MATCH_PF` NuPACK charges +100,000 kcal/mol per
  exposed side to any GU/UG pair bordering an exterior loop or a multiloop (+200,000 for both,
  +400,000 for exterior *and* multiloop-closing). GU in hairpins, bulges, interior loops and
  stacks is free. The opening builder therefore places GU strictly on interior pairs.
- **A crash workaround.** NuPACK 3.0.6 at complexity 5 deterministically segfaults on the
  *second* `np_fold_pk` call in a process. The solver runs pseudoknot folds in a persistent,
  SIGSEGV-safe, timeout-safe, RSS-guarded forked child — one fresh child per call, about
  6.5 ms at L = 26, roughly 300× cheaper than crashing and dumping core.

---

## 3. Shared machinery every solver uses

| File | Role |
|---|---|
| `solver_openings.hpp` | Builds the **starting sequence**. Thermodynamic, quota-, lock- and `CONSECUTIVE_*`-aware: scarce GC goes on lone/short/triloop/hairpin/multiloop closing pairs, GU goes deep inside long interior stems away from hairpins, bulges and junctions, and an exact `stack_table` 1D DP orients each stem to avoid +1.00 UG/GU seams and over-long G runs. Also builds the `TargetGraph` (stems, depths, bipartite components) that the solvers navigate. |
| `polisher_u1.hpp` | The **repair layer** (2,743 lines, the largest single file). Takes any candidate — from `--init-seq`, from `inv_rna`, from another solver — and makes locks, canonical target pairs, GC/GU/AU budgets and `CONSECUTIVE_*` caps *strictly* satisfied while minimising the change in target energy and preserving the rival gap. It also owns the near-miss ladder you see as `u1_p1_1pos` → `u1_p2_donor` → `u1_p3_motif` → `u1_p4_2pos` → `u1_p6_beam`. |
| `solver_single_v2.hpp` | Exact **quota arithmetic** (`QuotaBounds`: effective `[lo, hi]` per pair kind, propagating complementary bounds and locked pairs), per-pair structural leverage for biasing swaps, and the motif descriptors (hairpin 3/4/5+, 1×1, 1×2, 2×2, bulge, multiloop) that the loop-boost moves key off. |
| `ensemble.hpp` | Owned zero-based pair and unpaired probabilities plus ensemble free energy from either Vienna engine. Use one thread per process. |
| `engine_hub.hpp` | Routes every evaluation to the right engine — Vienna 1.8.5, Vienna2 2.1.9, EternaFold, LinearFoldE, NuPACK — behind one interface, and returns per-state `bp`, `gap` and energies. |
| `validator.hpp` | Scores a design exactly as the game does. This is what makes `FP = 0` checkable: a solver's claim of "solved" is re-verified here. |

---

## 4. Reading the `Stage` field

The live `Stage` readout in the web app (and the `stage` field in `--out` JSONL) names the
exact move being tried. The prefix tells you which solver is running:

| Prefix | Solver |
|---|---|
| `opening`, `search`, `au_*` | `solver_mfe` (`solve_mfe_worker`) |
| `u1_*` | `polisher_u1`, called from whichever solver is active |
| `so_*` | `solver_single_omni` (`so_xover` = solver_c crossover, `so_restitute` / `so_relax` = solver_d) |
| `sw_omni_*` | `solver_switch_omni` (`helix` = helix search, `ls` = local search, `pin` = misfold pin escape, `pair` = pair polish, `motif` = 2-hop LNS, `ils` = elite ILS) |
| `ef_adjoint:*` | `solver_ef_adjoint` |
| `tk_*` | `solver_tk` |
| `lfe_*` | `solver_lfe` (`lfe_ef_surr` = stage 1 surrogate, `lfe_polish` = stage 2) |
| `p97_*` | `solver_p97` (`p97_adv`, `p97_proj`, `p97_tie`) |
| `p100b_*` | `solver_p100b` (`p100b_helix`, `p100b_tmpl`, `p100b_polish`) |
| `sf_*` | `solver_f` (`sf_cap`, `sf_xover`, `sf_tunnel`, `sf_sa`) |
| `cegar_*`, `p99_*` | `solver_cegar_lns` (`cegar_bnb`, `cegar_clamp`, `cegar_lns`, `p99_cuts`, `p99_bnb`) |
| `boltz_v1_*` | `solver_boltz_v1` (`boltz_v1_smooth`, `boltz_v1_mix`, `boltz_v1_esc`) |
| `boltz_v2_*` | `solver_boltz_v2` (`boltz_v2_down`, `boltz_v2_ned`, `boltz_v2_esc`) |
| `ef_fast_*`, `ef_sa_*` | `solver_ef_polish` (`ef_fast_cegar`, `ef_fast_2opt`, `ef_sa_sweep`, `ef_sa_cool`) |
| `sw_pol_*` | `solver_switch_polish` (`sw_pol_comp`, `sw_pol_pair`, `sw_pol_lns`) |
| `sw_r6_*` | `solver_switch_r6` (`sw_r6_init`, `sw_r6_loop`, `sw_r6_bfs`, `sw_r6_xover`) |
| `hg_*` | `solver_hairpin_grow` (`hg_grow`, `hg_reconcile`, `hg_polish`) |
| `invd_*`, `inve_*` | `solver_inv_de` (`invd_evo`/`walk`/`restit`, `inve_back`/`tree`/`reconcile`) |
| `efc_*` | `solver_ef_construct` (`efc_build`, `efc_repair`, `efc_surr`) |
| `mclamp_*` | `solver_motif_clamp` (`mclamp_sub`, `mclamp_cegar`, `mclamp_donor`) |
| `inva_*`, `invb_*`, `invc_*` | `solver_inv_ab` / `solver_inv_c` (`inva_sa`/`factor`/`cegar`, `invb_pyr`/`dbl`/`bfs`, `invc_pop`/`xover`/`rinv`/`repair`) |
| `p94_*`, `p100a_*`, `aulow_*` | `solver_p94_p100a` (`p94_adv`/`bnb`/`polish`, `p100a_adv`/`bnb`/`polish`, `aulow_open`/`repair`) |
| `cs_*`, `fsw_*`, `pko_*` | `solver_long_splice` (`cs_cut`/`splice`/`repair`, `fsw_frag`/`stitch`/`repair`, `pko_orient`/`bpp`/`polish`) |
| `relay` | `web/app.js` two-wave cross-worker elite relay (`--relay W` in native CLI) |
| `np_*` | `solver_nupack` |

The web app strips the `sw_omni_` prefix in the per-worker chips to keep them narrow, so a chip
reading `helix` is `sw_omni_helix`.

---

## 5. The `rnanvil-omni` Python portfolio (`omni_plugins/`, native only)

Used for the offline 28k-archive sweep, not by the browser app. Roughly four roles:

**Engine backends** — native drop-in replacements for the folding call, so the Python solvers
run at C speed: `ef_backend.py` (EternaFold / LinearFoldE), `vienna2_backend.py` (ViennaRNA
2.1.9, Turner 2004, dangles = 2, 37 °C), `lfe_driver.py` (persistent batched LinearFoldE driver
at beam = 100), `ef_energy.py` (exact EternaFold/LinearFoldE local energy decomposition),
`efold_fast.cpp` (the `libefold_fast.so` behind them).

**Exact / constraint-programming polishers** — where the local searches stop and an exact
method takes over: `motif_cegar.py` and `ef_cegar_sat.py` (coupled-motif CEGAR plus OR-Tools
CP-SAT, for Vienna and for EternaFold/LinearFoldE respectively), `lns_cpsat_polish.py` and
`lns_clamp_redesign.py` (large-neighbourhood CP-SAT with negative-design clamps),
`motif_clamp_solver.py` (self-folding negative-design clamps for Vienna 1.8.5 / 2.1.9),
`boltz_bpp_polish.py` and `v2_boltz_repair.py` (Boltzmann base-pair-probability / NED
polishing), `ef_fast_polish.py`, `ef_sa_bp1.py`, `lfe_polish.py`, `nupack_polish.py`,
`nupack_quota_repair.py`, `switch_polish.py` / `switch_polish_p4.py` (exact-rival multi-state
switch polish), `quota_utils.py` (the shared quota / `CONSECUTIVE_*` / lock / donor-swap
helpers).

**Standalone solvers** — `p94_quota.py`, `p97_quota.py`, `p99_quota.py`, `p100a_quota.py`,
`p100b_quota.py` (rival-guided and adversary-guided inverse folding, each a different
screening strategy), `solver_c_warm.py` and `solver_d_warm.py` (**ports of Autokit's `inv_rna`
solvers**, and the Python originals of the two escalations in `solver_single_omni.hpp`),
`solver_f_quota.py` (quota-exact capped-subtree and tunnelling solver).

**Batch drivers** — the Sherlock-side plumbing: `run_inv_*.py` (per-engine child-process
runners that execute an installed **Autokit** checkout's `inv_rna` solvers `solver_a`..`solver_e`
unmodified — they monkeypatch `core._vienna` inside the child process only, and Autokit is not
bundled here), `run_repro_solver.py` / `run_repro_v2.py`, `relay_repro.py` (pass-4 warm-start
relay), `ef_hybrid_runner.py`, `push_recent5.py`.

---

## See also

- [`OMNI_28K_REPORT.md`](OMNI_28K_REPORT.md) — full 28k-archive results, rescue attribution, audit proof
- [`BENCHMARK_REPORT.md`](BENCHMARK_REPORT.md) — benchmark methodology and timings
- [`REGRESSION_16666893.md`](REGRESSION_16666893.md) — a worked debugging case on a 3-state switch
- [`../AGENTS.md`](../AGENTS.md) — build, environment variables, thread-safety rules, parity checks
- [`../THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) — licenses and citations, including Autokit (§ 5)
