#!/usr/bin/env python3
"""ef_fast_polish.py: Surgical CEGAR-rival-ranked surgical polisher for EternaFold & LinearFoldE.

Designed specifically for Pass-3/4 bp=1..10 survivors across L=90..2200 (including tight
GC/GU/AU quotas and locks):
  - Maintains a growing set of discovered rival MFE structures R_1, R_2, ... (CEGAR!).
  - Generates hundreds of targeted moves around missing/extra pairs (all free GC donors
    for open triloops/missing pairs, 3-cycle GC/AU/GU swaps, extra-pair smashers, paired
    orientation + neighbor flips, exact 16-way mismatch & bulge_0x1 optimization, and
    sideways anti-repeat flips for gap==0.0 ties).
  - Pre-ranks ALL candidate moves in microseconds using `libefold_fast.so` exact
    `target_score(cand) - max_R rival_score(cand, R)` (with CGUA delta for LinearFoldE!).
  - Evaluates the top diverse moves on the exact engine (float64 `ef_viterbi_fold_exact`
    + external `contrafold` certification for EternaFold; persistent `linearfold_e` for
    LinearFoldE) — guaranteeing FP=0!
  - Runs a depth-3 sideways beam over top states when greedy hits a 2-3 step barrier.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ef_backend
from ef_energy import BASES, BI, CANON_MASK, EFParams, PAIR_KIND_MAT, parse_pair_table
from lfe_driver import LinearFoldEPool
from lfe_polish import PuzzleSpec, _apply_changes_copy, _bp_diff, _make_record, _seq_to_str

_NON_COMP = (
    (0, 1, 2),  # A: not U
    (0, 1, 3),  # C: not G
    (0, 2),     # G: not C, U
    (1, 3),     # U: not A, G
)


def _pt_to_str(pt: Sequence[int]) -> str:
    return "".join("(" if pt[i] > i else (")" if pt[i] >= 0 else ".") for i in range(len(pt)))


def _repair_to_feasible_target(spec: PuzzleSpec, seq: List[int], rng: random.Random) -> List[int]:
    """Ensure locks, canonical target pairs, and (best-effort) GC/GU/AU/CONSECUTIVE constraints."""
    sq = list(seq)
    for i in range(spec.n):
        if spec.locked[i]:
            sq[i] = spec.begin_idx[i]
    # Fix non-canonical target pairs
    for pk, (i, j) in enumerate(spec.pairs):
        if PAIR_KIND_MAT[sq[i]][sq[j]] < 0:
            opts = spec.allowed_by_kind[pk][1] or spec.allowed_by_kind[pk][0] or spec.allowed_by_kind[pk][2]
            if opts:
                sq[i], sq[j] = opts[0]
    # Try fixing pair count shortfalls
    for _ in range(max(40, spec.n_bp)):
        counts = spec.count_target_pairs(sq)
        need_down = [k for k in (0, 1, 2) if counts[k] > spec.high[k]]
        need_up = [k for k in (0, 1, 2) if counts[k] < spec.low[k]]
        if not need_down and not need_up:
            break
        src_ks = need_down or [k for k in (0, 1, 2) if counts[k] > spec.low[k]]
        dst_ks = need_up or [k for k in (0, 1, 2) if counts[k] < spec.high[k]]
        moved = False
        for sk in src_ks:
            for dk in dst_ks:
                if sk == dk:
                    continue
                cands = [
                    pk for pk in spec.free_pairs
                    if PAIR_KIND_MAT[sq[spec.pairs[pk][0]]][sq[spec.pairs[pk][1]]] == sk
                    and spec.allowed_by_kind[pk][dk]
                ]
                if cands:
                    pk = rng.choice(cands)
                    i, j = spec.pairs[pk]
                    sq[i], sq[j] = rng.choice(spec.allowed_by_kind[pk][dk])
                    moved = True
                    break
            if moved:
                break
        if not moved:
            break
    return sq


class RivalScorer:
    """Microsecond EternaFold / LinearFoldE exact target vs rival-set margin evaluator."""

    def __init__(self, spec: PuzzleSpec, ef: ef_backend.EternaFoldLib, is_lfe: bool):
        self.spec = spec
        self.ef = ef
        self.is_lfe = is_lfe
        self.cgua_delta = (0.4696145329 - float(ef.stack[BI["C"], BI["G"], BI["U"], BI["A"]])) if is_lfe else 0.0
        self.rivals: List[str] = []
        self.rival_set: Set[str] = set()

    def add_rival(self, pred_str: str) -> None:
        if pred_str and pred_str != self.spec.target and pred_str not in self.rival_set:
            self.rival_set.add(pred_str)
            self.rivals.append(pred_str)
            if len(self.rivals) > 16:
                old = self.rivals.pop(0)
                self.rival_set.discard(old)

    def score_struct(self, sq_str: str, st_str: str) -> float:
        sc = self.ef.target_score(sq_str, st_str)
        if self.cgua_delta != 0.0:
            sc += ef_backend._count_cgua_stacks(sq_str, st_str) * self.cgua_delta
        return sc

    def est_worst_gap(self, sq_str: str, cur_pred: str) -> Tuple[float, float]:
        """Return (worst_rival_gap, cur_pred_gap); lower = better (negative = beats ALL known rivals!)."""
        t_sc = self.score_struct(sq_str, self.spec.target)
        cur_gap = self.score_struct(sq_str, cur_pred) - t_sc if cur_pred != self.spec.target else -1.0
        worst = cur_gap
        # Check last 8 rivals (most relevant!) for fast CEGAR avoidance
        for rv in self.rivals[-8:]:
            g = self.score_struct(sq_str, rv) - t_sc
            if g > worst:
                worst = g
        return worst, cur_gap


def generate_surgical_moves(
    spec: PuzzleSpec,
    sq: List[int],
    pred_pt: List[int],
    visited: Set[str],
    rng: random.Random,
    max_raw: int = 350,
    include_random_pair_flips: bool = False,
) -> List[Tuple[str, Tuple[Tuple[int, int], ...]]]:
    """Generate comprehensive targeted surgical moves around missing/extra pairs."""
    tm = spec.tm
    counts = spec.count_target_pairs(sq)
    bp, miss, extra = _bp_diff(spec.pt, pred_pt)
    miss_set = set(miss)
    sigs: Set[Tuple[Tuple[int, int], ...]] = set()
    moves: List[Tuple[str, Tuple[Tuple[int, int], ...]]] = []
    sq_str = _seq_to_str(sq)

    def add(tag: str, ch: Sequence[Tuple[int, int]]) -> None:
        if len(moves) >= max_raw:
            return
        cmap = {p: nb for p, nb in ch if sq[p] != nb}
        if not cmap:
            return
        norm = tuple(sorted(cmap.items()))
        if norm in sigs:
            return
        if not spec.can_apply_changes(sq, norm, counts):
            return
        chars = list(sq_str)
        for p, nb in norm:
            chars[p] = BASES[nb]
        ns = "".join(chars)
        if ns in visited:
            return
        sigs.add(norm)
        moves.append((tag, norm))

    # Build donor GC / AU / GU lists sorted by stem safety
    stem_gc = [0] * len(tm.stems)
    for pk, (a, b) in enumerate(spec.pairs):
        if PAIR_KIND_MAT[sq[a]][sq[b]] == 0:
            stem_gc[tm.stem_of_pair[pk]] += 1

    gc_donors = [
        pk for pk, (a, b) in enumerate(spec.pairs)
        if pk in spec.free_pairs and pk not in spec.triloop_locked
        and PAIR_KIND_MAT[sq[a]][sq[b]] == 0
        and (a, b) not in miss_set
    ]
    gc_donors.sort(
        key=lambda pk: (
            stem_gc[tm.stem_of_pair[pk]] >= 2,
            not tm.pair_is_end[pk],
            not tm.pair_is_ml_closing[pk],
            tm.pair_depth_from_end[pk],
            len(tm.stems[tm.stem_of_pair[pk]]),
        ),
        reverse=True,
    )
    au_donors = [
        pk for pk, (a, b) in enumerate(spec.pairs)
        if pk in spec.free_pairs and (a, b) not in miss_set
        and PAIR_KIND_MAT[sq[a]][sq[b]] == 1
    ]
    au_donors.sort(key=lambda pk: (tm.pair_depth_from_end[pk], len(tm.stems[tm.stem_of_pair[pk]])), reverse=True)

    # 1) ALL missing pairs: orientation flips, GC upgrades (ALL donors for triloops/bp<=2!),
    #    coupled parent/child flips, 3-cycle GC/AU/GU swaps, 16-way mismatch & bulge_0x1 optimization!
    miss_prio = sorted(
        miss,
        key=lambda ij: (
            (ij[1] - ij[0] - 1 == 3) and not tm.kids[ij[0]],
            tm.pair_is_end[tm.pair_idx[ij[0]]],
        ),
        reverse=True,
    )
    for i, j in miss_prio[:8]:
        pk = tm.pair_idx[i]
        ck = PAIR_KIND_MAT[sq[i]][sq[j]]
        is_tl = (j - i - 1 == 3) and not tm.kids[i]

        if pk in spec.free_pairs:
            # 1a) Direct same-kind flips + coupled parent/child flips
            for alt in spec.allowed_by_kind[pk][ck]:
                if alt != (sq[i], sq[j]):
                    add("miss_flip", [(i, alt[0]), (j, alt[1])])
                    for ni, nj in ((i - 1, j + 1), (i + 1, j - 1)):
                        if 0 <= ni < nj < spec.n and spec.pt[ni] == nj:
                            npk = tm.pair_idx[ni]
                            if npk in spec.free_pairs:
                                nck = PAIR_KIND_MAT[sq[ni]][sq[nj]]
                                for nalt in spec.allowed_by_kind[npk][nck]:
                                    if nalt != (sq[ni], sq[nj]):
                                        add("miss_cpl_flip", [(i, alt[0]), (j, alt[1]), (ni, nalt[0]), (nj, nalt[1])])
            # 1b) Upgrade missing pair to GC (free slack OR ALL donors when triloop/bp<=3!)
            if ck != 0 and spec.allowed_by_kind[pk][0]:
                for gc_ab in spec.allowed_by_kind[pk][0]:
                    # Free GC slack
                    if counts[0] < spec.high[0] and counts[ck] > spec.low[ck]:
                        add("miss_to_gc", [(i, gc_ab[0]), (j, gc_ab[1])])
                        if is_tl:
                            ch_ga = [(i, gc_ab[0]), (j, gc_ab[1])]
                            if not spec.locked[i + 1]:
                                ch_ga.append((i + 1, 2))
                            if not spec.locked[j - 1]:
                                ch_ga.append((j - 1, 0))
                            add("tl_to_gc_ga", ch_ga)
                    # Donor swaps: ALL donors for triloop or bp<=2, top 24 otherwise
                    don_lim = len(gc_donors) if (is_tl or bp <= 2) else min(24, len(gc_donors))
                    for dpk in gc_donors[:don_lim]:
                        if dpk == pk or not spec.allowed_by_kind[dpk][ck]:
                            continue
                        di, dj = spec.pairs[dpk]
                        du, dv = max(spec.allowed_by_kind[dpk][ck], key=lambda xy: tm.local_delta(sq, ((di, xy[0]), (dj, xy[1]))))
                        add("gc_donor", [(i, gc_ab[0]), (j, gc_ab[1]), (di, du), (dj, dv)])
                        if is_tl:
                            ch_ga = [(i, gc_ab[0]), (j, gc_ab[1]), (di, du), (dj, dv)]
                            if not spec.locked[i + 1]:
                                ch_ga.append((i + 1, 2))
                            if not spec.locked[j - 1]:
                                ch_ga.append((j - 1, 0))
                            add("tl_gc_donor_ga", ch_ga)
                    # 3-cycle: defect(GU) <- GC(d1) <- AU(d2) <- GU(defect)
                    if ck == 2 and gc_donors and au_donors:
                        for d1 in gc_donors[:8]:
                            if d1 == pk or not spec.allowed_by_kind[d1][1]:
                                continue
                            d1i, d1j = spec.pairs[d1]
                            au_o = spec.allowed_by_kind[d1][1][0]
                            for d2 in au_donors[:4]:
                                if d2 == pk or d2 == d1 or not spec.allowed_by_kind[d2][2]:
                                    continue
                                d2i, d2j = spec.pairs[d2]
                                gu_o = spec.allowed_by_kind[d2][2][0]
                                add("3cycle", [(i, gc_ab[0]), (j, gc_ab[1]), (d1i, au_o[0]), (d1j, au_o[1]), (d2i, gu_o[0]), (d2j, gu_o[1])])
            # 1c) Also try GU -> AU swap directly or via AU donor
            if ck == 2 and spec.allowed_by_kind[pk][1]:
                for au_ab in spec.allowed_by_kind[pk][1]:
                    add("miss_gu_to_au", [(i, au_ab[0]), (j, au_ab[1])])
                    for dpk in au_donors[:6]:
                        if dpk != pk and spec.allowed_by_kind[dpk][2]:
                            di, dj = spec.pairs[dpk]
                            gu_o = spec.allowed_by_kind[dpk][2][0]
                            add("au_gu_swap", [(i, au_ab[0]), (j, au_ab[1]), (di, gu_o[0]), (dj, gu_o[1])])
            # 1d) Half-locked wobble swaps directly on missing pair!
            if pk not in spec.both_free_pairs:
                for nk in (0, 1, 2):
                    if nk != ck and spec.allowed_by_kind[pk][nk]:
                        na, nb = spec.allowed_by_kind[pk][nk][0]
                        add("miss_hl_wobble", [(i, na), (j, nb)])

        # 1e) Exact flanking mismatch enumeration (inner i+1, j-1 AND outer i-1, j+1!)
        for u, v in ((i + 1, j - 1), (i - 1, j + 1)):
            if 0 <= u < v < spec.n and spec.pt[u] == -1 and spec.pt[v] == -1:
                uo = (sq[u],) if spec.locked[u] else (0, 1, 2, 3)
                vo = (sq[v],) if spec.locked[v] else (0, 1, 2, 3)
                for bu in uo:
                    for bv in vo:
                        if bu == sq[u] and bv == sq[v]:
                            continue
                        add("mm_pair", [(u, bu), (v, bv)])
            elif 0 <= u < spec.n and spec.pt[u] == -1 and not spec.locked[u]:
                for bu in (0, 1, 2, 3):
                    add("flank_u", [(u, bu)])
            elif 0 <= v < spec.n and spec.pt[v] == -1 and not spec.locked[v]:
                for bv in (0, 1, 2, 3):
                    add("flank_v", [(v, bv)])

        # 1f) Single-bulge nucleotide mutations (0x1 / 1x0) touching (i, j)
        for kp in tm.kids[i]:
            kq = spec.pt[kp]
            if kp - i - 1 == 1 and j - kq - 1 == 0 and not spec.locked[i + 1]:
                for nb in (0, 1, 2, 3):
                    add("bulge_10", [(i + 1, nb)])
            elif kp - i - 1 == 0 and j - kq - 1 == 1 and not spec.locked[j - 1]:
                for nb in (0, 1, 2, 3):
                    add("bulge_01", [(j - 1, nb)])

    # 2) ALL extra pairs: smash unpaired endpoints, flip paired endpoints, tweak immediate flanks!
    for u, v in extra[:10]:
        for x, y in ((u, v), (v, u)):
            if spec.pt[x] == -1 and not spec.locked[x]:
                for nb in _NON_COMP[sq[y]]:
                    add("smash_unp", [(x, nb)])
            elif tm.pair_idx[x] in spec.free_pairs:
                pk = tm.pair_idx[x]
                ai, aj = spec.pairs[pk]
                ack = PAIR_KIND_MAT[sq[ai]][sq[aj]]
                for alt in spec.allowed_by_kind[pk][ack]:
                    if alt != (sq[ai], sq[aj]):
                        add("smash_pair_flip", [(ai, alt[0]), (aj, alt[1])])
                # Half-locked wobble or kind switch if slack permits
                for nk in (0, 1, 2):
                    if nk != ack and spec.allowed_by_kind[pk][nk]:
                        na, nb = spec.allowed_by_kind[pk][nk][0]
                        add("smash_pair_kind", [(ai, na), (aj, nb)])
                        # Also paired swap with a donor when quota is tight
                        if nk == 1 and ack == 0 and miss_prio:
                            mi, mj = miss_prio[0]
                            mpk = tm.pair_idx[mi]
                            if mpk in spec.free_pairs and mpk != pk and PAIR_KIND_MAT[sq[mi]][sq[mj]] == 1 and spec.allowed_by_kind[mpk][0]:
                                mga, mgb = spec.allowed_by_kind[mpk][0][0]
                                add("smash_to_miss_gc", [(ai, na), (aj, nb), (mi, mga), (mj, mgb)])
            # Immediate flanking unpaired bases (kills dangles & alternative shifts!)
            for fx in (x - 1, x + 1):
                if 0 <= fx < spec.n and spec.pt[fx] == -1 and not spec.locked[fx]:
                    for nb in (0, 1, 2, 3):
                        if nb != sq[fx]:
                            add("extra_flank", [(fx, nb)])

    # 3) Stem-neighbor flips around ALL missing pairs (fixes terminal/junction propagation)
    if bp <= 4:
        touched_stems = {tm.stem_of_pair[tm.pair_idx[i]] for i, j in miss if tm.pair_idx[i] >= 0}
        for sid in list(touched_stems)[:4]:
            for si, sj in tm.stems[sid]:
                pk = tm.pair_idx[si]
                if pk not in spec.free_pairs:
                    continue
                ck = PAIR_KIND_MAT[sq[si]][sq[sj]]
                for alt in spec.allowed_by_kind[pk][ck]:
                    if alt != (sq[si], sq[sj]):
                        add("stem_flip", [(si, alt[0]), (sj, alt[1])])

    # 4) Occasional global anti-repeat pair flips to escape stuck bp=1-2 basins
    if include_random_pair_flips and spec.free_pairs:
        free_list = list(spec.free_pairs)
        for _ in range(24):
            pk = rng.choice(free_list)
            i, j = spec.pairs[pk]
            ck = PAIR_KIND_MAT[sq[i]][sq[j]]
            alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (sq[i], sq[j])]
            if alts:
                ab = rng.choice(alts)
                add("rand_flip", [(i, ab[0]), (j, ab[1])])

    return moves


def polish_one(
    row: dict,
    init_seqs: List[str],
    ef: ef_backend.EternaFoldLib,
    lfe_pool: Optional[LinearFoldEPool],
    seconds: float = 45.0,
    seed: int = 0,
    beam_width: int = 5,
    max_depth: int = 5,
) -> dict:
    t0 = time.perf_counter()
    deadline = t0 + seconds
    rng = random.Random(seed ^ (int(row["puzzle_id"]) if str(row["puzzle_id"]).isdigit() else 0))
    is_lfe = (row.get("folder") == "LinearFoldE")
    params = EFParams()
    spec = PuzzleSpec(row, params)
    scorer = RivalScorer(spec, ef, is_lfe=is_lfe)
    fold_cache: Dict[str, Tuple[str, float]] = {}
    folds = 0

    def fold_one(sq_str: str) -> Tuple[str, float]:
        nonlocal folds
        hit = fold_cache.get(sq_str)
        if hit is not None:
            return hit
        if is_lfe:
            assert lfe_pool is not None
            ps, lsc = lfe_pool.fold(sq_str)
            res = (ps, float(lsc))
        else:
            ps, sc = ef.viterbi_fold(sq_str, exact=True)
            res = (ps, float(sc))
        fold_cache[sq_str] = res
        folds += 1
        return res

    def fold_batch(sq_strs: List[str]) -> List[Tuple[str, float]]:
        nonlocal folds
        missing = [s for s in dict.fromkeys(sq_strs) if s not in fold_cache]
        if missing:
            if is_lfe:
                assert lfe_pool is not None
                res = lfe_pool.fold_batch(missing)
                for s, (ps, sc) in zip(missing, res):
                    fold_cache[s] = (ps, float(sc))
                folds += len(missing)
            else:
                for s in missing:
                    ps, sc = ef.viterbi_fold(s, exact=True)
                    fold_cache[s] = (ps, float(sc))
                folds += len(missing)
        return [fold_cache[s] for s in sq_strs]

    def certify(sq_str: str) -> bool:
        if is_lfe:
            assert lfe_pool is not None
            ps, _ = lfe_pool.fold_batch([sq_str], use_cache=False)[0]
            return ps == spec.target
        if ef.cf_bin:
            return ef.contrafold_viterbi(sq_str) == spec.target
        ps, _ = ef.viterbi_fold(sq_str, exact=True)
        return ps == spec.target

    # Prepare starting states from init_seqs
    visited: Set[str] = set()
    start_states = []
    for raw_s in init_seqs:
        su = (raw_s or "").strip().upper().replace("T", "U")
        if not su or len(su) != spec.n or (set(su) - set("ACGU")):
            continue
        sq = _repair_to_feasible_target(spec, [BI[c] for c in su], rng)
        ss = _seq_to_str(sq)
        if ss in visited:
            continue
        visited.add(ss)
        ps, psc = fold_one(ss)
        ok, nv, rs = spec.check_full(sq, ps)
        ppt = parse_pair_table(ps)
        bp, _, _ = _bp_diff(spec.pt, ppt)
        gap = psc - scorer.score_struct(ss, spec.target)
        scorer.add_rival(ps)
        if ok and certify(ss):
            return _make_record(spec, True, sq, 0, 0.0, [], folds, time.perf_counter() - t0, "cegar_init_exact")
        start_states.append(((nv, bp, round(gap, 4)), sq, ppt, ps, rs))

    if not start_states:
        return _make_record(spec, False, [BI[c] for c in spec.begin], 999999, 999999.0, ["no_seed"], 0, time.perf_counter() - t0, "no_seed")

    start_states.sort(key=lambda x: x[0])
    best_key, best_sq, best_ppt, best_ps, best_rs = start_states[0]
    batch_per_node = 48 if (is_lfe and spec.n <= 600) else (32 if is_lfe else (80 if spec.n <= 450 else (36 if spec.n <= 1100 else 16)))

    beam = [(k, list(sq), ppt, ps) for k, sq, ppt, ps, _ in start_states[:beam_width]]
    round_idx = 0
    while time.perf_counter() < deadline - 0.5:
        round_idx += 1
        all_cands: List[Tuple[Tuple[float, float], str, List[int], str]] = []
        seen_batch: Set[str] = set()
        for b_i, (bk, bsq, bppt, bps) in enumerate(beam):
            raw_moves = generate_surgical_moves(
                spec, bsq, bppt, visited, rng,
                max_raw=400 if (bk[1] <= 3) else 250,
                include_random_pair_flips=(round_idx >= 3 and b_i == 0),
            )
            scored_m = []
            bstr = _seq_to_str(bsq)
            for tag, ch in raw_moves:
                chars = list(bstr)
                for p, nb in ch:
                    chars[p] = BASES[nb]
                ns = "".join(chars)
                if ns in seen_batch:
                    continue
                seen_batch.add(ns)
                wg, cg = scorer.est_worst_gap(ns, bps)
                scored_m.append(((wg, cg), tag, _apply_changes_copy(bsq, ch), ns))
            scored_m.sort(key=lambda x: x[0])
            # Take top moves ranked by CEGAR worst-rival gap + a slice of diverse direct donor swaps
            take = max(12, batch_per_node // max(1, len(beam))) if len(beam) > 1 else batch_per_node
            chosen = scored_m[:take]
            # Guarantee ALL triloop donor swaps get checked even if est_gap slightly rose!
            tl_extras = [x for x in scored_m[take:] if x[1] in ("gc_donor", "tl_gc_donor_ga", "3cycle", "miss_hl_wobble")][:take // 2]
            chosen.extend(tl_extras)
            all_cands.extend(chosen)

        if not all_cands:
            break
        # Global cap per round so we stay responsive on L=1000..2200
        if len(all_cands) > batch_per_node * 2:
            all_cands.sort(key=lambda x: x[0])
            all_cands = all_cands[: batch_per_node * 2]

        strs = [x[3] for x in all_cands]
        visited.update(strs)
        preds = fold_batch(strs)

        next_pool = []
        for (_mg, tag, nsq, ns), (ps, psc) in zip(all_cands, preds):
            ok, nv, rs = spec.check_full(nsq, ps)
            ppt = parse_pair_table(ps)
            bp, _, _ = _bp_diff(spec.pt, ppt)
            gap = psc - scorer.score_struct(ns, spec.target)
            if ok:
                if certify(ns):
                    return _make_record(spec, True, nsq, 0, 0.0, [], folds, time.perf_counter() - t0, f"cegar:{tag}:r{round_idx}")
                # Rare float tie mismatch vs external contrafold: add rival & continue!
                if not is_lfe:
                    scorer.add_rival(ef.contrafold_viterbi(ns))
                continue
            scorer.add_rival(ps)
            nk = (nv, bp, round(gap, 4))
            if nk < best_key:
                best_key, best_sq, best_ppt, best_ps, best_rs = nk, nsq, ppt, ps, rs
            if nv == 0 and bp <= best_key[1] + 4:
                next_pool.append((nk, nsq, ppt, ps))

        if not next_pool:
            # Perturb best_sq once and retry
            ps_b, _ = best_ps, 0.0
            miss_b, extra_b = _bp_diff(spec.pt, best_ppt)[1:]
            p_bad = list({i for i, j in miss_b} | {j for i, j in miss_b} | {u for u, v in extra_b} | {v for u, v in extra_b})
            sq_p = list(best_sq)
            rng.shuffle(p_bad)
            counts = spec.count_target_pairs(sq_p)
            for p in p_bad[:3]:
                if spec.pt[p] == -1 and not spec.locked[p]:
                    nb = rng.choice([b for b in range(4) if b != sq_p[p]])
                    if spec.can_apply_changes(sq_p, ((p, nb),), counts):
                        sq_p[p] = nb
            sp_s = _seq_to_str(sq_p)
            ps2, sc2 = fold_one(sp_s)
            ok2, nv2, rs2 = spec.check_full(sq_p, ps2)
            if ok2 and certify(sp_s):
                return _make_record(spec, True, sq_p, 0, 0.0, [], folds, time.perf_counter() - t0, f"cegar_pert:r{round_idx}")
            ppt2 = parse_pair_table(ps2)
            bp2, _, _ = _bp_diff(spec.pt, ppt2)
            gap2 = sc2 - scorer.score_struct(sp_s, spec.target)
            scorer.add_rival(ps2)
            beam = [((nv2, bp2, round(gap2, 4)), sq_p, ppt2, ps2)]
            continue

        # Diverse beam selection (keep best + sideways diverse bp<=best+2)
        next_pool.sort(key=lambda x: x[0])
        new_beam = []
        for item in next_pool:
            if len(new_beam) >= beam_width:
                break
            if all(sum(1 for a, b in zip(item[1], bn[1]) if a != b) >= 2 for bn in new_beam):
                new_beam.append(item)
        # Keep best_sq in beam on early rounds if dropped
        if round_idx < max_depth and all(sum(1 for a, b in zip(best_sq, bn[1]) if a != b) > 0 for bn in new_beam):
            if len(new_beam) >= beam_width:
                new_beam[-1] = (best_key, list(best_sq), best_ppt, best_ps)
        beam = new_beam
        if round_idx >= max_depth * 3:
            # Restart from best_sq with fresh perturbation to explore new rival basins
            round_idx = 0
            beam = [(best_key, list(best_sq), best_ppt, best_ps)]

    rec = _make_record(spec, False, best_sq, best_key[1], best_key[2], best_rs, folds, time.perf_counter() - t0, "cegar_miss")
    rec["folder"] = "LinearFoldE" if is_lfe else "EternaFold"
    return rec


def main() -> int:
    ap = argparse.ArgumentParser(description="Surgical CEGAR-rival polisher for EF & LFE")
    ap.add_argument("--csv", required=True)
    ap.add_argument("--ids", default="")
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--extra-jsonl", nargs="*", default=[])
    ap.add_argument("--folder", default="", help="Optional filter: EternaFold or LinearFoldE")
    ap.add_argument("--seconds", type=float, default=45.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.csv)))
    if args.folder:
        rows = [r for r in rows if r.get("folder") == args.folder]
    if args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if str(r["puzzle_id"]) in want]

    seeds_map = json.load(open(args.seeds_json)) if args.seeds_json and os.path.isfile(args.seeds_json) else {}
    extra_map: Dict[str, List[str]] = {}
    for jf in args.extra_jsonl:
        if os.path.isfile(jf):
            for ln in open(jf):
                if ln.strip().startswith("{"):
                    d = json.loads(ln)
                    pid = str(d.get("puzzle_id"))
                    if d.get("sequence"):
                        extra_map.setdefault(pid, []).append(d["sequence"])
                    for tf in d.get("top_feasible") or []:
                        if tf.get("seq"):
                            extra_map.setdefault(pid, []).append(tf["seq"])

    ef = ef_backend.EternaFoldLib()
    has_lfe = any(r.get("folder") == "LinearFoldE" for r in rows)
    out_fh = open(args.out, "w") if args.out else None
    solved = 0
    t_all = time.perf_counter()

    def run_all(lfe_pool: Optional[LinearFoldEPool]):
        nonlocal solved
        for idx, r in enumerate(rows, 1):
            pid = str(r["puzzle_id"])
            se = seeds_map.get(pid) or {}
            inits = []
            for s in extra_map.get(pid, []) + [se.get("best_feas_seq", ""), se.get("best_near_seq", "")]:
                if s and s not in inits:
                    inits.append(s)
            rec = polish_one(r, inits, ef, lfe_pool, seconds=args.seconds, seed=args.seed)
            rec["folder"] = r["folder"]
            if rec.get("solved"):
                solved += 1
            if out_fh:
                out_fh.write(json.dumps(rec) + "\n")
                out_fh.flush()
            st = "SOLVED" if rec.get("solved") else "MISS  "
            print(f"[{idx:2d}/{len(rows)}] [{st}] {r['folder']:11s} {pid:>8s} L={rec['length']:4d} bp={rec['bp']:3d} gap={rec['gap']:7.3f} folds={rec['folds']:4d} {rec['elapsed_s']:5.1f}s {rec['stage']}", flush=True)

    if has_lfe:
        with LinearFoldEPool(workers=1) as pool:
            run_all(pool)
    else:
        run_all(None)

    if out_fh:
        out_fh.close()
    print(f"DONE ef_fast_polish: {solved}/{len(rows)} in {time.perf_counter() - t_all:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
