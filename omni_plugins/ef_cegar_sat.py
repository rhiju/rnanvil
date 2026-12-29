#!/usr/bin/env python3
"""ef_cegar_sat.py: Exact Coupled-Motif CEGAR + OR-Tools CP-SAT solver for EternaFold & LinearFoldE.

Given a near-miss seed (bp=1..10, feasible or slightly off-quota), iteratively:
  1. Identifies an active coupled neighborhood B around missing/extra pairs (plus optional
     free GC/AU/GU donor pairs anywhere in the RNA when quotas are tight!).
  2. Encodes exact EternaFold loop-term factor tables (from libefold_fast.so, with CGUA
     delta correction for LinearFoldE!) in integer milli-units (1000x) via OR-Tools CP-SAT
     (num_search_workers=1), enforcing ALL locks, canonical target pairs, GC/GU/AU quotas,
     and CONSECUTIVE_* limits.
  3. Enforces exact CEGAR separation cuts:
       score(seq, target) - score(seq, R) >= +1   (for every discovered rival R!)
     strictly breaking gap==0.0 ties and multi-rival oscillations!
  4. Evaluates each candidate on exact `ef_viterbi_fold_exact` (certified by external
     `contrafold`!) or real persistent `linearfold_e`, guaranteeing FP=0.
  5. If pred != target, adds `R_new = pred` to the CEGAR set and expands B if needed!
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from ortools.sat.python import cp_model

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ef_backend
from ef_energy import BASES, BI, EFParams, PAIR_KIND_MAT, parse_pair_table
from lfe_driver import LinearFoldEPool
from lfe_polish import PuzzleSpec, _bp_diff, _make_record, _seq_to_str

SCALE = 1000


def _encode_struct_terms(ef: ef_backend.EternaFoldLib, pt: Sequence[int], n: int, cgua_delta: float = 0.0):
    """Decompose ANY nested structure into exact additive EternaFold factor terms:
    each term is (const_int, var_positions_tuple, eval_fn_on_base_tuple).
    Sum of ALL terms equals ef.target_score(seq, struct) * SCALE (with CGUA delta if LFE).
    """
    hp_cap = 30
    terms = []  # (positions_tuple, fn_key, meta)

    def rec_iter():
        # Iterative traversal to avoid recursion limit on L=4000
        stack = [(0, n + 1, True)]
        # Convert to 1-based sentinel indexing: pos-1 is 0-based, 0 / n+1 map to sentinel code 4
        tid = [0] * (n + 2)
        for i in range(n):
            tid[i + 1] = (pt[i] + 1) if pt[i] >= 0 else 0
        while stack:
            i, j, outside = stack.pop()
            cnt = 0
            k = 0
            g = 0
            branches = []
            h = i + 1
            while h < j:
                if not tid[h]:
                    h += 1
                    g += 1
                    continue
                cnt += 1
                k = h
                branches.append((h, tid[h]))
                h = tid[h] + 1
            if not outside:
                # bp(i, j) term
                terms.append(("bp", (i - 1, j - 1), None))
            if not outside and cnt == 0:
                const_hp = float(ef.hp[min(j - i - 1, hp_cap)])
                p0, p1, p2, p3 = i - 1, i, j - 2, j - 1
                terms.append(("B_hp", (p0, p3, p1, p2), const_hp))
            elif not outside and cnt == 1:
                tk = tid[k]
                a = k - i - 1
                b = j - tk - 1
                if a == 0 and b == 0:
                    terms.append(("stack", (i - 1, j - 1, k - 1, tk - 1), None))
                else:
                    const_sl = float(ef.sl[min(a, 30), min(b, 30)]) if a + b <= 30 else -1e9
                    terms.append(("B_const", (i - 1, j - 1, i, j - 2), const_sl))
                    terms.append(("B_const", (tk - 1, k - 1, tk, k - 2), 0.0))
                    if a == 1 and b == 0:
                        terms.append(("bul", (i,), None))
                    elif a == 0 and b == 1:
                        terms.append(("bul", (j - 2,), None))
                    elif a == 1 and b == 1:
                        terms.append(("in11", (i, j - 2), None))
                stack.append((k, tk, False))
            else:
                if outside:
                    terms.append(("const", (), g * ef.eu))
                else:
                    terms.append(("A_const", (i - 1, j - 1, i, j - 2), ef.mb + ef.mp + g * ef.mu))
                br_c = ef.ep if outside else ef.mp
                for bh, bth in branches:
                    terms.append(("A_const", (bth - 1, bh - 1, bth, bh - 2), br_c))
                    stack.append((bh, bth, False))

    rec_iter()
    return terms


def _eval_term_val(ef: ef_backend.EternaFoldLib, kind: str, meta, vals: Tuple[int, ...], cgua_delta: float) -> float:
    if kind == "const":
        return float(meta)
    if kind == "bp":
        return float(ef.bp[vals[0], vals[1]])
    if kind == "bul":
        return float(ef.bul[vals[0]])
    if kind == "in11":
        return float(ef.in11[vals[0], vals[1]])
    if kind == "stack":
        v = float(ef.stack[vals[0], vals[1], vals[2], vals[3]])
        if cgua_delta != 0.0 and vals == (1, 2, 3, 0):
            v += cgua_delta
        return v
    if kind == "B_hp" or kind == "B_const":
        return float(meta) + float(ef.v64_B[vals[0], vals[1], vals[2], vals[3]])
    if kind == "A_const":
        return float(meta) + float(ef.v64_A[vals[0], vals[1], vals[2], vals[3]])
    return 0.0


def _score_terms_exact(ef: ef_backend.EternaFoldLib, terms, seq: Sequence[int], n: int, cgua_delta: float) -> float:
    tot = 0.0
    for kind, pos, meta in terms:
        vals = tuple(seq[p] if 0 <= p < n else 4 for p in pos)
        tot += _eval_term_val(ef, kind, meta, vals, cgua_delta)
    return tot


def _solve_block_cegar(
    spec: PuzzleSpec,
    base_seq: List[int],
    active_set: Set[int],
    rivals: List[str],
    ef: ef_backend.EternaFoldLib,
    cgua_delta: float,
    max_s: float = 4.0,
    min_margin: int = 1,
) -> Optional[List[int]]:
    """Build and solve one CP-SAT subproblem over `active_set` defeating ALL `rivals`."""
    n = spec.n
    model = cp_model.CpModel()
    active_sorted = sorted(p for p in active_set if 0 <= p < n and not spec.locked[p])
    if not active_sorted:
        return None
    active_idx = set(active_sorted)

    # Create base variable x[p] in 0..3 for every active position
    x_var: Dict[int, cp_model.IntVar] = {}
    for p in active_sorted:
        x_var[p] = model.NewIntVar(0, 3, f"b{p}")

    # Enforce canonical pairing on ALL target pairs touching active_idx
    canon_tuples = [(2, 1), (1, 2), (0, 3), (3, 0), (2, 3), (3, 2)]
    pair_kind_vars: Dict[int, List[cp_model.IntVar]] = {0: [], 1: [], 2: []}
    fixed_counts = [0, 0, 0]
    for pk, (i, j) in enumerate(spec.pairs):
        in_i = i in active_idx
        in_j = j in active_idx
        if not in_i and not in_j:
            ck = PAIR_KIND_MAT[base_seq[i]][base_seq[j]]
            if ck >= 0:
                fixed_counts[ck] += 1
            continue
        if in_i and in_j:
            model.AddAllowedAssignments([x_var[i], x_var[j]], canon_tuples)
            for k, allowed_k in ((0, [(2, 1), (1, 2)]), (1, [(0, 3), (3, 0)]), (2, [(2, 3), (3, 2)])):
                bv = model.NewBoolVar(f"pk{pk}_{k}")
                model.AddAllowedAssignments([x_var[i], x_var[j]], allowed_k).OnlyEnforceIf(bv)
                not_k = [t for t in canon_tuples if t not in allowed_k]
                model.AddAllowedAssignments([x_var[i], x_var[j]], not_k).OnlyEnforceIf(bv.Not())
                pair_kind_vars[k].append(bv)
        else:
            fp = j if in_i else i
            vp = i if in_i else j
            fb = base_seq[fp]
            opts = [b for b in range(4) if (b, fb) in canon_tuples]
            if not opts:
                return None
            model.AddAllowedAssignments([x_var[vp]], [(b,) for b in opts])
            for k, allowed_b in ((0, [b for b in opts if PAIR_KIND_MAT[b][fb] == 0]),
                                 (1, [b for b in opts if PAIR_KIND_MAT[b][fb] == 1]),
                                 (2, [b for b in opts if PAIR_KIND_MAT[b][fb] == 2])):
                if not allowed_b:
                    continue
                if len(allowed_b) == len(opts):
                    fixed_counts[k] += 1
                else:
                    bv = model.NewBoolVar(f"pk{pk}_{k}")
                    model.AddAllowedAssignments([x_var[vp]], [(b,) for b in allowed_b]).OnlyEnforceIf(bv)
                    model.AddAllowedAssignments([x_var[vp]], [(b,) for b in opts if b not in allowed_b]).OnlyEnforceIf(bv.Not())
                    pair_kind_vars[k].append(bv)

    # Exact global GC/GU/AU quotas
    for k in (0, 1, 2):
        lo = spec.low[k] - fixed_counts[k]
        hi = spec.high[k] - fixed_counts[k]
        if pair_kind_vars[k]:
            s = sum(pair_kind_vars[k])
            if lo > 0:
                model.Add(s >= lo)
            if hi < len(pair_kind_vars[k]):
                model.Add(s <= hi)
        else:
            if lo > 0 or hi < 0:
                return None

    # Exact CONSECUTIVE_* constraints around active_idx
    for b_code, lim in spec.max_consec.items():
        if lim <= 0:
            continue
        checked_starts = set()
        for p in active_sorted:
            for st in range(max(0, p - lim + 1), min(n - lim + 1, p + 1)):
                if st in checked_starts:
                    continue
                checked_starts.add(st)
                win_vars = []
                impossible = False
                for q in range(st, st + lim):
                    if q in x_var:
                        eqb = model.NewBoolVar(f"eq_{q}_{b_code}")
                        model.Add(x_var[q] == b_code).OnlyEnforceIf(eqb)
                        model.Add(x_var[q] != b_code).OnlyEnforceIf(eqb.Not())
                        win_vars.append(eqb)
                    elif base_seq[q] != b_code:
                        impossible = True
                        break
                if not impossible:
                    if win_vars:
                        model.Add(sum(win_vars) <= len(win_vars) - 1)
                    else:
                        return None

    # Cache term-score integer variables so identical active terms are shared across target & rivals!
    term_var_cache: Dict[Tuple, cp_model.IntVar] = {}

    def build_struct_score_expr(terms) -> Tuple[int, List[cp_model.IntVar]]:
        const_sum = 0
        vars_list: List[cp_model.IntVar] = []
        for kind, pos, meta in terms:
            # Restrict to variables inside active_idx; fixed positions are constant!
            free_p = []
            seen_fp = set()
            for p in pos:
                if p in active_idx and p not in seen_fp:
                    seen_fp.add(p)
                    free_p.append(p)
            if not free_p:
                vals = tuple(base_seq[p] if 0 <= p < n else 4 for p in pos)
                const_sum += int(round(SCALE * _eval_term_val(ef, kind, meta, vals, cgua_delta)))
                continue
            free_p_t = tuple(free_p)
            # Signature includes exact fixed values
            fixed_sig = tuple((idx_p, base_seq[p] if 0 <= p < n else 4) for idx_p, p in enumerate(pos) if p not in active_idx)
            # Re-check canonicalization key including meta (const_hp/const_sl)
            key = (kind, pos, round(float(meta), 6) if meta is not None else None, fixed_sig)
            tv = term_var_cache.get(key)
            if tv is None:
                # Enumerate 4^|free_p| table entries
                table = []
                nf = len(free_p_t)
                lo_v, hi_v = 10**12, -10**12
                pos_to_fi = {p: fi for fi, p in enumerate(free_p_t)}
                for code in range(1 << (2 * nf)):
                    fvals = [(code >> (2 * fi)) & 3 for fi in range(nf)]
                    full_vals = tuple(
                        fvals[pos_to_fi[p]] if p in pos_to_fi else (base_seq[p] if 0 <= p < n else 4)
                        for p in pos
                    )
                    iv = int(round(SCALE * _eval_term_val(ef, kind, meta, full_vals, cgua_delta)))
                    if iv < lo_v:
                        lo_v = iv
                    if iv > hi_v:
                        hi_v = iv
                    table.append((*fvals, iv))
                if lo_v == hi_v:
                    const_sum += lo_v
                    continue
                tv = model.NewIntVar(lo_v, hi_v, f"t{len(term_var_cache)}")
                model.AddAllowedAssignments([x_var[p] for p in free_p_t] + [tv], table)
                term_var_cache[key] = tv
            vars_list.append(tv)
        return const_sum, vars_list

    tgt_terms = _encode_struct_terms(ef, spec.pt, n, cgua_delta)
    # Build rival cuts: for each rival R, cancel identical terms (huge speedup & cleaner model!)
    tgt_key_cnt: Dict[Tuple, int] = {}
    for tm_item in tgt_terms:
        tgt_key_cnt[tm_item] = tgt_key_cnt.get(tm_item, 0) + 1

    margins = []
    # Also forbid repeating any rival's exact active pattern if unchanged? No, margin >= +1 handles it!
    for r_idx, rv_str in enumerate(rivals):
        rv_pt = parse_pair_table(rv_str)
        rv_terms = _encode_struct_terms(ef, rv_pt, n, cgua_delta)
        # Cancel identical terms between target and rival R (exact mathematical identity!)
        rv_cnt: Dict[Tuple, int] = {}
        for tm_item in rv_terms:
            rv_cnt[tm_item] = rv_cnt.get(tm_item, 0) + 1
        t_diff = []
        r_diff = []
        for k_item, c_t in tgt_key_cnt.items():
            c_r = rv_cnt.get(k_item, 0)
            if c_t > c_r:
                t_diff.extend([k_item] * (c_t - c_r))
        for k_item, c_r in rv_cnt.items():
            c_t = tgt_key_cnt.get(k_item, 0)
            if c_r > c_t:
                r_diff.extend([k_item] * (c_r - c_t))
        tc, tv = build_struct_score_expr(t_diff)
        rc, rv = build_struct_score_expr(r_diff)
        diff_expr = (tc - rc) + (sum(tv) if tv else 0) - (sum(rv) if rv else 0)
        # Strictly defeat rival R!
        model.Add(diff_expr >= min_margin)
        margins.append(diff_expr)

    # Objective: keep target helices rock-solid while beating ALL rivals!
    # Minimize Hamming distance from base_seq (and softly reward target energy margin)
    # so we don't flip unrelated pairs into weak AU/GU and wake up 49-bp distant rivals!
    if margins:
        diff_bools = []
        for p in active_sorted:
            db = model.NewBoolVar(f"df_{p}")
            model.Add(x_var[p] != base_seq[p]).OnlyEnforceIf(db)
            model.Add(x_var[p] == base_seq[p]).OnlyEnforceIf(db.Not())
            diff_bools.append(db)
        w_min = model.NewIntVar(-1000000, 1000000, "w_min")
        for m_expr in margins:
            model.Add(w_min <= m_expr)
        w_cap = model.NewIntVar(-1000000, 500, "w_cap")
        model.Add(w_cap <= w_min)
        model.Maximize(w_cap - 120 * sum(diff_bools))
    # Hint from base_seq
    for p in active_sorted:
        model.AddHint(x_var[p], base_seq[p])

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max(0.2, max_s)
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        out = list(base_seq)
        for p in active_sorted:
            out[p] = int(solver.Value(x_var[p]))
        return out
    return None


def solve_cegar_sat(
    row: dict,
    init_seqs: List[str],
    ef: ef_backend.EternaFoldLib,
    lfe_pool: Optional[LinearFoldEPool],
    seconds: float = 45.0,
    seed: int = 0,
    max_active: int = 24,
) -> dict:
    t0 = time.perf_counter()
    deadline = t0 + seconds
    rng = random.Random(seed ^ (int(row["puzzle_id"]) if str(row["puzzle_id"]).isdigit() else 0))
    is_lfe = (row.get("folder") == "LinearFoldE")
    cgua_delta = (0.4696145329 - float(ef.stack[BI["C"], BI["G"], BI["U"], BI["A"]])) if is_lfe else 0.0
    params = EFParams()
    spec = PuzzleSpec(row, params)
    folds = 0
    rivals: List[str] = []
    rival_set: Set[str] = set()

    def fold_exact(sq_str: str) -> Tuple[str, float]:
        nonlocal folds
        folds += 1
        if is_lfe:
            assert lfe_pool is not None
            ps, sc = lfe_pool.fold(sq_str)
            return ps, float(sc)
        ps, sc = ef.viterbi_fold(sq_str, exact=True)
        return ps, float(sc)

    def certify(sq_str: str) -> bool:
        if is_lfe:
            assert lfe_pool is not None
            ps, _ = lfe_pool.fold_batch([sq_str], use_cache=False)[0]
            return ps == spec.target
        if ef.cf_bin:
            return ef.contrafold_viterbi(sq_str) == spec.target
        return ef.viterbi_fold(sq_str, exact=True)[0] == spec.target

    def add_rival(ps: str) -> None:
        if ps and ps != spec.target and ps not in rival_set:
            rival_set.add(ps)
            rivals.append(ps)
            if len(rivals) > 14:
                old = rivals.pop(0)
                rival_set.discard(old)

    def est_score(sq_str: str, st_str: str) -> float:
        sc = ef.target_score(sq_str, st_str)
        if cgua_delta != 0.0:
            sc += ef_backend._count_cgua_stacks(sq_str, st_str) * cgua_delta
        return sc

    # Prefer constraint-feasible (nv==0) seed with lowest bp! (Never let nv=1 clobber nv=0!)
    start_best = None
    for raw_s in init_seqs:
        su = (raw_s or "").strip().upper().replace("T", "U")
        if not su or len(su) != spec.n or (set(su) - set("ACGU")):
            continue
        sq = [BI[c] for c in su]
        ps, sc = fold_exact(su)
        ok, nv, rs = spec.check_full(sq, ps)
        ppt = parse_pair_table(ps)
        bp, miss, extra = _bp_diff(spec.pt, ppt)
        gap = sc - est_score(su, spec.target)
        if ok and certify(su):
            rec = _make_record(spec, True, sq, 0, 0.0, [], folds, time.perf_counter() - t0, "cegar_sat:init")
            rec["folder"] = row["folder"]; rec["solver"] = "cegar_sat:init"
            return rec
        add_rival(ps)
        key = (nv, bp, round(gap, 4))
        if start_best is None or key < start_best[0]:
            start_best = (key, sq, ppt, ps, rs, miss, extra)

    if start_best is None:
        rec = _make_record(spec, False, [BI[c] for c in spec.begin], 999999, 999999.0, ["no_seed"], 0, time.perf_counter() - t0, "cegar_sat:no_seed")
        rec["folder"] = row["folder"]; rec["solver"] = "cegar_sat:no_seed"
        return rec

    best_key, cur_sq, cur_ppt, cur_ps, best_rs, cur_miss, cur_extra = start_best
    best_sq = list(cur_sq)

    def build_active_block(sq: List[int], miss, extra, radius: int, add_gc_donors: int = 0) -> Set[int]:
        active: Set[int] = set()
        seeds_p = list({i for i, j in miss} | {j for i, j in miss} | {u for u, v in extra} | {v for u, v in extra})
        for p in seeds_p:
            if 0 <= p < spec.n:
                active.add(p)
                if spec.pt[p] >= 0:
                    active.add(spec.pt[p])
                for q in range(max(0, p - radius), min(spec.n, p + radius + 1)):
                    active.add(q)
                    if spec.pt[q] >= 0 and radius >= 1:
                        active.add(spec.pt[q])
        # Optionally pull in free GC donor pairs (so tight GC=6 / GC=24 / GC=38 quotas can swap inside CP-SAT!)
        if add_gc_donors > 0:
            miss_set = set(miss)
            dons = [
                pk for pk, (a, b) in enumerate(spec.pairs)
                if pk in spec.free_pairs and pk not in spec.triloop_locked
                and PAIR_KIND_MAT[sq[a]][sq[b]] == 0 and (a, b) not in miss_set
                and a not in active and b not in active
            ]
            # Prefer interior pairs in >=2-GC stems
            stem_gc = [0] * len(spec.tm.stems)
            for pk, (a, b) in enumerate(spec.pairs):
                if PAIR_KIND_MAT[sq[a]][sq[b]] == 0:
                    stem_gc[spec.tm.stem_of_pair[pk]] += 1
            dons.sort(key=lambda pk: (stem_gc[spec.tm.stem_of_pair[pk]] >= 2, spec.tm.pair_depth_from_end[pk], rng.random()), reverse=True)
            for pk in dons[:add_gc_donors]:
                a, b = spec.pairs[pk]
                active.add(a); active.add(b)
        # Also pull in AU/GU donors if GU/AU quota is tight!
        if add_gc_donors > 0 and spec.low[2] > 0:
            aus = [pk for pk, (a, b) in enumerate(spec.pairs) if pk in spec.free_pairs and PAIR_KIND_MAT[sq[a]][sq[b]] == 1 and a not in active and b not in active]
            rng.shuffle(aus)
            for pk in aus[: min(2, add_gc_donors)]:
                a, b = spec.pairs[pk]
                active.add(a); active.add(b)
        # Trim to max_active prioritizing unlocked defect positions and their target partners
        unlocked_act = [p for p in active if not spec.locked[p]]
        if len(unlocked_act) > max_active:
            prio_set = set(seeds_p)
            unlocked_act.sort(key=lambda p: (p in prio_set or spec.pt[p] in prio_set, rng.random()), reverse=True)
            keep = set()
            for p in unlocked_act:
                if len(keep) >= max_active:
                    break
                keep.add(p)
                if spec.pt[p] >= 0 and not spec.locked[spec.pt[p]] and len(keep) < max_active:
                    keep.add(spec.pt[p])
            active = keep
        return active

    # Schedule: keep trying fresh donor subsets & rival resets until deadline!
    iters = 0
    radius = 1
    donors = 0
    # Clear multi-seed unrelated rivals so active block starts cleanly with cur_ps!
    rivals = [cur_ps] if cur_ps and cur_ps != spec.target else []
    rival_set = set(rivals)
    counts0 = spec.count_target_pairs(cur_sq)
    if counts0[0] > spec.high[0] or (counts0[0] >= spec.high[0] and any(PAIR_KIND_MAT[cur_sq[i]][cur_sq[j]] != 0 for i, j in cur_miss)):
        donors = 3
    elif any(PAIR_KIND_MAT[cur_sq[i]][cur_sq[j]] != 0 for i, j in cur_miss):
        donors = 2
    active = build_active_block(cur_sq, cur_miss, cur_extra, radius=radius, add_gc_donors=donors)
    sat_fails = 0
    total_resets = 0
    cur_margin = 1
    seen_cands: Set[str] = set()
    dup_hits = 0
    while time.perf_counter() < deadline - 0.5:
        iters += 1
        rem = deadline - time.perf_counter()
        cand = _solve_block_cegar(
            spec, cur_sq, active, rivals, ef, cgua_delta,
            max_s=min(4.0, max(0.4, rem * 0.40)),
            min_margin=cur_margin,
        )
        if cand is None:
            sat_fails += 1
            cur_margin = 1
            if sat_fails == 1 and len(rivals) > 1:
                donors = min(5, donors + 2)
                radius = 2
                active = build_active_block(best_sq, cur_miss, cur_extra, radius=radius, add_gc_donors=donors)
            elif sat_fails == 2:
                rivals = rivals[-6:]
                rival_set = set(rivals)
                donors = rng.choice((2, 3, 4, 5))
                radius = rng.choice((1, 2, 3))
                active = build_active_block(best_sq, cur_miss, cur_extra, radius=radius, add_gc_donors=donors)
            else:
                total_resets += 1
                sat_fails = 0
                # Switch to another distinct starting seed when available so we escape dead-end basins!
                rivals = [cur_ps] if cur_ps and cur_ps != spec.target else []
                rival_set = set(rivals)
                donors = rng.choice((0, 2, 3, 4, 5))
                radius = rng.choice((1, 2, 3))
                active = build_active_block(best_sq, cur_miss, cur_extra, radius=radius, add_gc_donors=donors)
                if spec.free_pairs and len(active) < max_active - 2:
                    pk_r = rng.choice(list(spec.free_pairs))
                    a_r, b_r = spec.pairs[pk_r]
                    active.add(a_r); active.add(b_r)
                if total_resets > 40:
                    break
            continue

        sat_fails = 0
        cs = _seq_to_str(cand)
        if cs in seen_cands:
            dup_hits += 1
            # Force new donor neighborhood + higher margin instead of looping on identical candidate!
            cur_margin = min(400, cur_margin + 60)
            donors = rng.choice((1, 2, 3, 4, 5))
            active = build_active_block(best_sq, cur_miss, cur_extra, radius=rng.choice((1, 2, 3)), add_gc_donors=donors)
            if spec.free_pairs and len(active) < max_active - 2:
                pk_r = rng.choice(list(spec.free_pairs))
                active.add(spec.pairs[pk_r][0]); active.add(spec.pairs[pk_r][1])
            if dup_hits > 12:
                dup_hits = 0
                cur_margin = 1
                rivals = [cur_ps] if cur_ps and cur_ps != spec.target else []
                rival_set = set(rivals)
            continue
        seen_cands.add(cs)
        ps, sc = fold_exact(cs)
        ok, nv, rs = spec.check_full(cand, ps)
        ppt = parse_pair_table(ps)
        bp, miss, extra = _bp_diff(spec.pt, ppt)
        gap = sc - est_score(cs, spec.target)
        if ok and certify(cs):
            rec = _make_record(spec, True, cand, 0, 0.0, [], folds, time.perf_counter() - t0, f"cegar_sat:it{iters}")
            rec["folder"] = row["folder"]; rec["solver"] = f"cegar_sat:it{iters}"
            return rec
        if ps in rival_set:
            cur_margin = min(400, cur_margin + 50)
            donors = min(5, donors + 1)
            active = build_active_block(cand, miss, extra, radius=2, add_gc_donors=donors)
            continue
        cur_margin = 1
        add_rival(ps)
        nk = (nv, bp, round(gap, 4))
        if nk < best_key:
            best_key, best_sq, best_rs = nk, list(cand), rs
            cur_sq, cur_ppt, cur_ps, cur_miss, cur_extra = list(cand), ppt, ps, miss, extra
            active |= build_active_block(cur_sq, miss, extra, radius=1, add_gc_donors=0)
            if len([p for p in active if not spec.locked[p]]) > max_active:
                active = build_active_block(cur_sq, miss, extra, radius=1, add_gc_donors=min(2, donors))
        else:
            active |= build_active_block(cand, miss, extra, radius=0, add_gc_donors=0)
            if len([p for p in active if not spec.locked[p]]) > max_active:
                active = build_active_block(best_sq, cur_miss, cur_extra, radius=1, add_gc_donors=rng.choice((0, 2, 3, 4)))

    rec = _make_record(spec, False, best_sq, best_key[1], best_key[2], best_rs, folds, time.perf_counter() - t0, "cegar_sat:miss")
    rec["folder"] = row["folder"]; rec["solver"] = "cegar_sat:miss"
    return rec


def main() -> int:
    ap = argparse.ArgumentParser(description="Exact Coupled-Motif CEGAR + OR-Tools CP-SAT for EF & LFE")
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", default="")
    ap.add_argument("--ids", default="")
    ap.add_argument("--folder", default="")
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--extra-jsonl", nargs="*", default=[])
    ap.add_argument("--seconds", type=float, default=45.0)
    ap.add_argument("--max-active", type=int, default=22)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.csv)))
    if args.folder:
        rows = [r for r in rows if r.get("folder") == args.folder]
    if args.puzzle_id:
        rows = [r for r in rows if str(r["puzzle_id"]) == str(args.puzzle_id)]
    elif args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if str(r["puzzle_id"]) in want]

    cli_inits = [s.strip().upper().replace("T", "U") for s in args.init_seq.split(",") if s.strip()]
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
            for s in cli_inits + extra_map.get(pid, []) + [se.get("best_feas_seq", ""), se.get("best_near_seq", "")]:
                if s and len(s) == len(r["structure"]) and s not in inits:
                    inits.append(s)
            rec = solve_cegar_sat(r, inits, ef, lfe_pool, seconds=args.seconds, seed=args.seed, max_active=args.max_active)
            if rec.get("solved"):
                solved += 1
            if out_fh:
                out_fh.write(json.dumps(rec) + "\n")
                out_fh.flush()
            if args.json:
                print(json.dumps(rec), flush=True)
            else:
                st = "SOLVED" if rec.get("solved") else "MISS  "
                print(f"[{idx:2d}/{len(rows)}] [{st}] {r['folder']:11s} {pid:>8s} L={rec['length']:4d} bp={rec['bp']:3d} gap={rec['gap']:7.3f} folds={rec['folds']:3d} {rec['elapsed_s']:5.1f}s {rec['stage']}", flush=True)

    if has_lfe:
        with LinearFoldEPool(workers=1) as pool:
            run_all(pool)
    else:
        run_all(None)

    if out_fh:
        out_fh.close()
    if not args.json:
        print(f"DONE ef_cegar_sat: {solved}/{len(rows)} in {time.perf_counter() - t_all:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
