#!/usr/bin/env python3
"""lfe_polish.py: Native LinearFoldE beam-aware solver & polisher (ZERO LLM tokens).

Portable to Sherlock using only the LINEARFOLD_E / RNANVIL_LFE binary (+ optional
ETERNAFOLD_PARAMS / RNANVIL_EFPARAMS for exact local energy guidance) and stdlib Python.

Features:
  - Persistent, batched stdin/stdout LinearFoldE worker pool (exact beam=100, sharp turns off).
  - Exact EternaFold v1 target free-energy model (0.00 diff vs LinearFoldE) giving exact
    gap = E_target - E_pred and O(1) incremental deltas for local optimization.
  - Stage A: Diverse hard-constraint-exact initializer (strategic GC/GU/AU placement,
    lock-aware half-locked pairs, EternaFold stacking DP, mismatch guards, fast 4-mer
    negative-design optimization) + optional --init-seq warm-start.
  - Stage A2: Sub-window divide-and-conquer pre-polishing for long RNAs (L >= 600).
  - Stage B: Native LinearFoldE beam-aware repair with:
      * Hard-invariant GC/AU/GU/PAIRS/CONSECUTIVE_X/lock enforcement
      * Targeted extra-pair breaking & competing-helix smashing
      * Missing-stem strengthening, orientation flips, donor GC/GU budget-preserving swaps
      * Flanking loop mismatch tuning
      * Multi-edit LNS beam-escape & disjoint-improvement batch merging
      * Elite archive + subtree crossover + restarts

Can be run as a CLI or imported (`polish_puzzle(...)`).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import re
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from ef_energy import (
    BASES,
    BI,
    CANON_MASK,
    COMP,
    EFParams,
    PAIR_BY_KIND,
    PAIR_KIND,
    PAIR_KIND_MAT,
    PAIRS,
    TargetModel,
    parse_pair_table,
)
from lfe_driver import LinearFoldEPool

_MAX_KEYS = {"GC": 0, "AUMAX": 1, "GUMAX": 2}
_MIN_KEYS = {"GCMIN": 0, "AU": 1, "GU": 2}
_NON_COMP_BASE = {
    0: (0, 1, 2),  # not pairing with A(0): A, C, G
    1: (0, 1, 3),  # not pairing with C(1): A, C, U
    2: (0, 2),     # not pairing with G(2): A, G
    3: (1, 3),     # not pairing with U(3): C, U
}
# Wait: for C(1) non-pair is A,C,U; for A(0) non-pair is A,C,G; for G(2) non-pair is A,G; for U(3) non-pair is C,U.
_COMP_SET = {
    0: (3,),       # A pairs with U
    1: (2,),       # C pairs with G
    2: (1, 3),     # G pairs with C, U
    3: (0, 2),     # U pairs with A, G
}


class PuzzleSpec:
    """Strict representation of a single-state LinearFoldE puzzle & its constraints."""

    def __init__(self, row: dict, params: EFParams):
        self.puzzle_id = str(row["puzzle_id"])
        self.title = str(row.get("title", self.puzzle_id))
        self.target = row["structure"].strip()
        self.n = len(self.target)
        self.locks = (row.get("locks") or ("o" * self.n)).strip()
        self.begin = (row.get("begin_sequence") or ("A" * self.n)).strip().upper()
        self.raw_constraints = (row.get("constraints") or "").strip()
        if len(self.locks) != self.n:
            self.locks = "o" * self.n
        if len(self.begin) != self.n:
            self.begin = "A" * self.n

        self.tm = TargetModel(self.target, params)
        self.pt = self.tm.pt
        self.pairs = self.tm.pairs
        self.n_bp = len(self.pairs)

        self.locked = [c == "x" for c in self.locks]
        self.begin_idx = [BI[c] if c in BI else 0 for c in self.begin]

        # Parse constraints strictly matching validator/check_design.py
        self.raw_rules: List[Tuple[str, int]] = []
        self.low = [0, 0, 0]                       # GC, AU, GU min
        self.high = [self.n_bp, self.n_bp, self.n_bp]  # GC, AU, GU max
        self.min_pairs = 0
        self.max_consec: Dict[int, int] = {}       # base_idx -> exclusive upper bound
        self.check_shape = False
        if self.raw_constraints:
            toks = [t.strip() for t in self.raw_constraints.split(",") if t.strip()]
            for k, v_s in zip(toks[0::2], toks[1::2]):
                iv = int(v_s)
                self.raw_rules.append((k, iv))
                if k == "SHAPE":
                    self.check_shape = True
                elif k in _MAX_KEYS:
                    kind = _MAX_KEYS[k]
                    self.high[kind] = min(self.high[kind], iv)
                elif k in _MIN_KEYS:
                    kind = _MIN_KEYS[k]
                    self.low[kind] = max(self.low[kind], iv)
                elif k == "PAIRS":
                    self.min_pairs = max(self.min_pairs, iv)
                elif k.startswith("CONSECUTIVE_") and len(k) == 13 and k[-1] in BI:
                    b = BI[k[-1]]
                    self.max_consec[b] = min(self.max_consec.get(b, 10**9), iv)
        else:
            self.check_shape = True

        # Tighten bounds using exact target pair total (when target is achieved)
        for k in range(3):
            self.high[k] = min(self.high[k], self.n_bp - sum(self.low[j] for j in range(3) if j != k))
        for k in range(3):
            self.low[k] = max(self.low[k], self.n_bp - sum(self.high[j] for j in range(3) if j != k))

        # Per-pair allowed (bi, bj) orientations considering locks
        self.allowed_pairs: List[List[Tuple[int, int]]] = []
        self.allowed_by_kind: List[List[List[Tuple[int, int]]]] = []
        self.free_pairs: List[int] = []
        self.both_free_pairs: List[int] = []
        self.fixed_counts = [0, 0, 0]
        for pk, (i, j) in enumerate(self.pairs):
            li, lj = self.locked[i], self.locked[j]
            bi0, bj0 = self.begin_idx[i], self.begin_idx[j]
            opts = [
                (a, b)
                for a, b in PAIRS
                if (not li or a == bi0) and (not lj or b == bj0)
            ]
            if not opts:
                # Impossible/non-canonical locked target pair; fall back to locked bases
                opts = [(bi0, bj0)]
            self.allowed_pairs.append(opts)
            by_k: List[List[Tuple[int, int]]] = [[], [], []]
            for a, b in opts:
                kk = PAIR_KIND_MAT[a][b]
                if kk >= 0:
                    by_k[kk].append((a, b))
            self.allowed_by_kind.append(by_k)
            if not (li and lj):
                self.free_pairs.append(pk)
                if not li and not lj:
                    self.both_free_pairs.append(pk)
            else:
                kk = PAIR_KIND_MAT[opts[0][0]][opts[0][1]]
                if kk >= 0:
                    self.fixed_counts[kk] += 1

        self.free_unpaired = [i for i in range(self.n) if self.pt[i] == -1 and not self.locked[i]]
        self.has_locks = any(self.locked)
        self.has_tight_budget = any(self.low[k] == self.high[k] for k in range(3)) or (
            self.high[0] < int(0.35 * self.n_bp)
        ) or self.low[2] > 0 or self.low[1] > int(0.5 * self.n_bp)

        # Precompute locked runs (length >= 3) so unpaired/stem bases avoid pairing with them
        self.locked_kmers_rc: Set[Tuple[int, ...]] = set()
        for klen in (4, 5):
            for i in range(self.n - klen + 1):
                if all(self.locked[i + t] for t in range(klen)):
                    # Any complementary k-mer in the RNA is dangerous
                    pass

        # Precompute triloop closing pairs (j - i - 1 == 3).
        # MATHEMATICAL THEOREM in LinearFoldE: over all 4 parent pairs x 16 mismatches,
        # the max closing margin of a triloop is AU=-0.241, GU=-0.655, GC=+2.159!
        # Therefore EVERY triloop in LinearFoldE MUST be closed by GC/CG whenever the
        # puzzle's GC budget permits it.
        self.triloop_pks: Set[int] = set()
        self.triloop_locked: Set[int] = set()
        for pk, (i, j) in enumerate(self.pairs):
            if (j - i - 1 == 3) and not self.tm.kids[i] and self.allowed_by_kind[pk][0]:
                self.triloop_pks.add(pk)
        fixed_free_tl = [pk for pk in self.triloop_pks if pk in self.free_pairs]
        # Count already-fixed GC pairs
        need_tl_gc = len(fixed_free_tl) + self.fixed_counts[0]
        if fixed_free_tl and need_tl_gc <= self.high[0] and (self.n_bp - max(self.low[0], need_tl_gc) - self.low[2]) >= self.low[1]:
            self.triloop_locked = set(fixed_free_tl)

        # Precompute pair vulnerability scores for strategic GC allocation
        self._init_pair_priorities()

    def _init_pair_priorities(self) -> None:
        self.pair_vuln = [0.0] * self.n_bp
        tm = self.tm
        for pk, (i, j) in enumerate(self.pairs):
            sid = tm.stem_of_pair[pk]
            slen = len(tm.stems[sid])
            s = 0.0
            if tm.pair_is_root_side[pk]:
                s += 3.0
            if tm.stem_exposed[sid]:
                s += 2.5
            if tm.pair_is_ml_closing[pk]:
                s += 4.5
            if tm.pair_is_end[pk]:
                s += 3.5
            if slen == 1:
                s += 6.0
            elif slen == 2:
                s += 4.0
            elif slen == 3:
                s += 2.0
            if tm.pair_is_hp_closing[pk]:
                hp_len = j - i - 1
                if hp_len == 3:
                    # Triloops have hairpin_length[3] = -3.023 in EternaFold — hardest motif
                    # to close with pure AU! Give them top priority for CG+GA on GC-capped RNAs.
                    s += 14.0
                elif hp_len == 4:
                    s += 4.0
                else:
                    s += 1.5
            # Small bonus for long-range span (helps beam=100 retain long pairs)
            s += 1.5 * math.log1p(j - i) / max(1.0, math.log1p(self.n))
            # Slightly prefer deeper pair index separation
            s -= 0.6 * min(tm.pair_depth_from_end[pk], 5)
            self.pair_vuln[pk] = s

        # Precompute contiguous unpaired runs (loop spans >= 5) for intra-loop hairpin prevention
        self.long_unp_runs: List[Tuple[int, int]] = []
        self.pos_unp_run: List[int] = [-1] * self.n
        cur = -1
        for i in range(self.n):
            if self.pt[i] == -1:
                if cur < 0:
                    cur = i
            else:
                if cur >= 0 and i - cur >= 5:
                    rid = len(self.long_unp_runs)
                    self.long_unp_runs.append((cur, i - 1))
                    for p in range(cur, i):
                        self.pos_unp_run[p] = rid
                cur = -1
        if cur >= 0 and self.n - cur >= 5:
            rid = len(self.long_unp_runs)
            self.long_unp_runs.append((cur, self.n - 1))
            for p in range(cur, self.n):
                self.pos_unp_run[p] = rid

    def count_pairs_on_pt(self, seq: Sequence[int], pt: Sequence[int]) -> List[int]:
        c = [0, 0, 0, 0]  # GC, AU, GU, ANY
        for i, j in enumerate(pt):
            if j > i:
                k = PAIR_KIND_MAT[seq[i]][seq[j]]
                if k >= 0:
                    c[k] += 1
                c[3] += 1
        return c

    def count_target_pairs(self, seq: Sequence[int]) -> List[int]:
        c = [0, 0, 0]
        for i, j in self.pairs:
            k = PAIR_KIND_MAT[seq[i]][seq[j]]
            if k >= 0:
                c[k] += 1
        return c

    def run_violations(self, seq: Sequence[int]) -> int:
        if not self.max_consec:
            return 0
        viol = 0
        for b, lim in self.max_consec.items():
            cur = 0
            best = 0
            for x in seq:
                if x == b:
                    cur += 1
                    if cur > best:
                        best = cur
                else:
                    cur = 0
            if best >= lim:
                viol += (best - lim + 1)
        return viol

    def local_run_ok(self, seq: Sequence[int], pos: int, nb: int) -> bool:
        lim = self.max_consec.get(nb)
        if lim is None:
            return True
        n = self.n
        cnt = 1
        p = pos - 1
        while p >= 0 and seq[p] == nb:
            cnt += 1
            p -= 1
        p = pos + 1
        while p < n and seq[p] == nb:
            cnt += 1
            p += 1
        return cnt < lim

    def target_budget_ok(self, counts3: Sequence[int]) -> bool:
        for k in range(3):
            if counts3[k] < self.low[k] or counts3[k] > self.high[k]:
                return False
        return True

    def check_full(self, seq: Sequence[int], pred_struct: str) -> Tuple[bool, int, List[str]]:
        """Exact validator/check_design.py parity check on a folded sequence."""
        pred_pt = parse_pair_table(pred_struct)
        reasons: List[str] = []
        n_viol = 0
        if self.check_shape and pred_pt != self.pt:
            reasons.append("SHAPE: MFE != target")
        for i in range(self.n):
            if self.locked[i] and seq[i] != self.begin_idx[i]:
                reasons.append(f"lock: position {i + 1}")
                n_viol += 1
        c = self.count_pairs_on_pt(seq, pred_pt)
        for name, val in self.raw_rules:
            if name in _MAX_KEYS:
                k = _MAX_KEYS[name]
                if c[k] > val:
                    reasons.append(f"{name}: {c[k]} > {val}")
                    n_viol += (c[k] - val)
            elif name in _MIN_KEYS:
                k = _MIN_KEYS[name]
                if c[k] < val:
                    reasons.append(f"{name}: {c[k]} < {val}")
                    n_viol += (val - c[k])
            elif name == "PAIRS":
                if c[3] < val:
                    reasons.append(f"PAIRS: {c[3]} < {val}")
                    n_viol += (val - c[3])
            elif name.startswith("CONSECUTIVE_"):
                b = BI[name[-1]]
                cur = best = 0
                for x in seq:
                    if x == b:
                        cur += 1
                        if cur > best:
                            best = cur
                    else:
                        cur = 0
                if best >= val:
                    reasons.append(f"{name}: run {best} >= {val}")
                    n_viol += (best - val + 1)
        solved = (not reasons)
        return solved, n_viol, reasons

    def pair_counts_delta_ok(self, counts3: List[int], old_k: int, new_k: int) -> bool:
        if old_k == new_k:
            return True
        if old_k >= 0 and counts3[old_k] - 1 < self.low[old_k]:
            return False
        if new_k >= 0 and counts3[new_k] + 1 > self.high[new_k]:
            return False
        return True

    def can_apply_changes(self, seq: Sequence[int], changes: Sequence[Tuple[int, int]], counts3: Optional[List[int]] = None) -> bool:
        """Check locks, target pair compatibility, pair budgets, and consecutive limits."""
        if not changes:
            return False
        c_map: Dict[int, int] = {}
        for p, nb in changes:
            if self.locked[p] and nb != self.begin_idx[p]:
                return False
            c_map[p] = nb
        # Verify canonical target pairs for every touched pair position
        touched_pairs: Set[int] = set()
        for p in c_map:
            pk = self.tm.pair_idx[p]
            if pk >= 0:
                touched_pairs.add(pk)
        if touched_pairs:
            if counts3 is None:
                c = self.count_target_pairs(seq)
            else:
                c = [counts3[0], counts3[1], counts3[2]]
            for pk in touched_pairs:
                i, j = self.pairs[pk]
                oi, oj = seq[i], seq[j]
                ni, nj = c_map.get(i, oi), c_map.get(j, oj)
                if not CANON_MASK[ni][nj]:
                    return False
                ok = PAIR_KIND_MAT[oi][oj]
                nk = PAIR_KIND_MAT[ni][nj]
                # Enforce LinearFoldE triloop theorem: never downgrade a triloop_locked GC pair!
                if pk in self.triloop_locked and ok == 0 and nk != 0:
                    return False
                if ok >= 0:
                    c[ok] -= 1
                if nk >= 0:
                    c[nk] += 1
            if not self.target_budget_ok(c):
                return False
        if self.max_consec:
            # Temporarily inspect runs around touched bases
            for p, nb in c_map.items():
                lim = self.max_consec.get(nb)
                if lim is None:
                    continue
                cnt = 1
                q = p - 1
                while q >= 0 and c_map.get(q, seq[q]) == nb:
                    cnt += 1
                    q -= 1
                q = p + 1
                while q < self.n and c_map.get(q, seq[q]) == nb:
                    cnt += 1
                    q += 1
                if cnt >= lim:
                    return False
        return True


def _generate_structured_patterns(spec: PuzzleSpec, limit: int = 12) -> List[Tuple[str, List[int]]]:
    """Fast deterministic RNA-physics patterns: alternating AU/UA stacks, layer-spread
    GC clamps (with triloop & exposed-end priority), interior GU placement, optimal
    non-canonical closing mismatches (CG/GC/GU/UG->GA, AU->UU, UA->GG), and A/U/C filler.
    """
    tm = spec.tm
    n_bp = spec.n_bp
    if n_bp == 0:
        return []
    # Respect locks & exact budgets cleanly via _allocate_pair_kinds-like deterministic layout
    roots = set(tm.kids[-1])
    out: List[Tuple[str, List[int]]] = []
    seen: Set[str] = set()
    mm_map = {
        (2, 1): (2, 0), (1, 2): (2, 0),  # GC/CG -> GA
        (0, 3): (3, 3),                  # AU -> UU
        (3, 0): (2, 2),                  # UA -> GG
        (2, 3): (2, 0), (3, 2): (2, 0),  # GU/UG -> GA
    }
    gc_target = spec.high[0]
    gu_target = spec.low[2]
    if gc_target < spec.low[0] or gc_target > spec.high[0]:
        return []
    if n_bp - gc_target - gu_target < spec.low[1]:
        gc_target = max(spec.low[0], n_bp - spec.low[1] - gu_target)
    if n_bp - gc_target - gu_target > spec.high[1]:
        gu_target = min(spec.high[2], n_bp - gc_target - spec.high[1])

    # Precompute pair list per stem and fixed counts
    free_p = [pk for pk in spec.free_pairs if len(spec.allowed_by_kind[pk][0]) and len(spec.allowed_by_kind[pk][1])]
    if len(free_p) < len(spec.free_pairs) and spec.has_locks:
        # Handle locked pairs gracefully below by falling back to allowed_by_kind
        pass

    configs = [
        (0.5, False, False, 0, 2),
        (0.5, True, True, 0, 2),
        (0.9, False, True, 0, 0),
        (0.1, True, False, 0, 2),
        (0.5, False, False, 3, 2),
        (0.5, True, True, 1, 0),
        (0.9, True, False, 0, 0),
        (0.1, False, True, 1, 2),
        (0.5, False, True, 0, 2),
        (0.5, True, False, 3, 0),
        (0.9, False, False, 1, 2),
        (0.1, True, True, 0, 0),
    ]
    for phase, outward, flip, filler_b, dangle_b in configs:
        if len(out) >= limit:
            break
        # 1) Prioritize triloops -> exposed outer clamps (2 pairs) -> layer-spread GC!
        fixed_gc = spec.fixed_counts[0]
        fixed_gu = spec.fixed_counts[2]
        triloops: List[int] = []
        clamp: List[int] = []
        layers: List[List[int]] = []
        orders: List[Tuple[bool, List[Tuple[int, int]]]] = []
        for sid, stem in enumerate(tm.stems):
            exposed = stem[0][0] in roots
            forward = outward or exposed
            order = stem if forward else list(reversed(stem))
            orders.append((forward, order))
            for depth, (i, j) in enumerate(order):
                pk = tm.pair_idx[i]
                if pk not in spec.free_pairs:
                    continue
                if tm.pair_is_hp_closing[pk] and (j - i - 1 == 3):
                    triloops.append(pk)
                elif exposed and depth < 2:
                    clamp.append(pk)
                else:
                    while len(layers) <= depth:
                        layers.append([])
                    layers[depth].append(pk)
        strong: Set[int] = set()
        for pk in triloops + clamp:
            if len(strong) + fixed_gc >= gc_target:
                break
            if spec.allowed_by_kind[pk][0]:
                strong.add(pk)
        for layer in layers:
            left = gc_target - fixed_gc - len(strong)
            if left <= 0:
                break
            avail = [pk for pk in layer if pk not in strong and spec.allowed_by_kind[pk][0]]
            m = len(avail)
            if left >= m:
                strong.update(avail)
            else:
                for idx_k, pk in enumerate(avail):
                    if int((idx_k + 1) * left / m + phase) > int(idx_k * left / m + phase):
                        strong.add(pk)
        wobble: Set[int] = set()
        if gu_target > fixed_gu:
            weak = sorted(
                (pk for pk in spec.free_pairs if pk not in strong and spec.allowed_by_kind[pk][2]),
                key=lambda pk: (tm.pair_is_end[pk], tm.pair_is_ml_closing[pk], tm.pair_is_hp_closing[pk], pk),
            )
            wobble.update(weak[: gu_target - fixed_gu])

        seq = list(spec.begin_idx)
        for forward, order in orders:
            parity = flip
            for i, j in order:
                pk = tm.pair_idx[i]
                if pk in spec.free_pairs:
                    kk = 0 if pk in strong else (2 if pk in wobble else 1)
                    opts = spec.allowed_by_kind[pk][kk] or spec.allowed_pairs[pk]
                    want = PAIR_BY_KIND[kk][int(forward ^ parity)] if kk >= 0 else opts[0]
                    seq[i], seq[j] = want if want in opts else opts[0]
                kk = PAIR_KIND_MAT[seq[i]][seq[j]]
                parity = (not parity) if kk == 1 else flip

        # Enforce exact target counts in case locks constrained some pairs
        if not spec.target_budget_ok(spec.count_target_pairs(seq)):
            seq = _ensure_target_compatible(spec, seq, random.Random(0))

        # Fill unpaired bases with filler_b, set root dangles and closing mismatches
        unused = set(spec.free_unpaired)
        for pos in unused:
            seq[pos] = filler_b
        for stem in tm.stems:
            i0, j0 = stem[0]
            il, jl = stem[-1]
            if i0 in roots and (j0 + 1) in unused:
                seq[j0 + 1] = dangle_b
                unused.discard(j0 + 1)
            for u, v in ((il, jl), (jl, il)):
                x, y = u + 1, v - 1
                if x in unused and y in unused and x != y:
                    mm = mm_map.get((seq[u], seq[v]))
                    if mm is not None:
                        seq[x], seq[y] = mm
                        unused.discard(x)
                        unused.discard(y)
        if spec.max_consec and spec.run_violations(seq) > 0:
            _repair_runs(spec, seq, random.Random(int(phase * 100)))
        s_str = _seq_to_str(seq)
        if s_str not in seen and spec.target_budget_ok(spec.count_target_pairs(seq)) and spec.run_violations(seq) == 0:
            seen.add(s_str)
            out.append((f"pat_p{phase}_o{int(outward)}_f{int(flip)}_{BASES[filler_b]}", seq))
    return out


def _seq_to_str(seq: Sequence[int]) -> str:
    return "".join(BASES[b] for b in seq)


def _str_to_seq(s: str) -> List[int]:
    return [BI[c] for c in s.strip().upper()]


def _bp_diff(pt1: Sequence[int], pt2: Sequence[int]) -> Tuple[int, List[Tuple[int, int]], List[Tuple[int, int]]]:
    missing: List[Tuple[int, int]] = []
    extra: List[Tuple[int, int]] = []
    for i, a in enumerate(pt1):
        b = pt2[i]
        if a > i and b != a:
            missing.append((i, a))
        if b > i and a != b:
            extra.append((i, b))
    return len(missing) + len(extra), missing, extra


def _rc4_code(b0: int, b1: int, b2: int, b3: int) -> Tuple[int, int, int, int]:
    return (COMP[b3], COMP[b2], COMP[b1], COMP[b0])


def _kmer_comp_hits(seq: Sequence[int], pt: Sequence[int], k: int = 4) -> Tuple[int, List[int]]:
    """Fast O(L) count of non-target WC exact k-mer reverse-complement matches."""
    n = len(seq)
    if n < k:
        return 0, []
    # Map 4-mer int (0..255) -> list of start positions
    occ: Dict[int, List[int]] = defaultdict(list)
    codes = [0] * (n - k + 1)
    rc_codes = [0] * (n - k + 1)
    mask = (1 << (2 * k)) - 1
    code = 0
    for i in range(n):
        code = ((code << 2) | seq[i]) & mask
        if i >= k - 1:
            st = i - k + 1
            codes[st] = code
            occ[code].append(st)
            # compute WC complement reversed
            rc = 0
            for t in range(k):
                rc = (rc << 2) | (3 - seq[st + k - 1 - t])
            rc_codes[st] = rc
    # Wait: BI mapping is A=0, C=1, G=2, U=3, so 3-b IS exact Watson-Crick complement!
    hits = 0
    bad_pos: List[int] = []
    seen_pairs = 0
    for st in range(n - k + 1):
        mates = occ.get(rc_codes[st])
        if not mates:
            continue
        for m in mates:
            if m <= st + k - 1:
                continue
            # Check if this is already the intended target helix
            is_target = True
            for t in range(k):
                if pt[st + t] != m + k - 1 - t:
                    is_target = False
                    break
            if not is_target:
                hits += 1
                if seen_pairs < 64:
                    bad_pos.append(st)
                    bad_pos.append(m + k - 1)
                    seen_pairs += 1
    return hits, bad_pos


def _local_rc_count(seq: Sequence[int], pt: Sequence[int], occ: Dict[int, Set[int]], pos_list: Sequence[int], k: int = 4) -> int:
    """Count non-target WC k-mer collisions involving any window covering pos_list."""
    n = len(seq)
    if n < k:
        return 0
    starts: Set[int] = set()
    for p in pos_list:
        lo = max(0, p - k + 1)
        hi = min(n - k, p)
        for s in range(lo, hi + 1):
            starts.add(s)
    hits = 0
    for st in starts:
        rc = 0
        for t in range(k):
            rc = (rc << 2) | (3 - seq[st + k - 1 - t])
        mates = occ.get(rc)
        if not mates:
            continue
        for m in mates:
            if m == st or (st <= m < st + k) or (m <= st < m + k):
                continue
            is_target = True
            for t in range(k):
                if pt[st + t] != m + k - 1 - t:
                    is_target = False
                    break
            if not is_target:
                hits += 1
    return hits


def _build_kmer_occ(seq: Sequence[int], k: int = 4) -> Dict[int, Set[int]]:
    n = len(seq)
    occ: Dict[int, Set[int]] = defaultdict(set)
    if n < k:
        return occ
    mask = (1 << (2 * k)) - 1
    code = 0
    for i in range(n):
        code = ((code << 2) | seq[i]) & mask
        if i >= k - 1:
            occ[code].add(i - k + 1)
    return occ


def _update_kmer_occ(seq: List[int], occ: Dict[int, Set[int]], changes: Sequence[Tuple[int, int]], k: int = 4) -> None:
    n = len(seq)
    if n < k:
        return
    starts: Set[int] = set()
    for p, _ in changes:
        lo = max(0, p - k + 1)
        hi = min(n - k, p)
        for s in range(lo, hi + 1):
            starts.add(s)
    for st in starts:
        old_c = 0
        for t in range(k):
            old_c = (old_c << 2) | seq[st + t]
        s_set = occ.get(old_c)
        if s_set is not None:
            s_set.discard(st)
            if not s_set:
                del occ[old_c]
    for p, nb in changes:
        seq[p] = nb
    for st in starts:
        new_c = 0
        for t in range(k):
            new_c = (new_c << 2) | seq[st + t]
        occ[new_c].add(st)


def _allocate_pair_kinds(spec: PuzzleSpec, strategy: str, rng: random.Random, gc_frac: float = 0.78) -> List[int]:
    """Assign each pair a target kind in {0=GC, 1=AU, 2=GU} obeying exact bounds & locks."""
    n_bp = spec.n_bp
    kinds = [-1] * n_bp
    counts = [0, 0, 0]

    # Fixed (both-locked) pairs first
    for pk in range(n_bp):
        if len(spec.allowed_pairs[pk]) == 1:
            a, b = spec.allowed_pairs[pk][0]
            kk = PAIR_KIND_MAT[a][b]
            kinds[pk] = kk
            if kk >= 0:
                counts[kk] += 1

    # Free/half-locked pairs
    free = list(spec.free_pairs)
    # Track which free pairs can take each kind
    can_k = [[pk for pk in free if spec.allowed_by_kind[pk][k]] for k in range(3)]
    # Determine desired GC target count
    gc_min, gc_max = spec.low[0], spec.high[0]
    au_min, au_max = spec.low[1], spec.high[1]
    gu_min, gu_max = spec.low[2], spec.high[2]

    if gc_max == n_bp:
        # Unconstrained GC: aim for diverse gc_frac (avoid monotone GC homopolymers)
        gc_goal = int(round(gc_frac * n_bp))
    else:
        gc_goal = gc_max
    gc_goal = max(gc_min, min(gc_max, gc_goal, n_bp - au_min - gu_min))
    # CRITICAL: NEVER add unneeded GU pairs! GU is much weaker than AU in EternaFold
    # (-0.141 vs +0.533) and creates spurious G-C / A-U competing helices.
    gu_goal = max(gu_min, min(gu_max, n_bp - gc_goal - au_max))
    au_goal = n_bp - gc_goal - gu_goal
    if au_goal < au_min:
        deficit = au_min - au_goal
        take_gc = min(deficit, max(0, gc_goal - gc_min))
        gc_goal -= take_gc
        deficit -= take_gc
        take_gu = min(deficit, max(0, gu_goal - gu_min))
        gu_goal -= take_gu
        au_goal = n_bp - gc_goal - gu_goal
    if au_goal > au_max:
        excess = au_goal - au_max
        add_gc = min(excess, max(0, gc_max - gc_goal))
        gc_goal += add_gc
        excess -= add_gc
        add_gu = min(excess, max(0, gu_max - gu_goal))
        gu_goal += add_gu
        au_goal = n_bp - gc_goal - gu_goal

    goals = [gc_goal, au_goal, gu_goal]

    # Half-locked pairs that allow only 1 kind are forced immediately!
    unassigned: List[int] = []
    for pk in free:
        avail_k = [k for k in range(3) if spec.allowed_by_kind[pk][k]]
        if len(avail_k) == 1:
            kk = avail_k[0]
            kinds[pk] = kk
            counts[kk] += 1
        else:
            unassigned.append(pk)

    # Order unassigned pairs by strategy for GC selection
    tm = spec.tm
    if strategy == "junction_first":
        def key_gc(pk: int) -> float:
            return spec.pair_vuln[pk] + rng.uniform(-0.35, 0.35)
    elif strategy == "short_stems_first":
        def key_gc(pk: int) -> float:
            sid = tm.stem_of_pair[pk]
            slen = len(tm.stems[sid])
            return (-slen * 2.5) + (3.0 if tm.pair_is_end[pk] else 0.0) + (2.0 if tm.pair_is_ml_closing[pk] else 0.0) + rng.uniform(-0.4, 0.4)
    elif strategy == "long_span_first":
        def key_gc(pk: int) -> float:
            i, j = spec.pairs[pk]
            return 4.0 * math.log1p(j - i) + (3.0 if tm.pair_is_ml_closing[pk] else 0.0) + (2.0 if tm.pair_is_end[pk] else 0.0) + rng.uniform(-0.5, 0.5)
    elif strategy == "stem_balanced":
        def key_gc(pk: int) -> float:
            sid = tm.stem_of_pair[pk]
            slen = len(tm.stems[sid])
            # Favor 1-2bp stems and ends equally across all stems!
            return (6.0 if slen <= 2 else 0.0) + (2.0 if tm.pair_is_end[pk] else 0.0) + (1.5 if tm.pair_is_ml_closing[pk] else 0.0) + rng.uniform(-0.8, 0.8)
    else:  # balanced_random / anti_repeat / seg_*
        def key_gc(pk: int) -> float:
            return 0.6 * spec.pair_vuln[pk] + rng.uniform(-2.5, 2.5)

    # Layer-spread tie breaking helper: guarantee 1 GC per stem before loading a 2nd GC onto any stem!
    order_gc = sorted(unassigned, key=key_gc, reverse=True)
    stem_gc = [0] * len(tm.stems)
    # Count already-assigned fixed/forced GC per stem
    for pk in range(n_bp):
        if kinds[pk] == 0:
            stem_gc[tm.stem_of_pair[pk]] += 1

    cand_gc = [pk for pk in order_gc if spec.allowed_by_kind[pk][0]]
    need_gc = max(0, goals[0] - counts[0])
    chosen_set: Set[int] = set()
    if need_gc > 0:
        if strategy in ("junction_first", "balanced_random", "stem_balanced", "anti_repeat", "seg_cu_ga", "seg_ga_cu"):
            by_stem: Dict[int, List[int]] = defaultdict(list)
            for pk in cand_gc:
                by_stem[tm.stem_of_pair[pk]].append(pk)
            rounds: List[Tuple[float, int]] = []
            for sid, pks in by_stem.items():
                pks.sort(key=key_gc, reverse=True)
                slen = len(tm.stems[sid])
                base_gc = stem_gc[sid]
                for r_idx, pk in enumerate(pks):
                    g_rank = base_gc + r_idx
                    i_p, j_p = spec.pairs[pk]
                    is_triloop = tm.pair_is_hp_closing[pk] and (j_p - i_p - 1 == 3)
                    if is_triloop and g_rank == 0:
                        pen = -14.0
                    elif g_rank == 0:
                        pen = -6.0 if slen <= 2 else (-3.5 if slen <= 4 else -1.5)
                    else:
                        pen = g_rank * (3.2 if slen <= 2 else 2.6)
                    rounds.append((spec.pair_vuln[pk] - pen + rng.uniform(-0.4, 0.4), pk))
            rounds.sort(reverse=True)
            cand_gc = [pk for _, pk in rounds]
        for pk in cand_gc:
            if counts[0] >= goals[0]:
                break
            # Check remaining unassigned count can still satisfy au_min and gu_min
            rem_after = len(unassigned) - len(chosen_set) - 1
            if (max(0, au_min - counts[1]) + max(0, gu_min - counts[2])) > rem_after:
                continue
            kinds[pk] = 0
            counts[0] += 1
            stem_gc[tm.stem_of_pair[pk]] += 1
            chosen_set.add(pk)

    # Next: satisfy GU up to goals[2], preferring DEEP INTERIOR positions of long stems!
    rem = [pk for pk in unassigned if pk not in chosen_set]
    cand_gu = [pk for pk in rem if spec.allowed_by_kind[pk][2]]
    cand_gu.sort(
        key=lambda pk: (
            tm.pair_depth_from_end[pk] * 2.5
            + min(len(tm.stems[tm.stem_of_pair[pk]]), 15) * 0.4
            - (4.0 if tm.pair_is_end[pk] else 0.0)
            - (4.0 if tm.pair_is_ml_closing[pk] else 0.0)
            - (2.5 if tm.stem_exposed[tm.stem_of_pair[pk]] else 0.0)
            + rng.uniform(-0.6, 0.6)
        ),
        reverse=True,
    )
    for pk in cand_gu:
        if counts[2] >= goals[2]:
            break
        rem_after = len(rem) - 1 - sum(1 for x in rem if x in chosen_set)
        # Wait: simpler count check
        if max(0, au_min - counts[1]) > (len(unassigned) - len(chosen_set) - 1):
            continue
        kinds[pk] = 2
        counts[2] += 1
        chosen_set.add(pk)

    # Remainder: assign AU (or fallback to whatever allowed kind fits high bounds)
    for pk in unassigned:
        if pk in chosen_set:
            continue
        if spec.allowed_by_kind[pk][1] and counts[1] < spec.high[1]:
            kinds[pk] = 1
            counts[1] += 1
        elif spec.allowed_by_kind[pk][0] and counts[0] < spec.high[0]:
            kinds[pk] = 0
            counts[0] += 1
        elif spec.allowed_by_kind[pk][2] and counts[2] < spec.high[2]:
            kinds[pk] = 2
            counts[2] += 1
        else:
            # Forced fallback if half-locked constraints tightly interacted
            avail_k = [k for k in range(3) if spec.allowed_by_kind[pk][k]]
            kk = avail_k[0]
            kinds[pk] = kk
            counts[kk] += 1

    # Rebalance if any minimum was slightly missed due to half-locked interaction
    for need_k in range(3):
        while counts[need_k] < spec.low[need_k]:
            swapped = False
            for pk in unassigned:
                cur_k = kinds[pk]
                if cur_k == need_k or counts[cur_k] <= spec.low[cur_k]:
                    continue
                if spec.allowed_by_kind[pk][need_k]:
                    counts[cur_k] -= 1
                    counts[need_k] += 1
                    kinds[pk] = need_k
                    swapped = True
                    break
            if not swapped:
                break
    return kinds


def _optimize_joint_mismatches(spec: PuzzleSpec, seq: List[int], rng: random.Random, jitter: float = 0.08) -> None:
    """Jointly optimize non-canonical closing mismatch pairs (i+1, j-1) and (p-1, q+1).

    Essential for 1x1, 2x2 internal loops (e.g. Chessboard 14325551 where CG+GA is -0.58,
    ~+0.6 to +1.0 higher than single-base greedy starts) and hairpin closing mismatches.
    """
    tm = spec.tm
    pairs_to_opt: List[Tuple[int, int]] = list(tm.mismatch_guards)
    rng.shuffle(pairs_to_opt)
    for u, v in pairs_to_opt:
        lu, lv = spec.locked[u], spec.locked[v]
        if lu and lv:
            continue
        u_opts = (seq[u],) if lu else (0, 1, 2, 3)
        v_opts = (seq[v],) if lv else (0, 1, 2, 3)
        best_uv = (seq[u], seq[v])
        best_sc = -1e18
        for bu in u_opts:
            if not lu and not spec.local_run_ok(seq, u, bu):
                continue
            for bv in v_opts:
                if CANON_MASK[bu][bv]:
                    continue
                if not lv and not spec.local_run_ok(seq, v, bv):
                    continue
                d_e = tm.local_delta(seq, ((u, bu), (v, bv)))
                # Guard check on other guards touched? Already non-canon for (u,v).
                sc = d_e + rng.uniform(-jitter, jitter)
                if sc > best_sc:
                    best_sc = sc
                    best_uv = (bu, bv)
        seq[u], seq[v] = best_uv


def _build_initial_seq(
    spec: PuzzleSpec,
    strategy: str,
    rng: random.Random,
    gc_frac: float = 0.78,
) -> List[int]:
    """Construct a strong, diverse, hard-constraint-exact initial sequence."""
    tm = spec.tm
    p = tm.p
    n = spec.n
    kinds = _allocate_pair_kinds(spec, strategy, rng, gc_frac=gc_frac)
    seq = list(spec.begin_idx)

    # First give free unpaired bases safe non-pairing defaults:
    # For long unpaired runs (>=5 nt), default uniformly to A (or C if locked U is inside)
    # so intra-loop hairpins cannot form (e.g. 13494578 15-nt hairpin loop!).
    run_base = {}
    for rid, (lo, hi) in enumerate(spec.long_unp_runs):
        lk_bases = {spec.begin_idx[p] for p in range(lo, hi + 1) if spec.locked[p]}
        if 3 in lk_bases and 2 not in lk_bases:
            run_base[rid] = 1  # C cannot pair with U or A
        else:
            run_base[rid] = 0  # A cannot pair with A, C, or G
    for pos in spec.free_unpaired:
        rid = spec.pos_unp_run[pos]
        if rid >= 0:
            seq[pos] = run_base[rid]
        elif strategy in ("seg_cu_ga", "seg_ga_cu"):
            seq[pos] = 0
        else:
            seq[pos] = rng.choice((0, 0, 1, 3))

    # Assign pair orientations stem-by-stem using EternaFold stacking + closing + diversity noise
    # PLUS online 4-mer reverse-complement anti-cross-pairing (eliminates stem-to-stem misfolds!).
    is_seg = strategy in ("seg_cu_ga", "seg_ga_cu")
    is_anti = strategy in ("anti_repeat", "balanced_random", "stem_balanced")
    seg_5p_set = (1, 3) if strategy == "seg_cu_ga" else (2, 0)
    if strategy == "anti_repeat":
        noise_amp = 2.0
    elif strategy == "balanced_random":
        noise_amp = 1.35
    elif strategy == "stem_balanced":
        noise_amp = 0.85
    else:
        noise_amp = 0.45
    used_4mers: Dict[int, int] = defaultdict(int)
    stem_order = list(range(len(tm.stems)))
    if is_anti:
        rng.shuffle(stem_order)
    for sid in stem_order:
        stem = tm.stems[sid]
        slen = len(stem)
        if strategy == "anti_repeat" and slen >= 3:
            # Pure randomized orientation guided by anti-4mer-complementarity + mild EternaFold bonus!
            for idx, (i, j) in enumerate(stem):
                pk = tm.pair_idx[i]
                opts = spec.allowed_by_kind[pk][kinds[pk]] or spec.allowed_pairs[pk]
                if len(opts) == 1:
                    seq[i], seq[j] = opts[0]
                    continue
                best_ab = opts[0]
                best_sc = -1e18
                for a, b in opts:
                    sc = rng.uniform(-1.8, 1.8)
                    if idx > 0:
                        pi, pj = stem[idx - 1]
                        sc += 0.35 * p.helix_stacking[seq[pi] * 125 + seq[pj] * 25 + a * 5 + b]
                        if seq[pi] == a:
                            sc -= 0.45
                    # Penalize 4-mer reverse-complement collision with already placed stems!
                    if idx >= 3:
                        s0, s1, s2, s3 = stem[idx - 3][0], stem[idx - 2][0], stem[idx - 1][0], i
                        t0, t1, t2, t3 = j, stem[idx - 1][1], stem[idx - 2][1], stem[idx - 3][1]
                        fwd5 = (seq[s0] << 6) | (seq[s1] << 4) | (seq[s2] << 2) | a
                        rc5 = ((3 - a) << 6) | ((3 - seq[s2]) << 4) | ((3 - seq[s1]) << 2) | (3 - seq[s0])
                        fwd3 = (b << 6) | (seq[t1] << 4) | (seq[t2] << 2) | seq[t3]
                        rc3 = ((3 - seq[t3]) << 6) | ((3 - seq[t2]) << 4) | ((3 - seq[t1]) << 2) | (3 - b)
                        sc -= 2.5 * (used_4mers.get(rc5, 0) + used_4mers.get(rc3, 0))
                        sc -= 0.8 * (used_4mers.get(fwd5, 0) + used_4mers.get(fwd3, 0))
                    if sc > best_sc:
                        best_sc = sc
                        best_ab = (a, b)
                seq[i], seq[j] = best_ab
                if idx >= 3:
                    s0, s1, s2, s3 = stem[idx - 3][0], stem[idx - 2][0], stem[idx - 1][0], i
                    t0, t1, t2, t3 = j, stem[idx - 1][1], stem[idx - 2][1], stem[idx - 3][1]
                    used_4mers[(seq[s0] << 6) | (seq[s1] << 4) | (seq[s2] << 2) | seq[s3]] += 1
                    used_4mers[(seq[t0] << 6) | (seq[t1] << 4) | (seq[t2] << 2) | seq[t3]] += 1
            continue

        opts0 = spec.allowed_by_kind[tm.pair_idx[stem[0][0]]][kinds[tm.pair_idx[stem[0][0]]]]
        if not opts0:
            opts0 = spec.allowed_pairs[tm.pair_idx[stem[0][0]]]
        dp_prev: Dict[Tuple[int, int], float] = {}
        back: List[Dict[Tuple[int, int], Tuple[int, int]]] = []
        for idx, (i, j) in enumerate(stem):
            pk = tm.pair_idx[i]
            opts = spec.allowed_by_kind[pk][kinds[pk]] or spec.allowed_pairs[pk]
            if is_seg:
                seg_opts = [(a, b) for a, b in opts if a in seg_5p_set]
                if seg_opts and (rng.random() < 0.92 or slen <= 3):
                    opts = seg_opts
            if idx == 0:
                dp_cur = {}
                for a, b in opts:
                    sc = p.base_pair[b * 5 + a] + p.helix_closing[b * 5 + a] * 0.6 + rng.uniform(-noise_amp, noise_amp)
                    dp_cur[(a, b)] = sc
                dp_prev = dp_cur
                back.append({})
            else:
                dp_cur = {}
                bp_cur = {}
                for a, b in opts:
                    best_sc = -1e18
                    best_prev = next(iter(dp_prev))
                    for (pa, pb), psc in dp_prev.items():
                        st_sc = p.helix_stacking[pa * 125 + pb * 25 + a * 5 + b] + p.base_pair[b * 5 + a]
                        if pa == a and not is_seg:
                            st_sc -= 0.14 if spec.has_tight_budget else 0.08
                        elif pa == a and is_seg:
                            st_sc -= 0.03
                        if idx == slen - 1:
                            st_sc += p.helix_closing[a * 5 + b] * 0.5
                        tot = psc + st_sc + rng.uniform(-noise_amp, noise_amp)
                        if tot > best_sc:
                            best_sc = tot
                            best_prev = (pa, pb)
                    dp_cur[(a, b)] = best_sc
                    bp_cur[(a, b)] = best_prev
                dp_prev = dp_cur
                back.append(bp_cur)
        best_last = max(dp_prev, key=dp_prev.get)
        assign = [best_last] * slen
        for idx in range(slen - 1, 0, -1):
            assign[idx - 1] = back[idx][assign[idx]]
        for (i, j), (a, b) in zip(stem, assign):
            seq[i] = a
            seq[j] = b
        for idx in range(3, slen):
            s0, s1, s2, s3 = stem[idx - 3][0], stem[idx - 2][0], stem[idx - 1][0], stem[idx][0]
            t0, t1, t2, t3 = stem[idx][1], stem[idx - 1][1], stem[idx - 2][1], stem[idx - 3][1]
            used_4mers[(seq[s0] << 6) | (seq[s1] << 4) | (seq[s2] << 2) | seq[s3]] += 1
            used_4mers[(seq[t0] << 6) | (seq[t1] << 4) | (seq[t2] << 2) | seq[t3]] += 1

    # Optimize joint closing mismatch pairs FIRST (unlocks CG+GA = -0.58, GC+GA = -0.66!)
    _optimize_joint_mismatches(spec, seq, rng, jitter=0.06 if not is_seg else 0.12)

    # Optimize remaining unpaired bases locally against exact EternaFold terms + mismatch guards,
    # keeping interior bases of long unpaired runs (>=5 nt) inert (A or C) to prevent intra-loop hairpins!
    closing_mm_pos = {u for u, v in tm.mismatch_guards} | {v for u, v in tm.mismatch_guards}
    for _pass in range(2):
        order = list(spec.free_unpaired)
        rng.shuffle(order)
        for pos in order:
            if spec.pos_unp_run[pos] >= 0 and pos not in closing_mm_pos and not spec.max_consec:
                # Only allow loop-interior bases to stay at their safe non-pairing default
                seq[pos] = run_base[spec.pos_unp_run[pos]]
                continue
            best_b = seq[pos]
            best_sc = -1e18
            for b in range(4):
                if not spec.local_run_ok(seq, pos, b):
                    continue
                d_e = tm.local_delta(seq, ((pos, b),))
                d_g = tm.guard_delta(seq, ((pos, b),))
                bias = 0.08 if b == 0 else (0.02 if b == 1 else 0.0)
                sc = d_e - 4.5 * d_g + bias + rng.uniform(-0.08, 0.08)
                if sc > best_sc:
                    best_sc = sc
                    best_b = b
            seq[pos] = best_b

    # One more joint mismatch polish after unpaired sweep
    _optimize_joint_mismatches(spec, seq, rng, jitter=0.03)

    if spec.max_consec:
        _repair_runs(spec, seq, rng)

    return seq


def _repair_runs(spec: PuzzleSpec, seq: List[int], rng: random.Random) -> None:
    counts = spec.count_target_pairs(seq)
    for _ in range(3 * spec.n):
        if spec.run_violations(seq) == 0:
            return
        fixed = False
        for b, lim in spec.max_consec.items():
            cur = 0
            for i in range(spec.n):
                if seq[i] == b:
                    cur += 1
                    if cur >= lim:
                        # Try flipping a free position inside [i - lim + 1, i]
                        span = list(range(i - lim + 1, i + 1))
                        rng.shuffle(span)
                        for p in span:
                            if spec.locked[p]:
                                continue
                            pk = spec.tm.pair_idx[p]
                            if pk < 0:
                                for nb in (0, 1, 2, 3):
                                    if nb != b and spec.local_run_ok(seq, p, nb):
                                        seq[p] = nb
                                        fixed = True
                                        break
                            else:
                                u, v = spec.pairs[pk]
                                ok = PAIR_KIND_MAT[seq[u]][seq[v]]
                                for nu, nv in spec.allowed_pairs[pk]:
                                    if (nu, nv) == (seq[u], seq[v]):
                                        continue
                                    nk = PAIR_KIND_MAT[nu][nv]
                                    if ok == nk or spec.pair_counts_delta_ok(counts, ok, nk):
                                        ch = ((u, nu), (v, nv))
                                        if spec.can_apply_changes(seq, ch, counts):
                                            seq[u], seq[v] = nu, nv
                                            counts[ok] -= 1
                                            counts[nk] += 1
                                            fixed = True
                                            break
                            if fixed:
                                break
                        cur = 0
                        if fixed:
                            break
                else:
                    cur = 0
            if fixed:
                break
        if not fixed:
            return


def _ef_fast_optimize(
    spec: PuzzleSpec,
    seq: List[int],
    rng: random.Random,
    max_steps: int = 800,
    time_budget: float = 0.5,
) -> List[int]:
    """Fast pure-Python EternaFold local score + mismatch-guard + 4-mer negative design."""
    tm = spec.tm
    n = spec.n
    seq = list(seq)
    t0 = time.perf_counter()
    counts = spec.count_target_pairs(seq)
    use_rc = n >= 12
    kmer = 5 if n >= 900 else 4
    occ = _build_kmer_occ(seq, k=kmer) if use_rc else {}

    # 1) Sweep free unpaired positions for exact mismatch guards & EternaFold loop energy
    unp = list(spec.free_unpaired)
    rng.shuffle(unp)
    for pos in unp:
        if (time.perf_counter() - t0) > time_budget * 0.45:
            break
        cur_b = seq[pos]
        cur_rc = _local_rc_count(seq, spec.pt, occ, (pos,), k=kmer) if use_rc else 0
        best_b = cur_b
        best_val = 0.0
        for nb in (0, 1, 2, 3):
            if nb == cur_b:
                continue
            if not spec.local_run_ok(seq, pos, nb):
                continue
            d_e = tm.local_delta(seq, ((pos, nb),))
            d_g = tm.guard_delta(seq, ((pos, nb),))
            d_rc = 0
            if use_rc:
                seq[pos] = nb
                new_rc = _local_rc_count(seq, spec.pt, occ, (pos,), k=kmer)
                seq[pos] = cur_b
                d_rc = new_rc - cur_rc
            val = d_e - 4.0 * d_g - 1.1 * d_rc
            if val > best_val + 1e-6:
                best_val = val
                best_b = nb
        if best_b != cur_b:
            if use_rc:
                _update_kmer_occ(seq, occ, ((pos, best_b),), k=kmer)
            else:
                seq[pos] = best_b

    # 2) Targeted stochastic negative design + orientation flips + GC/GU donor swaps
    free_p = spec.free_pairs
    for step in range(max_steps):
        if (step & 31) == 0 and (time.perf_counter() - t0) > time_budget:
            break
        r = rng.random()
        if free_p and r < 0.48:
            # Flip a single pair orientation (exact count invariant!)
            pk = rng.choice(free_p)
            i, j = spec.pairs[pk]
            cur_pair = (seq[i], seq[j])
            cur_k = PAIR_KIND_MAT[cur_pair[0]][cur_pair[1]]
            alts = [ab for ab in spec.allowed_by_kind[pk][cur_k] if ab != cur_pair]
            if not alts:
                continue
            ni, nj = rng.choice(alts)
            ch = ((i, ni), (j, nj))
            if not spec.can_apply_changes(seq, ch, counts):
                continue
            d_e = tm.local_delta(seq, ch)
            d_rc = 0
            if use_rc:
                old_rc = _local_rc_count(seq, spec.pt, occ, (i, j), k=kmer)
                seq[i], seq[j] = ni, nj
                new_rc = _local_rc_count(seq, spec.pt, occ, (i, j), k=kmer)
                seq[i], seq[j] = cur_pair
                d_rc = new_rc - old_rc
            val = d_e - 1.3 * d_rc
            if val > 1e-6:
                if use_rc:
                    _update_kmer_occ(seq, occ, ch, k=kmer)
                else:
                    seq[i], seq[j] = ni, nj
        elif free_p and r < 0.72 and len(free_p) >= 2:
            # Budget-preserving pair-kind swap (e.g., move GC to higher-value/end pair!)
            pk1 = rng.choice(free_p)
            pk2 = rng.choice(free_p)
            if pk1 == pk2:
                continue
            i1, j1 = spec.pairs[pk1]
            i2, j2 = spec.pairs[pk2]
            k1 = PAIR_KIND_MAT[seq[i1]][seq[j1]]
            k2 = PAIR_KIND_MAT[seq[i2]][seq[j2]]
            if k1 == k2 or k1 < 0 or k2 < 0:
                continue
            opts1 = spec.allowed_by_kind[pk1][k2]
            opts2 = spec.allowed_by_kind[pk2][k1]
            if not opts1 or not opts2:
                continue
            n1 = rng.choice(opts1)
            n2 = rng.choice(opts2)
            ch = ((i1, n1[0]), (j1, n1[1]), (i2, n2[0]), (j2, n2[1]))
            if not spec.can_apply_changes(seq, ch, counts):
                continue
            d_e = tm.local_delta(seq, ch)
            if d_e > 0.05:
                d_rc = 0
                if use_rc:
                    old_rc = _local_rc_count(seq, spec.pt, occ, (i1, j1, i2, j2), k=kmer)
                    saved = [(p, seq[p]) for p, _ in ch]
                    for p, nb in ch:
                        seq[p] = nb
                    new_rc = _local_rc_count(seq, spec.pt, occ, (i1, j1, i2, j2), k=kmer)
                    for p, ob in saved:
                        seq[p] = ob
                    d_rc = new_rc - old_rc
                if d_e - 0.9 * d_rc > 0.05:
                    if use_rc:
                        _update_kmer_occ(seq, occ, ch, k=kmer)
                    else:
                        for p, nb in ch:
                            seq[p] = nb
        elif unp:
            # Tune an unpaired base (break RC k-mers or guard violations or boost loop!)
            pos = rng.choice(unp)
            cur_b = seq[pos]
            nb = rng.choice((0, 1, 2, 3))
            if nb == cur_b or not spec.local_run_ok(seq, pos, nb):
                continue
            d_e = tm.local_delta(seq, ((pos, nb),))
            d_g = tm.guard_delta(seq, ((pos, nb),))
            d_rc = 0
            if use_rc:
                old_rc = _local_rc_count(seq, spec.pt, occ, (pos,), k=kmer)
                seq[pos] = nb
                new_rc = _local_rc_count(seq, spec.pt, occ, (pos,), k=kmer)
                seq[pos] = cur_b
                d_rc = new_rc - old_rc
            if d_e - 4.0 * d_g - 1.2 * d_rc > 1e-6:
                if use_rc:
                    _update_kmer_occ(seq, occ, ((pos, nb),), k=kmer)
                else:
                    seq[pos] = nb
    return seq


def _find_extra_helices(extra: Sequence[Tuple[int, int]]) -> List[List[Tuple[int, int]]]:
    """Group stacked competing extra pairs into contiguous helices (longest first)."""
    if not extra:
        return []
    eset = set(extra)
    helices: List[List[Tuple[int, int]]] = []
    for i, j in sorted(extra):
        if (i - 1, j + 1) in eset:
            continue
        h = [(i, j)]
        ci, cj = i, j
        while (ci + 1, cj - 1) in eset:
            ci += 1
            cj -= 1
            h.append((ci, cj))
        helices.append(h)
    helices.sort(key=len, reverse=True)
    return helices


def _select_subwindow_domains(spec: PuzzleSpec, min_len: int = 35, max_len: int = 240) -> List[Tuple[int, int]]:
    """Select maximal non-overlapping nested domains (i..j) for fast local pre-polishing."""
    tm = spec.tm
    domains: List[Tuple[int, int]] = []

    def dfs(node: int) -> None:
        if node != -1:
            j = spec.pt[node]
            wlen = j - node + 1
            if min_len <= wlen <= max_len:
                domains.append((node, j))
                return
        for ch in tm.kids[node]:
            dfs(ch)

    dfs(-1)
    return domains


def _prepolish_domains(
    spec: PuzzleSpec,
    seq: List[int],
    pool: LinearFoldEPool,
    deadline: float,
    rng: random.Random,
    max_rounds: int = 5,
) -> List[int]:
    """Fold and rapidly repair non-overlapping local domains on real LinearFoldE (fast!)."""
    domains = _select_subwindow_domains(spec, min_len=35, max_len=240)
    if not domains:
        return seq
    seq = list(seq)
    counts = spec.count_target_pairs(seq)
    tm = spec.tm

    # Precompute domain metadata
    dom_info = []
    for a, b in domains:
        sub_t = spec.target[a : b + 1]
        sub_pt = parse_pair_table(sub_t)
        dom_info.append((a, b, sub_t, sub_pt))

    active = list(range(len(dom_info)))
    for rnd in range(max_rounds):
        if not active or time.perf_counter() >= deadline:
            break
        sub_seqs = [_seq_to_str(seq[dom_info[idx][0] : dom_info[idx][1] + 1]) for idx in active]
        preds = pool.fold_batch(sub_seqs)
        next_active: List[int] = []
        # Collect targeted mutations for ALL failing domains at once!
        cand_lists: List[Tuple[int, List[Tuple[Tuple[int, int], ...]]]] = []
        for idx, (pred_s, _) in zip(active, preds):
            a, b, sub_t, sub_pt = dom_info[idx]
            if pred_s == sub_t:
                continue
            pred_pt = parse_pair_table(pred_s)
            bp0, missing, extra = _bp_diff(sub_pt, pred_pt)
            if bp0 == 0:
                continue
            next_active.append(idx)
            # Generate 2-4 targeted edits strictly inside [a, b]
            moves: List[Tuple[Tuple[int, int], ...]] = []
            # 1) Break extra pair touching unpaired target base
            for u, v in extra[:4]:
                gu, gv = a + u, a + v
                if sub_pt[u] == -1 and not spec.locked[gu]:
                    bad_mate = seq[gv]
                    opts = [x for x in _NON_COMP_BASE[bad_mate] if x != seq[gu] and spec.local_run_ok(seq, gu, x)]
                    if opts:
                        nb = max(opts, key=lambda x: tm.local_delta(seq, ((gu, x),)))
                        moves.append(((gu, nb),))
                if sub_pt[v] == -1 and not spec.locked[gv]:
                    bad_mate = seq[gu]
                    opts = [x for x in _NON_COMP_BASE[bad_mate] if x != seq[gv] and spec.local_run_ok(seq, gv, x)]
                    if opts:
                        nb = max(opts, key=lambda x: tm.local_delta(seq, ((gv, x),)))
                        moves.append(((gv, nb),))
            # 2) Flip missing pair orientations
            for u, v in missing[:4]:
                gu, gv = a + u, a + v
                pk = tm.pair_idx[gu]
                if pk >= 0 and pk in spec.free_pairs:
                    ck = PAIR_KIND_MAT[seq[gu]][seq[gv]]
                    alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[gu], seq[gv])]
                    if alts:
                        nu, nv = alts[0]
                        ch = ((gu, nu), (gv, nv))
                        if spec.can_apply_changes(seq, ch, counts):
                            moves.append(ch)
            # 3) Combined multi-edit (smash up to 3 defects at once!)
            combo: Dict[int, int] = {}
            for mv in moves[:3]:
                for p, nb in mv:
                    combo[p] = nb
            if len(combo) >= 2:
                c_tup = tuple(combo.items())
                if spec.can_apply_changes(seq, c_tup, counts):
                    moves.append(c_tup)
            # 4) Random flip inside a defect pair if nothing else
            if not moves and missing:
                u, v = rng.choice(missing)
                gu, gv = a + u, a + v
                pk = tm.pair_idx[gu]
                if pk >= 0:
                    ck = PAIR_KIND_MAT[seq[gu]][seq[gv]]
                    alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[gu], seq[gv])]
                    if alts:
                        nu, nv = rng.choice(alts)
                        moves.append(((gu, nu), (gv, nv)))
            if moves:
                cand_lists.append((idx, moves[:4]))

        if not cand_lists or time.perf_counter() >= deadline:
            break
        # Batch fold ALL domain candidate edits in ONE pool call!
        eval_seqs: List[str] = []
        meta: List[Tuple[int, Tuple[Tuple[int, int], ...]]] = []
        for idx, moves in cand_lists:
            a, b, _, _ = dom_info[idx]
            for mv in moves:
                saved = [(p, seq[p]) for p, _ in mv]
                for p, nb in mv:
                    seq[p] = nb
                eval_seqs.append(_seq_to_str(seq[a : b + 1]))
                meta.append((idx, mv))
                for p, ob in saved:
                    seq[p] = ob

        cand_preds = pool.fold_batch(eval_seqs)
        # Keep the single best improving move per domain
        best_per_dom: Dict[int, Tuple[int, Tuple[Tuple[int, int], ...]]] = {}
        cur_bp: Dict[int, int] = {}
        for idx, (pred_s, _) in zip(active, preds):
            a, b, sub_t, sub_pt = dom_info[idx]
            if pred_s != sub_t:
                cur_bp[idx], _, _ = _bp_diff(sub_pt, parse_pair_table(pred_s))
        for (idx, mv), (pred_s, _) in zip(meta, cand_preds):
            _, _, sub_t, sub_pt = dom_info[idx]
            bp, _, _ = _bp_diff(sub_pt, parse_pair_table(pred_s))
            if bp < cur_bp.get(idx, 10**9):
                prev = best_per_dom.get(idx)
                if prev is None or bp < prev[0]:
                    best_per_dom[idx] = (bp, mv)
        for idx, (_, mv) in best_per_dom.items():
            if spec.can_apply_changes(seq, mv, counts):
                for p, nb in mv:
                    pk = tm.pair_idx[p]
                    if pk >= 0 and (seq[p] != nb):
                        pass
                # Update counts safely
                t_pks = {tm.pair_idx[p] for p, _ in mv if tm.pair_idx[p] >= 0}
                for pk in t_pks:
                    i, j = spec.pairs[pk]
                    k0 = PAIR_KIND_MAT[seq[i]][seq[j]]
                    if k0 >= 0:
                        counts[k0] -= 1
                for p, nb in mv:
                    seq[p] = nb
                for pk in t_pks:
                    i, j = spec.pairs[pk]
                    k1 = PAIR_KIND_MAT[seq[i]][seq[j]]
                    if k1 >= 0:
                        counts[k1] += 1
        active = next_active
    return seq


def _enforce_triloop_gc(spec: PuzzleSpec, seq: List[int]) -> Tuple[List[int], int]:
    """Enforce the LinearFoldE triloop theorem on `seq`: swap every non-GC triloop
    in `spec.triloop_locked` to GC/CG + GA mismatch using deepest non-triloop GC donors.

    Returns (new_seq, n_swapped).
    """
    if not spec.triloop_locked:
        return seq, 0
    tm = spec.tm
    out = list(seq)
    counts = spec.count_target_pairs(out)
    n_swapped = 0
    need_pks = [
        pk for pk in sorted(spec.triloop_locked)
        if PAIR_KIND_MAT[out[spec.pairs[pk][0]]][out[spec.pairs[pk][1]]] != 0
    ]
    # Pick non-triloop GC donors (prefer 2-GC stems, deepest interior, longest stems!)
    stem_gc = [0] * len(tm.stems)
    for pk, (a, b) in enumerate(spec.pairs):
        if PAIR_KIND_MAT[out[a]][out[b]] == 0:
            stem_gc[tm.stem_of_pair[pk]] += 1
    donors = [
        pk for pk, (a, b) in enumerate(spec.pairs)
        if pk in spec.free_pairs
        and pk not in spec.triloop_locked
        and PAIR_KIND_MAT[out[a]][out[b]] == 0
        and spec.allowed_by_kind[pk][1]
    ]
    donors.sort(
        key=lambda pk: (
            stem_gc[tm.stem_of_pair[pk]] >= 2,
            not tm.stem_exposed[tm.stem_of_pair[pk]],
            not tm.pair_is_end[pk],
            not tm.pair_is_ml_closing[pk],
            tm.pair_depth_from_end[pk] >= 2,
            tm.pair_depth_from_end[pk],
            len(tm.stems[tm.stem_of_pair[pk]]),
            -spec.pair_vuln[pk],
        ),
        reverse=True,
    )
    d_idx = 0
    for pk in need_pks:
        i, j = spec.pairs[pk]
        cur_k = PAIR_KIND_MAT[out[i]][out[j]]
        gc_opts = spec.allowed_by_kind[pk][0]
        if not gc_opts:
            continue
        # Optimal orientation per exact LinearFoldE theorem:
        # parent UA -> CG+GA (+1.543); parent AU/CG/GC -> GC+GA (+2.076/+1.898/+2.159)!
        par_pair = (out[i - 1], out[j + 1]) if (i > 0 and j + 1 < spec.n and spec.pt[i - 1] == j + 1) else None
        want = (1, 2) if par_pair == (3, 0) else (2, 1)
        ni, nj = want if want in gc_opts else gc_opts[0]
        if counts[0] < spec.high[0] and (cur_k < 0 or counts[cur_k] > spec.low[cur_k]):
            out[i], out[j] = ni, nj
            if cur_k >= 0:
                counts[cur_k] -= 1
            counts[0] += 1
            n_swapped += 1
        elif cur_k == 1 and d_idx < len(donors):
            dpk = donors[d_idx]
            d_idx += 1
            di, dj = spec.pairs[dpk]
            du, dv = max(spec.allowed_by_kind[dpk][1], key=lambda xy: tm.local_delta(out, ((di, xy[0]), (dj, xy[1]))))
            out[i], out[j] = ni, nj
            out[di], out[dj] = du, dv
            stem_gc[tm.stem_of_pair[dpk]] -= 1
            n_swapped += 1
        elif cur_k == 2 and d_idx < len(donors):
            # Swap GU with donor GC if donor allows GU
            for j_d in range(d_idx, len(donors)):
                dpk = donors[j_d]
                if spec.allowed_by_kind[dpk][2]:
                    di, dj = spec.pairs[dpk]
                    du, dv = spec.allowed_by_kind[dpk][2][0]
                    out[i], out[j] = ni, nj
                    out[di], out[dj] = du, dv
                    donors.pop(j_d)
                    n_swapped += 1
                    break
        # Optimal inner mismatch for GC/CG triloop is ALWAYS GA!
        if not spec.locked[i + 1]:
            out[i + 1] = 2
        if not spec.locked[j - 1]:
            out[j - 1] = 0
    # Also ensure already-GC triloops have optimal orientation + GA inner mismatch!
    for pk in spec.triloop_locked:
        i, j = spec.pairs[pk]
        if PAIR_KIND_MAT[out[i]][out[j]] == 0:
            par_pair = (out[i - 1], out[j + 1]) if (i > 0 and j + 1 < spec.n and spec.pt[i - 1] == j + 1) else None
            want = (1, 2) if par_pair == (3, 0) else (2, 1)
            if want in spec.allowed_by_kind[pk][0] and (out[i], out[j]) != want:
                # Only flip if delta_E improves or leaves GA viable
                out[i], out[j] = want
            if not spec.locked[i + 1]:
                out[i + 1] = 2
            if not spec.locked[j - 1]:
                out[j - 1] = 0
    return out, n_swapped


def _ensure_target_compatible(spec: PuzzleSpec, seq: List[int], rng: random.Random) -> List[int]:
    """Repair any lock / non-canonical pair / target-budget / consecutive violations on an init seq."""
    seq = list(seq)
    if len(seq) != spec.n:
        return _build_initial_seq(spec, "junction_first", rng)
    for i in range(spec.n):
        if spec.locked[i]:
            seq[i] = spec.begin_idx[i]
    for pk, (i, j) in enumerate(spec.pairs):
        if not CANON_MASK[seq[i]][seq[j]]:
            opts = spec.allowed_pairs[pk]
            seq[i], seq[j] = opts[0]
    counts = spec.count_target_pairs(seq)
    # Fix budget excess/deficit
    for _ in range(spec.n_bp * 2 + 5):
        over = [k for k in range(3) if counts[k] > spec.high[k]]
        under = [k for k in range(3) if counts[k] < spec.low[k]]
        if not over and not under:
            break
        moved = False
        if over:
            ok = over[0]
            # Prefer converting an over-budget pair from a less vulnerable interior position
            cands = [
                pk for pk in spec.free_pairs
                if PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]] == ok
            ]
            cands.sort(key=lambda pk: spec.pair_vuln[pk])
            target_ks = under if under else [k for k in range(3) if counts[k] < spec.high[k]]
            for pk in cands:
                i, j = spec.pairs[pk]
                for nk in target_ks:
                    opts = spec.allowed_by_kind[pk][nk]
                    if opts:
                        ni, nj = max(opts, key=lambda xy: spec.tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
                        seq[i], seq[j] = ni, nj
                        counts[ok] -= 1
                        counts[nk] += 1
                        moved = True
                        break
                if moved:
                    break
        elif under:
            nk = under[0]
            cands = [
                pk for pk in spec.free_pairs
                if spec.allowed_by_kind[pk][nk]
                and PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]] != nk
                and counts[PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]]] > spec.low[PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]]]
            ]
            cands.sort(key=lambda pk: spec.pair_vuln[pk], reverse=(nk == 0))
            if cands:
                pk = cands[0]
                i, j = spec.pairs[pk]
                ok = PAIR_KIND_MAT[seq[i]][seq[j]]
                opts = spec.allowed_by_kind[pk][nk]
                ni, nj = max(opts, key=lambda xy: spec.tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
                seq[i], seq[j] = ni, nj
                counts[ok] -= 1
                counts[nk] += 1
                moved = True
        if not moved:
            break
    if spec.max_consec:
        _repair_runs(spec, seq, rng)
    return seq


def _apply_changes_copy(seq: List[int], changes: Sequence[Tuple[int, int]]) -> List[int]:
    out = list(seq)
    for p, nb in changes:
        out[p] = nb
    return out


def _generate_repair_moves(
    spec: PuzzleSpec,
    seq: List[int],
    pred_pt: List[int],
    missing: List[Tuple[int, int]],
    extra: List[Tuple[int, int]],
    n_viol: int,
    rng: random.Random,
    max_moves: int = 24,
    stagnant: int = 0,
    elite_seqs: Optional[List[List[int]]] = None,
    visited_seqs: Optional[Set[str]] = None,
) -> List[Tuple[str, List[Tuple[int, int]]]]:
    """Generate targeted beam-aware single, swap, competing-helix, and LNS moves."""
    tm = spec.tm
    counts = spec.count_target_pairs(seq)
    moves: List[Tuple[str, List[Tuple[int, int]]]] = []
    seen_sigs: Set[Tuple[Tuple[int, int], ...]] = set()
    base_str = _seq_to_str(seq)

    def add_move(tag: str, ch: Sequence[Tuple[int, int]]) -> bool:
        if not ch:
            return False
        # Deduplicate positions (last wins) & strip no-ops
        cmap: Dict[int, int] = {}
        for p, nb in ch:
            if seq[p] != nb:
                cmap[p] = nb
        if not cmap:
            return False
        norm = tuple(sorted(cmap.items()))
        if norm in seen_sigs:
            return False
        if not spec.can_apply_changes(seq, norm, counts):
            return False
        if visited_seqs is not None:
            chars = list(base_str)
            for p, nb in norm:
                chars[p] = BASES[nb]
            if "".join(chars) in visited_seqs:
                return False
        seen_sigs.add(norm)
        moves.append((tag, list(norm)))
        return True

    # Identify donor pools for invariant-preserving GC/GU swaps!
    # CRITICAL: prioritize GC donors from stems that already have >=2 GC pairs (e.g. Chessboard 14325551!)
    missing_set = set(missing)
    correct_pks = [pk for pk, (i, j) in enumerate(spec.pairs) if (i, j) not in missing_set]
    missing_pks = [tm.pair_idx[i] for i, j in missing if tm.pair_idx[i] >= 0]

    stem_gc_cnt = [0] * len(tm.stems)
    for pk, (i, j) in enumerate(spec.pairs):
        if PAIR_KIND_MAT[seq[i]][seq[j]] == 0:
            stem_gc_cnt[tm.stem_of_pair[pk]] += 1

    gc_donors = [
        pk for pk in correct_pks
        if pk in spec.free_pairs
        and PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]] == 0
        and spec.allowed_by_kind[pk][1]
    ]
    gc_donors.sort(
        key=lambda pk: (
            not (tm.pair_is_hp_closing[pk] and spec.pairs[pk][1] - spec.pairs[pk][0] - 1 == 3),
            stem_gc_cnt[tm.stem_of_pair[pk]] >= 2,
            stem_gc_cnt[tm.stem_of_pair[pk]] / max(1, len(tm.stems[tm.stem_of_pair[pk]])),
            tm.pair_depth_from_end[pk],
            -spec.pair_vuln[pk],
        ),
        reverse=True,
    )

    gu_donors = [
        pk for pk in correct_pks
        if pk in spec.free_pairs
        and PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]] == 1
        and spec.allowed_by_kind[pk][2]
    ]
    gu_donors.sort(key=lambda pk: (tm.pair_depth_from_end[pk], len(tm.stems[tm.stem_of_pair[pk]])), reverse=True)

    extra_helices = _find_extra_helices(extra)
    extra_pos_set = {u for u, v in extra} | {v for u, v in extra}
    miss_pos_set = {i for i, j in missing} | {j for i, j in missing}
    defect_pos = sorted(extra_pos_set | miss_pos_set)

    # Note: do NOT remove target GC when target_counts[0] <= high[0]!
    if n_viol > 0:
        pred_c = spec.count_pairs_on_pt(seq, pred_pt)
        if pred_c[0] > spec.high[0]:
            for u, v in extra:
                if PAIR_KIND_MAT[seq[u]][seq[v]] == 0:
                    for x, y in ((u, v), (v, u)):
                        if not spec.locked[x] and spec.pt[x] == -1:
                            for nb in _NON_COMP_BASE[seq[y]]:
                                add_move("fix_gc_extra", [(x, nb)])
                                break
                        elif tm.pair_idx[x] in spec.free_pairs and counts[0] > spec.high[0]:
                            pk = tm.pair_idx[x]
                            i, j = spec.pairs[pk]
                            if spec.allowed_by_kind[pk][1]:
                                ni, nj = spec.allowed_by_kind[pk][1][0]
                                add_move("fix_gc_to_au", [(i, ni), (j, nj)])
        if pred_c[1] < spec.low[1]:
            for pk in missing_pks[:6]:
                i, j = spec.pairs[pk]
                if PAIR_KIND_MAT[seq[i]][seq[j]] == 1:
                    alts = [xy for xy in spec.allowed_by_kind[pk][1] if xy != (seq[i], seq[j])]
                    if alts:
                        add_move("fix_au_flip", [(i, alts[0][0]), (j, alts[0][1])])

    # 2) Break exact competing extra pairs (unpaired targets first!)
    # Special fast path when miss == [] (pure extra-pair cleanup, e.g. 13494578 bp=3 -> 0!):
    # test ALL non-complementary bases + fill_loop_A / fill_loop_C on long unpaired runs!
    unp_extra_moves: List[List[Tuple[int, int]]] = []
    if not missing and extra:
        for u, v in extra:
            for x, y in ((u, v), (v, u)):
                if spec.pt[x] == -1 and not spec.locked[x]:
                    rid = spec.pos_unp_run[x]
                    if rid >= 0:
                        lo, hi = spec.long_unp_runs[rid]
                        for fill_b in (0, 1):  # A-fill, C-fill
                            ch_f = [(p, fill_b) for p in range(lo, hi + 1) if spec.pt[p] == -1 and not spec.locked[p] and seq[p] != fill_b]
                            if ch_f:
                                add_move(f"fill_loop_{BASES[fill_b]}", ch_f)
                    for nb in (0, 1, 3, 2):
                        if nb != seq[x] and not CANON_MASK[nb][seq[y]]:
                            if add_move("break_extra_unp", [(x, nb)]):
                                unp_extra_moves.append([(x, nb)])
        # Also test joint pair of first 2-3 extra breaks!
        if len(extra) >= 2:
            for fill_b in (0, 1):
                ch_all: List[Tuple[int, int]] = []
                for u, v in extra[:8]:
                    for x, y in ((u, v), (v, u)):
                        if spec.pt[x] == -1 and not spec.locked[x]:
                            nb = fill_b if not CANON_MASK[fill_b][seq[y]] else _NON_COMP_BASE[seq[y]][0]
                            ch_all.append((x, nb))
                            break
                if ch_all:
                    add_move("clean_extra_all", ch_all)

    extra_sample = list(extra)
    rng.shuffle(extra_sample)
    prio_extra: List[Tuple[int, int]] = []
    for h in extra_helices[:4]:
        prio_extra.extend(h[:3])
    for bp in extra_sample:
        if bp not in prio_extra:
            prio_extra.append(bp)

    for u, v in prio_extra:
        if len(moves) >= max_moves // 2:
            break
        for x, y in ((u, v), (v, u)):
            if spec.pt[x] == -1 and not spec.locked[x]:
                mate_b = seq[y]
                opts = [nb for nb in _NON_COMP_BASE[mate_b] if nb != seq[x] and spec.local_run_ok(seq, x, nb)]
                if opts:
                    opts.sort(key=lambda nb: tm.local_delta(seq, ((x, nb),)) - 4.0 * tm.guard_delta(seq, ((x, nb),)), reverse=True)
                    mv = [(x, opts[0])]
                    if add_move("break_extra_unp", mv):
                        unp_extra_moves.append(mv)
            elif tm.pair_idx[x] in spec.free_pairs:
                pk = tm.pair_idx[x]
                i, j = spec.pairs[pk]
                ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                if alts:
                    nu, nv = max(alts, key=lambda xy: tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
                    add_move("break_extra_flip", [(i, nu), (j, nv)])

    # 3) Missing pair flips, GC upgrades, E_target-scored donor GC/GU swaps,
    #    whole-missing-stem exact DP rebuild, and joint adjacent-loop boosts!
    miss_sample = list(missing_pks)
    rng.shuffle(miss_sample)
    miss_sample.sort(key=lambda pk: (tm.pair_is_end[pk], tm.pair_is_ml_closing[pk], spec.pair_vuln[pk]), reverse=True)
    # 3-pre) Whole-missing-stem exact E_target DP + closing mismatch optimization!
    # Huge win for open stems (13508662, 13539434, 14307328, 13824642, 14325551)!
    defect_stems = sorted(
        {tm.stem_of_pair[pk] for pk in missing_pks},
        key=lambda sid: (
            sum(1 for a, b in tm.stems[sid] if (a, b) in missing_set),
            -len(tm.stems[sid]),
        ),
        reverse=True,
    )
    for sid in defect_stems[:4]:
        if len(moves) >= max(6, max_moves // 3):
            break
        stem = tm.stems[sid]
        # Build highest-E_target orientation for this stem keeping exact pair kinds!
        ch_opt: List[Tuple[int, int]] = []
        saved_s: List[Tuple[int, int]] = []
        for i, j in stem:
            pk = tm.pair_idx[i]
            if pk not in spec.free_pairs:
                continue
            ck = PAIR_KIND_MAT[seq[i]][seq[j]]
            opts = spec.allowed_by_kind[pk][ck]
            if len(opts) >= 2:
                best_ab = max(opts, key=lambda xy: tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
                if best_ab != (seq[i], seq[j]):
                    saved_s.extend([(i, seq[i]), (j, seq[j])])
                    seq[i], seq[j] = best_ab
                    ch_opt.extend([(i, best_ab[0]), (j, best_ab[1])])
        # Also jointly optimize inner/outer closing mismatch if unpaired!
        for end_i, end_j in (stem[0], stem[-1]):
            for ui, vi in ((end_i + 1, end_j - 1), (end_i - 1, end_j + 1)):
                if 0 <= ui < vi < spec.n and spec.pt[ui] == -1 and spec.pt[vi] == -1:
                    if not spec.locked[ui] or not spec.locked[vi]:
                        u_o = (seq[ui],) if spec.locked[ui] else (0, 1, 2, 3)
                        v_o = (seq[vi],) if spec.locked[vi] else (0, 1, 2, 3)
                        best_uv = (seq[ui], seq[vi])
                        best_d = -1e18
                        for bu in u_o:
                            for bv in v_o:
                                if CANON_MASK[bu][bv]:
                                    continue
                                d = tm.local_delta(seq, ((ui, bu), (vi, bv)))
                                if d > best_d:
                                    best_d = d
                                    best_uv = (bu, bv)
                        if best_uv != (seq[ui], seq[vi]):
                            saved_s.extend([(ui, seq[ui]), (vi, seq[vi])])
                            seq[ui], seq[vi] = best_uv
                            ch_opt.extend([(ui, best_uv[0]), (vi, best_uv[1])])
        # Restore seq
        for p, ob in reversed(saved_s):
            seq[p] = ob
        if ch_opt:
            add_move("opt_miss_stem", ch_opt)

    # 3-pre2) Explicit open-stem / weak-closing boost for missing pairs
    boost_cap = max_moves // 2 if len(extra) <= 4 else max(6, max_moves // 3)
    for pk in miss_sample[:6]:
        if len(moves) >= boost_cap:
            break
        i, j = spec.pairs[pk]
        adj_unp = [q for q in (i + 1, j - 1, i - 1, j + 1) if 0 <= q < spec.n and spec.pt[q] == -1 and not spec.locked[q]]
        if i + 1 < j - 1 and spec.pt[i + 1] == -1 and spec.pt[j - 1] == -1 and (not spec.locked[i + 1] or not spec.locked[j - 1]):
            u_opts = (seq[i + 1],) if spec.locked[i + 1] else (0, 1, 2, 3)
            v_opts = (seq[j - 1],) if spec.locked[j - 1] else (0, 1, 2, 3)
            best_list = []
            for bu in u_opts:
                for bv in v_opts:
                    if CANON_MASK[bu][bv] or (bu == seq[i + 1] and bv == seq[j - 1]):
                        continue
                    de = tm.local_delta(seq, ((i + 1, bu), (j - 1, bv)))
                    best_list.append((de, bu, bv))
            best_list.sort(reverse=True)
            for de, bu, bv in best_list[:2]:
                if de > -0.25:
                    add_move("open_mm_joint", [(i + 1, bu), (j - 1, bv)])
        for q in adj_unp:
            cands = []
            for nb in (0, 1, 2, 3):
                if nb != seq[q] and spec.local_run_ok(seq, q, nb):
                    de = tm.local_delta(seq, ((q, nb),)) - 4.0 * tm.guard_delta(seq, ((q, nb),))
                    cands.append((de, nb))
            cands.sort(reverse=True)
            if cands and cands[0][0] > -0.15:
                add_move("open_adj_tune", [(q, cands[0][1])])
        for ni, nj in ((i - 1, j + 1), (i + 1, j - 1)):
            if 0 <= ni < nj < spec.n and spec.pt[ni] == nj:
                npk = tm.pair_idx[ni]
                if npk in spec.free_pairs:
                    nck = PAIR_KIND_MAT[seq[ni]][seq[nj]]
                    nalts = [xy for xy in spec.allowed_by_kind[npk][nck] if xy != (seq[ni], seq[nj])]
                    if nalts:
                        add_move("open_nbr_flip", [(ni, nalts[0][0]), (nj, nalts[0][1])])

    for pk in miss_sample:
        if len(moves) >= int(max_moves * 0.78):
            break
        i, j = spec.pairs[pk]
        if pk not in spec.free_pairs:
            continue
        ck = PAIR_KIND_MAT[seq[i]][seq[j]]
        alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
        if alts:
            nu, nv = max(alts, key=lambda xy: tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
            add_move("miss_flip", [(i, nu), (j, nv)])
        if ck != 0 and counts[0] < spec.high[0] and spec.allowed_by_kind[pk][0]:
            opts = spec.allowed_by_kind[pk][0]
            nu, nv = max(opts, key=lambda xy: tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
            add_move("miss_to_gc", [(i, nu), (j, nv)])
        elif ck == 1 and gc_donors and spec.allowed_by_kind[pk][0]:
            # Delta-E scored donor selection (prefer donating from 2-GC stems with minimal loss!)
            gc_opts = spec.allowed_by_kind[pk][0]
            nu, nv = max(gc_opts, key=lambda xy: tm.local_delta(seq, ((i, xy[0]), (j, xy[1]))))
            gain = tm.local_delta(seq, ((i, nu), (j, nv)))
            sample_d = gc_donors[: min(24, len(gc_donors))]
            scored_d = []
            for dpk in sample_d:
                if dpk == pk:
                    continue
                di, dj = spec.pairs[dpk]
                au_opts = spec.allowed_by_kind[dpk][1]
                if not au_opts:
                    continue
                du, dv = max(au_opts, key=lambda xy: tm.local_delta(seq, ((di, xy[0]), (dj, xy[1]))))
                loss = tm.local_delta(seq, ((di, du), (dj, dv)))
                bonus_2gc = 1.2 if stem_gc_cnt[tm.stem_of_pair[dpk]] >= 2 and stem_gc_cnt[tm.stem_of_pair[pk]] <= 1 else 0.0
                scored_d.append((gain + loss + bonus_2gc + rng.uniform(-0.3, 0.3), dpk, du, dv))
            scored_d.sort(reverse=True)
            for _, dpk, du, dv in scored_d[:3]:
                di, dj = spec.pairs[dpk]
                if add_move("donor_gc_swap", [(i, nu), (j, nv), (di, du), (dj, dv)]):
                    break
        if ck == 2 and gu_donors and spec.allowed_by_kind[pk][1]:
            dpk = rng.choice(gu_donors[: max(1, min(12, len(gu_donors)))])
            if dpk != pk:
                di, dj = spec.pairs[dpk]
                au_opts = spec.allowed_by_kind[pk][1]
                gu_opts = spec.allowed_by_kind[dpk][2]
                if au_opts and gu_opts:
                    nu, nv = rng.choice(au_opts)
                    du, dv = rng.choice(gu_opts)
                    add_move("donor_gu_swap", [(i, nu), (j, nv), (di, du), (dj, dv)])

    # 4) Flanking loop mismatch tuning near defect positions
    flank_pos: Set[int] = set()
    for p in defect_pos[:16]:
        for d in (-2, -1, 1, 2):
            q = p + d
            if 0 <= q < spec.n and spec.pt[q] == -1 and not spec.locked[q]:
                flank_pos.add(q)
    flank_list = list(flank_pos)
    rng.shuffle(flank_list)
    for p in flank_list[:4]:
        cur_b = seq[p]
        cands = []
        for nb in (0, 1, 2, 3):
            if nb != cur_b and spec.local_run_ok(seq, p, nb):
                sc = tm.local_delta(seq, ((p, nb),)) - 4.0 * tm.guard_delta(seq, ((p, nb),))
                cands.append((sc, nb))
        if cands:
            cands.sort(reverse=True)
            add_move("flank_tune", [(p, cands[0][1])])

    # 5) Multi-edit LNS moves (competing-helix smash + defect-stem flip + combined extra-break!)
    # 5a) Smash the longest competing extra helices!
    # Flip 2..6 target pairs along the 5' OR 3' side of each long competing helix
    # specifically picking orientations that BREAK pairing with the competing partner!
    for h in extra_helices[: max(2, 2 + (stagnant >= 1))]:
        if len(h) >= 2:
            for side in (0, 1):
                ch: List[Tuple[int, int]] = []
                for u, v in h[:6]:
                    x, y = (u, v) if side == 0 else (v, u)
                    mate_b = seq[y]
                    if spec.pt[x] == -1 and not spec.locked[x]:
                        opts = [nb for nb in _NON_COMP_BASE[mate_b] if nb != seq[x]]
                        if opts:
                            ch.append((x, rng.choice(opts)))
                    elif tm.pair_idx[x] in spec.free_pairs:
                        pk = tm.pair_idx[x]
                        i, j = spec.pairs[pk]
                        ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                        alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                        # Strongly prefer orientation that does NOT canonically pair with mate_b!
                        good = [xy for xy in alts if not CANON_MASK[xy[0] if x == i else xy[1]][mate_b]]
                        if good:
                            nu, nv = rng.choice(good)
                            ch.extend([(i, nu), (j, nv)])
                        elif alts:
                            nu, nv = rng.choice(alts)
                            ch.extend([(i, nu), (j, nv)])
                if len(ch) >= 2:
                    add_move(f"smash_helix_s{side}", ch)
            # Also try smashing both sides at once for ultra-stubborn cross-stems (like 13525646!)
            if len(h) >= 3:
                ch_both: List[Tuple[int, int]] = []
                for u, v in h[:5]:
                    for x, y in ((u, v), (v, u)):
                        if spec.pt[x] == -1 and not spec.locked[x]:
                            opts = [nb for nb in _NON_COMP_BASE[seq[y]] if nb != seq[x]]
                            if opts:
                                ch_both.append((x, rng.choice(opts)))
                                break
                        elif tm.pair_idx[x] in spec.free_pairs:
                            pk = tm.pair_idx[x]
                            i, j = spec.pairs[pk]
                            ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                            alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                            good = [xy for xy in alts if not CANON_MASK[xy[0] if x == i else xy[1]][seq[y]]]
                            if good:
                                nu, nv = rng.choice(good)
                                ch_both.extend([(i, nu), (j, nv)])
                                break
                if len(ch_both) >= 3:
                    add_move("smash_helix_both", ch_both)

    # 5b) Defect stem rebuild (simultaneously flip 2-5 pairs in a defect stem + flanking mismatches!)
    defect_stems = sorted(
        {tm.stem_of_pair[pk] for pk in missing_pks},
        key=lambda sid: sum(1 for a, b in tm.stems[sid] if (a, b) in missing_set),
        reverse=True,
    )
    for sid in defect_stems[:2]:
        stem = tm.stems[sid]
        ch = []
        # Flip 2..min(5, len(stem)) free pairs in this stem
        fp = [(i, j) for i, j in stem if tm.pair_idx[i] in spec.free_pairs]
        if fp:
            k_pick = min(len(fp), rng.randint(2, max(2, min(5, len(fp)))))
            chosen = rng.sample(fp, k_pick)
            for i, j in chosen:
                pk = tm.pair_idx[i]
                ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                if alts:
                    nu, nv = rng.choice(alts)
                    ch.extend([(i, nu), (j, nv)])
        # Also smash 1-2 extra partners outside this stem if unpaired
        for u, v in extra[:6]:
            for x, y in ((u, v), (v, u)):
                if spec.pt[x] == -1 and not spec.locked[x]:
                    opts = [nb for nb in _NON_COMP_BASE[seq[y]] if nb != seq[x]]
                    if opts:
                        ch.append((x, rng.choice(opts)))
                        break
        if ch:
            add_move("lns_defect_stem", ch)

    # 5c) Combine multiple disjoint extra breaks (both unpaired AND paired flips!) in one shot!
    # Crucial for 13494578 (5 bridged junctions) and 13525646 (many disjoint cross-bridges)!
    if len(extra) >= 2:
        combo: List[Tuple[int, int]] = []
        used_p: Set[int] = set()
        for u, v in extra[:14]:
            for x, y in ((u, v), (v, u)):
                if x in used_p:
                    continue
                if spec.pt[x] == -1 and not spec.locked[x]:
                    opts = [nb for nb in _NON_COMP_BASE[seq[y]] if nb != seq[x]]
                    if opts:
                        combo.append((x, opts[0]))
                        used_p.add(x)
                        break
                elif tm.pair_idx[x] in spec.free_pairs:
                    pk = tm.pair_idx[x]
                    i, j = spec.pairs[pk]
                    if i in used_p or j in used_p:
                        continue
                    ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                    alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                    good = [xy for xy in alts if not CANON_MASK[xy[0] if x == i else xy[1]][seq[y]]]
                    if good:
                        nu, nv = good[0]
                        combo.extend([(i, nu), (j, nv)])
                        used_p.update((i, j))
                        break
            if len(used_p) >= 12:
                break
        if len(combo) >= 2:
            add_move("all_extra_break", combo)
    if len(unp_extra_moves) >= 2:
        combo_u: List[Tuple[int, int]] = []
        for mv in unp_extra_moves[: min(6, len(unp_extra_moves))]:
            combo_u.extend(mv)
        add_move("lns_multi_break", combo_u)

    # 5d) Heavy LNS escape when stagnant!
    if stagnant >= 3:
        for _ in range(min(4, max(1, max_moves - len(moves)))):
            ch = []
            n_edits = min(max(3, stagnant), 8)
            pool_pks = list(missing_pks) if missing_pks else list(spec.free_pairs)
            # Also include neighbors of defect stems
            for p in defect_pos[:10]:
                pk = tm.pair_idx[p]
                if pk >= 0 and pk in spec.free_pairs:
                    pool_pks.append(pk)
            if pool_pks:
                for pk in rng.sample(pool_pks, min(len(pool_pks), rng.randint(2, n_edits))):
                    i, j = spec.pairs[pk]
                    ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                    alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                    if alts:
                        nu, nv = rng.choice(alts)
                        ch.extend([(i, nu), (j, nv)])
            # Random donor GC swap into a missing pair
            if missing_pks and gc_donors:
                mpk = rng.choice(missing_pks)
                if mpk in spec.free_pairs and spec.allowed_by_kind[mpk][0]:
                    dpk = rng.choice(gc_donors[: min(16, len(gc_donors))])
                    if dpk != mpk:
                        mi, mj = spec.pairs[mpk]
                        di, dj = spec.pairs[dpk]
                        if PAIR_KIND_MAT[seq[mi]][seq[mj]] == 1 and spec.allowed_by_kind[dpk][1]:
                            nu, nv = rng.choice(spec.allowed_by_kind[mpk][0])
                            du, dv = rng.choice(spec.allowed_by_kind[dpk][1])
                            ch.extend([(mi, nu), (mj, nv), (di, du), (dj, dv)])
            # Mutate 1-2 unpaired bases near defects
            if flank_list:
                for p in rng.sample(flank_list, min(len(flank_list), 2)):
                    ch.append((p, rng.choice([b for b in range(4) if b != seq[p]])))
            if ch:
                add_move("lns_heavy", ch)

    # 5e) Elite subtree crossover (transplant a defect-covering segment from another elite!)
    if elite_seqs and len(elite_seqs) >= 2 and missing:
        other = rng.choice(elite_seqs[1:])
        mi, mj = rng.choice(missing)
        # Walk up to a subtree of modest size containing (mi, mj)
        lo, hi = mi, mj
        if hi - lo <= spec.n // 2:
            ch = [(p, other[p]) for p in range(lo, hi + 1) if seq[p] != other[p]]
            if ch:
                add_move("crossover", ch)

    # Pad up to max_moves with fresh unseen defect-neighbor & multi-edit moves!
    attempts = 0
    while len(moves) < max_moves and attempts < 80 and (spec.free_pairs or spec.free_unpaired):
        attempts += 1
        if attempts > 35 and spec.free_pairs:
            # Multi-edit jump to guarantee unseen candidates
            k_j = min(len(spec.free_pairs), rng.randint(2, 5))
            ch_j: List[Tuple[int, int]] = []
            pool_pks = missing_pks if (missing_pks and rng.random() < 0.7) else spec.free_pairs
            for pk in rng.sample(pool_pks, min(len(pool_pks), k_j)):
                if pk not in spec.free_pairs:
                    continue
                i, j = spec.pairs[pk]
                ck = PAIR_KIND_MAT[seq[i]][seq[j]]
                alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
                if alts:
                    nu, nv = rng.choice(alts)
                    ch_j.extend([(i, nu), (j, nv)])
            if ch_j:
                add_move("jump_multi", ch_j)
                continue
        if defect_pos and rng.random() < 0.7:
            p = rng.choice(defect_pos)
            if spec.pt[p] == -1 and not spec.locked[p]:
                nb = rng.choice([b for b in range(4) if b != seq[p]])
                add_move("rand_unp", [(p, nb)])
                continue
            pk = tm.pair_idx[p]
            if pk < 0 or pk not in spec.free_pairs:
                pk = rng.choice(spec.free_pairs) if spec.free_pairs else -1
        else:
            pk = rng.choice(spec.free_pairs) if spec.free_pairs else -1
        if pk < 0:
            continue
        i, j = spec.pairs[pk]
        ck = PAIR_KIND_MAT[seq[i]][seq[j]]
        alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (seq[i], seq[j])]
        if alts:
            nu, nv = rng.choice(alts)
            add_move("rand_flip", [(i, nu), (j, nv)])

    return moves[:max_moves]


def _endgame_triloop_and_extra_finish(
    spec: PuzzleSpec,
    seq: List[int],
    pred_pt: List[int],
    pool: LinearFoldEPool,
    deadline: float,
    rng: random.Random,
    max_rounds: int = 8,
) -> Tuple[bool, List[int], Tuple[int, int, float], List[int], List[str]]:
    """Ultra-fast surgical endgame finisher for near-misses (bp <= 24).

    Directly targets the #1 failure mode of LinearFoldE / EternaFold-surrogate designs:
      1) Unclosed triloops (hairpin_length[3] = -3.023): upgrades/swaps them to CG+GA
         (-3.61, +0.51 stronger than UA+GG and +0.54 stronger than AU+UU), both singly
         and in bulk (closing all missing triloops in 1 fold!).
      2) Lone unpaired extra bases: tries all non-complementary bases + A/C loop fills.
      3) Weak open 1-3bp stems: tries donor_gc_swap WITH joint inner mismatch GA (-0.58)
         and parent-pair orientation flip.
    """
    tm = spec.tm
    cur = list(seq)
    ps, psc = pool.fold(_seq_to_str(cur))
    ok, nv, rs = spec.check_full(cur, ps)
    ppt = parse_pair_table(ps)
    bp, missing, extra = _bp_diff(spec.pt, ppt)
    gap = psc - tm.score(cur)
    cur_key = (nv, bp, round(gap, 4))
    if ok:
        return True, cur, cur_key, ppt, []

    visited: Set[str] = {_seq_to_str(cur)}
    for _rnd in range(max_rounds):
        if time.perf_counter() >= deadline:
            break
        counts = spec.count_target_pairs(cur)
        miss_set = set(missing)
        triloop_miss = [
            (i, j) for i, j in missing
            if (j - i - 1 == 3) and not tm.kids[i] and tm.pair_idx[i] in spec.free_pairs
        ]
        # Build donor GC pool: non-missing, non-triloop GC pairs (prefer 2-GC stems, deepest interior!)
        stem_gc = [0] * len(tm.stems)
        for pk, (a, b) in enumerate(spec.pairs):
            if PAIR_KIND_MAT[cur[a]][cur[b]] == 0:
                stem_gc[tm.stem_of_pair[pk]] += 1
        donors = [
            pk for pk, (a, b) in enumerate(spec.pairs)
            if (a, b) not in miss_set
            and pk in spec.free_pairs
            and PAIR_KIND_MAT[cur[a]][cur[b]] == 0
            and not (tm.pair_is_hp_closing[pk] and b - a - 1 == 3)
            and spec.allowed_by_kind[pk][1]
        ]
        donors.sort(
            key=lambda pk: (
                stem_gc[tm.stem_of_pair[pk]] >= 2,
                len(tm.stems[tm.stem_of_pair[pk]]),
                tm.pair_depth_from_end[pk],
                -spec.pair_vuln[pk],
            ),
            reverse=True,
        )

        moves: List[Tuple[str, List[Tuple[int, int]]]] = []
        seen_ch: Set[Tuple[Tuple[int, int], ...]] = set()

        def push(tag: str, ch: Sequence[Tuple[int, int]]) -> bool:
            cmap = {p: nb for p, nb in ch if cur[p] != nb}
            if not cmap:
                return False
            norm = tuple(sorted(cmap.items()))
            if norm in seen_ch or not spec.can_apply_changes(cur, norm, counts):
                return False
            chars = list(_seq_to_str(cur))
            for p, nb in norm:
                chars[p] = BASES[nb]
            s_new = "".join(chars)
            if s_new in visited:
                return False
            seen_ch.add(norm)
            visited.add(s_new)
            moves.append((tag, list(norm)))
            return True

        # A) Bulk triloop CG+GA upgrade (fixes ALL open triloops in 1 single fold!)
        if triloop_miss:
            bulk_ch: List[Tuple[int, int]] = []
            used_don: Set[int] = set()
            free_gc_cap = max(0, spec.high[0] - counts[0])
            don_idx = 0
            for i, j in triloop_miss:
                pk = tm.pair_idx[i]
                cur_k = PAIR_KIND_MAT[cur[i]][cur[j]]
                ch_one: List[Tuple[int, int]] = []
                # Prefer CG (1,2) + GA (2,0) if allowed!
                cg_opts = spec.allowed_by_kind[pk][0]
                want_cg = (1, 2) if (1, 2) in cg_opts else (cg_opts[0] if cg_opts else None)
                if cur_k == 0 and want_cg:
                    # Already GC/CG -> flip to CG + set inner (i+1,j-1) = GA!
                    ch_one.extend([(i, want_cg[0]), (j, want_cg[1])])
                elif want_cg and free_gc_cap > 0 and counts[1] > spec.low[1]:
                    ch_one.extend([(i, want_cg[0]), (j, want_cg[1])])
                    free_gc_cap -= 1
                elif want_cg and cur_k == 1 and don_idx < len(donors):
                    while don_idx < len(donors) and donors[don_idx] in used_don:
                        don_idx += 1
                    if don_idx < len(donors):
                        dpk = donors[don_idx]
                        used_don.add(dpk)
                        di, dj = spec.pairs[dpk]
                        du, dv = max(spec.allowed_by_kind[dpk][1], key=lambda xy: tm.local_delta(cur, ((di, xy[0]), (dj, xy[1]))))
                        ch_one.extend([(i, want_cg[0]), (j, want_cg[1]), (di, du), (dj, dv)])
                elif cur_k == 1:
                    # No donor left -> flip UA/AU + best mismatch
                    alts = [xy for xy in spec.allowed_by_kind[pk][1] if xy != (cur[i], cur[j])]
                    if alts:
                        ch_one.extend([(i, alts[0][0]), (j, alts[0][1])])
                # Always set inner mismatch to optimal non-canon pair (GA for CG/GC, GG for UA, UU for AU)!
                bi_new = dict(ch_one).get(i, cur[i])
                bj_new = dict(ch_one).get(j, cur[j])
                mm = (2, 0) if (bi_new, bj_new) in ((1, 2), (2, 1)) else ((2, 2) if (bi_new, bj_new) == (3, 0) else (3, 3))
                if not spec.locked[i + 1]:
                    ch_one.append((i + 1, mm[0]))
                if not spec.locked[j - 1]:
                    ch_one.append((j - 1, mm[1]))
                if ch_one:
                    push("eg_triloop_cgga", ch_one)
                    bulk_ch.extend(ch_one)
                    # Also try flipping parent pair (i-1, j+1) together!
                    if i > 0 and j + 1 < spec.n and spec.pt[i - 1] == j + 1:
                        ppk = tm.pair_idx[i - 1]
                        if ppk in spec.free_pairs:
                            pck = PAIR_KIND_MAT[cur[i - 1]][cur[j + 1]]
                            palts = [xy for xy in spec.allowed_by_kind[ppk][pck] if xy != (cur[i - 1], cur[j + 1])]
                            if palts:
                                push("eg_triloop_par", ch_one + [(i - 1, palts[0][0]), (j + 1, palts[0][1])])
            if len(triloop_miss) >= 2 and bulk_ch:
                push("eg_triloop_bulk", bulk_ch)

        # B) For ALL other missing pairs (up to 8): donor GC+GA swap, flip, & joint mismatch!
        for i, j in missing[:8]:
            pk = tm.pair_idx[i]
            if pk < 0:
                continue
            # Joint inner mismatch (GA, GG, UU)
            if i + 1 < j - 1 and spec.pt[i + 1] == -1 and spec.pt[j - 1] == -1:
                for mu, mv in ((2, 0), (3, 3), (2, 2), (1, 0), (1, 3)):
                    ch_m = []
                    if not spec.locked[i + 1]:
                        ch_m.append((i + 1, mu))
                    if not spec.locked[j - 1]:
                        ch_m.append((j - 1, mv))
                    if ch_m:
                        push("eg_mm", ch_m)
            # Joint outer mismatch (i-1, j+1)
            if i > 0 and j + 1 < spec.n and spec.pt[i - 1] == -1 and spec.pt[j + 1] == -1:
                for mu, mv in ((2, 0), (0, 2), (3, 3), (2, 2)):
                    ch_m = []
                    if not spec.locked[i - 1]:
                        ch_m.append((i - 1, mu))
                    if not spec.locked[j + 1]:
                        ch_m.append((j + 1, mv))
                    if ch_m:
                        push("eg_outer_mm", ch_m)
            if pk not in spec.free_pairs:
                continue
            cur_k = PAIR_KIND_MAT[cur[i]][cur[j]]
            gc_opts = spec.allowed_by_kind[pk][0]
            if cur_k == 1 and gc_opts and donors:
                want_cg = (1, 2) if (1, 2) in gc_opts else gc_opts[0]
                for dpk in donors[:3]:
                    if dpk == pk:
                        continue
                    di, dj = spec.pairs[dpk]
                    du, dv = max(spec.allowed_by_kind[dpk][1], key=lambda xy: tm.local_delta(cur, ((di, xy[0]), (dj, xy[1]))))
                    ch_d = [(i, want_cg[0]), (j, want_cg[1]), (di, du), (dj, dv)]
                    if i + 1 < j - 1 and spec.pt[i + 1] == -1 and spec.pt[j - 1] == -1:
                        if not spec.locked[i + 1]:
                            ch_d.append((i + 1, 2))
                        if not spec.locked[j - 1]:
                            ch_d.append((j - 1, 0))
                    push("eg_gcga_swap", ch_d)
            # Orientation flip + parent flip
            alts = [xy for xy in spec.allowed_by_kind[pk][cur_k] if xy != (cur[i], cur[j])]
            if alts:
                push("eg_flip", [(i, alts[0][0]), (j, alts[0][1])])
                if i > 0 and j + 1 < spec.n and spec.pt[i - 1] == j + 1:
                    ppk = tm.pair_idx[i - 1]
                    if ppk in spec.free_pairs:
                        pck = PAIR_KIND_MAT[cur[i - 1]][cur[j + 1]]
                        palts = [xy for xy in spec.allowed_by_kind[ppk][pck] if xy != (cur[i - 1], cur[j + 1])]
                        if palts:
                            push("eg_flip_par", [(i, alts[0][0]), (j, alts[0][1]), (i - 1, palts[0][0]), (j + 1, palts[0][1])])

        # C) Extra pair cleanup (all non-comp bases on free unpaired endpoints + loop fill A/C!)
        for u, v in extra[:6]:
            for x, y in ((u, v), (v, u)):
                if spec.pt[x] == -1 and not spec.locked[x]:
                    for nb in (0, 1, 3, 2):
                        if nb != cur[x] and not CANON_MASK[nb][cur[y]]:
                            push("eg_extra_unp", [(x, nb)])
                    rid = spec.pos_unp_run[x]
                    if rid >= 0:
                        lo, hi = spec.long_unp_runs[rid]
                        for fb in (0, 1):
                            push(f"eg_fill_{BASES[fb]}", [(p, fb) for p in range(lo, hi + 1) if spec.pt[p] == -1 and not spec.locked[p]])
                elif tm.pair_idx[x] in spec.free_pairs:
                    pk = tm.pair_idx[x]
                    a, b = spec.pairs[pk]
                    ck = PAIR_KIND_MAT[cur[a]][cur[b]]
                    alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (cur[a], cur[b])]
                    if alts:
                        push("eg_extra_flip", [(a, alts[0][0]), (b, alts[0][1])])

        if not moves:
            break
        # Evaluate in batches (keep fast!)
        cand_seqs = [_apply_changes_copy(cur, ch) for _, ch in moves]
        preds = pool.fold_batch([_seq_to_str(s) for s in cand_seqs])
        improving = []
        for (tag, ch), sq, (p_s, p_sc) in zip(moves, cand_seqs, preds):
            ok_c, nv_c, rs_c = spec.check_full(sq, p_s)
            ppt_c = parse_pair_table(p_s)
            bp_c, _, _ = _bp_diff(spec.pt, ppt_c)
            gap_c = p_sc - tm.score(sq)
            if ok_c:
                return True, sq, (0, 0, 0.0), ppt_c, []
            k_c = (nv_c, bp_c, round(gap_c, 4))
            if k_c < cur_key:
                improving.append((k_c, ch, sq, ppt_c, rs_c))
        if not improving:
            break
        improving.sort(key=lambda x: x[0])
        # Try merging disjoint improvements if >= 2!
        best_k, _, best_sq, best_ppt, best_rs = improving[0]
        if len(improving) >= 2 and time.perf_counter() < deadline:
            used_p: Set[int] = set()
            merged: List[Tuple[int, int]] = []
            nm = 0
            for _, ch, *_ in improving:
                ps_set = {p for p, _ in ch}
                if not (ps_set & used_p):
                    used_p |= ps_set
                    merged.extend(ch)
                    nm += 1
                    if nm >= 10:
                        break
            if nm >= 2 and spec.can_apply_changes(cur, merged):
                msq = _apply_changes_copy(cur, merged)
                mp_s, mp_sc = pool.fold(_seq_to_str(msq))
                mok, mnv, mrs = spec.check_full(msq, mp_s)
                mppt = parse_pair_table(mp_s)
                mbp, _, _ = _bp_diff(spec.pt, mppt)
                mgap = mp_sc - tm.score(msq)
                if mok:
                    return True, msq, (0, 0, 0.0), mppt, []
                mk = (mnv, mbp, round(mgap, 4))
                if mk < best_k:
                    best_k, best_sq, best_ppt, best_rs = mk, msq, mppt, mrs
        cur, cur_key, ppt, rs = best_sq, best_k, best_ppt, best_rs
        _, missing, extra = _bp_diff(spec.pt, ppt)
    return False, cur, cur_key, ppt, rs


def _make_record(
    spec: PuzzleSpec,
    solved: bool,
    seq: List[int],
    bp: int,
    gap: float,
    reasons: List[str],
    evals: int,
    elapsed: float,
    stage: str,
) -> dict:
    return {
        "puzzle_id": spec.puzzle_id,
        "title": spec.title,
        "folder": "LinearFoldE",
        "length": spec.n,
        "solved": bool(solved),
        "sequence": _seq_to_str(seq) if seq else "",
        "bp": int(bp),
        "gap": round(float(gap), 4),
        "reasons": reasons[:5],
        "folds": int(evals),
        "elapsed_s": round(elapsed, 3),
        "stage": stage,
    }


def _build_bulge_layout_inits(spec: PuzzleSpec, rng: random.Random, limit: int = 4) -> List[Tuple[str, List[int]]]:
    """Port of ef_long900's bulge-branch layout (G-U-G on single-bulge arms, unbroken C
    on the opposite arm, exposed-end reversal, U-U leaf cap on bulged tips) paired with
    exact EternaFold stacking+bulge DP quota packing, scored natively by LinearFoldE.
    """
    tm = spec.tm
    pt = spec.pt
    n = spec.n
    if spec.n_bp == 0:
        return []

    # Build maximal single-child chains (exact port of ef_long900)
    chains: List[List[int]] = []
    groups: Dict[int, List[int]] = {}
    for par, kids in tm.kids.items():
        if par != -1 and len(kids) == 1:
            continue
        for ch in kids:
            chain = [ch]
            while len(tm.kids[chain[-1]]) == 1:
                chain.append(tm.kids[chain[-1]][0])
            chains.append(chain)
            for node in chain:
                groups[node] = chain

    # Construct base layout (GC-first, bulge-aware) respecting locks
    s = [0] * n
    for i in range(n):
        if spec.locked[i]:
            s[i] = spec.begin_idx[i]

    def set_if_free(pos: int, b: int) -> None:
        if 0 <= pos < n and not spec.locked[pos]:
            s[pos] = b

    def set_pair_if_allowed(i: int, a: int, b: int) -> None:
        j = pt[i]
        pk = tm.pair_idx[i]
        if pk < 0:
            return
        if (a, b) in spec.allowed_pairs[pk]:
            s[i], s[j] = a, b
        elif spec.allowed_by_kind[pk][0]:
            s[i], s[j] = spec.allowed_by_kind[pk][0][0]
        else:
            s[i], s[j] = spec.allowed_pairs[pk][0]

    tips: List[int] = []
    bulged = False
    for chain in chains:
        first, tip = chain[0], chain[-1]
        leaf = not tm.kids[tip]
        segments: List[List[int]] = [[first]]
        for i, u in zip(chain, chain[1:]):
            left, right = u - i - 1, pt[i] - pt[u] - 1
            if left + right <= 1:
                segments[-1].append(u)
            else:
                if left and right:
                    set_if_free(i + 1, 2)  # G
                    if right > 1:
                        set_if_free(pt[u] + 1, 2)  # G
                segments.append([u])
        for seg in segments:
            a, b = seg[0], seg[-1]
            nl = b - a + 1 - len(seg)
            nr = pt[a] - pt[b] + 1 - len(seg)
            if nl + nr:
                # G-U-G on the interrupted arm, unbroken C on the other arm!
                bulged = True
                w_a, w_b = (2, 1) if nl >= nr else (1, 2)  # GC vs CG
                for i in seg:
                    set_pair_if_allowed(i, w_a, w_b)
                for i, u in zip(seg, seg[1:]):
                    if i + 1 < u:
                        set_if_free(i + 1, 3 if nl >= nr else 0)  # U if nl>=nr else A
                    if pt[u] + 1 < pt[i]:
                        set_if_free(pt[i] - 1, 3 if nr > nl else 0)
                if len(seg) > 2:
                    if a == first and tm.parent.get(first, -1) != -1:
                        set_pair_if_allowed(a, w_b, w_a)  # reverse exposed end
                    elif b == tip and not leaf:
                        set_pair_if_allowed(b, 1, 2)  # CG
            elif b == tip and leaf:
                for z, i in enumerate(seg):
                    if z % 2:
                        set_pair_if_allowed(i, 1, 2)  # CG
                    else:
                        set_pair_if_allowed(i, 2, 1)  # GC
                if len(seg) >= 3:
                    tips.append(b)
            else:
                for i in seg:
                    set_pair_if_allowed(i, 1, 2)  # CG
        if leaf:
            if segments[-1][-1] - segments[-1][0] >= len(segments[-1]):
                # U-U cap prevents G stealing C from uninterrupted bulge arm
                set_if_free(tip + 1, 3)
                set_if_free(pt[tip] - 1, 3)
            elif (pt[tip] - tip - 1) == 3:
                # Triloop theorem: GA mismatch with GC/CG closing pair!
                set_if_free(tip + 1, 2)
                set_if_free(pt[tip] - 1, 0)
            else:
                set_if_free(tip + 1, 2)  # G
            continue
        children = tm.kids[tip]
        if len(chain) <= 2 and children[0] > tip + 1:
            set_if_free(tip + 1, 2)
        for u, v in zip(children, children[1:] + [pt[tip]]):
            gap = v - pt[u] - 1
            if gap == 2:
                set_if_free(pt[u] + 1, 2)
        if children[0] == tip + 3:
            set_if_free(tip + 1, 2)

    # Exact EternaFold v1 stacking+bulge DP packer for a contiguous stack
    p = tm.p

    def _pack_stack_dp(sq: List[int], stack: List[int], add_au: int, add_gu: int) -> None:
        if add_au + add_gu <= 0 or not stack:
            return
        chain = groups[stack[0]]
        first, last = stack[0], stack[-1]
        at = chain.index(first)
        before = chain[at - 1] if at > 0 else None
        after = tm.kids[last][0] if len(tm.kids[last]) == 1 else None

        def bulge_bonus(a: int, b: int, pa_t: Tuple[int, int], pb_t: Tuple[int, int]) -> Tuple[float, Tuple[Tuple[int, int], ...]]:
            left, right = b - a - 1, pt[a] - pt[b] - 1
            if left + right != 1:
                return 0.0, ()
            site = (a + 1) if left else (pt[b] + 1)
            if spec.locked[site]:
                bx = sq[site]
                sc_b = (
                    p.cache_single[left][right]
                    + p.bulge_0x1[bx]
                    + p.junction_B(pa_t[0], sq[a + 1] if left else pb_t[0], sq[pt[a] - 1] if right else pb_t[1], pa_t[1])
                    + p.junction_B(pb_t[1], sq[pt[b] + 1] if right else pa_t[1], sq[b - 1] if left else pa_t[0], pb_t[0])
                )
                return sc_b, ()
            best_sc = -1e18
            best_bx = 0
            for bx in range(4):
                l_in = bx if left else pb_t[0]
                r_in = bx if right else pb_t[1]
                sc_b = (
                    p.cache_single[left][right]
                    + p.bulge_0x1[bx]
                    + p.junction_B(pa_t[0], l_in, r_in, pa_t[1])
                    + p.junction_B(pb_t[1], r_in, l_in, pb_t[0])
                )
                if sc_b > best_sc:
                    best_sc = sc_b
                    best_bx = bx
            return best_sc, ((site, best_bx),)

        prev: Dict[Tuple[int, int, Optional[Tuple[int, int]]], Tuple[float, Tuple[Tuple[int, int], ...]]] = {
            (0, 0, None): (0.0, ())
        }
        k_len = len(stack)
        for k, i in enumerate(stack):
            j = pt[i]
            pk = tm.pair_idx[i]
            is_tl = pk in spec.triloop_locked
            opts = spec.allowed_pairs[pk]
            if is_tl and spec.allowed_by_kind[pk][0]:
                opts = spec.allowed_by_kind[pk][0]
            nxt: Dict[Tuple[int, int, Optional[Tuple[int, int]]], Tuple[float, Tuple[Tuple[int, int], ...]]] = {}
            for (u, v, x_ab), (val, edits) in prev.items():
                for y_ab in opts:
                    yk = PAIR_KIND_MAT[y_ab[0]][y_ab[1]]
                    na = u + (1 if yk == 1 else 0)
                    nb = v + (1 if yk == 2 else 0)
                    rem_slots = k_len - (k + 1)
                    if na > add_au or nb > add_gu:
                        continue
                    if (add_au - na) + (add_gu - nb) > rem_slots:
                        continue
                    sc = val + p.base_pair[y_ab[1] * 5 + y_ab[0]]
                    new_edits = edits + ((i, y_ab[0]), (j, y_ab[1]))
                    if k > 0 and x_ab is not None:
                        sc += p.helix_stacking[x_ab[0] * 125 + x_ab[1] * 25 + y_ab[0] * 5 + y_ab[1]]
                    elif before is None:
                        l_ctx = sq[i - 1] if i > 0 else 4
                        r_ctx = sq[j + 1] if j + 1 < n else 4
                        sc += p.junction_A(j, i, y_ab[1], r_ctx, l_ctx, y_ab[0], n)
                    else:
                        b_ab = (sq[before], sq[pt[before]])
                        bsc, bed = bulge_bonus(before, i, b_ab, y_ab)
                        sc += bsc
                        new_edits += bed
                    if i == last:
                        if after is not None:
                            a_ab = (sq[after], sq[pt[after]])
                            bsc, bed = bulge_bonus(i, after, y_ab, a_ab)
                            sc += bsc
                            new_edits += bed
                        elif not tm.kids[i]:
                            sc += p.junction_B(y_ab[0], sq[i + 1], sq[j - 1], y_ab[1])
                        else:
                            sc += p.helix_closing[y_ab[1] * 5 + y_ab[0]]
                    key = (na, nb, y_ab)
                    if key not in nxt or sc > nxt[key][0]:
                        nxt[key] = (sc, new_edits)
            if not nxt:
                return
            prev = nxt
        best_val = max(prev.values(), key=lambda x: x[0])
        for pos, ch in best_val[1]:
            if not spec.locked[pos]:
                sq[pos] = ch

    # Find contiguous free-able GC stacks for quota packing (preferring leaf arms)
    blocks: List[List[int]] = []
    for chain in chains:
        start = 0
        for stop in range(1, len(chain) + 1):
            if stop < len(chain):
                a, b = chain[stop - 1], chain[stop]
                if b == a + 1 and pt[b] == pt[a] - 1:
                    continue
            st = chain[start:stop]
            if len(st) >= 2 and any(tm.pair_idx[i] in spec.free_pairs and tm.pair_idx[i] not in spec.triloop_locked for i in st):
                blocks.append(st)
            start = stop
    blocks.sort(key=lambda st: (bool(tm.kids[groups[st[0]][-1]]), -len(st), -len(groups[st[0]]), st[0]))

    def _pack_quotas(base_sq: List[int], phase: int) -> List[int]:
        sq = list(base_sq)
        counts = spec.count_target_pairs(sq)
        add_gu = max(0, spec.low[2] - counts[2], counts[0] - spec.high[0] - max(0, spec.high[1] - counts[1]))
        add_au = max(0, spec.low[1] - counts[1], counts[0] - spec.high[0] - add_gu)
        weak = add_au + add_gu
        if weak > 0 and blocks:
            # Spread weak pairs across layers of stacks (keeping >=1 GC per stack when possible!)
            slots: List[int] = []
            max_bl = max(len(st) for st in blocks)
            for depth in range(1, max_bl):
                for bk, st in enumerate(blocks):
                    if len(st) > depth:
                        slots.append(bk)
                        if len(slots) >= weak:
                            break
                if len(slots) >= weak:
                    break
            if len(slots) < weak:
                for bk, st in enumerate(blocks):
                    if len(st) >= 1 and slots.count(bk) < len(st):
                        slots.append(bk)
                        if len(slots) >= weak:
                            break
            if slots:
                use_n = min(weak, len(slots))
                wob_idx: Set[int] = set()
                if add_gu > 0:
                    wob_idx = {(phase + k * use_n // add_gu) % use_n for k in range(add_gu)}
                per_block = [[0, 0] for _ in blocks]
                for k in range(use_n):
                    bk = slots[k]
                    if k in wob_idx:
                        per_block[bk][1] += 1
                    else:
                        per_block[bk][0] += 1
                for bk, (bau, bgu) in enumerate(per_block):
                    if bau + bgu > 0:
                        _pack_stack_dp(sq, blocks[bk], bau, bgu)
        sq = _ensure_target_compatible(spec, sq, rng)
        if spec.triloop_locked:
            sq, _ = _enforce_triloop_gc(spec, sq)
        _optimize_joint_mismatches(spec, sq, rng, jitter=0.04)
        if spec.max_consec:
            _repair_runs(spec, sq, rng)
        return sq

    results: List[Tuple[str, List[int]]] = []
    seen_s: Set[str] = set()
    # Generate up to `limit` diverse variants: vary GU phase and tip orientations
    for v_idx in range(limit * 2):
        if len(results) >= limit:
            break
        base_v = list(s)
        if v_idx > 0 and tips:
            k_flip = min(len(tips), 1 + (v_idx % 3))
            for ti in rng.sample(tips, k_flip):
                tj = pt[ti]
                if not spec.locked[ti] and not spec.locked[tj]:
                    base_v[ti], base_v[tj] = base_v[tj], base_v[ti]
        cand = _pack_quotas(base_v, phase=v_idx)
        cs = _seq_to_str(cand)
        if cs not in seen_s and spec.target_budget_ok(spec.count_target_pairs(cand)) and spec.run_violations(cand) == 0:
            seen_s.add(cs)
            tag = f"bulge_dp_{'b' if bulged else 's'}{v_idx}"
            results.append((tag, cand))
    return results


def _smart_enforce_triloop_gc_batch(
    spec: PuzzleSpec,
    seq: List[int],
    pool: LinearFoldEPool,
    deadline: float,
    beam_w: int = 4,
) -> Tuple[bool, List[int], Tuple[int, int, float], List[int], int]:
    """Exact fold_batch-screened triloop-GC enforcer (LinearFoldE triloop theorem).

    Instead of blindly picking a heuristic donor stem (which can shift the donor stem
    from bp=2 -> bp=60), tests ALL non-triloop GC donors in one batched LinearFoldE
    call per open triloop and keeps the beam of `beam_w` lowest-(n_viol, bp, gap) states!
    """
    if not spec.triloop_locked:
        ps, psc = pool.fold(_seq_to_str(seq))
        ok, nv, _ = spec.check_full(seq, ps)
        ppt = parse_pair_table(ps)
        bp, _, _ = _bp_diff(spec.pt, ppt)
        return ok, list(seq), (nv, bp, round(psc - spec.tm.score(seq), 4)), ppt, 0
    tm = spec.tm
    open_tls = [
        pk for pk in sorted(spec.triloop_locked)
        if PAIR_KIND_MAT[seq[spec.pairs[pk][0]]][seq[spec.pairs[pk][1]]] != 0
    ]
    if not open_tls:
        sq_opt, nsw = _enforce_triloop_gc(spec, seq)
        ps, psc = pool.fold(_seq_to_str(sq_opt))
        ok, nv, _ = spec.check_full(sq_opt, ps)
        ppt = parse_pair_table(ps)
        bp, _, _ = _bp_diff(spec.pt, ppt)
        return ok, sq_opt, (nv, bp, round(psc - tm.score(sq_opt), 4)), ppt, nsw

    # Cap total open_tls batch work gracefully on long RNAs
    cur_beam: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = [((0, 0, 0.0), list(seq), [])]
    n_sw = 0
    for tl_pk in open_tls:
        if time.perf_counter() >= deadline - 0.5:
            break
        i, j = spec.pairs[tl_pk]
        gc_opts = spec.allowed_by_kind[tl_pk][0]
        if not gc_opts:
            continue
        batch_seqs: List[List[int]] = []
        batch_strs: List[str] = []
        seen_s: Set[str] = set()
        for _, bsq, _ in cur_beam:
            counts = spec.count_target_pairs(bsq)
            ck = PAIR_KIND_MAT[bsq[i]][bsq[j]]
            par_ua = (i > 0 and j + 1 < spec.n and spec.pt[i - 1] == j + 1 and (bsq[i - 1], bsq[j + 1]) == (3, 0))
            want_gc = (1, 2) if par_ua else (2, 1)
            if want_gc not in gc_opts:
                want_gc = gc_opts[0]
            # Free GC slack?
            if counts[0] < spec.high[0] and (ck < 0 or counts[ck] > spec.low[ck]):
                ch = [(i, want_gc[0]), (j, want_gc[1])]
                if not spec.locked[i + 1]:
                    ch.append((i + 1, 2))
                if not spec.locked[j - 1]:
                    ch.append((j - 1, 0))
                if spec.can_apply_changes(bsq, ch, counts):
                    nsq = _apply_changes_copy(bsq, ch)
                    ns = _seq_to_str(nsq)
                    if ns not in seen_s:
                        seen_s.add(ns)
                        batch_seqs.append(nsq)
                        batch_strs.append(ns)
                continue
            donors = [
                pk for pk, (a, b) in enumerate(spec.pairs)
                if pk in spec.free_pairs and pk not in spec.triloop_locked
                and PAIR_KIND_MAT[bsq[a]][bsq[b]] == 0 and spec.allowed_by_kind[pk][ck]
            ]
            # Sort donors by local target-energy impact (preserve all donors, no blind index truncation!)
            donors.sort(
                key=lambda pk: (
                    len(tm.stems[tm.stem_of_pair[pk]]) >= 2,
                    tm.pair_depth_from_end[pk],
                    len(tm.stems[tm.stem_of_pair[pk]]),
                    -spec.pair_vuln[pk],
                ),
                reverse=True,
            )
            if len(donors) > 60:
                donors = donors[:60]
            for dpk in donors:
                di, dj = spec.pairs[dpk]
                best_duv = max(spec.allowed_by_kind[dpk][ck], key=lambda xy: tm.local_delta(bsq, ((di, xy[0]), (dj, xy[1]))))
                for gc_ab in gc_opts:
                    for use_ga in (False, True):
                        ch = [(i, gc_ab[0]), (j, gc_ab[1]), (di, best_duv[0]), (dj, best_duv[1])]
                        if use_ga:
                            if not spec.locked[i + 1]:
                                ch.append((i + 1, 2))
                            if not spec.locked[j - 1]:
                                ch.append((j - 1, 0))
                        if spec.can_apply_changes(bsq, ch, counts):
                            nsq = _apply_changes_copy(bsq, ch)
                            ns = _seq_to_str(nsq)
                            if ns not in seen_s:
                                seen_s.add(ns)
                                batch_seqs.append(nsq)
                                batch_strs.append(ns)
        if not batch_strs:
            continue
        # Cap huge batches cleanly by ranking with EternaFold local_delta proxy
        if len(batch_strs) > 120:
            order_b = sorted(
                range(len(batch_seqs)),
                key=lambda idx: -tm.score(batch_seqs[idx]),
            )[:120]
            batch_seqs = [batch_seqs[idx] for idx in order_b]
            batch_strs = [batch_strs[idx] for idx in order_b]
        preds = pool.fold_batch(batch_strs)
        scored: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = []
        for nsq, (ps, psc) in zip(batch_seqs, preds):
            ok, nv, _ = spec.check_full(nsq, ps)
            ppt = parse_pair_table(ps)
            bp, _, _ = _bp_diff(spec.pt, ppt)
            gap = psc - tm.score(nsq)
            if ok:
                return True, nsq, (0, 0, 0.0), ppt, n_sw + 1
            scored.append(((nv, bp, round(gap, 4)), nsq, ppt))
        if not scored:
            continue
        scored.sort(key=lambda x: x[0])
        new_beam: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = []
        for k_s, nsq, ppt in scored:
            if len(new_beam) >= beam_w:
                break
            if all(sum(1 for a, b in zip(nsq, bsq) if a != b) >= 2 for _, bsq, _ in new_beam):
                new_beam.append((k_s, nsq, ppt))
        cur_beam = new_beam
        n_sw += 1

    # Fallback: finish any remaining open triloops heuristically
    best_k, best_sq, best_ppt = cur_beam[0]
    if not best_ppt:
        best_sq, extra_sw = _enforce_triloop_gc(spec, best_sq)
        ps, psc = pool.fold(_seq_to_str(best_sq))
        ok, nv, _ = spec.check_full(best_sq, ps)
        best_ppt = parse_pair_table(ps)
        best_k = (nv, _bp_diff(spec.pt, best_ppt)[0], round(psc - tm.score(best_sq), 4))
        return ok, best_sq, best_k, best_ppt, n_sw + extra_sw
    return False, best_sq, best_k, best_ppt, n_sw


def _beam_repair_search(
    spec: PuzzleSpec,
    start_seq: List[int],
    start_ppt: List[int],
    pool: LinearFoldEPool,
    deadline: float,
    rng: random.Random,
    beam_width: int = 5,
    max_depth: int = 4,
) -> Tuple[bool, List[int], Tuple[int, int, float], List[int], List[str]]:
    """Multi-step beam search over forced triloop-GC donor swaps, donor-stem flanking
    repair, 3-cycle quota swaps, half-locked wobbles, and competing-helix smashing.

    Solves 2-4 step barriers on low-GC RNAs where greedy descent rejects an intermediate
    step that temporarily raises bp before donor-stem repair / helix smashing closes both!
    """
    tm = spec.tm
    start_str = _seq_to_str(start_seq)
    ps0, psc0 = pool.fold(start_str)
    ok0, nv0, rs0 = spec.check_full(start_seq, ps0)
    ppt0 = parse_pair_table(ps0)
    bp0, miss0, extra0 = _bp_diff(spec.pt, ppt0)
    gap0 = psc0 - tm.score(start_seq)
    key0 = (nv0, bp0, round(gap0, 4))
    if ok0:
        return True, list(start_seq), (0, 0, 0.0), ppt0, []
    if nv0 > 0:
        return False, list(start_seq), key0, ppt0, rs0

    def triloop_miss_cnt(ppt_x: List[int]) -> int:
        c = 0
        for pk in spec.triloop_pks:
            a, b = spec.pairs[pk]
            if ppt_x[a] != b:
                c += 1
        return c

    bp_cap = bp0 + (8 if bp0 <= 6 else 6)
    best_state = (key0, list(start_seq), ppt0, rs0)
    beam: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = [(key0, list(start_seq), ppt0)]
    visited: Set[str] = {start_str}
    max_exp_per_node = 18 if spec.n <= 800 else (16 if spec.n <= 1500 else 12)
    pool_exp_cap = max_exp_per_node * 5

    # Optional microsecond rival-energy pre-filter via libefold_fast.so (graceful fallback if absent).
    _ef_lib = None
    _cgua_delta = 0.0
    try:
        import ef_backend as _efb
        _ef_lib = _efb.EternaFoldLib(cf_bin="")
        _cgua_delta = 0.4696145329 - float(_ef_lib.stack[BI["C"], BI["G"], BI["U"], BI["A"]])
    except Exception:
        _ef_lib = None

    def _lfe_est_gap(sq_str: str, pred_str: str) -> float:
        assert _ef_lib is not None
        ts = _ef_lib.target_score(sq_str, spec.target)
        ps = _ef_lib.target_score(sq_str, pred_str)
        if _cgua_delta != 0.0:
            ts += _efb._count_cgua_stacks(sq_str, spec.target) * _cgua_delta
            ps += _efb._count_cgua_stacks(sq_str, pred_str) * _cgua_delta
        return ps - ts

    for _depth in range(max_depth):
        if not beam or time.perf_counter() >= deadline - 0.5:
            break
        batch_seqs: List[List[int]] = []
        batch_strs: List[str] = []

        for _bkey, bseq, bppt in beam:
            counts = spec.count_target_pairs(bseq)
            _, miss, extra = _bp_diff(spec.pt, bppt)
            miss_set = set(miss)
            local_sigs: Set[Tuple[Tuple[int, int], ...]] = set()
            bstr = _seq_to_str(bseq)
            bp_pred_str = "".join("(" if bppt[i] > i else (")" if bppt[i] >= 0 else ".") for i in range(spec.n))
            node_cands: List[Tuple[int, float, List[int], str]] = []  # (prio, est_gap, seq, str)

            def push_mv(ch: Sequence[Tuple[int, int]], prio: int = 1) -> bool:
                if len(node_cands) >= pool_exp_cap:
                    return False
                cmap = {p: nb for p, nb in ch if bseq[p] != nb}
                if not cmap:
                    return False
                norm = tuple(sorted(cmap.items()))
                if norm in local_sigs or not spec.can_apply_changes(bseq, norm, counts):
                    return False
                chars = list(bstr)
                for p, nb in norm:
                    chars[p] = BASES[nb]
                ns = "".join(chars)
                if ns in visited:
                    return False
                local_sigs.add(norm)
                visited.add(ns)
                nsq = _apply_changes_copy(bseq, norm)
                eg = _lfe_est_gap(ns, bp_pred_str) if _ef_lib is not None else -tm.local_delta(bseq, norm)
                node_cands.append((prio, eg, nsq, ns))
                return True

            # Compute donor GC & AU & GU pools (allow 1-GC interior donors too so trapped triloops escape!)
            stem_gc = [0] * len(tm.stems)
            for pk, (a, b) in enumerate(spec.pairs):
                if PAIR_KIND_MAT[bseq[a]][bseq[b]] == 0:
                    stem_gc[tm.stem_of_pair[pk]] += 1
            gc_donors = [
                pk for pk, (a, b) in enumerate(spec.pairs)
                if pk in spec.free_pairs
                and pk not in spec.triloop_locked
                and PAIR_KIND_MAT[bseq[a]][bseq[b]] == 0
                and spec.allowed_by_kind[pk][1]
            ]
            gc_donors.sort(
                key=lambda pk: (
                    (spec.pairs[pk][0], spec.pairs[pk][1]) not in miss_set,
                    stem_gc[tm.stem_of_pair[pk]] >= 2,
                    not tm.pair_is_end[pk],
                    not tm.pair_is_ml_closing[pk],
                    tm.pair_depth_from_end[pk],
                    len(tm.stems[tm.stem_of_pair[pk]]),
                    -spec.pair_vuln[pk],
                ),
                reverse=True,
            )
            au_donors = [
                pk for pk, (a, b) in enumerate(spec.pairs)
                if (a, b) not in miss_set and pk in spec.free_pairs
                and PAIR_KIND_MAT[bseq[a]][bseq[b]] == 1
                and spec.allowed_by_kind[pk][2]
            ]
            au_donors.sort(key=lambda pk: (tm.pair_depth_from_end[pk], len(tm.stems[tm.stem_of_pair[pk]])), reverse=True)

            # 1) Forced triloop-GC / weak-missing-pair donor swaps (+ GA mismatch + donor-stem flanking orient!)
            miss_prio = sorted(
                miss,
                key=lambda ij: (
                    (ij[1] - ij[0] - 1 == 3) and not tm.kids[ij[0]],
                    tm.pair_is_end[tm.pair_idx[ij[0]]],
                    spec.pair_vuln[tm.pair_idx[ij[0]]],
                ),
                reverse=True,
            )
            for i, j in miss_prio[:5]:
                if len(node_cands) >= pool_exp_cap:
                    break
                pk = tm.pair_idx[i]
                if pk not in spec.free_pairs:
                    continue
                ck = PAIR_KIND_MAT[bseq[i]][bseq[j]]
                # Forced upgrade to GC from top 12 donors (crucial for L=500..2000 low-GC RNAs!)
                if ck == 1 and spec.allowed_by_kind[pk][0] and gc_donors:
                    par_ua = (i > 0 and j + 1 < spec.n and spec.pt[i - 1] == j + 1 and (bseq[i - 1], bseq[j + 1]) == (3, 0))
                    want_gc = (1, 2) if par_ua else (2, 1)
                    if want_gc not in spec.allowed_by_kind[pk][0]:
                        want_gc = spec.allowed_by_kind[pk][0][0]
                    for dpk in gc_donors[:12]:
                        if dpk == pk:
                            continue
                        di, dj = spec.pairs[dpk]
                        du, dv = max(spec.allowed_by_kind[dpk][1], key=lambda xy: tm.local_delta(bseq, ((di, xy[0]), (dj, xy[1]))))
                        ch_d: List[Tuple[int, int]] = [(i, want_gc[0]), (j, want_gc[1]), (di, du), (dj, dv)]
                        if (j - i - 1 == 3) or (i + 1 < j - 1 and spec.pt[i + 1] == -1 and spec.pt[j - 1] == -1):
                            if not spec.locked[i + 1]:
                                ch_d.append((i + 1, 2))
                            if not spec.locked[j - 1]:
                                ch_d.append((j - 1, 0))
                        push_mv(ch_d, prio=0)
                # 3-cycle swap: defect (GU) <- GC from d1 <- AU from d2 <- GU from defect!
                elif ck == 2 and spec.allowed_by_kind[pk][0] and gc_donors and au_donors:
                    gc_o = spec.allowed_by_kind[pk][0][0]
                    for d1 in gc_donors[:4]:
                        if d1 == pk:
                            continue
                        d1i, d1j = spec.pairs[d1]
                        au_o = spec.allowed_by_kind[d1][1][0]
                        for d2 in au_donors[:3]:
                            if d2 == pk or d2 == d1:
                                continue
                            d2i, d2j = spec.pairs[d2]
                            gu_o = spec.allowed_by_kind[d2][2][0]
                            push_mv([(i, gc_o[0]), (j, gc_o[1]), (d1i, au_o[0]), (d1j, au_o[1]), (d2i, gu_o[0]), (d2j, gu_o[1])], prio=0)
                # Donor-stem flanking repair: flip pair orientation + adjacent parent/child pair!
                alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (bseq[i], bseq[j])]
                if alts:
                    push_mv([(i, alts[0][0]), (j, alts[0][1])], prio=0)
                    for ni, nj in ((i - 1, j + 1), (i + 1, j - 1)):
                        if 0 <= ni < nj < spec.n and spec.pt[ni] == nj:
                            npk = tm.pair_idx[ni]
                            if npk in spec.free_pairs:
                                nck = PAIR_KIND_MAT[bseq[ni]][bseq[nj]]
                                nalts = [xy for xy in spec.allowed_by_kind[npk][nck] if xy != (bseq[ni], bseq[nj])]
                                if nalts:
                                    push_mv([(i, alts[0][0]), (j, alts[0][1]), (ni, nalts[0][0]), (nj, nalts[0][1])], prio=0)
                # Exact top-4 joint inner/outer mismatch + single-bulge nucleotide repair near defect!
                if i + 1 < j - 1 and spec.pt[i + 1] == -1 and spec.pt[j - 1] == -1:
                    mm_opts = []
                    u_o = (bseq[i + 1],) if spec.locked[i + 1] else (0, 1, 2, 3)
                    v_o = (bseq[j - 1],) if spec.locked[j - 1] else (0, 1, 2, 3)
                    for mu in u_o:
                        for mv in v_o:
                            if mu == bseq[i + 1] and mv == bseq[j - 1]:
                                continue
                            if (j - i - 1 >= 5 or len(tm.kids[i]) == 1) and CANON_MASK[mu][mv]:
                                continue
                            ch_m = []
                            if mu != bseq[i + 1]:
                                ch_m.append((i + 1, mu))
                            if mv != bseq[j - 1]:
                                ch_m.append((j - 1, mv))
                            if ch_m:
                                mm_opts.append((tm.local_delta(bseq, ch_m), ch_m))
                    mm_opts.sort(key=lambda x: -x[0])
                    for _, ch_m in mm_opts[:4]:
                        push_mv(ch_m, prio=0)
                # Single-bulge nucleotide optimization (0x1 / 1x0 bulge_0x1_nucleotides)
                ch_kids = tm.kids[i]
                if len(ch_kids) == 1:
                    kp = ch_kids[0]
                    kq = spec.pt[kp]
                    if (kp - i - 1 == 1 and j - kq - 1 == 0 and not spec.locked[i + 1]):
                        for nb in (2, 3, 0, 1):
                            if nb != bseq[i + 1]:
                                push_mv([(i + 1, nb)], prio=0)
                    elif (kp - i - 1 == 0 and j - kq - 1 == 1 and not spec.locked[j - 1]):
                        for nb in (2, 3, 0, 1):
                            if nb != bseq[j - 1]:
                                push_mv([(j - 1, nb)], prio=0)

            # 2) Half-locked wobble swaps touching missing/extra positions
            for p_bad in sorted({i for i, j in miss} | {j for i, j in miss} | {u for u, v in extra} | {v for u, v in extra})[:10]:
                if len(node_cands) >= pool_exp_cap:
                    break
                pk = tm.pair_idx[p_bad]
                if pk < 0 or pk not in spec.free_pairs or pk in spec.both_free_pairs:
                    continue
                i, j = spec.pairs[pk]
                ck = PAIR_KIND_MAT[bseq[i]][bseq[j]]
                for nk in (0, 1, 2):
                    if nk == ck or not spec.allowed_by_kind[pk][nk]:
                        continue
                    na, nb = spec.allowed_by_kind[pk][nk][0]
                    if counts[ck] > spec.low[ck] and counts[nk] < spec.high[nk]:
                        push_mv([(i, na), (j, nb)], prio=0)
                    elif nk == 0 and gc_donors and spec.allowed_by_kind[gc_donors[0]][ck]:
                        di, dj = spec.pairs[gc_donors[0]]
                        da, db = spec.allowed_by_kind[gc_donors[0]][ck][0]
                        push_mv([(i, na), (j, nb), (di, da), (dj, db)], prio=0)

            # 3) Competing-helix smashing & extra-pair breaking
            helices = _find_extra_helices(extra)
            for h in helices[:3]:
                if len(node_cands) >= pool_exp_cap:
                    break
                for mode in (0, 1, 2):
                    ch_h: List[Tuple[int, int]] = []
                    for u, v in h[:6]:
                        sides = (0, 1) if mode == 2 else (mode,)
                        for sd in sides:
                            x, y = (u, v) if sd == 0 else (v, u)
                            if spec.pt[x] == -1 and not spec.locked[x]:
                                opts = [nb for nb in _NON_COMP_BASE[bseq[y]] if nb != bseq[x]]
                                if opts:
                                    ch_h.append((x, max(opts, key=lambda nb: tm.local_delta(bseq, ((x, nb),)))))
                                    if mode == 2:
                                        break
                            elif tm.pair_idx[x] in spec.free_pairs:
                                pk = tm.pair_idx[x]
                                ai, aj = spec.pairs[pk]
                                ack = PAIR_KIND_MAT[bseq[ai]][bseq[aj]]
                                alts = [xy for xy in spec.allowed_by_kind[pk][ack] if xy != (bseq[ai], bseq[aj])]
                                good = [xy for xy in alts if not CANON_MASK[xy[0] if x == ai else xy[1]][bseq[y]]]
                                if good:
                                    ch_h.extend([(ai, good[0][0]), (aj, good[0][1])])
                                    if mode == 2:
                                        break
                    if ch_h:
                        push_mv(ch_h, prio=0)
            # 3b) Whole missing/shifted donor-stem exact E_target orientation + closing mismatch rebuild!
            defect_stems = sorted(
                {tm.stem_of_pair[pk] for pk in (tm.pair_idx[i] for i, j in miss) if pk >= 0},
                key=lambda sid: sum(1 for a, b in tm.stems[sid] if (a, b) in miss_set),
                reverse=True,
            )
            for sid in defect_stems[:2]:
                if len(node_cands) >= pool_exp_cap:
                    break
                stem = tm.stems[sid]
                ch_opt: List[Tuple[int, int]] = []
                saved_s: List[Tuple[int, int]] = []
                for si, sj in stem:
                    pk_s = tm.pair_idx[si]
                    if pk_s not in spec.free_pairs:
                        continue
                    ck_s = PAIR_KIND_MAT[bseq[si]][bseq[sj]]
                    opts_s = spec.allowed_by_kind[pk_s][ck_s]
                    if len(opts_s) >= 2:
                        best_ab = max(opts_s, key=lambda xy: tm.local_delta(bseq, ((si, xy[0]), (sj, xy[1]))))
                        if best_ab != (bseq[si], bseq[sj]):
                            saved_s.extend([(si, bseq[si]), (sj, bseq[sj])])
                            bseq[si], bseq[sj] = best_ab
                            ch_opt.extend([(si, best_ab[0]), (sj, best_ab[1])])
                for ei, ej in (stem[0], stem[-1]):
                    for ui, vi in ((ei + 1, ej - 1), (ei - 1, ej + 1)):
                        if 0 <= ui < vi < spec.n and spec.pt[ui] == -1 and spec.pt[vi] == -1 and (not spec.locked[ui] or not spec.locked[vi]):
                            u_o = (bseq[ui],) if spec.locked[ui] else (0, 1, 2, 3)
                            v_o = (bseq[vi],) if spec.locked[vi] else (0, 1, 2, 3)
                            best_uv = (bseq[ui], bseq[vi])
                            best_d = -1e18
                            for bu in u_o:
                                for bv in v_o:
                                    if CANON_MASK[bu][bv]:
                                        continue
                                    d = tm.local_delta(bseq, ((ui, bu), (vi, bv)))
                                    if d > best_d:
                                        best_d = d
                                        best_uv = (bu, bv)
                            if best_uv != (bseq[ui], bseq[vi]):
                                saved_s.extend([(ui, bseq[ui]), (vi, bseq[vi])])
                                bseq[ui], bseq[vi] = best_uv
                                ch_opt.extend([(ui, best_uv[0]), (vi, best_uv[1])])
                for pos_r, ob_r in reversed(saved_s):
                    bseq[pos_r] = ob_r
                if ch_opt:
                    push_mv(ch_opt, prio=0)

            # 3c) Sideways tie-break / anti-repeat single-base flips around extra pairs (kills gap==0.0!)
            for u, v in extra[:6]:
                if len(node_cands) >= pool_exp_cap:
                    break
                for x, y in ((u, v), (v, u)):
                    if spec.pt[x] == -1 and not spec.locked[x]:
                        for nb in _NON_COMP_BASE[bseq[y]]:
                            if nb != bseq[x]:
                                push_mv([(x, nb)], prio=1)
                    # Also tweak immediate flanking unpaired bases
                    for fx in (x - 1, x + 1):
                        if 0 <= fx < spec.n and spec.pt[fx] == -1 and not spec.locked[fx]:
                            for nb in (0, 1, 2, 3):
                                if nb != bseq[fx]:
                                    push_mv([(fx, nb)], prio=2)
                                    break

            # Select top `max_exp_per_node` candidates ranked by microsecond rival-gap pre-filter!
            node_cands.sort(key=lambda x: (x[1], x[0]))
            for _, _, nsq, ns in node_cands[:max_exp_per_node]:
                batch_seqs.append(nsq)
                batch_strs.append(ns)

        if not batch_strs:
            break
        # Single batched LinearFoldE evaluation across ALL beam expansions at this depth!
        preds = pool.fold_batch(batch_strs)
        next_cands: List[Tuple[Tuple[int, int, float], int, List[int], List[int], List[str]]] = []
        for sq, (ps_c, psc_c) in zip(batch_seqs, preds):
            ok_c, nv_c, rs_c = spec.check_full(sq, ps_c)
            ppt_c = parse_pair_table(ps_c)
            bp_c, _, _ = _bp_diff(spec.pt, ppt_c)
            gap_c = psc_c - tm.score(sq)
            if ok_c:
                return True, sq, (0, 0, 0.0), ppt_c, []
            kc = (nv_c, bp_c, round(gap_c, 4))
            if kc < best_state[0]:
                best_state = (kc, list(sq), ppt_c, rs_c)
            if nv_c == 0 and bp_c <= bp_cap:
                next_cands.append((kc, triloop_miss_cnt(ppt_c), sq, ppt_c, rs_c))
        if not next_cands:
            break
        # Rank prioritizing fewer bp, fewer unclosed triloops, smaller gap; enforce diversity
        next_cands.sort(key=lambda x: (x[0][1], x[1], x[0][2]))
        new_beam: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = []
        for kc, _tlc, sq, ppt_c, _rs in next_cands:
            if len(new_beam) >= beam_width:
                break
            if all(sum(1 for a, b in zip(sq, bsq) if a != b) >= 2 for _, bsq, _ in new_beam):
                new_beam.append((kc, sq, ppt_c))
        beam = new_beam

    return False, best_state[1], best_state[0], best_state[2], best_state[3]


def polish_puzzle(
    row: dict,
    pool: LinearFoldEPool,
    seconds: float = 90.0,
    init_seq: Optional[str] = None,
    seed: int = 0,
    params: Optional[EFParams] = None,
    batch_size: Optional[int] = None,
    init_seqs: Optional[Sequence[str]] = None,
) -> dict:
    """Solve/polish a single LinearFoldE puzzle directly on `pool` within `seconds`."""
    t0 = time.perf_counter()
    deadline = t0 + max(1.0, float(seconds))
    rng = random.Random(seed ^ (int(row["puzzle_id"]) if str(row["puzzle_id"]).isdigit() else 0))
    if params is None:
        params = EFParams()
    spec = PuzzleSpec(row, params)
    start_folds = pool.total_folds

    # Adaptive batch size: big enough to sweep defects rapidly!
    if batch_size is None:
        if spec.n <= 250:
            batch_size = max(16, pool.num_workers * 8)
        elif spec.n <= 600:
            batch_size = max(14, pool.num_workers * 4)
        elif spec.n <= 1200:
            batch_size = max(12, pool.num_workers * 3)
        else:
            batch_size = max(10, pool.num_workers * 2)

    # Check degenerate empty-pair or fully-locked puzzle immediately
    n_free_total = len(spec.free_pairs) + len(spec.free_unpaired)
    if n_free_total == 0:
        sq = list(spec.begin_idx)
        pred_s, pred_sc = pool.fold(_seq_to_str(sq))
        ok, _, reasons = spec.check_full(sq, pred_s)
        bp, _, _ = _bp_diff(spec.pt, parse_pair_table(pred_s))
        gap = pred_sc - spec.tm.score(sq)
        return _make_record(spec, ok, sq, bp, gap, reasons, pool.total_folds - start_folds, time.perf_counter() - t0, "fully_locked")

    # === STAGE A: Diverse Hard-Constraint-Exact Candidate Generation ===
    candidates: List[Tuple[str, List[int]]] = []
    # Collect ALL unique valid initial sequences from init_seq / init_seqs (e.g. ef_short + ef_long900 + ef_locked!)
    raw_inits: List[str] = []
    seen_inits: Set[str] = set()
    for src_s in ([init_seq] if init_seq else []) + (list(init_seqs) if init_seqs else []):
        if not src_s:
            continue
        for tok in str(src_s).replace(";", ",").split(","):
            sq_t = tok.strip().upper()
            if sq_t and len(sq_t) == spec.n and not (set(sq_t) - set("ACGU")) and sq_t not in seen_inits:
                seen_inits.add(sq_t)
                raw_inits.append(sq_t)

    init_cands: List[Tuple[str, List[int]]] = []
    for idx_i, sq_t in enumerate(raw_inits[:6]):
        s_init = _ensure_target_compatible(spec, _str_to_seq(sq_t), rng)
        if spec.triloop_locked:
            s_tl, n_sw = _enforce_triloop_gc(spec, s_init)
            if n_sw > 0:
                init_cands.append((f"init{idx_i}_triloop_gc", s_tl))
        init_cands.append((f"init{idx_i}_raw", s_init))
        if idx_i == 0 and time.perf_counter() < deadline - 0.5:
            s_init_opt = _ef_fast_optimize(spec, s_init, rng, max_steps=min(400, 120 + spec.n // 2), time_budget=min(0.4, seconds * 0.05))
            init_cands.append((f"init{idx_i}_opt", s_init_opt))
    candidates.extend(init_cands)

    # Ported ef_long900 bulge-branch layout (G-U-G single-bulge arms) + exact stacking/bulge DP!
    # Shines on locked / moderate-GC / bulged RNAs (e.g. 11528677: bp=48 vs 103); cap to 1 on ultra-low-GC
    # where anti_repeat avoids monotone poly-AU slippage (e.g. 14306429: bp=22 vs 430).
    if time.perf_counter() < deadline - 1.0:
        n_bulge = 4 if (spec.has_locks or spec.high[0] >= int(0.25 * spec.n_bp)) else 1
        try:
            b_inits = _build_bulge_layout_inits(spec, rng, limit=n_bulge)
            candidates.extend(b_inits)
        except Exception:
            pass

    # Build diverse native starting points: anti-repeat / balanced_random / stem_balanced dominate
    # (8x-9x lower initial bp than periodic patterns on L=666-2139!); keep at most 1-2 structured patterns.
    if spec.high[0] < spec.n_bp:
        for tag_p, sq_p in _generate_structured_patterns(spec, limit=1):
            candidates.append((tag_p, sq_p))

    n_init = 8 if spec.n <= 600 else (6 if spec.n <= 1400 else 4)
    if spec.high[0] == spec.n_bp:
        plan_A = [
            ("anti_repeat", 0.82),
            ("anti_repeat", 0.68),
            ("balanced_random", 0.74),
            ("anti_repeat", 0.90),
            ("stem_balanced", 0.78),
            ("balanced_random", 0.58),
            ("anti_repeat", 0.52),
            ("seg_cu_ga", 0.82),
            ("balanced_random", 0.88),
            ("anti_repeat", 0.94),
        ]
    else:
        plan_A = [
            ("anti_repeat", 1.0),
            ("anti_repeat", 1.0),
            ("balanced_random", 1.0),
            ("stem_balanced", 1.0),
            ("anti_repeat", 1.0),
            ("balanced_random", 1.0),
            ("stem_balanced", 1.0),
            ("seg_cu_ga", 1.0),
            ("junction_first", 1.0),
            ("balanced_random", 1.0),
        ]
    opt_time_each = min(0.45, max(0.08, seconds * 0.03))
    for strat, gcf in plan_A[:n_init]:
        if time.perf_counter() >= deadline - 0.8:
            break
        sq = _build_initial_seq(spec, strat, rng, gc_frac=gcf)
        if spec.n <= 2500:
            sq = _ef_fast_optimize(
                spec, sq, rng,
                max_steps=min(600, max(120, spec.n)),
                time_budget=opt_time_each,
            )
        candidates.append((f"init_{strat}", sq))

    # Also enforce LinearFoldE triloop theorem on EVERY native Stage-A candidate!
    if spec.triloop_locked:
        fixed_cands = []
        for tag, sq in candidates:
            if tag in ("init_seq_triloop_gc", "endgame_triloop_gc", "init_seq"):
                fixed_cands.append((tag, sq))
            else:
                sq_tl, _ = _enforce_triloop_gc(spec, sq)
                fixed_cands.append((tag, sq_tl))
        candidates = fixed_cands

    if not candidates:
        candidates.append(("init_fallback", _build_initial_seq(spec, "junction_first", rng)))

    # NOTE: LinearFoldE score is HIGHER = more stable, so deficit = E_pred - E_target (>= 0 when pred beats target).
    # If init_seq(s) were supplied (e.g. from ef_short + ef_long900 + ef_locked!), evaluate ALL of them
    # (raw AND triloop-GC-enforced!) in ONE batch on real LinearFoldE, polish the top distinct seeds
    # via endgame + multi-step beam search, and keep secondary seeds queued for restarts!
    pending_init_seeds: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = []
    if init_cands:
        init_preds = pool.fold_batch([_seq_to_str(sq) for _, sq in init_cands])
        scored_inits: List[Tuple[Tuple[int, int, float], str, List[int], str, float, List[str], List[int]]] = []
        for (tag, sq), (ip_s, ip_sc) in zip(init_cands, init_preds):
            iok, inv, irs = spec.check_full(sq, ip_s)
            ippt = parse_pair_table(ip_s)
            ibp, _, _ = _bp_diff(spec.pt, ippt)
            if iok:
                return _make_record(spec, True, sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"{tag}_exact")
            ik = (inv, ibp, round(ip_sc - spec.tm.score(sq), 4))
            scored_inits.append((ik, tag, sq, ip_s, ip_sc, irs, ippt))
        scored_inits.sort(key=lambda x: x[0])
        # Prefer triloop-GC-enforced variants when tie-breaking or within bp<=48!
        distinct_inits = []
        for item in scored_inits:
            if all(sum(1 for a, b in zip(item[2], d[2]) if a != b) >= 2 for d in distinct_inits):
                distinct_inits.append(item)
            if len(distinct_inits) >= 3:
                break
        # Queue secondary seeds so Stage B restarts explore ALL ef_surr near-misses!
        for item in distinct_inits[1:]:
            pending_init_seeds.append((item[0], list(item[2]), item[6]))
        # Smart all-donor fold_batch triloop-GC beam on the top distinct init seed with open triloops!
        if spec.triloop_locked and distinct_inits and (deadline - time.perf_counter()) > 4.0:
            top_raw = next((it for it in distinct_inits if it[1].endswith("_raw")), distinct_inits[0])
            open_tl_cnt = sum(1 for pk in spec.triloop_locked if PAIR_KIND_MAT[top_raw[2][spec.pairs[pk][0]]][top_raw[2][spec.pairs[pk][1]]] != 0)
            if open_tl_cnt > 0:
                stl_dl = min(deadline, time.perf_counter() + min(18.0, (deadline - time.perf_counter()) * 0.30))
                stl_ok, stl_sq, stl_k, stl_ppt, stl_sw = _smart_enforce_triloop_gc_batch(spec, top_raw[2], pool, stl_dl, beam_w=4)
                if stl_ok:
                    return _make_record(spec, True, stl_sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, "smart_triloop_gc")
                if stl_sw > 0:
                    # Insert AFTER any strictly lower-bp raw seed so we never clobber a bp=1 seed!
                    item_stl = (stl_k, "smart_triloop_gc", stl_sq, "", 0.0, ["SHAPE: MFE != target"], stl_ppt)
                    if stl_k <= distinct_inits[0][0]:
                        distinct_inits.insert(0, item_stl)
                    else:
                        distinct_inits.insert(1, item_stl)
        # Run surgical endgame + multi-step beam search on the BEST init seed (and #2 if close!)
        for k_try, item in enumerate(distinct_inits[:2]):
            if time.perf_counter() >= deadline - 1.0:
                break
            ik, tag, sq_i, ip_s, ip_sc, irs, ippt = item
            bp_lim = max(70, int(0.35 * spec.n_bp)) if spec.triloop_locked else max(24, int(0.14 * spec.n_bp))
            if ik[0] == 0 and ik[1] <= bp_lim:
                eg_dl = min(deadline, time.perf_counter() + min(16.0 if k_try == 0 else 10.0, (deadline - time.perf_counter()) * 0.35))
                eg_ok, eg_sq, eg_key, eg_ppt, eg_rs = _endgame_triloop_and_extra_finish(
                    spec, sq_i, ippt, pool, eg_dl, rng, max_rounds=10
                )
                if eg_ok:
                    return _make_record(spec, True, eg_sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"endgame_{tag}")
                if eg_key < ik:
                    sq_i, ik, ippt, irs = eg_sq, eg_key, eg_ppt, eg_rs
                # Immediately try multi-step beam search (width=6/5, depth=5) on bp <= 16 (or <=24 with open triloops)!
                if ik[0] == 0 and 0 < ik[1] <= (24 if spec.triloop_locked else 16) and (deadline - time.perf_counter()) > 2.5:
                    bm_dl = min(deadline, time.perf_counter() + min(26.0 if k_try == 0 else 14.0, (deadline - time.perf_counter()) * 0.45))
                    bm_ok, bm_sq, bm_key, bm_ppt, bm_rs = _beam_repair_search(
                        spec, sq_i, ippt, pool, bm_dl, rng, beam_width=(6 if spec.n <= 1400 else 5), max_depth=(5 if ik[1] <= 8 else 4)
                    )
                    if bm_ok:
                        return _make_record(spec, True, bm_sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"beam_{tag}")
                    if bm_key < ik:
                        sq_i, ik, ippt, irs = bm_sq, bm_key, bm_ppt, bm_rs
                if k_try == 0:
                    candidates.insert(0, (f"pol_{tag}", sq_i))
                else:
                    pending_init_seeds.insert(0, (ik, list(sq_i), ippt))

    # === STAGE A2: Fast Sub-Window Domain Pre-Polish for Long RNAs (L >= 650) ===
    if spec.n >= 650 and (deadline - time.perf_counter()) > 5.0:
        # First evaluate raw Stage-A candidates in case one already solves!
        raw_preds = pool.fold_batch([_seq_to_str(sq) for _, sq in candidates])
        scored_A: List[Tuple[Tuple[int, int, float], str, List[int], str, float, List[str], List[int]]] = []
        for (tag, sq), (pred_s, pred_sc) in zip(candidates, raw_preds):
            ok, n_viol, reasons = spec.check_full(sq, pred_s)
            pred_pt = parse_pair_table(pred_s)
            bp, _, _ = _bp_diff(spec.pt, pred_pt)
            deficit = pred_sc - spec.tm.score(sq)
            if ok:
                return _make_record(spec, True, sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, tag)
            key = (n_viol, bp, round(deficit, 4))
            scored_A.append((key, tag, sq, pred_s, pred_sc, reasons, pred_pt))
        # Pre-polish the top 2 Stage-A candidates at the domain level (super fast!)
        scored_A.sort(key=lambda x: x[0])
        dom_budget = min(12.0, (deadline - time.perf_counter()) * 0.25)
        pre_deadline = time.perf_counter() + dom_budget
        pre_cands = []
        for k_i in range(min(2, len(scored_A))):
            if time.perf_counter() >= pre_deadline:
                break
            per_dl = min(pre_deadline, time.perf_counter() + dom_budget * (0.6 if k_i == 0 else 0.4))
            sq_pre = _prepolish_domains(spec, scored_A[k_i][2], pool, per_dl, rng, max_rounds=6)
            pre_cands.append((f"dom_{scored_A[k_i][1]}", sq_pre))
        if pre_cands:
            pre_preds = pool.fold_batch([_seq_to_str(sq) for _, sq in pre_cands])
            for (tag, sq), (pred_s, pred_sc) in zip(pre_cands, pre_preds):
                ok, n_viol, reasons = spec.check_full(sq, pred_s)
                pred_pt = parse_pair_table(pred_s)
                bp, _, _ = _bp_diff(spec.pt, pred_pt)
                deficit = pred_sc - spec.tm.score(sq)
                if ok:
                    return _make_record(spec, True, sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, tag)
                scored_A.append(((n_viol, bp, round(deficit, 4)), tag, sq, pred_s, pred_sc, reasons, pred_pt))
        scored_A.sort(key=lambda x: x[0])
    else:
        raw_preds = pool.fold_batch([_seq_to_str(sq) for _, sq in candidates])
        scored_A = []
        for (tag, sq), (pred_s, pred_sc) in zip(candidates, raw_preds):
            ok, n_viol, reasons = spec.check_full(sq, pred_s)
            pred_pt = parse_pair_table(pred_s)
            bp, _, _ = _bp_diff(spec.pt, pred_pt)
            deficit = pred_sc - spec.tm.score(sq)
            if ok:
                return _make_record(spec, True, sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, tag)
            scored_A.append(((n_viol, bp, round(deficit, 4)), tag, sq, pred_s, pred_sc, reasons, pred_pt))
        scored_A.sort(key=lambda x: x[0])

    # Global best tracking
    best_key, best_tag, best_seq, best_pred_s, best_pred_sc, best_reasons, best_pred_pt = scored_A[0]
    cur_seq = list(best_seq)
    cur_key = best_key
    cur_pred_pt = best_pred_pt
    cur_tag = best_tag

    # Elite archive (up to 4 diverse sequences)
    elites: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = []
    for k, _, sq, _, _, _, ppt in scored_A:
        if len(elites) >= 4:
            break
        if all(sum(1 for a, b in zip(sq, esq) if a != b) >= max(4, spec.n // 50) for _, esq, _ in elites):
            elites.append((k, list(sq), ppt))

    def add_elite(k: Tuple[int, int, float], sq: List[int], ppt: List[int]) -> None:
        elites.append((k, list(sq), ppt))
        elites.sort(key=lambda x: x[0])
        kept: List[Tuple[Tuple[int, int, float], List[int], List[int]]] = []
        for item in elites:
            if len(kept) >= 4:
                break
            if not kept or all(sum(1 for a, b in zip(item[1], ke[1]) if a != b) >= max(4, spec.n // 60) for ke in kept):
                kept.append(item)
        elites[:] = kept

    # === STAGE B: Native LinearFoldE Beam-Aware Targeted Repair + LNS ===
    visited_seqs: Set[str] = {_seq_to_str(sq) for _, _, sq, _, _, _, _ in scored_A}
    # NOTE: LinearFoldE score is HIGHER = more stable, so deficit = E_pred - E_target (>= 0 when pred beats target).
    # Trigger surgical triloop/extra endgame + multi-step beam search whenever Stage B reaches bp <= 18!
    endgame_triggered_bp = 10**9
    beam_triggered_bp = 10**9
    stagnant = 0
    restarts = 0
    iters = 0
    while time.perf_counter() < deadline:
        iters += 1
        bp_cur, missing, extra = _bp_diff(spec.pt, cur_pred_pt)
        n_viol_cur = cur_key[0]
        if n_viol_cur == 0 and 0 < bp_cur <= 18 and bp_cur < endgame_triggered_bp and (deadline - time.perf_counter()) > 2.0:
            endgame_triggered_bp = bp_cur
            eg_dl = min(deadline, time.perf_counter() + min(14.0, (deadline - time.perf_counter()) * 0.30))
            eg_ok, eg_sq, eg_key, eg_ppt, eg_rs = _endgame_triloop_and_extra_finish(
                spec, cur_seq, cur_pred_pt, pool, eg_dl, rng, max_rounds=8
            )
            if eg_ok:
                return _make_record(spec, True, eg_sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"endgame_polish:it{iters}")
            if eg_key < cur_key:
                cur_key, cur_seq, cur_pred_pt = eg_key, eg_sq, eg_ppt
                add_elite(cur_key, cur_seq, cur_pred_pt)
                if eg_key < best_key:
                    best_key, best_seq, best_reasons, best_pred_pt, best_tag = eg_key, list(eg_sq), eg_rs, eg_ppt, f"endgame_polish:it{iters}"
                bp_cur, missing, extra = _bp_diff(spec.pt, cur_pred_pt)
                stagnant = 0
        if n_viol_cur == 0 and 0 < bp_cur <= 16 and (bp_cur < beam_triggered_bp or stagnant >= 10) and (deadline - time.perf_counter()) > 3.0:
            beam_triggered_bp = min(beam_triggered_bp, bp_cur)
            bm_dl = min(deadline, time.perf_counter() + min(24.0, (deadline - time.perf_counter()) * 0.40))
            bm_ok, bm_sq, bm_key, bm_ppt, bm_rs = _beam_repair_search(
                spec, cur_seq, cur_pred_pt, pool, bm_dl, rng, beam_width=(6 if spec.n <= 1400 else 5), max_depth=(5 if bp_cur <= 8 else 4)
            )
            if bm_ok:
                return _make_record(spec, True, bm_sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"beam_polish:it{iters}")
            if bm_key < cur_key:
                cur_key, cur_seq, cur_pred_pt = bm_key, bm_sq, bm_ppt
                add_elite(cur_key, cur_seq, cur_pred_pt)
                if bm_key < best_key:
                    best_key, best_seq, best_reasons, best_pred_pt, best_tag = bm_key, list(bm_sq), bm_rs, bm_ppt, f"beam_polish:it{iters}"
                bp_cur, missing, extra = _bp_diff(spec.pt, cur_pred_pt)
                stagnant = 0
            elif stagnant >= 10:
                beam_triggered_bp = 0  # avoid re-triggering on identical basin until bp improves or restart

        moves = _generate_repair_moves(
            spec,
            cur_seq,
            cur_pred_pt,
            missing,
            extra,
            n_viol_cur,
            rng,
            max_moves=batch_size,
            stagnant=stagnant,
            elite_seqs=[e[1] for e in elites],
            visited_seqs=visited_seqs,
        )
        if not moves:
            stagnant += 1
        else:
            cand_seqs = [_apply_changes_copy(cur_seq, ch) for _, ch in moves]
            cand_strs = [_seq_to_str(s) for s in cand_seqs]
            visited_seqs.update(cand_strs)
            preds = pool.fold_batch(cand_strs)

            # Check for exact solve & track improvements
            improving: List[Tuple[Tuple[int, int, float], str, List[Tuple[int, int]], List[int], str, float, List[str], List[int]]] = []
            best_cand = None
            for (tag, ch), sq, (pred_s, pred_sc) in zip(moves, cand_seqs, preds):
                ok, n_viol, reasons = spec.check_full(sq, pred_s)
                ppt = parse_pair_table(pred_s)
                bp, _, _ = _bp_diff(spec.pt, ppt)
                gap = pred_sc - spec.tm.score(sq)
                if ok:
                    return _make_record(spec, True, sq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"polish:{tag}:it{iters}")
                key = (n_viol, bp, round(gap, 4))
                if key < best_key:
                    best_key = key
                    best_seq = list(sq)
                    best_pred_s = pred_s
                    best_pred_sc = pred_sc
                    best_reasons = reasons
                    best_pred_pt = ppt
                    best_tag = f"polish:{tag}:it{iters}"
                if key < cur_key:
                    improving.append((key, tag, ch, sq, pred_s, pred_sc, reasons, ppt))
                if best_cand is None or key < best_cand[0]:
                    best_cand = (key, tag, ch, sq, pred_s, pred_sc, reasons, ppt)

            # Disjoint-improvement batch merging! (Huge win for long RNAs with independent defects!)
            if len(improving) >= 2 and time.perf_counter() < deadline:
                improving.sort(key=lambda x: x[0])
                used_pos: Set[int] = set()
                merged_ch: List[Tuple[int, int]] = []
                n_merged = 0
                for _, _, ch, *_ in improving:
                    p_set = {p for p, _ in ch}
                    if not (p_set & used_pos):
                        used_pos |= p_set
                        merged_ch.extend(ch)
                        n_merged += 1
                        if n_merged >= 5:
                            break
                if n_merged >= 2 and spec.can_apply_changes(cur_seq, merged_ch):
                    msq = _apply_changes_copy(cur_seq, merged_ch)
                    mpred_s, mpred_sc = pool.fold(_seq_to_str(msq))
                    mok, mn_viol, mreasons = spec.check_full(msq, mpred_s)
                    mppt = parse_pair_table(mpred_s)
                    mbp, _, _ = _bp_diff(spec.pt, mppt)
                    mgap = mpred_sc - spec.tm.score(msq)
                    if mok:
                        return _make_record(spec, True, msq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"merge{n_merged}:it{iters}")
                    mkey = (mn_viol, mbp, round(mgap, 4))
                    if mkey < improving[0][0]:
                        improving.insert(0, (mkey, f"merge{n_merged}", merged_ch, msq, mpred_s, mpred_sc, mreasons, mppt))
                        if mkey < best_key:
                            best_key = mkey
                            best_seq = list(msq)
                            best_reasons = mreasons
                            best_pred_pt = mppt
                            best_tag = f"merge{n_merged}:it{iters}"

            if improving:
                improving.sort(key=lambda x: x[0])
                cur_key, ctag, _, cur_seq, _, _, _, cur_pred_pt = improving[0]
                cur_tag = ctag
                add_elite(cur_key, cur_seq, cur_pred_pt)
                stagnant = 0
            elif best_cand is not None:
                # Simulated annealing acceptance (avoid blind neutral drift!)
                ckey, ctag, _, csq, _, _, _, cppt = best_cand
                d_bp = ckey[1] - cur_key[1]
                d_gap = ckey[2] - cur_key[2]
                temp = 0.55 + 0.45 * min(stagnant, 6)
                accept = False
                if ckey[0] < cur_key[0]:
                    accept = True
                elif ckey[0] == cur_key[0]:
                    if d_bp == 0 and d_gap < -0.05:
                        accept = True
                    elif d_bp <= 4:
                        prob = math.exp(-(max(0, d_bp) * 0.6 + max(0.0, d_gap) * 0.6) / temp)
                        if rng.random() < prob:
                            accept = True
                if accept:
                    cur_key, cur_seq, cur_pred_pt = ckey, list(csq), cppt
                stagnant += 1
            else:
                stagnant += 1

        # NEVER throw away a strong elite (e.g. bp=1..150 on L=1000-2200)!
        restart_thresh = 24 if spec.n <= 600 else 18
        if stagnant >= restart_thresh and time.perf_counter() < deadline - 0.5:
            restarts += 1
            stagnant = 0
            beam_triggered_bp = 10**9
            # Switch to next queued ef_surr near-miss seed if available!
            if pending_init_seeds:
                pk_s, pseq_s, pppt_s = pending_init_seeds.pop(0)
                cur_key, cur_seq, cur_pred_pt = pk_s, list(pseq_s), pppt_s
                add_elite(cur_key, cur_seq, cur_pred_pt)
                endgame_triggered_bp = 10**9
                if cur_key < best_key:
                    best_key, best_seq, best_pred_pt = cur_key, list(cur_seq), cur_pred_pt
                continue
            # 75% of restarts perturb best_seq directly in defect zones; 25% try fresh start!
            if restarts % 4 != 0:
                cur_seq = list(best_seq)
                cur_pred_pt = best_pred_pt
                _, miss_e, extra_e = _bp_diff(spec.pt, cur_pred_pt)
                dp = list({i for i, j in miss_e} | {j for i, j in miss_e} | {u for u, v in extra_e} | {v for u, v in extra_e})
                rng.shuffle(dp)
                counts = spec.count_target_pairs(cur_seq)
                # Also swap 1-2 GC pairs from 2-GC stems into missing stems
                miss_pks_e = [spec.tm.pair_idx[i] for i, j in miss_e if spec.tm.pair_idx[i] in spec.free_pairs and spec.allowed_by_kind[spec.tm.pair_idx[i]][0]]
                stem_gc_e = [0] * len(spec.tm.stems)
                for pk, (i, j) in enumerate(spec.pairs):
                    if PAIR_KIND_MAT[cur_seq[i]][cur_seq[j]] == 0:
                        stem_gc_e[spec.tm.stem_of_pair[pk]] += 1
                don_e = [pk for pk in spec.free_pairs if stem_gc_e[spec.tm.stem_of_pair[pk]] >= 2 and PAIR_KIND_MAT[cur_seq[spec.pairs[pk][0]]][cur_seq[spec.pairs[pk][1]]] == 0 and spec.allowed_by_kind[pk][1]]
                if miss_pks_e and don_e:
                    mpk = rng.choice(miss_pks_e)
                    dpk = rng.choice(don_e)
                    if mpk != dpk and PAIR_KIND_MAT[cur_seq[spec.pairs[mpk][0]]][cur_seq[spec.pairs[mpk][1]]] == 1:
                        mi, mj = spec.pairs[mpk]
                        di, dj = spec.pairs[dpk]
                        nu, nv = rng.choice(spec.allowed_by_kind[mpk][0])
                        du, dv = rng.choice(spec.allowed_by_kind[dpk][1])
                        ch_sw = ((mi, nu), (mj, nv), (di, du), (dj, dv))
                        if spec.can_apply_changes(cur_seq, ch_sw, counts):
                            for p, nb in ch_sw:
                                cur_seq[p] = nb
                for p in dp[: min(8, max(3, len(dp) // 2))]:
                    if spec.pt[p] == -1 and not spec.locked[p]:
                        nb = rng.choice([b for b in range(4) if b != cur_seq[p]])
                        if spec.local_run_ok(cur_seq, p, nb):
                            cur_seq[p] = nb
                        continue
                    pk = spec.tm.pair_idx[p]
                    if pk >= 0 and pk in spec.free_pairs:
                        i, j = spec.pairs[pk]
                        ck = PAIR_KIND_MAT[cur_seq[i]][cur_seq[j]]
                        alts = [xy for xy in spec.allowed_by_kind[pk][ck] if xy != (cur_seq[i], cur_seq[j])]
                        if alts:
                            nu, nv = rng.choice(alts)
                            if spec.can_apply_changes(cur_seq, ((i, nu), (j, nv)), counts):
                                cur_seq[i], cur_seq[j] = nu, nv
                ps, psc = pool.fold(_seq_to_str(cur_seq))
                ok, n_viol, reasons = spec.check_full(cur_seq, ps)
                ppt = parse_pair_table(ps)
                bp, _, _ = _bp_diff(spec.pt, ppt)
                gap = psc - spec.tm.score(cur_seq)
                if ok:
                    return _make_record(spec, True, cur_seq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"restart_best:{restarts}")
                cur_key = (n_viol, bp, round(gap, 4))
                cur_pred_pt = ppt
                if cur_key < best_key:
                    best_key, best_seq, best_reasons, best_pred_pt = cur_key, list(cur_seq), reasons, ppt
            else:
                strat = ("anti_repeat", "balanced_random", "stem_balanced", "anti_repeat", "seg_cu_ga", "junction_first")[restarts % 6]
                gcf = rng.choice((0.55, 0.70, 0.85, 0.94)) if spec.high[0] == spec.n_bp else 1.0
                nsq = _build_initial_seq(spec, strat, rng, gc_frac=gcf)
                if spec.n <= 2500 and (deadline - time.perf_counter()) > 1.0:
                    nsq = _ef_fast_optimize(spec, nsq, rng, max_steps=min(500, max(120, spec.n)), time_budget=min(0.4, (deadline - time.perf_counter()) * 0.08))
                if spec.n >= 650 and (deadline - time.perf_counter()) > 4.0:
                    nsq = _prepolish_domains(spec, nsq, pool, time.perf_counter() + min(4.0, (deadline - time.perf_counter()) * 0.15), rng, max_rounds=4)
                ps, psc = pool.fold(_seq_to_str(nsq))
                ok, n_viol, reasons = spec.check_full(nsq, ps)
                ppt = parse_pair_table(ps)
                bp, _, _ = _bp_diff(spec.pt, ppt)
                gap = psc - spec.tm.score(nsq)
                if ok:
                    return _make_record(spec, True, nsq, 0, 0.0, [], pool.total_folds - start_folds, time.perf_counter() - t0, f"restart_fresh:{restarts}")
                nkey = (n_viol, bp, round(gap, 4))
                add_elite(nkey, nsq, ppt)
                if nkey < best_key:
                    best_key, best_seq, best_reasons, best_pred_pt = nkey, list(nsq), reasons, ppt
                    cur_key, cur_seq, cur_pred_pt = nkey, list(nsq), ppt

    return _make_record(
        spec,
        False,
        best_seq,
        best_key[1],
        best_key[2],
        best_reasons,
        pool.total_folds - start_folds,
        time.perf_counter() - t0,
        best_tag,
    )


def _run_ef_surr_warmstarts(row: dict, seconds: float, seed: int = 0) -> List[str]:
    """Optional Stage-A multi-seed warm-start using EternaFold surrogate solvers if installed.

    Gracefully returns [] if autokit_switch or contrafold isn't available (so standalone
    Sherlock use needs only LINEARFOLD_E). Collects ALL unique near-miss sequences across
    ef_long900, ef_short, and ef_locked (when locked) — NEVER discarding one surrogate's
    near-miss or returning early without preserving alternatives for real LinearFoldE check!
    """
    import subprocess
    import tempfile

    if seconds <= 2.0:
        return []
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    kit_dir = os.environ.get("SWITCH_KIT_DIR") or next(
        (p for p in (
            f"{ghome}/rhiju/rnanvil/autokit_switch/kit" if ghome else "",
            f"{home}/src/autokit_switch/kit" if home else "",
        ) if p and os.path.isdir(p)),
        "",
    )
    lib_dir = os.environ.get("SWITCH_LIB_DIR") or next(
        (p for p in (
            f"{ghome}/rhiju/rnanvil/autokit_switch/library" if ghome else "",
            f"{home}/src/autokit_switch/library" if home else "",
        ) if p and os.path.isdir(p)),
        "",
    )
    if not kit_dir or not lib_dir:
        return []
    runner = os.path.join(kit_dir, "runner.py")
    if not os.path.isfile(runner):
        return []
    L = len(row["structure"])
    has_locks = "x" in (row.get("locks") or "")
    # Adaptive cap: contrafold is O(L^3), so cap it tightly on very long RNAs so
    # native O(L*beam) LinearFoldE polishing gets the lion's share of the budget.
    if L > 1500:
        seconds = min(seconds, 25.0)
        plan = [("ef_long900_16664185_g01.py", seed)]
    elif L > 800:
        seconds = min(seconds, 52.0)
        plan = [("ef_long900_16664185_g01.py", seed), ("ef_short_16649417_g01.py", seed)]
    elif L < 320 and has_locks:
        seconds = min(seconds, 48.0)
        plan = [("ef_locked_16664488_g01.py", seed), ("ef_short_16649417_g01.py", seed), ("ef_long900_16664185_g01.py", seed)]
    elif L < 380:
        seconds = min(seconds, 48.0)
        plan = [("ef_short_16649417_g01.py", seed), ("ef_long900_16664185_g01.py", seed)]
    else:
        seconds = min(seconds, 52.0)
        plan = [("ef_long900_16664185_g01.py", seed), ("ef_short_16649417_g01.py", seed)]
        if has_locks:
            plan.append(("ef_locked_16664488_g01.py", seed))
    plan = [(os.path.join(lib_dir, s), sd) for s, sd in plan if os.path.isfile(os.path.join(lib_dir, s))]
    if not plan:
        return []

    t0 = time.perf_counter()
    deadline = t0 + seconds
    fields = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]
    collected: List[Tuple[int, float, str]] = []
    seen_s: Set[str] = set()
    py = os.environ.get("INV_RNA_PY") or sys.executable
    with tempfile.TemporaryDirectory(prefix="lfe_efsurr_") as td:
        pcsv = os.path.join(td, "surr.csv")
        with open(pcsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            r2 = {k: row.get(k, "") for k in fields}
            r2["folder"] = "EternaFold"
            w.writerow(r2)
        env = dict(os.environ)
        env["SWITCH_PUZZLES"] = pcsv
        if not env.get("ETERNAFOLD") and home:
            cf = f"{home}/src/eterna_engines/EternaFold/src/contrafold"
            if os.path.isfile(cf):
                env["ETERNAFOLD"] = cf
        if not env.get("ETERNAFOLD_PARAMS") and home:
            ep = f"{home}/src/eterna_engines/EternaFold/parameters/EternaFoldParams.v1"
            if os.path.isfile(ep):
                env["ETERNAFOLD_PARAMS"] = ep
        if not env.get("SWITCH_LIBRNA") and home:
            lr = f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so"
            if os.path.isfile(lr):
                env["SWITCH_LIBRNA"] = lr
        for s_idx, (spath, sd) in enumerate(plan):
            rem = deadline - time.perf_counter()
            if rem <= 2.0:
                break
            frac = 0.55 if (len(plan) == 2 and s_idx == 0) else (0.45 if s_idx == 0 else (0.55 if s_idx < len(plan) - 1 else 1.0))
            use_s = max(2, int(min(rem * frac, rem)))
            try:
                p = subprocess.run(
                    [py, runner, spath, str(row["puzzle_id"]), str(use_s), str(sd)],
                    env=env, cwd=kit_dir, capture_output=True, text=True, timeout=use_s + 45,
                )
                for ln in reversed(p.stdout.splitlines()):
                    if ln.strip().startswith("{"):
                        d = json.loads(ln.strip())
                        sq = (d.get("seq") or "").strip().upper()
                        bp = int(d["bp"]) if d.get("bp") is not None else 10**8
                        gap = float(d["gap"]) if d.get("gap") is not None else 1e8
                        if sq and len(sq) == L and not (set(sq) - set("ACGU")) and sq not in seen_s:
                            seen_s.add(sq)
                            collected.append((bp, gap, sq))
                        break
            except Exception:
                continue
    collected.sort(key=lambda x: (x[0], x[1]))
    return [x[2] for x in collected]


def _run_ef_surr_warmstart(row: dict, seconds: float, seed: int = 0) -> Optional[str]:
    seqs = _run_ef_surr_warmstarts(row, seconds=seconds, seed=seed)
    return seqs[0] if seqs else None


def _mp_run_one(row: dict, seconds: float, workers: int, seed: int, lfe_bin: Optional[str], ef_surr_s: float = 0.0, init_list_in: Optional[List[str]] = None) -> dict:
    t0 = time.perf_counter()
    init_list: List[str] = list(init_list_in) if init_list_in else []
    if not init_list and ef_surr_s > 0.0:
        use_ef = min(ef_surr_s, seconds * 0.65)
        init_list = _run_ef_surr_warmstarts(row, seconds=use_ef, seed=seed)
    rem = max(3.0, seconds - (time.perf_counter() - t0))
    params = EFParams()
    with LinearFoldEPool(workers=workers, bin_path=lfe_bin) as pool:
        rec = polish_puzzle(row, pool, seconds=rem, init_seqs=init_list, seed=seed, params=params)
    rec["elapsed_s"] = round(time.perf_counter() - t0, 3)
    rec["used_ef_surr"] = bool(init_list)
    rec["n_ef_seeds"] = len(init_list)
    return rec


def _extract_seeds_for_pid(seeds_map: dict, pid: str) -> List[str]:
    entry = seeds_map.get(str(pid)) or {}
    out: List[str] = []
    for k in ("best_feas_seq", "best_near_seq"):
        v = (entry.get(k) or "").strip().upper()
        if v and v not in out:
            out.append(v)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Native LinearFoldE beam-aware solver & polisher (zero LLM tokens)")
    ap.add_argument("--csv", required=True, help="Input puzzles CSV")
    ap.add_argument("--puzzle-id", default="", help="Single puzzle_id to solve")
    ap.add_argument("--ids", default="", help="Comma-separated puzzle_ids")
    ap.add_argument("--init-seq", default="", help="Optional initial RNA sequence(s), comma-separated (single puzzle mode)")
    ap.add_argument("--init-seqs-file", default="", help="Optional file with one initial RNA sequence per line (single puzzle mode)")
    ap.add_argument("--seeds-json", default="", help="Optional Pass-3 warm-start seeds JSON (best_feas_seq / best_near_seq)")
    ap.add_argument("--seconds", type=float, default=90.0, help="Per-puzzle time budget (s)")
    ap.add_argument("--workers", type=int, default=1, help="Persistent linearfold_e workers per puzzle")
    ap.add_argument("--jobs", type=int, default=1, help="Concurrent puzzles (each gets --workers LFE procs)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ef-surr-s", type=float, default=0.0, help="Optional Stage-A EternaFold surrogate warm-start budget (s)")
    ap.add_argument("--lfe-bin", default="", help="Optional explicit path to linearfold_e binary")
    ap.add_argument("--out", default="", help="Optional output JSONL path")
    ap.add_argument("--json", action="store_true", help="Print single JSON line to stdout")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.csv)))
    if args.puzzle_id:
        rows = [r for r in rows if str(r["puzzle_id"]) == str(args.puzzle_id)]
    elif args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if str(r["puzzle_id"]) in want]
    if not rows:
        print("No matching puzzles found", file=sys.stderr)
        return 1

    params = EFParams()
    lfe_bin = args.lfe_bin or None

    file_inits: List[str] = []
    if args.init_seqs_file and os.path.isfile(args.init_seqs_file):
        file_inits = [ln.strip() for ln in open(args.init_seqs_file) if ln.strip()]
    seeds_map = json.load(open(args.seeds_json)) if args.seeds_json and os.path.isfile(args.seeds_json) else {}

    if len(rows) == 1 or args.jobs <= 1:
        results = []
        with LinearFoldEPool(workers=args.workers, bin_path=lfe_bin) as pool:
            for r in rows:
                t_r0 = time.perf_counter()
                init_list: List[str] = []
                if len(rows) == 1:
                    if args.init_seq:
                        init_list.append(args.init_seq)
                    init_list.extend(file_inits)
                for sq_s in _extract_seeds_for_pid(seeds_map, r["puzzle_id"]):
                    if sq_s not in init_list:
                        init_list.append(sq_s)
                if not init_list and args.ef_surr_s > 0.0:
                    init_list = _run_ef_surr_warmstarts(r, seconds=min(args.ef_surr_s, args.seconds * 0.65), seed=args.seed)
                rem_s = max(3.0, args.seconds - (time.perf_counter() - t_r0))
                rec = polish_puzzle(r, pool, seconds=rem_s, init_seqs=init_list, seed=args.seed, params=params)
                rec["elapsed_s"] = round(time.perf_counter() - t_r0, 3)
                rec["used_ef_surr"] = bool(init_list)
                rec["n_ef_seeds"] = len(init_list)
                results.append(rec)
                if args.json and len(rows) == 1:
                    print(json.dumps(rec), flush=True)
                elif not args.json:
                    status = "SOLVED" if rec["solved"] else "MISS  "
                    print(f"[{status}] {rec['puzzle_id']:>8s} L={rec['length']:4d} bp={rec['bp']:3d} gap={rec['gap']:6.2f} folds={rec['folds']:4d} {rec['elapsed_s']:5.1f}s {rec['stage']} {rec['reasons'][:1]}", flush=True)
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed
        results = []
        out_fh = open(args.out, "w") if args.out else None
        done = 0
        solved = 0
        t_all = time.perf_counter()

        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            futs = [
                ex.submit(_mp_run_one, r, args.seconds, args.workers, args.seed, lfe_bin, args.ef_surr_s, _extract_seeds_for_pid(seeds_map, r["puzzle_id"]))
                for r in rows
            ]
            for fut in as_completed(futs):
                rec = fut.result()
                results.append(rec)
                done += 1
                if rec["solved"]:
                    solved += 1
                if out_fh:
                    out_fh.write(json.dumps(rec) + "\n")
                    out_fh.flush()
                status = "SOLVED" if rec["solved"] else "MISS  "
                print(f"[{done:2d}/{len(rows)}] [{status}] {rec['puzzle_id']:>8s} L={rec['length']:4d} bp={rec['bp']:3d} gap={rec['gap']:6.2f} folds={rec['folds']:4d} {rec['elapsed_s']:5.1f}s {rec['stage']} {rec['reasons'][:1]}", flush=True)
        if out_fh:
            out_fh.close()
        print(f"DONE: {solved}/{len(rows)} ({100*solved/len(rows):.1f}%) in {time.perf_counter()-t_all:.1f}s", flush=True)
        return 0

    if args.out:
        with open(args.out, "w") as f:
            for rec in results:
                f.write(json.dumps(rec) + "\n")
    if not args.json:
        sol = sum(1 for r in results if r["solved"])
        print(f"DONE: {sol}/{len(results)} ({100*sol/len(results):.1f}%)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
