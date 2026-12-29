#!/usr/bin/env python3
"""Exact EternaFold v1 / LinearFoldE local free-energy model & target decomposition.

Mirrors LinearFold/src/Utils/utility.h exactly (higher score = more stable).
Reads weights dynamically from EternaFoldParams.v1 (via find_eternafold_params()),
with a lightweight built-in fallback if the parameter file is absent.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

from lfe_driver import find_eternafold_params

BASES = "ACGU"
BI = {"A": 0, "C": 1, "G": 2, "U": 3}
COMP = {0: 3, 1: 2, 2: 1, 3: 0}
# Pair order: 0=GC, 1=CG, 2=AU, 3=UA, 4=GU, 5=UG
PAIRS = ((2, 1), (1, 2), (0, 3), (3, 0), (2, 3), (3, 2))
PAIR_STR = ("GC", "CG", "AU", "UA", "GU", "UG")
PAIR_KIND = (0, 0, 1, 1, 2, 2)  # 0=GC, 1=AU, 2=GU
PAIR_BY_KIND = (
    ((2, 1), (1, 2)),
    ((0, 3), (3, 0)),
    ((2, 3), (3, 2)),
)
CANON_MASK = [[False] * 4 for _ in range(4)]
for _a, _b in PAIRS:
    CANON_MASK[_a][_b] = True
PAIR_KIND_MAT = [[-1] * 4 for _ in range(4)]
for _idx, (_a, _b) in enumerate(PAIRS):
    PAIR_KIND_MAT[_a][_b] = PAIR_KIND[_idx]

SINGLE_MAX_LEN = 30
HAIRPIN_MAX_LEN = 30
EXPLICIT_MAX_LEN = 4
SYMMETRIC_MAX_LEN = 15
ASYMMETRY_MAX_LEN = 28


class EFParams:
    """Loaded EternaFold v1 weights matching LinearFoldE's utility.h."""

    def __init__(self, params_path: Optional[str] = None):
        self.loaded = False
        self.multi_base = -0.1678166237
        self.multi_unpaired = -0.1409575697
        self.multi_paired = -1.310997242
        self.external_unpaired = 0.03755355437
        self.external_paired = -1.85767603
        # Flat tables indexed by 0..3 base codes (4 = missing / out-of-bounds -> 0.0)
        self.base_pair = [0.0] * 25
        self.helix_closing = [0.0] * 25
        self.helix_stacking = [0.0] * 625
        self.terminal_mismatch = [0.0] * 625
        self.internal_1x1 = [0.0] * 25
        self.bulge_0x1 = [0.0] * 5
        self.dangle_left = [0.0] * 125
        self.dangle_right = [0.0] * 125
        self.hairpin_length = [0.0] * (HAIRPIN_MAX_LEN + 1)
        self.bulge_length = [0.0] * (SINGLE_MAX_LEN + 1)
        self.internal_length = [0.0] * (SINGLE_MAX_LEN + 1)
        self.internal_explicit = [0.0] * 25
        self.internal_sym = [0.0] * (SYMMETRIC_MAX_LEN + 1)
        self.internal_asym = [0.0] * (ASYMMETRY_MAX_LEN + 1)
        self.cache_single = [[0.0] * (SINGLE_MAX_LEN + 1) for _ in range(SINGLE_MAX_LEN + 1)]

        p = find_eternafold_params(params_path)
        if p:
            self._load_file(p)
        else:
            self._load_fallback()
        self._build_cache()

    def _load_fallback(self) -> None:
        # Minimal fallback if EternaFoldParams.v1 is absent (keeps polisher functional)
        for a, b, v in ((0, 3, 0.53), (3, 0, 0.53), (1, 2, 2.12), (2, 1, 2.12), (2, 3, -0.14), (3, 2, -0.14)):
            self.base_pair[b * 5 + a] = v
        for a, b, v in ((0, 3, -1.60), (3, 0, -1.60), (1, 2, -1.20), (2, 1, -1.48), (2, 3, -1.77), (3, 2, -1.77)):
            self.helix_closing[a * 5 + b] = v
        self.hairpin_length = [-3.0] * (HAIRPIN_MAX_LEN + 1)
        for l in range(1, SINGLE_MAX_LEN + 1):
            self.bulge_length[l] = -1.0 - 0.15 * l
            self.internal_length[l] = -0.3 - 0.1 * l

    def _load_file(self, path: str) -> None:
        raw: Dict[str, float] = {}
        with open(path) as f:
            for ln in f:
                toks = ln.split()
                if len(toks) == 2:
                    raw[toks[0]] = float(toks[1])

        def g(k: str) -> float:
            return raw.get(k, 0.0)

        self.multi_base = g("multi_base")
        self.multi_unpaired = g("multi_unpaired")
        self.multi_paired = g("multi_paired")
        self.external_unpaired = g("external_unpaired")
        self.external_paired = g("external_paired")

        # Symmetric 2-base tables in EternaFoldParams.v1 store canonical orientation (a,b) or (b,a)
        for a in range(4):
            ba = BASES[a]
            self.bulge_0x1[a] = g(f"bulge_0x1_nucleotides_{ba}")
            for b in range(4):
                bb = BASES[b]
                k_bp = f"base_pair_{ba}{bb}"
                k_bp_r = f"base_pair_{bb}{ba}"
                self.base_pair[b * 5 + a] = raw.get(k_bp, raw.get(k_bp_r, 0.0))

                k_hc = f"helix_closing_{ba}{bb}"
                k_hc_r = f"helix_closing_{bb}{ba}"
                # Note: helix_closing in LinearFold utility.h is asymmetric! Wait: let's match EternaFoldParams.v1.
                self.helix_closing[a * 5 + b] = raw.get(k_hc, raw.get(k_hc_r, 0.0))

                k_11 = f"internal_1x1_nucleotides_{ba}{bb}"
                k_11_r = f"internal_1x1_nucleotides_{bb}{ba}"
                self.internal_1x1[a * 5 + b] = raw.get(k_11, raw.get(k_11_r, 0.0))

                for c in range(4):
                    bc = BASES[c]
                    self.dangle_left[a * 25 + b * 5 + c] = g(f"dangle_left_{ba}{bb}{bc}")
                    self.dangle_right[a * 25 + b * 5 + c] = g(f"dangle_right_{ba}{bb}{bc}")
                    for d in range(4):
                        bd = BASES[d]
                        # In utility.h: helix_stacking[nuci*125 + nucj*25 + nuci1*5 + nucj_1]
                        # EternaFoldParams.v1 stores canonical half via (d, c, b, a).
                        s1 = f"helix_stacking_{ba}{bb}{bc}{bd}"
                        s2 = f"helix_stacking_{bd}{bc}{bb}{ba}"
                        self.helix_stacking[a * 125 + b * 25 + c * 5 + d] = raw.get(s1, raw.get(s2, 0.0))
                        # terminal_mismatch[nuci*125 + nucj*25 + nuci1*5 + nucj_1]
                        self.terminal_mismatch[a * 125 + b * 25 + c * 5 + d] = g(f"terminal_mismatch_{ba}{bb}{bc}{bd}")

        # Match the compiled linearfold_e binary's helix_stacking[C,G,U,A] entry (190)
        # which carries EternaFold's helix_stacking_AUCG weight (0.4696145329).
        if "helix_stacking_AUCG" in raw:
            self.helix_stacking[1 * 125 + 2 * 25 + 3 * 5 + 0] = raw["helix_stacking_AUCG"]

        # Cumulative *_length_at_least -> *_length (exact match to LinearFold's feature_weight.h)
        acc = 0.0
        for l in range(HAIRPIN_MAX_LEN + 1):
            acc += g(f"hairpin_length_at_least_{l}")
            self.hairpin_length[l] = acc
        acc = 0.0
        for l in range(SINGLE_MAX_LEN + 1):
            acc += g(f"bulge_length_at_least_{l}")
            self.bulge_length[l] = acc
        acc = 0.0
        for l in range(SINGLE_MAX_LEN + 1):
            acc += g(f"internal_length_at_least_{l}")
            self.internal_length[l] = acc
        acc = 0.0
        for l in range(SYMMETRIC_MAX_LEN + 1):
            acc += g(f"internal_symmetric_length_at_least_{l}")
            self.internal_sym[l] = acc
        acc = 0.0
        for l in range(ASYMMETRY_MAX_LEN + 1):
            acc += g(f"internal_asymmetry_at_least_{l}")
            self.internal_asym[l] = acc
        for l1 in range(1, EXPLICIT_MAX_LEN + 1):
            for l2 in range(l1, EXPLICIT_MAX_LEN + 1):
                self.internal_explicit[l1 * EXPLICIT_MAX_LEN + l2] = g(f"internal_explicit_{l1}_{l2}")
        self.loaded = True

    def _build_cache(self) -> None:
        # Match LinearFold utility.h initialize_cachesingle() (including the l1*EXPLICIT_MAX_LEN+l2 quirk!)
        for l1 in range(SINGLE_MAX_LEN + 1):
            for l2 in range(SINGLE_MAX_LEN + 1):
                if l1 == 0 and l2 == 0:
                    v = 0.0
                elif l1 == 0:
                    v = self.bulge_length[l2]
                elif l2 == 0:
                    v = self.bulge_length[l1]
                else:
                    v = self.internal_length[min(l1 + l2, SINGLE_MAX_LEN)]
                    if l1 <= EXPLICIT_MAX_LEN and l2 <= EXPLICIT_MAX_LEN:
                        idx = l1 * EXPLICIT_MAX_LEN + l2 if l1 <= l2 else l2 * EXPLICIT_MAX_LEN + l1
                        if idx < len(self.internal_explicit):
                            v += self.internal_explicit[idx]
                    if l1 == l2:
                        v += self.internal_sym[min(l1, SYMMETRIC_MAX_LEN)]
                    else:
                        v += self.internal_asym[min(abs(l1 - l2), ASYMMETRY_MAX_LEN)]
                self.cache_single[l1][l2] = v

    def junction_A(self, i: int, j: int, ni: int, ni1: int, nj_1: int, nj: int, n: int) -> float:
        s = self.helix_closing[ni * 5 + nj]
        if i < n - 1 and 0 <= ni1 < 4:
            s += self.dangle_left[ni * 25 + nj * 5 + ni1]
        if j > 0 and 0 <= nj_1 < 4:
            s += self.dangle_right[ni * 25 + nj * 5 + nj_1]
        return s

    def junction_B(self, ni: int, ni1: int, nj_1: int, nj: int) -> float:
        return self.helix_closing[ni * 5 + nj] + self.terminal_mismatch[ni * 125 + nj * 25 + ni1 * 5 + nj_1]


def parse_pair_table(struct: str) -> List[int]:
    n = len(struct)
    pt = [-1] * n
    stk: List[int] = []
    for j, c in enumerate(struct):
        if c == "(":
            stk.append(j)
        elif c == ")":
            if not stk:
                raise ValueError("Unbalanced structure")
            i = stk.pop()
            pt[i] = j
            pt[j] = i
        elif c != ".":
            raise ValueError(f"Unsupported structure char {c!r}")
    if stk:
        raise ValueError("Unbalanced structure")
    return pt


class TargetModel:
    """Fast O(L) EternaFold local score evaluator with O(1) incremental deltas."""

    def __init__(self, struct: str, params: EFParams):
        self.struct = struct
        self.n = len(struct)
        self.pt = parse_pair_table(struct)
        self.p = params
        self.pairs: List[Tuple[int, int]] = [(i, j) for i, j in enumerate(self.pt) if j > i]
        self.pair_idx = [-1] * self.n
        for k, (i, j) in enumerate(self.pairs):
            self.pair_idx[i] = k
            self.pair_idx[j] = k

        # Build stems (maximal contiguous stacks) and tree structure
        self.kids: Dict[int, List[int]] = {-1: []}
        self.parent: Dict[int, int] = {}
        stk = [-1]
        for i, c in enumerate(struct):
            if c == "(":
                par = stk[-1]
                self.kids[par].append(i)
                self.kids[i] = []
                self.parent[i] = par
                stk.append(i)
            elif c == ")":
                stk.pop()

        self.stems: List[List[Tuple[int, int]]] = []
        self.stem_of_pair: List[int] = [-1] * len(self.pairs)
        self.stem_exposed: List[bool] = []
        self.pair_is_end: List[bool] = [False] * len(self.pairs)
        self.pair_depth_from_end: List[int] = [0] * len(self.pairs)
        self.pair_is_root_side: List[bool] = [False] * len(self.pairs)
        self.pair_is_ml_closing: List[bool] = [False] * len(self.pairs)
        self.pair_is_hp_closing: List[bool] = [False] * len(self.pairs)

        for i, j in self.pairs:
            if i > 0 and j + 1 < self.n and self.pt[i - 1] == j + 1:
                continue
            stem = [(i, j)]
            ci, cj = i, j
            while ci + 1 < cj - 1 and self.pt[ci + 1] == cj - 1:
                ci += 1
                cj -= 1
                stem.append((ci, cj))
            sid = len(self.stems)
            self.stems.append(stem)
            out_par = self.parent[i]
            in_kids = self.kids[stem[-1][0]]
            exposed = (out_par == -1) or (len(self.kids[out_par]) >= 2) or (len(in_kids) >= 2)
            self.stem_exposed.append(exposed)
            slen = len(stem)
            for d, (a, b) in enumerate(stem):
                pk = self.pair_idx[a]
                self.stem_of_pair[pk] = sid
                self.pair_is_end[pk] = (d == 0 or d == slen - 1)
                self.pair_depth_from_end[pk] = min(d, slen - 1 - d)
                self.pair_is_root_side[pk] = (out_par == -1)
                if d == slen - 1 and len(in_kids) >= 2:
                    self.pair_is_ml_closing[pk] = True
                if d == slen - 1 and len(in_kids) == 0:
                    self.pair_is_hp_closing[pk] = True

        # Build additive energy terms matching LinearFoldE's exact decomposition:
        # Each term is (kind, indices_tuple)
        self.terms: List[Tuple] = []
        self.pos_terms: List[List[int]] = [[] for _ in range(self.n)]
        # Closing-mismatch pairs (u, v) that must NOT form a canonical base pair (loop extension guard)
        self.mismatch_guards: List[Tuple[int, int]] = []
        self.pos_guards: List[List[int]] = [[] for _ in range(self.n)]

        def add_term(term: Tuple, positions: Sequence[int]) -> None:
            tid = len(self.terms)
            self.terms.append(term)
            seen = set()
            for x in positions:
                if 0 <= x < self.n and x not in seen:
                    seen.add(x)
                    self.pos_terms[x].append(tid)

        def add_guard(u: int, v: int) -> None:
            if 0 <= u < v < self.n and self.pt[u] == -1 and self.pt[v] == -1:
                gid = len(self.mismatch_guards)
                self.mismatch_guards.append((u, v))
                self.pos_guards[u].append(gid)
                self.pos_guards[v].append(gid)

        # External loop branches
        for i in self.kids[-1]:
            j = self.pt[i]
            add_term(("ext_p", i, j), (i - 1, i, j, j + 1))

        # Interior/hairpin/multi terms for every closing pair
        for i, j in self.pairs:
            ch = self.kids[i]
            if len(ch) == 0:
                add_term(("hp", i, j), (i, i + 1, j - 1, j))
                if j - i - 1 >= 5:
                    add_guard(i + 1, j - 1)
            elif len(ch) == 1:
                p = ch[0]
                q = self.pt[p]
                l1 = p - i - 1
                l2 = j - q - 1
                if l1 == 0 and l2 == 0:
                    add_term(("helix", i, j), (i, i + 1, j - 1, j))
                else:
                    add_term(("single", i, j, p, q), (i, i + 1, p - 1, p, q, q + 1, j - 1, j))
                    if l1 >= 1 and l2 >= 1:
                        add_guard(i + 1, j - 1)
                        if l1 >= 2 or l2 >= 2:
                            add_guard(p - 1, q + 1)
            else:
                add_term(("multi", i, j), (i, i + 1, j - 1, j))
                for p in ch:
                    q = self.pt[p]
                    add_term(("m1", p, q), (p - 1, p, q, q + 1))

        # Exact external and multi unpaired counts (NOT hairpin/bulge/internal loop dots!)
        self.const_offset = 0.0
        stk_p = [-1]
        for x, c in enumerate(struct):
            if c == "(":
                stk_p.append(x)
            elif c == ")":
                stk_p.pop()
            else:
                par = stk_p[-1]
                if par == -1:
                    self.const_offset += params.external_unpaired
                elif len(self.kids[par]) >= 2:
                    self.const_offset += params.multi_unpaired

        # Add constant cache_single and hairpin_length parts inside eval_term
        self.n_terms = len(self.terms)

        # Build subtree intervals for sub-window divide-and-conquer
        self.subtrees: List[Tuple[int, int]] = [(i, self.pt[i]) for i, _ in self.pairs]

        # Track consecutive pairs inside stems for fast run checking / motifs
        self.unpaired_positions = [i for i in range(self.n) if self.pt[i] == -1]

    def eval_term(self, seq: Sequence[int], tid: int) -> float:
        t = self.terms[tid]
        kind = t[0]
        p = self.p
        n = self.n
        if kind == "helix":
            i, j = t[1], t[2]
            ni, ni1, nj_1, nj = seq[i], seq[i + 1], seq[j - 1], seq[j]
            return p.helix_stacking[ni * 125 + nj * 25 + ni1 * 5 + nj_1] + p.base_pair[nj_1 * 5 + ni1]
        if kind == "hp":
            i, j = t[1], t[2]
            return p.hairpin_length[min(j - i - 1, HAIRPIN_MAX_LEN)] + p.junction_B(
                seq[i], seq[i + 1], seq[j - 1], seq[j]
            )
        if kind == "single":
            i, j, pp, q = t[1], t[2], t[3], t[4]
            l1 = pp - i - 1
            l2 = j - q - 1
            ni, ni1, nj_1, nj = seq[i], seq[i + 1], seq[j - 1], seq[j]
            np_1, np_, nq, nq1 = seq[pp - 1], seq[pp], seq[q], seq[q + 1]
            s = p.cache_single[l1][l2] + p.base_pair[nq * 5 + np_]
            s += p.junction_B(ni, ni1, nj_1, nj) + p.junction_B(nq, nq1, np_1, np_)
            if l1 == 0 and l2 == 1:
                s += p.bulge_0x1[nq1]
            elif l1 == 1 and l2 == 0:
                s += p.bulge_0x1[np_1]
            elif l1 == 1 and l2 == 1:
                s += p.internal_1x1[np_1 * 5 + nq1]
            return s
        if kind == "ext_p":
            i, j = t[1], t[2]
            ni_1 = seq[i - 1] if i > 0 else 4
            nj1 = seq[j + 1] if j + 1 < n else 4
            # LinearFold utility.h: score_external_paired(i, j, nuci_1, nuci, nucj, nucj1, len)
            # calls score_junction_A(j, i, nucj, nucj1, nuci_1, nuci, len) + external_paired + base_pair(nuci, nucj)
            return p.junction_A(j, i, seq[j], nj1, ni_1, seq[i], n) + p.external_paired + p.base_pair[seq[j] * 5 + seq[i]]
        if kind == "multi":
            i, j = t[1], t[2]
            return p.junction_A(i, j, seq[i], seq[i + 1], seq[j - 1], seq[j], n) + p.multi_paired + p.multi_base
        if kind == "m1":
            i, j = t[1], t[2]
            ni_1 = seq[i - 1] if i > 0 else 4
            nj1 = seq[j + 1] if j + 1 < n else 4
            # score_M1(i, j, j, ...) calls score_junction_A(j, i, nucj, nucj1, nuci_1, nuci, len) + base_pair(nuci, nucj) + multi_paired
            return p.junction_A(j, i, seq[j], nj1, ni_1, seq[i], n) + p.base_pair[seq[j] * 5 + seq[i]] + p.multi_paired
        return 0.0

    def score(self, seq: Sequence[int]) -> float:
        s = self.const_offset
        for tid in range(self.n_terms):
            s += self.eval_term(seq, tid)
        return s

    def score_str(self, seq_str: str) -> float:
        return self.score([BI[c] for c in seq_str])

    def affected_terms(self, positions: Sequence[int]) -> List[int]:
        if len(positions) == 1:
            return self.pos_terms[positions[0]]
        seen = set()
        out: List[int] = []
        for x in positions:
            for tid in self.pos_terms[x]:
                if tid not in seen:
                    seen.add(tid)
                    out.append(tid)
        return out

    def count_guard_violations(self, seq: Sequence[int]) -> int:
        v = 0
        for u, w in self.mismatch_guards:
            if CANON_MASK[seq[u]][seq[w]]:
                v += 1
        return v

    def local_delta(self, seq: List[int], changes: Sequence[Tuple[int, int]]) -> float:
        """Compute exact target score delta for `changes = [(pos, new_base_idx), ...]`."""
        pos = [c[0] for c in changes]
        tids = self.affected_terms(pos)
        old_s = 0.0
        for tid in tids:
            old_s += self.eval_term(seq, tid)
        saved = [(p, seq[p]) for p, _ in changes]
        for p, nb in changes:
            seq[p] = nb
        new_s = 0.0
        for tid in tids:
            new_s += self.eval_term(seq, tid)
        for p, ob in saved:
            seq[p] = ob
        return new_s - old_s

    def guard_delta(self, seq: List[int], changes: Sequence[Tuple[int, int]]) -> int:
        seen = set()
        gids: List[int] = []
        for p, _ in changes:
            for gid in self.pos_guards[p]:
                if gid not in seen:
                    seen.add(gid)
                    gids.append(gid)
        if not gids:
            return 0
        old_v = 0
        for gid in gids:
            u, w = self.mismatch_guards[gid]
            if CANON_MASK[seq[u]][seq[w]]:
                old_v += 1
        saved = [(p, seq[p]) for p, _ in changes]
        for p, nb in changes:
            seq[p] = nb
        new_v = 0
        for gid in gids:
            u, w = self.mismatch_guards[gid]
            if CANON_MASK[seq[u]][seq[w]]:
                new_v += 1
        for p, ob in saved:
            seq[p] = ob
        return new_v - old_v
