#!/usr/bin/env python3
"""solver_f_quota.py — Standalone thermodynamic, quota-exact capped-subtree & tunneling RNA solver.

Designed specifically for hard Vienna 1.8.5 (dangles=1), Vienna2 2.1.9 (dangles=2), and 1-state
fold_version>=2 aptamer quota/locked/CONSECUTIVE_* puzzles (L=40..450+).

Key pillars:
  1. Feasible Smart Quota Init:
     - High-leverage GC priority: triloops -> lone pairs -> 2-bp stems -> multiloop junctions -> root/closing.
     - Tandem GU/GU & UG/UG blocks (max len <= min(2, max_consec['G']-1)) separated by UA/AU breakers
       (NEVER alternating GU/UG +0.60/+1.00 seams; ZERO GGG runs; ZERO C-flood when max_gc==0 & min_gu>0).
     - Anti-coalescence alternating branch polarity across sibling branches (for repeated-leg GC=0 targets).
     - Loop G-A/G-G/UUCG/GAAA boosts respecting GC/GU/AU quotas & CONSECUTIVE_*.
  2. Quota-Exact Capped-Subtree Redesign (core L=150..400 engine):
     - Extracts closed neighborhoods (L_sub <= 65) around defects, replacing distant well-folded subtrees
       with ultra-stable synthetic locked 10-nt caps (preserving fv>=2 aptamer site inside if present).
     - Solves L_sub <= 65 subproblem fast (~1,000-3,000 folds/sec) testing delta_gc in {0, +1, -1}
       paired with exact external donor swaps so full-strand quotas/locks/CONSECUTIVE_* stay satisfied.
     - Screens transplants with zero-fold energy_of_struct_pt against LRU full-strand rivals before folding.
  3. Quota-Preserving Population (K=6) + Closed-Subtree Crossover + Tunneling (relax & snapback)
     + Hard CONSECUTIVE_* Run-Breaking (donor AU/UA spacer insertion avoiding GU/UG seams).

Sherlock-portable: stdlib + ctypes + libRNA_eterna.so / libRNA_v2_eterna.so (+ vienna2_site).
Always single-core (1 thread). Verify solved candidates with Judge / verify_omni_audit.py.

CLI:
  python solver_f_quota.py --csv FILE --puzzle-id ID --seconds S --seed K [--init-seq SEQ] [--json]
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import math
import os
import random
import subprocess
import sys
import time
from collections import deque
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

HERE = Path(__file__).resolve().parent
CANON = frozenset(("AU", "UA", "GC", "CG", "GU", "UG"))
KIND_PAIRS = (("GC", "CG"), ("AU", "UA"), ("GU", "UG"))
PAIR_TO_KIND = {"GC": 0, "CG": 0, "AU": 1, "UA": 1, "GU": 2, "UG": 2}
BASES = "ACGU"
BASE_CODE = {"A": 1, "C": 2, "G": 3, "U": 4}
PARTNERS = {"A": "U", "C": "G", "G": "CU", "U": "AG"}


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_lib(folder: str) -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rn_root = str(HERE.parent) if HERE.name == "omni_plugins" else (str(HERE.parents[1]) if len(HERE.parents) >= 2 else "")
    if folder == "Vienna2":
        return _first_existing(
            os.environ.get("SWITCH_LIBRNA2", ""),
            os.environ.get("RNANVIL_LIBV2", ""),
            f"{eng_dir}/libRNA_v2_eterna.so" if eng_dir else "",
            f"{rn_root}/engines/libRNA_v2_eterna.so" if rn_root else "",
            f"{ghome}/rhiju/rnanvil/engines/libRNA_v2_eterna.so",
            f"{home}/src/eterna_engines/libRNA_v2_eterna.so",
        )
    return _first_existing(
        os.environ.get("SWITCH_LIBRNA", ""),
        os.environ.get("RNANVIL_LIBV1", ""),
        f"{eng_dir}/libRNA_eterna.so" if eng_dir else "",
        f"{rn_root}/engines/libRNA_eterna.so" if rn_root else "",
        f"{ghome}/rhiju/rnanvil/engines/libRNA_eterna.so",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
        f"{home}/src/eterna_engines/libRNA_eterna.so",
    )


def _resolve_v2site() -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rn_root = str(HERE.parent) if HERE.name == "omni_plugins" else (str(HERE.parents[1]) if len(HERE.parents) >= 2 else "")
    return _first_existing(
        os.environ.get("VIENNA2_SITE", ""),
        os.environ.get("RNANVIL_V2SITE", ""),
        f"{eng_dir}/vienna2_site" if eng_dir else "",
        f"{rn_root}/engines/vienna2_site" if rn_root else "",
        f"{ghome}/rhiju/rnanvil/engines/vienna2_site",
        f"{home}/src/eterna_engines/vienna2_site",
    )


def pair_table(st: str) -> List[int]:
    pt = [-1] * len(st)
    stk: List[int] = []
    for i, c in enumerate(st):
        if c == "(":
            stk.append(i)
        elif c == ")":
            if stk:
                j = stk.pop()
                pt[i] = j
                pt[j] = i
    return pt


def site_loop(site: Sequence[int]) -> Optional[Tuple[int, int, int, int]]:
    if not site:
        return None
    runs = [[int(site[0])]]
    for b in site[1:]:
        bi = int(b)
        if bi - runs[-1][-1] == 1:
            runs[-1].append(bi)
        else:
            runs.append([bi])
    if len(runs) != 2:
        return None
    return runs[0][0] + 1, runs[0][-1] + 1, runs[1][-1] + 1, runs[1][0] + 1


def has_site_pt(pt: Sequence[int], loop: Optional[Tuple[int, int, int, int]]) -> bool:
    if not loop:
        return False
    i, p, j, q = (x - 1 for x in loop)
    n = len(pt)
    if i < 0 or j >= n or p <= i or q >= j or p >= q:
        return False
    if pt[i] != j or pt[p] != q:
        return False
    for k in range(i + 1, p):
        if pt[k] >= 0:
            return False
    for k in range(q + 1, j):
        if pt[k] >= 0:
            return False
    return True


def bp_dist_pt(a: Sequence[int], b: Sequence[int]) -> int:
    d = 0
    for i, aj in enumerate(a):
        bj = b[i]
        if aj > i and bj != aj:
            d += 1
        if bj > i and aj != bj:
            d += 1
    return d


class ViennaLibEngine:
    """Fast in-process ctypes binding to libRNA_eterna.so (V1 d=1) or libRNA_v2_eterna.so (V2 d=2)."""

    def __init__(self, folder: str):
        self.folder = "Vienna" if folder == "Vienna1" else folder
        self.is_v2 = (self.folder == "Vienna2")
        self.dangles_val = 2 if self.is_v2 else 1
        path = _resolve_lib(self.folder)
        if not path:
            raise FileNotFoundError(f"Shared library not found for {self.folder}")
        lib = ctypes.CDLL(path)
        self.lib = lib
        lib.fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.fold.restype = ctypes.c_float
        lib.energy_of_struct_pt.argtypes = [
            ctypes.c_char_p,
            ctypes.POINTER(ctypes.c_short),
            ctypes.POINTER(ctypes.c_short),
            ctypes.POINTER(ctypes.c_short),
        ]
        lib.energy_of_struct_pt.restype = ctypes.c_int
        if self.is_v2:
            lib.energy_of_structure.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
            lib.energy_of_structure.restype = ctypes.c_float
            self.p_fold_site = None
            self.v2_site_bin = _resolve_v2site()
            self.v2_proc: Optional[subprocess.Popen] = None
        else:
            lib.fold_with_binding_site.argtypes = [ctypes.c_char_p, ctypes.c_char_p] + [ctypes.c_int] * 5
            lib.fold_with_binding_site.restype = ctypes.c_float
            lib.energy_of_struct.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
            lib.energy_of_struct.restype = ctypes.c_float
            self.p_fold_site = lib.fold_with_binding_site
            self.v2_proc = None

        self.p_dangles = ctypes.c_int.in_dll(lib, "dangles")
        self.p_temp = ctypes.c_double.in_dll(lib, "temperature")
        self.p_fc = ctypes.c_int.in_dll(lib, "fold_constrained")
        self.p_dangles.value = self.dangles_val
        self.p_temp.value = 37.0
        self.p_fc.value = 0
        if hasattr(lib, "update_fold_params"):
            lib.update_fold_params()
        if hasattr(lib, "initialize_fold"):
            lib.initialize_fold(512)
        self.stack_cc = self._build_stack_table()
        self.folds = 0
        self._buf_cache: Dict[int, ctypes.Array] = {}
        self._s_cache: Dict[int, Tuple[ctypes.Array, ctypes.Array]] = {}

    def close(self) -> None:
        if self.v2_proc is not None:
            try:
                if self.v2_proc.stdin:
                    self.v2_proc.stdin.close()
                self.v2_proc.terminate()
                self.v2_proc.wait(timeout=2.0)
            except Exception:
                try:
                    self.v2_proc.kill()
                except Exception:
                    pass
            self.v2_proc = None

    def _reset(self) -> None:
        self.p_dangles.value = self.dangles_val
        self.p_temp.value = 37.0
        self.p_fc.value = 0

    def _build_stack_table(self) -> List[List[int]]:
        p6 = ("GC", "CG", "AU", "UA", "GU", "UG")
        tab = [[0] * 6 for _ in range(6)]
        for a in range(6):
            hp = p6[a][0] + "AAAA" + p6[a][1]
            e_hp = self.energy(hp, "(....)")
            for b in range(6):
                s2 = p6[b][0] + hp + p6[b][1]
                e2 = self.energy(s2, "((....))")
                tab[b][a] = int(round((e2 - e_hp) * 100.0))
        return tab

    def encode_seq(self, seq: str) -> Tuple[ctypes.Array, ctypes.Array]:
        n = len(seq)
        pair = self._s_cache.get(n)
        if pair is None:
            arr_t = ctypes.c_short * (n + 2)
            pair = (arr_t(), arr_t())
            self._s_cache[n] = pair
        S, S1 = pair
        S[0] = n
        for i, ch in enumerate(seq, 1):
            v = BASE_CODE.get(ch, 0)
            S[i] = v
            S1[i] = v
        S[n + 1] = S[1]
        S1[n + 1] = S1[1]
        S1[0] = S1[n]
        return S, S1

    @staticmethod
    def make_pt1(pt0: Sequence[int]) -> ctypes.Array:
        n = len(pt0)
        arr = (ctypes.c_short * (n + 2))()
        arr[0] = n
        for i, j in enumerate(pt0):
            arr[i + 1] = (j + 1) if j >= 0 else 0
        arr[n + 1] = 0
        return arr

    def energy_pt_cc(self, seq_b: bytes, pt1: ctypes.Array, S: ctypes.Array, S1: ctypes.Array) -> int:
        self._reset()
        return int(self.lib.energy_of_struct_pt(seq_b, pt1, S, S1))

    def energy(self, seq: str, struct: str) -> float:
        self._reset()
        if self.is_v2:
            e = self.lib.energy_of_structure(seq.encode(), struct.encode(), 0)
        else:
            e = self.lib.energy_of_struct(seq.encode(), struct.encode())
        return round(float(e), 2)

    def _fold_v2_site(self, seq: str, loop: Tuple[int, int, int, int], bonus: int) -> Tuple[str, float]:
        i, p, j, q = loop
        req = f"{seq} {i} {p} {j} {q} {int(bonus)}\n"
        for _ in range(2):
            if self.v2_proc is None or self.v2_proc.poll() is not None:
                self.close()
                self.v2_proc = subprocess.Popen(
                    ["stdbuf", "-oL", self.v2_site_bin],
                    stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                    text=True, bufsize=1,
                )
            try:
                assert self.v2_proc.stdin and self.v2_proc.stdout
                self.v2_proc.stdin.write(req)
                self.v2_proc.stdin.flush()
                ln = self.v2_proc.stdout.readline().strip().split()
                if len(ln) >= 2 and len(ln[0]) == len(seq):
                    return ln[0], round(float(ln[1]), 2)
            except Exception:
                self.close()
        raise RuntimeError("vienna2_site failed")

    def fold(self, seq: str, loop: Optional[Tuple[int, int, int, int]] = None, bonus: int = 0) -> Tuple[str, float]:
        self.folds += 1
        if loop and bonus > 0:
            if self.is_v2:
                return self._fold_v2_site(seq, loop, bonus)
            self._reset()
            n = len(seq)
            buf = self._buf_cache.get(n)
            if buf is None:
                buf = ctypes.create_string_buffer(n + 4)
                self._buf_cache[n] = buf
            i, p, j, q = loop
            e = self.p_fold_site(seq.encode(), buf, i, p, j, q, int(bonus))
            return buf.value.decode(), round(float(e), 2)
        self._reset()
        n = len(seq)
        buf = self._buf_cache.get(n)
        if buf is None:
            buf = ctypes.create_string_buffer(n + 4)
            self._buf_cache[n] = buf
        e = self.lib.fold(seq.encode(), buf)
        return buf.value.decode(), round(float(e), 2)


class Problem:
    def __init__(self, row: dict):
        self.row = row
        self.pid = str(row["puzzle_id"])
        self.folder = "Vienna" if (row.get("folder") or "Vienna").strip() == "Vienna1" else (row.get("folder") or "Vienna").strip()
        self.target = row["structure"].strip()
        self.n = len(self.target)
        self.pt = pair_table(self.target)
        self.pairs = sorted((i, j) for i, j in enumerate(self.pt) if j > i)
        self.unpaired = [i for i, j in enumerate(self.pt) if j < 0]
        self.n_pairs = len(self.pairs)

        raw_locks = row.get("locks") or ""
        raw_begin = (row.get("begin_sequence") or "").upper().replace("T", "U")
        self.locked: Dict[int, str] = {}
        if len(raw_locks) == self.n and len(raw_begin) == self.n:
            for i, c in enumerate(raw_locks):
                if c == "x":
                    self.locked[i] = raw_begin[i]

        # Parse constraints
        self.lo = [0, 0, 0]  # GC, AU, GU
        self.hi = [self.n_pairs, self.n_pairs, self.n_pairs]
        self.max_consec: Dict[str, int] = {}
        raw_c = (row.get("constraints") or "").strip()
        if raw_c:
            toks = [t.strip() for t in raw_c.split(",") if t.strip()]
            for k, v in zip(toks[::2], toks[1::2]):
                try:
                    iv = int(v)
                except ValueError:
                    continue
                if k == "GC":
                    self.hi[0] = min(self.hi[0], iv)
                elif k == "GCMIN":
                    self.lo[0] = max(self.lo[0], iv)
                elif k == "AU":
                    self.lo[1] = max(self.lo[1], iv)
                elif k == "AUMAX":
                    self.hi[1] = min(self.hi[1], iv)
                elif k == "GU":
                    self.lo[2] = max(self.lo[2], iv)
                elif k == "GUMAX":
                    self.hi[2] = min(self.hi[2], iv)
                elif k.startswith("CONSECUTIVE_") and len(k) == 13:
                    bc = k[-1]
                    self.max_consec[bc] = min(self.max_consec.get(bc, iv), iv)

        # Tighten bounds using locks & complementary totals
        self.fixed_cnt = [0, 0, 0]
        self.free_pairs: List[Tuple[int, int]] = []
        self.half_pairs: List[Tuple[int, int, str, int]] = []  # (i, j, locked_base, locked_side 0/1)
        wob_g = wob_u = 0
        for i, j in self.pairs:
            li, lj = (i in self.locked), (j in self.locked)
            if not li and not lj:
                self.free_pairs.append((i, j))
            elif li and lj:
                pk = PAIR_TO_KIND.get(self.locked[i] + self.locked[j])
                if pk is not None:
                    self.fixed_cnt[pk] += 1
            else:
                lb = self.locked[i] if li else self.locked[j]
                if lb == "C":
                    self.fixed_cnt[0] += 1
                elif lb == "A":
                    self.fixed_cnt[1] += 1
                elif lb == "G":
                    wob_g += 1
                    self.half_pairs.append((i, j, lb, 0 if li else 1))
                elif lb == "U":
                    wob_u += 1
                    self.half_pairs.append((i, j, lb, 0 if li else 1))

        nf = len(self.free_pairs)
        min_k = list(self.fixed_cnt)
        max_k = [self.fixed_cnt[0] + nf + wob_g, self.fixed_cnt[1] + nf + wob_u, self.fixed_cnt[2] + nf + wob_g + wob_u]
        for k in range(3):
            self.lo[k] = max(self.lo[k], min_k[k])
            self.hi[k] = min(self.hi[k], max_k[k])
        for _ in range(3):
            for k in range(3):
                j1, j2 = (k + 1) % 3, (k + 2) % 3
                self.lo[k] = max(self.lo[k], self.n_pairs - self.hi[j1] - self.hi[j2])
                self.hi[k] = min(self.hi[k], self.n_pairs - self.lo[j1] - self.lo[j2])

        self.free_unp = [u for u in self.unpaired if u not in self.locked]
        self.pair_of_left = {i: (i, j) for i, j in self.pairs}
        self.free_pair_lefts = [i for i, _ in self.free_pairs]
        self.free_pair_set = set(self.free_pair_lefts)

        # Aptamer metadata (1-state fv>=2)
        self.loop: Optional[Tuple[int, int, int, int]] = None
        self.bonus = 0
        self.bonus_kcal = 0.0
        self.target_has_site = False
        raw_st = (row.get("states") or "").strip()
        if raw_st:
            try:
                sts = json.loads(raw_st)
                if isinstance(sts, list) and len(sts) == 1 and sts[0].get("type") == "aptamer":
                    s0 = sts[0]
                    if int(s0.get("fold_version", 1)) >= 2:
                        self.loop = site_loop(s0.get("site") or [])
                        conc = float(s0.get("concentration", 10000.0))
                        self.bonus = int(0.6 * math.log(conc / 3.0) * 100.0)
                        self.bonus_kcal = self.bonus / 100.0
                        self.target_has_site = has_site_pt(self.pt, self.loop)
            except Exception:
                pass

        # Structural tree, stems, sibling branches, leverage weights
        self.children: Dict[int, List[int]] = {-1: []}
        self.parent: Dict[int, int] = {}
        stk = [-1]
        for i, c in enumerate(self.target):
            if c == "(":
                self.children[stk[-1]].append(i)
                self.children[i] = []
                self.parent[i] = stk[-1]
                stk.append(i)
            elif c == ")":
                stk.pop()

        self.stems: List[List[Tuple[int, int]]] = []
        self.pair_stem: Dict[int, int] = {}
        self.pair_depth: Dict[int, int] = {}
        self.pair_slen: Dict[int, int] = {}
        self.need_w: Dict[int, float] = {}
        self.donor_w: Dict[int, float] = {}
        self.branch_id: Dict[int, int] = {}
        self.triloops: List[Tuple[int, int]] = []
        self.tetraloops: List[Tuple[int, int]] = []
        self.multiloop_adj = set()
        pset = set(self.pairs)
        for i, j in self.pairs:
            if (i - 1, j + 1) not in pset:
                sm: List[Tuple[int, int]] = []
                a, b = i, j
                while (a, b) in pset:
                    sm.append((a, b))
                    a += 1
                    b -= 1
                sid = len(self.stems)
                slen = len(sm)
                end_i, end_j = sm[-1]
                is_leaf = not self.children.get(end_i)
                if is_leaf and end_j - end_i - 1 == 3:
                    self.triloops.append((end_i, end_j))
                elif is_leaf and end_j - end_i - 1 == 4:
                    self.tetraloops.append((end_i, end_j))
                if len(self.children.get(end_i, [])) > 1:
                    self.multiloop_adj.add(end_i)
                    for ck in self.children[end_i]:
                        self.multiloop_adj.add(ck)
                if self.parent.get(i, -1) != -1 and len(self.children.get(self.parent[i], [])) > 1:
                    self.multiloop_adj.add(i)
                for idx, (pi, pj) in enumerate(sm):
                    self.pair_stem[pi] = sid
                    self.pair_slen[pi] = slen
                    dep = min(idx, slen - 1 - idx)
                    self.pair_depth[pi] = dep
                    is_end = (idx == 0 or idx == slen - 1)
                    nw = 1.0 / max(0.6, slen)
                    if slen == 1:
                        nw += 2.2
                    elif slen == 2:
                        nw += 1.2
                    elif is_end:
                        nw += 0.7
                    if (pi, pj) in self.triloops:
                        nw += 2.4
                    if pi in self.multiloop_adj:
                        nw += 1.0
                    self.need_w[pi] = nw
                    dw = 0.4 + math.sqrt(slen) + (1.0 if not is_end else 0.0)
                    if slen <= 2 or (pi, pj) in self.triloops:
                        dw *= 0.35
                    self.donor_w[pi] = dw
                self.stems.append(sm)

        # Assign sibling branch indices for anti-coalescence polarity
        def mark_branch(root_i: int, bid: int):
            self.branch_id[root_i] = bid
            for ck in self.children.get(root_i, []):
                mark_branch(ck, bid)
        for pnode, kids in self.children.items():
            if len(kids) >= 2:
                for idx, ck in enumerate(kids):
                    mark_branch(ck, idx)

        self.pure_au = (self.hi[0] == 0 and self.hi[2] == 0)
        self.gu_heavy_low_gc = (not self.pure_au and self.hi[0] <= 5 and (self.lo[2] >= 6 or self.hi[0] == 0))
        self.unp_alpha = "ACU" if self.pure_au else ("AUGC" if self.gu_heavy_low_gc else "AGUC")
        self.target_pt1 = ViennaLibEngine.make_pt1(self.pt)

    def sample_unp(self, rng: random.Random) -> str:
        r = rng.random()
        if self.pure_au:
            return "C" if r < 0.60 else ("A" if r < 0.90 else "U")
        if self.hi[0] == 0:
            # Avoid C-flood on GC=0 (C pairs with any G to create illegal GC extra pairs!)
            return "A" if r < 0.66 else ("U" if r < 0.86 else ("G" if r < 0.97 else "C"))
        if self.gu_heavy_low_gc:
            return "A" if r < 0.62 else ("U" if r < 0.80 else ("G" if r < 0.93 else "C"))
        return "A" if r < 0.45 else ("C" if r < 0.68 else ("G" if r < 0.86 else "U"))

    def pair_counts(self, seq: Sequence[str], pt: Optional[Sequence[int]] = None) -> List[int]:
        c = [0, 0, 0]
        if pt is None:
            for i, j in self.pairs:
                pk = PAIR_TO_KIND.get(seq[i] + seq[j])
                if pk is not None:
                    c[pk] += 1
        else:
            for i, j in enumerate(pt):
                if j > i:
                    pk = PAIR_TO_KIND.get(seq[i] + seq[j])
                    if pk is not None:
                        c[pk] += 1
        return c

    def pair_viol(self, cnt: Sequence[int]) -> int:
        v = 0
        for k in range(3):
            if cnt[k] < self.lo[k]:
                v += self.lo[k] - cnt[k]
            elif cnt[k] > self.hi[k]:
                v += cnt[k] - self.hi[k]
        return v

    def consec_viol_full(self, seq: Sequence[str]) -> int:
        if not self.max_consec:
            return 0
        v = 0
        cur_c = ""
        cur_l = 0
        mc = self.max_consec
        for ch in seq:
            if ch == cur_c:
                cur_l += 1
            else:
                cur_c = ch
                cur_l = 1
            lim = mc.get(cur_c)
            if lim and cur_l >= lim:
                v += 1
        return v

    def consec_ok_at(self, seq: Sequence[str], pos: int) -> bool:
        if not self.max_consec:
            return True
        ch = seq[pos]
        lim = self.max_consec.get(ch)
        if not lim:
            return True
        n = len(seq)
        cnt = 1
        l = pos - 1
        while l >= 0 and seq[l] == ch and cnt < lim:
            cnt += 1
            l -= 1
        r = pos + 1
        while r < n and seq[r] == ch and cnt < lim:
            cnt += 1
            r += 1
        return cnt < lim

    def consec_viol_positions(self, seq: Sequence[str], positions: Sequence[int]) -> int:
        if not self.max_consec:
            return 0
        n = len(seq)
        mc = self.max_consec
        seen_l = set()
        tot = 0
        for pos in positions:
            if pos < 0 or pos >= n:
                continue
            ch = seq[pos]
            lim = mc.get(ch)
            if not lim:
                continue
            l = pos
            while l > 0 and seq[l - 1] == ch:
                l -= 1
            if l in seen_l:
                continue
            seen_l.add(l)
            r = pos
            while r + 1 < n and seq[r + 1] == ch:
                r += 1
            ln = r - l + 1
            if ln >= lim:
                tot += ln - lim + 1
        return tot

    def all_target_canonical(self, seq: Sequence[str]) -> bool:
        return all((seq[i] + seq[j]) in CANON for i, j in self.pairs)

    def target_viol(self, seq: Sequence[str]) -> int:
        v = self.pair_viol(self.pair_counts(seq))
        v += self.consec_viol_full(seq)
        for i, j in self.pairs:
            if (seq[i] + seq[j]) not in CANON:
                v += 10
        return v

    def exact_verify(self, eng: ViennaLibEngine, seq: str, pred_st: str) -> Tuple[bool, int, List[str]]:
        reasons: List[str] = []
        if len(seq) != self.n or set(seq) - set(BASES):
            return False, 999999, ["bad_seq"]
        for i, b in self.locked.items():
            if seq[i] != b:
                reasons.append(f"lock@{i+1}")
                break
        ppt = pair_table(pred_st)
        bp = bp_dist_pt(self.pt, ppt)
        if bp != 0:
            reasons.append("SHAPE: MFE != target")
        pc = self.pair_counts(seq, ppt)
        pv = self.pair_viol(pc)
        if pv > 0:
            if pc[0] > self.hi[0]:
                reasons.append(f"GC:{pc[0]}>{self.hi[0]}")
            if pc[0] < self.lo[0]:
                reasons.append(f"GCMIN:{pc[0]}<{self.lo[0]}")
            if pc[2] < self.lo[2]:
                reasons.append(f"GU:{pc[2]}<{self.lo[2]}")
            if pc[2] > self.hi[2]:
                reasons.append(f"GUMAX:{pc[2]}>{self.hi[2]}")
            if pc[1] < self.lo[1]:
                reasons.append(f"AU:{pc[1]}<{self.lo[1]}")
            if pc[1] > self.hi[1]:
                reasons.append(f"AUMAX:{pc[1]}>{self.hi[1]}")
        cv = self.consec_viol_full(seq)
        if cv > 0:
            for b, lim in self.max_consec.items():
                if b * lim in seq:
                    reasons.append(f"CONSECUTIVE_{b}")
        return (not reasons), bp, reasons


class QuotaSolver:
    def __init__(self, prob: Problem, eng: ViennaLibEngine, seed: int = 0):
        self.p = prob
        self.eng = eng
        self.rng = random.Random(seed)
        self.rivals: deque = deque(maxlen=96)  # (st, pt0, pt1, pairs, has_apt)
        self.rival_set = set()
        self.folded_seen = set()
        self.top_feas: List[Tuple[int, float, str]] = []
        self.top_infeas: List[Tuple[int, int, float, str]] = []
        self.best = {"solved": False, "seq": "", "bp": 999999, "tviol": 999999, "gap": 1e9, "stage": "", "reasons": []}

    def _add_rival(self, st: str, ppt: List[int]) -> None:
        if st == self.p.target or st in self.rival_set:
            return
        if len(self.rivals) == self.rivals.maxlen:
            old = self.rivals.popleft()
            self.rival_set.discard(old[0])
        self.rival_set.add(st)
        pairs = [(i, j) for i, j in enumerate(ppt) if j > i]
        self.rivals.append((st, ppt, ViennaLibEngine.make_pt1(ppt), pairs, bool(self.p.loop and has_site_pt(ppt, self.p.loop))))

    def target_energy(self, seq: str) -> float:
        if not self.p.all_target_canonical(seq):
            return 1e9
        S, S1 = self.eng.encode_seq(seq)
        e = self.eng.energy_pt_cc(seq.encode(), self.p.target_pt1, S, S1) * 0.01
        if self.p.target_has_site:
            e -= self.p.bonus_kcal
        return e

    def screen_gap(self, seq: str, cutoff: float) -> Tuple[bool, float, float]:
        if not self.p.all_target_canonical(seq):
            return False, 1e9, 1e9
        S, S1 = self.eng.encode_seq(seq)
        sb = seq.encode()
        et = self.eng.energy_pt_cc(sb, self.p.target_pt1, S, S1) * 0.01
        if self.p.target_has_site:
            et -= self.p.bonus_kcal
        worst = -1e9
        for _st, _ppt, rpt1, rpairs, r_apt in reversed(self.rivals):
            can = True
            for a, b in rpairs:
                if (seq[a] + seq[b]) not in CANON:
                    can = False
                    break
            if not can:
                continue
            er = self.eng.energy_pt_cc(sb, rpt1, S, S1) * 0.01
            if r_apt:
                er -= self.p.bonus_kcal
            gp = et - er
            if gp > worst:
                worst = gp
                if worst > cutoff + 1e-4:
                    return False, worst, et
        return True, worst, et

    def eval_full(self, seq: str, stage: str) -> Tuple[bool, int, int, float, str, List[int]]:
        pred_st, ep = self.eng.fold(seq, self.p.loop, self.p.bonus)
        ppt = pair_table(pred_st)
        self._add_rival(pred_st, ppt)
        bp = bp_dist_pt(self.p.pt, ppt)
        tviol = self.p.target_viol(seq)
        et = self.target_energy(seq)
        # Recompute pred energy cleanly if aptamer (fold_site returns bonus-adjusted energy)
        gap = round(max(0.0, et - ep), 2) if et < 1e8 else 1e9
        solved, _, reasons = self.p.exact_verify(self.eng, seq, pred_st)
        if solved:
            self.best = {"solved": True, "seq": seq, "bp": 0, "tviol": 0, "gap": 0.0, "stage": stage, "reasons": []}
            return True, 0, 0, 0.0, pred_st, ppt
        if tviol == 0 and bp <= 10:
            self.top_feas.append((bp, gap, seq))
            self.top_feas.sort(key=lambda x: (x[0], x[1]))
            if len(self.top_feas) > 24:
                del self.top_feas[24:]
        elif tviol > 0 and bp <= 3:
            self.top_infeas.append((bp, tviol, gap, seq))
            self.top_infeas.sort(key=lambda x: (x[0], x[1], x[2]))
            if len(self.top_infeas) > 24:
                del self.top_infeas[24:]
        key = (tviol, bp, gap)
        bkey = (self.best["tviol"], self.best["bp"], self.best["gap"])
        if key < bkey:
            self.best = {"solved": False, "seq": seq, "bp": bp, "tviol": tviol, "gap": gap, "stage": stage, "reasons": reasons[:5]}
        return False, bp, tviol, gap, pred_st, ppt

    # ---- Pillar 1: Feasible Smart Quota Init ----
    def make_smart_init(self, variant: int = 0) -> str:
        p = self.p
        rng = self.rng
        arr = ["A"] * p.n
        for i, b in p.locked.items():
            arr[i] = b

        gc, au, gu = p.fixed_cnt[0], p.fixed_cnt[1], p.fixed_cnt[2]
        # Fill half-locked pairs
        for i, j, lb, lside in p.half_pairs:
            u = j if lside == 0 else i
            if lb == "C":
                arr[u] = "G"
            elif lb == "A":
                arr[u] = "U"
            elif lb == "G":
                use_gc = (gc < p.hi[0] and (gu >= p.lo[2] or variant % 3 == 0))
                arr[u] = "C" if use_gc else "U"
                if use_gc:
                    gc += 1
                else:
                    gu += 1
            elif lb == "U":
                use_au = (au < p.hi[1] and (gu >= p.lo[2] or variant % 2 == 0))
                arr[u] = "A" if use_au else "G"
                if use_au:
                    au += 1
                else:
                    gu += 1

        rem = len(p.free_pairs)
        need_gc = max(0, p.lo[0] - gc)
        need_gu = max(0, p.lo[2] - gu)
        need_au = max(0, p.lo[1] - au)
        cap_gc = max(0, p.hi[0] - gc)
        cap_gu = max(0, p.hi[2] - gu)
        cap_au = max(0, p.hi[1] - au)

        hi_gc = min(cap_gc, max(need_gc, rem - need_gu - need_au))
        tgt_gc = hi_gc if variant % 4 != 3 else max(need_gc, hi_gc - max(1, (hi_gc - need_gc) // 4))
        tgt_gu = min(cap_gu, need_gu)
        if rem - tgt_gc - tgt_gu > cap_au:
            tgt_gu = min(cap_gu, rem - tgt_gc - cap_au)
        tgt_au = max(0, rem - tgt_gc - tgt_gu)

        # Priority: triloops -> lone pairs -> 2-bp stems -> multiloop junctions -> root/closing
        order = list(range(rem))
        rng.shuffle(order)
        order.sort(key=lambda idx: -p.need_w[p.free_pairs[idx][0]])
        ptype = [1] * rem
        agc = 0
        for idx in order:
            if agc < tgt_gc:
                ptype[idx] = 0
                agc += 1

        # GU placement: tandem blocks of length <= min(2, max_consec['G']-1) deep inside long stems,
        # separated by UA/AU breakers (NO alternating GU/UG +0.60/+1.00 seams, ZERO GGG runs!)
        pmap = {p.free_pairs[k][0]: k for k in range(rem)}
        max_g = p.max_consec.get("G", 99)
        blk_len = min(2, max(1, max_g - 1)) if max_g < 99 else 3
        agu = 0
        if tgt_gu > 0:
            # Prefer interior positions of longest stems, reserving 1 AU spacer per blk_len GU pairs
            spacer_set = set()
            if max_g <= 4 and tgt_au > 0:
                used_sp = 0
                for sm in sorted(p.stems, key=len, reverse=True):
                    run_l = 0
                    for sidx in range(1, max(1, len(sm) - 1)):
                        pi = sm[sidx][0]
                        pk = pmap.get(pi)
                        if pk is None or ptype[pk] == 0:
                            run_l = 0
                            continue
                        if run_l >= blk_len and used_sp < tgt_au:
                            spacer_set.add(pk)
                            used_sp += 1
                            run_l = 0
                        else:
                            run_l += 1
            rev_ord = list(reversed(order))
            for idx in rev_ord:
                if agu >= tgt_gu:
                    break
                if ptype[idx] == 1 and idx not in spacer_set:
                    ptype[idx] = 2
                    agu += 1
            if agu < tgt_gu:
                for idx in rev_ord:
                    if agu >= tgt_gu:
                        break
                    if ptype[idx] == 1:
                        ptype[idx] = 2
                        agu += 1

        # Orient stems with anti-coalescence branch polarity & exact stack_cc 1D DP (zero GGG, no GU/UG seams!)
        p6 = ("GC", "CG", "AU", "UA", "GU", "UG")
        p6_id = {x: k for k, x in enumerate(p6)}
        st_tab = self.eng.stack_cc
        R = 4
        SMAX = 6 * R * R
        INF = 10**9

        def _cpen(prev_b: str, prev_r: int, cur_b: str) -> Tuple[int, int]:
            nr = (prev_r + 1) if cur_b == prev_b else 1
            lim = p.max_consec.get(cur_b)
            return (100000 if (lim and nr >= lim) else 0), nr

        for sm in p.stems:
            bid = p.branch_id.get(sm[0][0], 0)
            # Flip starting orientation across sibling branches for anti-coalescence (esp. 4087329!)
            anti_flip = (bid + variant) % 2
            slen = len(sm)
            if slen == 1:
                i, j = sm[0]
                pk = pmap.get(i)
                if pk is not None:
                    kind = ptype[pk]
                    pair_s = KIND_PAIRS[kind][anti_flip]
                    arr[i], arr[j] = pair_s[0], pair_s[1]
                continue
            dp = [[INF] * SMAX for _ in range(slen)]
            par = [[-1] * SMAX for _ in range(slen)]

            def cands_at(sidx: int) -> List[int]:
                i, j = sm[sidx]
                pk = pmap.get(i)
                if pk is None:
                    pc = p6_id.get(arr[i] + arr[j], 2)
                    return [pc]
                knd = ptype[pk]
                return [knd * 2, knd * 2 + 1]

            jitter = 0 if variant == 0 else (25 + 15 * (variant % 3))
            # For repeated-leg GC=0 puzzles (anti_coalesce), strongly bias sibling legs to opposite polarities
            sib_bias = 55 if (p.hi[0] == 0 and len(p.branch_id) >= 4) else 0
            for pc in cands_at(0):
                b_pen = sib_bias if ((pc % 2) != anti_flip) else 0
                noise = rng.randint(0, jitter) if jitter else 0
                dp[0][(pc * R) * R] = b_pen + noise
            for sidx in range(1, slen):
                cc = cands_at(sidx)
                for ps in range(SMAX):
                    pv = dp[sidx - 1][ps]
                    if pv >= INF:
                        continue
                    p_pc = ps // (R * R)
                    p_r5 = (ps // R) % R + 1
                    p_r3 = (ps % R) + 1
                    p5, p3 = p6[p_pc][0], p6[p_pc][1]
                    for pc in cc:
                        c5, c3 = p6[pc][0], p6[pc][1]
                        pen5, nr5 = _cpen(p5, p_r5, c5)
                        pen3, nr3 = _cpen(p3, p_r3, c3)
                        # Mild sibling-branch anti-coalescence polarity bias on AU pairs
                        bp_pen = sib_bias if (pc in (2, 3) and (pc % 2) != anti_flip) else 0
                        # Slight explicit discouragement of GU/UG seams beyond Turner table
                        seam = 30 if ((p_pc == 4 and pc == 5) or (p_pc == 5 and pc == 4)) else 0
                        noise = rng.randint(0, jitter) if jitter else 0
                        val = pv + st_tab[p_pc][pc] + pen5 + pen3 + bp_pen + seam + noise
                        ns = (pc * R + (min(nr5, R) - 1)) * R + (min(nr3, R) - 1)
                        if val < dp[sidx][ns]:
                            dp[sidx][ns] = val
                            par[sidx][ns] = ps
            best_s = min(range(SMAX), key=lambda s: dp[slen - 1][s])
            cur_s = best_s
            for sidx in range(slen - 1, -1, -1):
                pc = cur_s // (R * R)
                i, j = sm[sidx]
                if i in pmap:
                    arr[i], arr[j] = p6[pc][0], p6[pc][1]
                cur_s = par[sidx][cur_s]
                if cur_s < 0:
                    cur_s = 0

        # Unpaired loop boosts: zero C-flood when max_gc==0 and min_gu>0; anti-coalescence on sibling branches
        for u in p.free_unp:
            if p.pure_au:
                arr[u] = "C" if rng.random() < 0.68 else "A"
            elif p.gu_heavy_low_gc:
                r = rng.random()
                arr[u] = "A" if r < 0.82 else ("U" if r < 0.94 else "G")
            else:
                r = rng.random()
                arr[u] = "A" if r < 0.68 else ("C" if r < 0.82 else ("G" if r < 0.92 else "U"))
            if p.max_consec and not p.consec_ok_at(arr, u):
                for alt in ("A", "C", "U", "G"):
                    if p.gu_heavy_low_gc and alt == "C":
                        continue
                    arr[u] = alt
                    if p.consec_ok_at(arr, u):
                        break

        # Tetraloop & triloop GAAA / UUCG / GA boosts (respecting quotas & CONSECUTIVE_*)
        for i, j in p.tetraloops:
            closing = arr[i] + arr[j]
            tl = "UUCG" if (closing == "CG" and not p.gu_heavy_low_gc) else ("GAAA" if not p.pure_au else "UUUU")
            if p.gu_heavy_low_gc:
                tl = "AAAA" if (variant % 2 == 0) else "GAAA"
            if p.hi[0] == 0 and len(p.branch_id) >= 4 and (p.branch_id.get(i, 0) + variant) % 2 == 1:
                tl = "UUUU" if p.pure_au else "UAAU"
            bak = arr[i + 1:j]
            for k, ch in enumerate(tl):
                pos = i + 1 + k
                if pos not in p.locked:
                    arr[pos] = ch
            if p.max_consec and p.consec_viol_positions(arr, range(i + 1, j)) > 0:
                arr[i + 1:j] = bak
        for i, j in p.triloops:
            if not p.pure_au and not p.gu_heavy_low_gc:
                bak = arr[i + 1:j]
                for pos, ch in zip(range(i + 1, j), "GAA"):
                    if pos not in p.locked:
                        arr[pos] = ch
                if p.max_consec and p.consec_viol_positions(arr, range(i + 1, j)) > 0:
                    arr[i + 1:j] = bak

        seq = "".join(arr)
        return self.repair_consec_fast(seq, max_iters=40, use_fold=False)

    # ---- Hard Quota + CONSECUTIVE_* Repair (donor AU/UA spacer swaps!) ----
    def repair_quota_fast(self, seq: str) -> str:
        p = self.p
        arr = list(seq)
        for i, b in p.locked.items():
            arr[i] = b
        # Fix non-canonical pairs first
        for i, j in p.pairs:
            if (arr[i] + arr[j]) not in CANON:
                if i in p.locked and j in p.locked:
                    continue
                if i in p.locked:
                    arr[j] = PARTNERS[arr[i]][0]
                elif j in p.locked:
                    arr[i] = PARTNERS[arr[j]][0]
                else:
                    arr[i], arr[j] = ("A", "U") if p.hi[0] == 0 else ("G", "C")
        for _ in range(p.n_pairs + 8):
            cnt = p.pair_counts(arr)
            viol = p.pair_viol(cnt)
            if viol == 0:
                break
            best_mv = None
            best_sc = (0, 1e18)
            for i, j in p.free_pairs:
                ok = PAIR_TO_KIND[arr[i] + arr[j]]
                for nk in range(3):
                    if nk == ok or p.hi[nk] <= 0:
                        continue
                    nc = list(cnt)
                    nc[ok] -= 1
                    nc[nk] += 1
                    dv = p.pair_viol(nc) - viol
                    if dv >= 0:
                        continue
                    # Heuristic: prefer putting GC on high-need pairs, GU on low-need interior pairs
                    sc = (1.5 * p.need_w[i] if nk == 2 else (0.5 * p.need_w[i] if nk == 1 else -1.5 * p.need_w[i]))
                    if ok == 0:
                        sc -= 0.5 * p.donor_w[i]
                    if (dv, sc) < best_sc:
                        best_sc = (dv, sc)
                        best_mv = (i, j, KIND_PAIRS[nk][self.rng.randint(0, 1)])
            for i, j, lb, lside in p.half_pairs:
                ok = PAIR_TO_KIND[arr[i] + arr[j]]
                opts = [(0, "C"), (2, "U")] if lb == "G" else [(1, "A"), (2, "G")]
                u = j if lside == 0 else i
                for nk, nb in opts:
                    if nk == ok or p.hi[nk] <= 0:
                        continue
                    nc = list(cnt)
                    nc[ok] -= 1
                    nc[nk] += 1
                    dv = p.pair_viol(nc) - viol
                    if dv >= 0:
                        continue
                    sc = 1.0 * p.need_w[i] if nk == 2 else 0.0
                    if (dv, sc) < best_sc:
                        best_sc = (dv, sc)
                        best_mv = (u, u, nb)
            if best_mv is None:
                break
            a, b, val = best_mv
            if a == b:
                arr[a] = val
            else:
                arr[a], arr[b] = val[0], val[1]
        return "".join(arr)

    def repair_consec_fast(self, seq: str, max_iters: int = 80, use_fold: bool = True) -> str:
        p = self.p
        if not p.max_consec:
            return seq
        arr = list(seq)
        cv = p.consec_viol_full(arr)
        if cv == 0:
            return seq
        for _ in range(max_iters):
            if cv == 0:
                break
            # Find worst run
            bad_pos = -1
            cur_c = ""
            cur_l = 0
            for idx, ch in enumerate(arr):
                if ch == cur_c:
                    cur_l += 1
                else:
                    cur_c = ch
                    cur_l = 1
                lim = p.max_consec.get(cur_c)
                if lim and cur_l >= lim:
                    bad_pos = idx
                    break
            if bad_pos < 0:
                break
            run_c = arr[bad_pos]
            rs = bad_pos
            while rs > 0 and arr[rs - 1] == run_c:
                rs -= 1
            re_ = bad_pos
            while re_ + 1 < p.n and arr[re_ + 1] == run_c:
                re_ += 1

            cands: List[Tuple[int, float, str]] = []
            seen_c = set()
            base_s = "".join(arr)
            # 1. Unpaired base edits inside run
            for pos in range(rs, re_ + 1):
                if pos in p.locked:
                    continue
                if p.pt[pos] < 0:
                    old = arr[pos]
                    for nb in p.unp_alpha:
                        if nb == old:
                            continue
                        arr[pos] = nb
                        ncv = cv + p.consec_viol_positions(arr, (pos - 1, pos, pos + 1)) - p.consec_viol_positions(base_s, (pos - 1, pos, pos + 1))
                        if ncv < cv:
                            cs = "".join(arr)
                            if cs not in seen_c:
                                seen_c.add(cs)
                                cands.append((ncv, self.target_energy(cs), cs))
                    arr[pos] = old
                else:
                    i1, j1 = min(pos, p.pt[pos]), max(pos, p.pt[pos])
                    if i1 not in p.free_pair_set:
                        continue
                    # 2. Pair orientation flip
                    a1, b1 = arr[i1], arr[j1]
                    if a1 != b1:
                        arr[i1], arr[j1] = b1, a1
                        ps = (i1 - 1, i1, i1 + 1, j1 - 1, j1, j1 + 1)
                        ncv = cv + p.consec_viol_positions(arr, ps) - p.consec_viol_positions(base_s, ps)
                        if ncv < cv:
                            cs = "".join(arr)
                            if cs not in seen_c:
                                seen_c.add(cs)
                                cands.append((ncv, self.target_energy(cs), cs))
                        arr[i1], arr[j1] = a1, b1
                    # 3. Quota-preserving donor spacer swap (e.g. GU <-> AU/UA inside stem, avoiding GU/UG seams!)
                    k1 = PAIR_TO_KIND[a1 + b1]
                    for i2, j2 in p.free_pairs:
                        if i2 == i1:
                            continue
                        a2, b2 = arr[i2], arr[j2]
                        if PAIR_TO_KIND[a2 + b2] == k1:
                            continue
                        ps = (i1 - 1, i1, i1 + 1, j1 - 1, j1, j1 + 1, i2 - 1, i2, i2 + 1, j2 - 1, j2, j2 + 1)
                        before_v = p.consec_viol_positions(base_s, ps)
                        for fl in range(4):
                            arr[i1], arr[j1] = (b2, a2) if (fl & 1) else (a2, b2)
                            arr[i2], arr[j2] = (b1, a1) if (fl & 2) else (a1, b1)
                            ncv = cv + p.consec_viol_positions(arr, ps) - before_v
                            if ncv < cv:
                                cs = "".join(arr)
                                if cs not in seen_c:
                                    seen_c.add(cs)
                                    cands.append((ncv, self.target_energy(cs), cs))
                        arr[i1], arr[j1] = a1, b1
                        arr[i2], arr[j2] = a2, b2
            if not cands:
                break
            cands.sort(key=lambda x: (x[0], x[1]))
            pick = cands[0]
            if use_fold and len(cands) > 1 and p.n <= 400:
                best_k = (999999, 1e9, 999999)
                for ncv, _et, cs in cands[:6]:
                    solved, bp, _tv, gp, _ps, _ppt = self.eval_full(cs, "sf_consec_repair")
                    if solved:
                        return cs
                    k = (bp, gp, ncv)
                    if k < best_k:
                        best_k = k
                        pick = (ncv, _et, cs)
            arr = list(pick[2])
            cv = pick[0]
        return "".join(arr)

    # ---- Pillar 2: Quota-Exact Capped-Subtree Redesign ----
    def _extract_capped_subproblem(self, seq: str, ppt: List[int], seed_i: int, max_len: int = 65):
        """Extract closed neighborhood around defect `seed_i`, capping well-folded child subtrees
        with synthetic locked 10-nt hairpins `GUCGAAAGAC` ((((....)))) -> 3-pair stem + GAAA)."""
        p = self.p
        # Walk up enclosing pairs until we get a clean closed subtree covering defects with size <= max_len after capping
        cur = seed_i
        if p.pt[cur] > cur:
            pass
        elif p.pt[cur] >= 0:
            cur = p.pt[cur]
        else:
            # Find smallest enclosing pair
            best_enc = -1
            for i, j in p.pairs:
                if i < cur < j:
                    if best_enc < 0 or (j - i) < (p.pt[best_enc] - best_enc):
                        best_enc = i
            cur = best_enc
        if cur < 0:
            return None

        # Choose well-folded children to cap
        def child_ok(ci: int) -> bool:
            cj = p.pt[ci]
            if cj - ci + 1 < 14:
                return False
            # Do NOT cap a subtree enclosing an aptamer site
            if p.loop and (ci <= p.loop[0] - 1 and p.loop[2] - 1 <= cj):
                return False
            for k in range(ci, cj + 1):
                pk = p.pt[k]
                if ppt[k] != pk:
                    return False
            return True

        # Climb 0..2 levels to include flanking context while staying <= max_len after capping
        chosen = None
        node = cur
        for _ in range(4):
            lo, hi = node, p.pt[node]
            caps: List[Tuple[int, int]] = []
            # BFS over descendants to cap maximal well-folded children
            q = deque(p.children.get(node, []))
            while q:
                c = q.popleft()
                if child_ok(c):
                    caps.append((c, p.pt[c]))
                else:
                    for gc in p.children.get(c, []):
                        q.append(gc)
            caps.sort()
            # Build sub_seq, sub_tgt, sub_locks, mapping
            CAP_SEQ = "GUCGAAAGAC"  # 10 nt, (((....))), self-contained ultra-stable
            CAP_TGT = "(((....)))"
            sub_seq: List[str] = []
            sub_tgt: List[str] = []
            sub_lock: Dict[int, str] = {}
            sub_to_full: List[int] = []
            full_to_sub: Dict[int, int] = {}
            pos = lo
            ci = 0
            while pos <= hi:
                if ci < len(caps) and pos == caps[ci][0]:
                    s0 = len(sub_seq)
                    for k in range(len(CAP_SEQ)):
                        sub_seq.append(CAP_SEQ[k])
                        sub_tgt.append(CAP_TGT[k])
                        sub_lock[s0 + k] = CAP_SEQ[k]
                        sub_to_full.append(-1)
                    pos = caps[ci][1] + 1
                    ci += 1
                else:
                    s_idx = len(sub_seq)
                    sub_seq.append(seq[pos])
                    sub_tgt.append(p.target[pos])
                    if pos in p.locked:
                        sub_lock[s_idx] = p.locked[pos]
                    sub_to_full.append(pos)
                    full_to_sub[pos] = s_idx
                    pos += 1
            if 12 <= len(sub_seq) <= max_len:
                sub_loop = None
                if p.loop:
                    li, lp_, lj, lq = (x - 1 for x in p.loop)
                    if all(x in full_to_sub for x in (li, lp_, lj, lq)):
                        sub_loop = (full_to_sub[li] + 1, full_to_sub[lp_] + 1, full_to_sub[lj] + 1, full_to_sub[lq] + 1)
                chosen = ("".join(sub_seq), "".join(sub_tgt), sub_lock, sub_to_full, full_to_sub, sub_loop)
                if len(sub_seq) >= 24:
                    break
            par = p.parent.get(node, -1)
            if par < 0:
                break
            node = par
        return chosen

    def _run_capped_redesign(self, cur_seq: str, cur_ppt: List[int], deadline: float) -> Optional[str]:
        p = self.p
        rng = self.rng
        # Collect defect positions
        defects = [i for i in range(p.n) if cur_ppt[i] != p.pt[i]]
        if not defects:
            return None
        seed_i = rng.choice(defects)
        sub = self._extract_capped_subproblem(cur_seq, cur_ppt, seed_i, max_len=65)
        if sub is None:
            return None
        sub_seq0, sub_tgt, sub_lock, sub_to_full, _f2s, sub_loop = sub
        sub_pt = pair_table(sub_tgt)
        sub_pairs = [(a, b) for a, b in enumerate(sub_pt) if b > a and sub_to_full[a] >= 0 and sub_to_full[b] >= 0]
        sub_free_pairs = [(a, b) for a, b in sub_pairs if a not in sub_lock and b not in sub_lock]
        sub_free_unp = [k for k in range(len(sub_tgt)) if sub_pt[k] < 0 and k not in sub_lock and sub_to_full[k] >= 0]
        if not sub_free_pairs and not sub_free_unp:
            return None

        full_cnt = p.pair_counts(cur_seq)
        sub_cnt0 = [0, 0, 0]
        for a, b in sub_pairs:
            sub_cnt0[PAIR_TO_KIND[sub_seq0[a] + sub_seq0[b]]] += 1
        in_sub_full = {f for f in sub_to_full if f >= 0}
        ext_donors: List[List[Tuple[int, int]]] = [[], [], []]
        for i, j in p.free_pairs:
            if i in in_sub_full or j in in_sub_full:
                continue
            if cur_ppt[i] == j:
                ext_donors[PAIR_TO_KIND[cur_seq[i] + cur_seq[j]]].append((i, j))
        for k in range(3):
            ext_donors[k].sort(key=lambda pr: -p.donor_w[pr[0]])

        sub_bonus = p.bonus if sub_loop else 0
        sub_pt1 = ViennaLibEngine.make_pt1(sub_pt)
        sub_has_site = bool(sub_loop and has_site_pt(sub_pt, sub_loop))

        def sub_eval(sq: str) -> Tuple[int, float, str]:
            ps, ep = self.eng.fold(sq, sub_loop, sub_bonus)
            ppt_s = pair_table(ps)
            d = bp_dist_pt(sub_pt, ppt_s)
            S, S1 = self.eng.encode_seq(sq)
            et = self.eng.energy_pt_cc(sq.encode(), sub_pt1, S, S1) * 0.01
            if sub_has_site:
                et -= p.bonus_kcal
            return d, round(max(0.0, et - ep), 2), ps

        # Test delta_gc in (0, +1, -1) respecting full-strand quotas!
        trials = [0]
        if p.hi[0] > 0 and sub_free_pairs:
            if ext_donors[0] and (full_cnt[0] >= p.hi[0] or ext_donors[0]):
                trials.append(1)
            if full_cnt[0] > p.lo[0]:
                trials.append(-1)
        rng.shuffle(trials)

        best_full_cand = None
        best_full_sc = (999999, 1e9)
        for dgc in trials[:2]:
            if time.time() >= deadline:
                break
            tgt_lo_gc = sub_cnt0[0] + dgc
            tgt_hi_gc = sub_cnt0[0] + dgc
            # If slack exists and dgc==1, no external swap needed; otherwise prepare donor pair
            need_ext_gc_swap = (dgc == 1 and full_cnt[0] >= p.hi[0])
            if need_ext_gc_swap and not ext_donors[0]:
                continue
            arr = list(sub_seq0)
            # Perturb local GC count by dgc if needed
            if dgc == 1:
                cands_up = [(a, b) for a, b in sub_free_pairs if PAIR_TO_KIND[arr[a] + arr[b]] != 0]
                if not cands_up:
                    continue
                a, b = rng.choice(cands_up)
                arr[a], arr[b] = ("G", "C") if rng.random() < 0.5 else ("C", "G")
            elif dgc == -1:
                cands_dn = [(a, b) for a, b in sub_free_pairs if PAIR_TO_KIND[arr[a] + arr[b]] == 0]
                if not cands_dn:
                    continue
                a, b = rng.choice(cands_dn)
                nk = 1 if p.hi[1] > 0 else 2
                arr[a], arr[b] = KIND_PAIRS[nk][rng.randint(0, 1)]

            cur_s = "".join(arr)
            cur_d, cur_gp, _cur_ps = sub_eval(cur_s)
            if cur_d == 0:
                sol_s = cur_s
            else:
                sol_s = cur_s if cur_d <= 1 else None
                for step in range(180):
                    if time.time() >= deadline:
                        break
                    t_s = list(cur_s)
                    r = rng.random()
                    if r < 0.35 and sub_free_unp:
                        u = rng.choice(sub_free_unp)
                        t_s[u] = p.sample_unp(rng)
                    elif r < 0.65 and sub_free_pairs:
                        a, b = rng.choice(sub_free_pairs)
                        t_s[a], t_s[b] = t_s[b], t_s[a]
                    elif len(sub_free_pairs) >= 2:
                        (a1, b1), (a2, b2) = rng.sample(sub_free_pairs, 2)
                        k1 = PAIR_TO_KIND[t_s[a1] + t_s[b1]]
                        k2 = PAIR_TO_KIND[t_s[a2] + t_s[b2]]
                        if k1 != k2:
                            o1, o2 = rng.randint(0, 1), rng.randint(0, 1)
                            t_s[a1], t_s[b1] = KIND_PAIRS[k2][o1]
                            t_s[a2], t_s[b2] = KIND_PAIRS[k1][o2]
                        else:
                            t_s[a1], t_s[b1] = t_s[b1], t_s[a1]
                    elif sub_free_unp:
                        u = rng.choice(sub_free_unp)
                        t_s[u] = p.sample_unp(rng)
                    cand_s = "".join(t_s)
                    if cand_s == cur_s:
                        continue
                    nd, ngp, _ = sub_eval(cand_s)
                    temp = 0.10 + 0.55 * (1.0 - step / 180.0)
                    cost_old = cur_gp + 0.08 * cur_d
                    cost_new = ngp + 0.08 * nd
                    if nd == 0 or cost_new <= cost_old - temp * math.log(max(1e-9, rng.random())):
                        cur_s, cur_d, cur_gp = cand_s, nd, ngp
                        if nd == 0:
                            sol_s = cand_s
                            break
                        if sol_s is None and cur_d <= 1:
                            sol_s = cand_s
            if not sol_s:
                continue
            # Transplant back onto full sequence + reconcile quota drift strictly!
            full_arr = list(cur_seq)
            for k, fidx in enumerate(sub_to_full):
                if fidx >= 0 and fidx not in p.locked:
                    full_arr[fidx] = sol_s[k]
            if need_ext_gc_swap and ext_donors[0]:
                di, dj = ext_donors[0][0]
                nk = 1 if (p.lo[1] > full_cnt[1] or p.hi[1] > full_cnt[1]) else 2
                if nk == 1 or p.hi[2] > full_cnt[2]:
                    full_arr[di], full_arr[dj] = KIND_PAIRS[nk][rng.randint(0, 1)]
            full_s = self.repair_quota_fast("".join(full_arr))
            full_s = self.repair_consec_fast(full_s, max_iters=25, use_fold=False)
            if full_s == cur_seq or full_s in self.folded_seen:
                continue
            if p.target_viol(full_s) > 0:
                continue
            ok_scr, gp_scr, _ = self.screen_gap(full_s, 1e9)
            if not ok_scr:
                continue
            if (0, gp_scr) < best_full_sc:
                best_full_sc = (0, gp_scr)
                best_full_cand = full_s
        return best_full_cand

    # ---- Pillar 3: Quota-Preserving Population + Crossover + Tunneling ----
    def solve(self, seconds: float, init_seq: str = "") -> dict:
        t0 = time.time()
        deadline = t0 + seconds
        p = self.p
        rng = self.rng
        pop: List[Tuple[int, int, float, str, List[int]]] = []  # (tviol, bp, gap, seq, ppt)

        def push_pop(tviol: int, bp: int, gap: float, seq: str, ppt: List[int]) -> None:
            for idx, item in enumerate(pop):
                if item[3] == seq:
                    return
            pop.append((tviol, bp, gap, seq, ppt))
            pop.sort(key=lambda x: (x[0], x[1], x[2]))
            if len(pop) > 6:
                del pop[6:]

        # Seed initial population (optional --init-seq + diverse smart quota openings)
        seeds: List[str] = []
        if init_seq and len(init_seq) == p.n:
            s0 = self.repair_quota_fast(init_seq.upper().replace("T", "U"))
            seeds.append(self.repair_consec_fast(s0, max_iters=40, use_fold=False))
            seeds.append(init_seq.upper().replace("T", "U"))
        for v in range(6):
            seeds.append(self.make_smart_init(v))

        for s in seeds:
            if time.time() >= deadline:
                break
            if s in self.folded_seen:
                continue
            self.folded_seen.add(s)
            solved, bp, tv, gp, _ps, ppt = self.eval_full(s, "sf_open")
            if solved:
                return self._finish(t0)
            push_pop(tv, bp, gp, s, ppt)

        if not pop:
            return self._finish(t0)

        stale = 0
        tunnel_left = 0
        cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = pop[0]
        step = 0
        while time.time() < deadline:
            step += 1
            frac = min(1.0, (time.time() - t0) / max(0.5, seconds))
            temp = 0.08 + 0.72 * ((1.0 - frac) ** 1.3)

            # Adaptive tunneling: temporarily allow +-2 quota/consec slack to escape deep barriers (e.g. 333692!)
            if stale > 0 and stale % 45 == 0 and tunnel_left == 0:
                tunnel_left = 18
                cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = rng.choice(pop[:min(3, len(pop))])
            elif tunnel_left == 1:
                # Snap back strictly to feasible!
                snapped = self.repair_consec_fast(self.repair_quota_fast(cur_s), max_iters=40, use_fold=True)
                if self.best["solved"]:
                    return self._finish(t0)
                if snapped not in self.folded_seen:
                    self.folded_seen.add(snapped)
                    solved, bp, tv, gp, _ps, ppt = self.eval_full(snapped, "sf_snapback")
                    if solved:
                        return self._finish(t0)
                    push_pop(tv, bp, gp, snapped, ppt)
                    cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = tv, bp, gp, snapped, ppt
                tunnel_left = 0
                stale = 0
                continue
            elif tunnel_left > 1:
                tunnel_left -= 1

            allow_slack = 2 if tunnel_left > 0 else 0

            # Periodic Quota-Exact Capped-Subtree Redesign on current defect!
            if cur_bp >= 1 and (step % 12 == 0 or (p.n >= 140 and step % 7 == 0)):
                cand = self._run_capped_redesign(cur_s, cur_ppt, min(deadline, time.time() + 1.2))
                if self.best["solved"]:
                    return self._finish(t0)
                if cand and cand not in self.folded_seen:
                    self.folded_seen.add(cand)
                    solved, bp, tv, gp, _ps, ppt = self.eval_full(cand, "sf_capped_subtree")
                    if solved:
                        return self._finish(t0)
                    push_pop(tv, bp, gp, cand, ppt)
                    if (tv, bp, gp) < (cur_tv, cur_bp, cur_gp):
                        cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = tv, bp, gp, cand, ppt
                        stale = 0
                        continue

            # Periodic closed-subtree crossover across population members
            if len(pop) >= 2 and step % 28 == 0:
                p1, p2 = rng.sample(pop[:min(4, len(pop))], 2)
                if p.stems:
                    sm_root = rng.choice(p.stems)[0][0]
                    lo, hi = sm_root, p.pt[sm_root]
                    child = list(p1[3])
                    for k in range(lo, hi + 1):
                        if k not in p.locked:
                            child[k] = p2[3][k]
                    cs = self.repair_consec_fast(self.repair_quota_fast("".join(child)), max_iters=20, use_fold=False)
                    if cs not in self.folded_seen:
                        self.folded_seen.add(cs)
                        solved, bp, tv, gp, _ps, ppt = self.eval_full(cs, "sf_xover")
                        if solved:
                            return self._finish(t0)
                        push_pop(tv, bp, gp, cs, ppt)
                        if (tv, bp, gp) < (cur_tv, cur_bp, cur_gp):
                            cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = tv, bp, gp, cs, ppt
                            stale = 0
                            continue

            # Defect-focused quota-preserving moves
            defects = [i for i in range(p.n) if cur_ppt[i] != p.pt[i]]
            bad_u = set()
            bad_pl = set()
            for df in defects:
                for q in range(max(0, df - 3), min(p.n, df + 4)):
                    if p.pt[q] < 0 and q not in p.locked:
                        bad_u.add(q)
                    elif p.pt[q] >= 0:
                        l = min(q, p.pt[q])
                        if l in p.free_pair_set:
                            bad_pl.add(l)
            bad_ul = list(bad_u)
            bad_pll = list(bad_pl)

            arr = list(cur_s)
            cnt = p.pair_counts(arr)
            n_mv = 1 if rng.random() < 0.65 else 2
            for _ in range(n_mv):
                u = rng.random()
                if u < 0.30 and p.free_pair_lefts:
                    i = rng.choice(bad_pll) if (bad_pll and rng.random() < 0.72) else rng.choice(p.free_pair_lefts)
                    j = p.pt[i]
                    arr[i], arr[j] = arr[j], arr[i]
                elif u < 0.66 and len(p.free_pair_lefts) >= 2:
                    i1 = rng.choice(bad_pll) if (bad_pll and rng.random() < 0.75) else rng.choice(p.free_pair_lefts)
                    j1 = p.pt[i1]
                    k1 = PAIR_TO_KIND[arr[i1] + arr[j1]]
                    # Pick high-donor-weight pair of another kind
                    best_d = -1
                    best_dw = -1.0
                    for _s in range(8):
                        cand_d = rng.choice(p.free_pair_lefts)
                        if cand_d == i1:
                            continue
                        kd = PAIR_TO_KIND[arr[cand_d] + arr[p.pt[cand_d]]]
                        if kd == k1:
                            continue
                        dw = p.donor_w[cand_d] * (2.0 if (cur_ppt[i1] != j1 and kd == 0) else 1.0) * (0.5 + rng.random())
                        if dw > best_dw:
                            best_dw = dw
                            best_d = cand_d
                    if best_d >= 0:
                        j2 = p.pt[best_d]
                        a1, b1, a2, b2 = arr[i1], arr[j1], arr[best_d], arr[j2]
                        f1, f2 = rng.randint(0, 1), rng.randint(0, 1)
                        arr[i1], arr[j1] = (b2, a2) if f1 else (a2, b2)
                        arr[best_d], arr[j2] = (b1, a1) if f2 else (a1, b1)
                elif u < 0.78 and p.free_pair_lefts and allow_slack >= 0:
                    i = rng.choice(bad_pll) if (bad_pll and rng.random() < 0.7) else rng.choice(p.free_pair_lefts)
                    j = p.pt[i]
                    ok = PAIR_TO_KIND[arr[i] + arr[j]]
                    opts = [nk for nk in range(3) if nk != ok and p.hi[nk] > 0]
                    if opts:
                        nk = rng.choice(opts)
                        nc = list(cnt)
                        nc[ok] -= 1
                        nc[nk] += 1
                        if p.pair_viol(nc) <= allow_slack:
                            arr[i], arr[j] = KIND_PAIRS[nk][rng.randint(0, 1)]
                            cnt = nc
                elif p.free_unp:
                    pos = rng.choice(bad_ul) if (bad_ul and rng.random() < 0.70) else rng.choice(p.free_unp)
                    arr[pos] = p.sample_unp(rng)

            trial = "".join(arr)
            if trial == cur_s or trial in self.folded_seen:
                stale += 1
                continue
            ttv = p.target_viol(trial)
            if ttv > cur_tv + allow_slack:
                stale += 1
                continue

            cutoff = cur_gp + 0.01 * cur_bp - temp * math.log(max(1e-9, rng.random())) + 2.0 * (cur_tv - ttv)
            ok_scr, _gp_scr, _ = self.screen_gap(trial, max(0.0, cutoff) + 0.05)
            if not ok_scr:
                stale += 1
                continue
            self.folded_seen.add(trial)
            solved, bp, tv, gp, _ps, ppt = self.eval_full(trial, "sf_sa")
            if solved:
                return self._finish(t0)
            push_pop(tv, bp, gp, trial, ppt)
            if (gp + 0.01 * bp + 2.0 * tv) <= cutoff + 1e-5:
                cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = tv, bp, gp, trial, ppt
                if (tv, bp, gp) < (pop[0][0], pop[0][1], pop[0][2]):
                    stale = 0
                else:
                    stale += 1
            else:
                stale += 1

            # Periodic restart from fresh smart init on very stale plateau
            if stale > 120:
                rs_s = self.make_smart_init(step % 17)
                if rs_s not in self.folded_seen:
                    self.folded_seen.add(rs_s)
                    solved, bp, tv, gp, _ps, ppt = self.eval_full(rs_s, "sf_restart")
                    if solved:
                        return self._finish(t0)
                    push_pop(tv, bp, gp, rs_s, ppt)
                    cur_tv, cur_bp, cur_gp, cur_s, cur_ppt = tv, bp, gp, rs_s, ppt
                stale = 0

        return self._finish(t0)

    def _finish(self, t0: float) -> dict:
        b = self.best
        return {
            "puzzle_id": self.p.pid,
            "folder": self.p.folder,
            "solved": bool(b["solved"]),
            "sequence": b["seq"],
            "bp": int(b["bp"]),
            "tviol": int(b["tviol"]),
            "gap": float(b["gap"]),
            "reasons": list(b["reasons"]),
            "stage": b["stage"],
            "evals": self.eng.folds,
            "elapsed_s": round(time.time() - t0, 3),
            "top_feasible": [{"bp": bp, "gap": gp, "seq": s} for bp, gp, s in self.top_feas[:10]],
            "top_infeasible": [{"bp": bp, "viol": v, "gap": gp, "seq": s} for bp, v, gp, s in self.top_infeas[:10]],
        }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--seconds", type=float, default=25.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    row = None
    for r in csv.DictReader(open(args.csv)):
        if str(r["puzzle_id"]) == str(args.puzzle_id):
            row = r
            break
    if row is None:
        print(json.dumps({"error": f"puzzle {args.puzzle_id} not found"}))
        return 1

    prob = Problem(row)
    eng = ViennaLibEngine(prob.folder)
    try:
        res = QuotaSolver(prob, eng, seed=args.seed).solve(args.seconds, init_seq=args.init_seq)
    finally:
        eng.close()
    if args.json:
        print(json.dumps(res), flush=True)
    else:
        print(f"{res['puzzle_id']} solved={res['solved']} bp={res['bp']} tviol={res['tviol']} gap={res['gap']:.2f} "
              f"evals={res['evals']} {res['elapsed_s']:.2f}s stage={res['stage']} rs={res['reasons']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
