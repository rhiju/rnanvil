#!/usr/bin/env python3
"""Boltzmann BPP / NED / -log P(target) polisher for Vienna 1.8.5 (dangles=1).

Uses properly initialized core._vienna / libRNA.so partition function
(explicit update_pf_params(n) + overflow-safe pf_scale retries) to optimize smooth
Normalized Ensemble Defect (NED) and -log P(target) with BPP-targeted and
quota-preserving donor-swap moves, verifying exact dangles=1 MFE (and aptamer
fold_with_binding_site for fv>=2) on every improvement.

Sherlock-portable: stdlib + numpy + inv_rna core._vienna (+ libRNA_eterna.so for aptamers).
Never modifies inv_rna on disk; never imports autokit_switch in the same process.
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import math
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

BASES = ("A", "C", "G", "U")
PAIR_MAP = {("G", "C"): 0, ("C", "G"): 0, ("A", "U"): 1, ("U", "A"): 1, ("G", "U"): 2, ("U", "G"): 2}
KP = ((("G", "C"), ("C", "G")), (("A", "U"), ("U", "A")), (("G", "U"), ("U", "G")))
WC_COMP = {"A": "U", "U": "A", "G": "C", "C": "G"}


def _first_existing(*cands: str) -> str:
    for c in cands:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_inv_rna_work() -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    return _first_existing(
        os.environ.get("INV_RNA_WORK", ""),
        f"{ghome}/rhiju/eterna_hard_autokit/external/work",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/work",
        f"{ghome}/rhiju/autokit/evolved_kits/inv_rna/external/work",
        "/home/groups/rhiju/rnanvil/inv_rna/external/work",
    )


def _resolve_libv1_eterna() -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    here = Path(__file__).resolve()
    rns = [str(here.parents[u]) for u in (1, 2, 3) if len(here.parents) > u]
    return _first_existing(
        os.environ.get("SWITCH_LIBRNA", ""),
        os.environ.get("RNANVIL_LIBV1", ""),
        f"{eng_dir}/libRNA_eterna.so" if eng_dir else "",
        *[f"{rd}/engines/libRNA_eterna.so" for rd in rns],
        f"{ghome}/rhiju/rnanvil/engines/libRNA_eterna.so",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
    )


# ---------------------------------------------------------------------------
# Structure & Eterna constraint helpers
# ---------------------------------------------------------------------------
def pair_table(ss: str) -> List[int]:
    n = len(ss)
    pt = [-1] * n
    sk: List[int] = []
    for i, c in enumerate(ss):
        if c == "(":
            sk.append(i)
        elif c == ")":
            if sk:
                j = sk.pop()
                pt[i] = j
                pt[j] = i
    return pt


def pairs_list(pt: Sequence[int]) -> List[Tuple[int, int]]:
    return [(i, j) for i, j in enumerate(pt) if j > i]


def site_loop_from_site(site: Sequence[int]) -> Optional[Tuple[int, int, int, int]]:
    if not site or len(site) < 2:
        return None
    runs = [[int(site[0])]]
    for b in site[1:]:
        b = int(b)
        if b - runs[-1][-1] == 1:
            runs[-1].append(b)
        else:
            runs.append([b])
    if len(runs) != 2:
        return None
    i, p, j, q = runs[0][0] + 1, runs[0][-1] + 1, runs[1][-1] + 1, runs[1][0] + 1
    if i < p < q < j:
        return (i, p, j, q)
    return None


def has_site_loop(pt: Sequence[int], loop_1b: Optional[Tuple[int, int, int, int]]) -> bool:
    if not loop_1b:
        return False
    i, p, j, q = (x - 1 for x in loop_1b)
    n = len(pt)
    if not (0 <= i < p < q < j < n):
        return False
    if pt[i] != j or pt[p] != q:
        return False
    for k in range(i + 1, p):
        if pt[k] != -1:
            return False
    for k in range(q + 1, j):
        if pt[k] != -1:
            return False
    return True


class PuzzleSpec:
    def __init__(self, row: dict):
        self.puzzle_id = str(row["puzzle_id"])
        self.folder = row.get("folder", "Vienna")
        self.target = row["structure"].strip()
        self.n = len(self.target)
        self.tgt_pt = pair_table(self.target)
        self.tgt_pairs = pairs_list(self.tgt_pt)
        self.tgt_pairs_set = set(self.tgt_pairs)
        locks_raw = (row.get("locks") or "").strip()
        begin_raw = (row.get("begin_sequence") or "").strip().upper().replace("T", "U")
        if len(locks_raw) != self.n:
            locks_raw = "o" * self.n
        if len(begin_raw) != self.n:
            begin_raw = "A" * self.n
        self.locked = [c == "x" for c in locks_raw]
        self.begin = list(begin_raw)

        # Aptamer state handling (Vienna fv>=2)
        self.site_loop: Optional[Tuple[int, int, int, int]] = None
        self.bonus_dcal = 0
        self.has_old_apt = False
        st_raw = (row.get("states") or "").strip()
        if st_raw:
            try:
                states = json.loads(st_raw)
                if len(states) == 1 and states[0].get("type") == "aptamer":
                    st0 = states[0]
                    fv = int(st0.get("fold_version", 1) or 1)
                    if fv >= 2:
                        self.site_loop = site_loop_from_site(st0.get("site", []))
                        conc = float(st0.get("concentration", 0) or 0)
                        if self.site_loop and conc > 0:
                            # Match EternaJS / rnanvil puzzle.hpp exactly (486 dcal for conc=10000)
                            self.bonus_dcal = int(0.6 * math.log(conc / 3.0) * 100.0)
                            if self.bonus_dcal < 0:
                                self.bonus_dcal = 0
                    else:
                        self.has_old_apt = True
            except Exception:
                pass

        # Parse Eterna constraints: GC/GU/AU (max), GCMIN/GUMIN/AUMIN (min), CONSECUTIVE_X (run < v)
        self.lo = [0, 0, 0]
        self.hi = [len(self.tgt_pairs), len(self.tgt_pairs), len(self.tgt_pairs)]
        self.max_run = [0, 0, 0, 0]  # 0 means unlimited; else max allowed run len = v - 1
        toks = [t.strip().upper() for t in (row.get("constraints") or "").split(",") if t.strip()]
        idx = 0
        while idx + 1 < len(toks):
            k = toks[idx]
            try:
                v = int(float(toks[idx + 1]))
            except ValueError:
                idx += 1
                continue
            idx += 2
            if k == "GC":
                self.hi[0] = min(self.hi[0], v)
            elif k == "AU":
                self.lo[1] = max(self.lo[1], v)
            elif k == "GU":
                self.lo[2] = max(self.lo[2], v)
            elif k in ("GCMIN", "MIN_GC"):
                self.lo[0] = max(self.lo[0], v)
            elif k in ("AUMIN", "MIN_AU"):
                self.lo[1] = max(self.lo[1], v)
            elif k in ("GUMIN", "MIN_GU"):
                self.lo[2] = max(self.lo[2], v)
            elif k == "GUMAX":
                self.hi[2] = min(self.hi[2], v)
            elif k == "AUMAX":
                self.hi[1] = min(self.hi[1], v)
            elif k == "GCMAX":
                self.hi[0] = min(self.hi[0], v)
            elif k == "CONSECUTIVE_A":
                self.max_run[0] = max(0, v - 1) if v > 0 else 0
            elif k == "CONSECUTIVE_C":
                self.max_run[1] = max(0, v - 1) if v > 0 else 0
            elif k == "CONSECUTIVE_G":
                self.max_run[2] = max(0, v - 1) if v > 0 else 0
            elif k == "CONSECUTIVE_U":
                self.max_run[3] = max(0, v - 1) if v > 0 else 0
        self.has_consec = any(x > 0 for x in self.max_run)
        self.has_quota = any(self.lo[k] > 0 or self.hi[k] < len(self.tgt_pairs) for k in range(3)) or self.has_consec

        # Precompute free / half-locked pairs & unlocked unpaired bases
        self.free_pl: List[int] = []
        self.half_pl: List[int] = []
        for i, j in self.tgt_pairs:
            if not self.locked[i] and not self.locked[j]:
                self.free_pl.append(i)
            elif self.locked[i] != self.locked[j]:
                lb = self.begin[i] if self.locked[i] else self.begin[j]
                if lb in ("G", "U"):
                    self.half_pl.append(i)
        self.free_unp = [i for i in range(self.n) if self.tgt_pt[i] < 0 and not self.locked[i]]

        # Stem IDs for diverse quota repair & 2-hop neighbor queries
        self.stem_id = [-1] * self.n
        sid = 0
        for i, j in self.tgt_pairs:
            if self.stem_id[i] >= 0:
                continue
            a, b = i, j
            while a >= 0 and b < self.n and self.tgt_pt[a] == b and self.stem_id[a] < 0:
                self.stem_id[a] = sid
                self.stem_id[b] = sid
                a += 1
                b -= 1
            sid += 1

        # Exact bound tightening
        n_bp = len(self.tgt_pairs)
        fix = [0, 0, 0]
        nf = len(self.free_pl)
        wg = wu = 0
        for i, j in self.tgt_pairs:
            if self.locked[i] and self.locked[j]:
                pk = PAIR_MAP.get((self.begin[i], self.begin[j]))
                if pk is not None:
                    fix[pk] += 1
            elif self.locked[i] != self.locked[j]:
                lb = self.begin[i] if self.locked[i] else self.begin[j]
                if lb == "C":
                    fix[0] += 1
                elif lb == "A":
                    fix[1] += 1
                elif lb == "G":
                    wg += 1
                elif lb == "U":
                    wu += 1
        self.lo = [max(self.lo[0], fix[0]), max(self.lo[1], fix[1]), max(self.lo[2], fix[2])]
        self.hi = [
            min(self.hi[0], fix[0] + nf + wg),
            min(self.hi[1], fix[1] + nf + wu),
            min(self.hi[2], fix[2] + nf + wg + wu),
        ]
        for _ in range(3):
            for k in range(3):
                j1, j2 = (k + 1) % 3, (k + 2) % 3
                self.lo[k] = max(self.lo[k], n_bp - self.hi[j1] - self.hi[j2])
                self.hi[k] = min(self.hi[k], n_bp - self.lo[j1] - self.lo[j2])

        # Note: exact Eterna GC/GU/AU constraint semantics: if GC,v appears with no GCMIN, hi[0]=v.
        # What about "exact" puzzles? No, in Eterna CSV GC,4 means <=4 GC, GU,8 means >=8?
        # WAIT: verify Eterna CSV rule directly from rnanvil/src/puzzle.hpp!
        self.consec_ok_map = {b: self.max_run[k] for k, b in enumerate(BASES)}

    def apply_raw_constraints_exact(self, row: dict) -> None:
        # Match rnanvil/src/puzzle.hpp exact semantics:
        # GC,v -> max_gc = v; AU,v -> min_au = v; GU,v -> min_gu = v!
        n_bp = len(self.tgt_pairs)
        self.lo = [0, 0, 0]
        self.hi = [n_bp, n_bp, n_bp]
        self.max_run = [0, 0, 0, 0]
        self.exact_pair_lo = [0, 0, 0]
        self.exact_pair_hi = [n_bp, n_bp, n_bp]
        toks = [t.strip().upper() for t in (row.get("constraints") or "").split(",") if t.strip()]
        idx = 0
        while idx + 1 < len(toks):
            k = toks[idx]
            try:
                v = int(float(toks[idx + 1]))
            except ValueError:
                idx += 1
                continue
            idx += 2
            if k == "GC":
                self.hi[0] = min(self.hi[0], v)
            elif k == "GCMIN":
                self.lo[0] = max(self.lo[0], v)
            elif k == "GU":
                self.lo[2] = max(self.lo[2], v)
            elif k == "GUMAX":
                self.hi[2] = min(self.hi[2], v)
            elif k == "AU":
                self.lo[1] = max(self.lo[1], v)
            elif k == "AUMAX":
                self.hi[1] = min(self.hi[1], v)
            elif k == "CONSECUTIVE_A":
                self.max_run[0] = max(0, v - 1) if v > 0 else 0
            elif k == "CONSECUTIVE_C":
                self.max_run[1] = max(0, v - 1) if v > 0 else 0
            elif k == "CONSECUTIVE_G":
                self.max_run[2] = max(0, v - 1) if v > 0 else 0
            elif k == "CONSECUTIVE_U":
                self.max_run[3] = max(0, v - 1) if v > 0 else 0
        self.has_consec = any(x > 0 for x in self.max_run)
        self.has_quota = any(self.lo[k] > 0 or self.hi[k] < n_bp for k in range(3)) or self.has_consec
        # Re-tighten
        fix = [0, 0, 0]
        nf = len(self.free_pl)
        wg = wu = 0
        for i, j in self.tgt_pairs:
            if self.locked[i] and self.locked[j]:
                pk = PAIR_MAP.get((self.begin[i], self.begin[j]))
                if pk is not None:
                    fix[pk] += 1
            elif self.locked[i] != self.locked[j]:
                lb = self.begin[i] if self.locked[i] else self.begin[j]
                if lb == "C":
                    fix[0] += 1
                elif lb == "A":
                    fix[1] += 1
                elif lb == "G":
                    wg += 1
                elif lb == "U":
                    wu += 1
        self.lo = [max(self.lo[0], fix[0]), max(self.lo[1], fix[1]), max(self.lo[2], fix[2])]
        self.hi = [
            min(self.hi[0], fix[0] + nf + wg),
            min(self.hi[1], fix[1] + nf + wu),
            min(self.hi[2], fix[2] + nf + wg + wu),
        ]
        for _ in range(3):
            for k in range(3):
                j1, j2 = (k + 1) % 3, (k + 2) % 3
                self.lo[k] = max(self.lo[k], n_bp - self.hi[j1] - self.hi[j2])
                self.hi[k] = min(self.hi[k], n_bp - self.lo[j1] - self.lo[j2])
        self.consec_ok_map = {b: self.max_run[k] for k, b in enumerate(BASES)}

    def count_pairs(self, seq: Sequence[str]) -> Tuple[int, int, int, int]:
        gc = gu = au = bad = 0
        for i, j in self.tgt_pairs:
            pk = PAIR_MAP.get((seq[i], seq[j]))
            if pk == 0:
                gc += 1
            elif pk == 1:
                au += 1
            elif pk == 2:
                gu += 1
            else:
                bad += 1
        return gc, au, gu, bad

    def consec_viol(self, seq: Sequence[str]) -> int:
        if not self.has_consec:
            return 0
        v = 0
        prev = ""
        run = 0
        for ch in seq:
            if ch == prev:
                run += 1
            else:
                prev = ch
                run = 1
            mr = self.consec_ok_map.get(ch, 0)
            if mr > 0 and run > mr:
                v += 1
        return v

    def locks_ok(self, seq: Sequence[str]) -> bool:
        for i in range(self.n):
            if self.locked[i] and seq[i] != self.begin[i]:
                return False
        return True

    def pair_viol(self, cnt: Sequence[int]) -> int:
        v = 0
        for k in range(3):
            if cnt[k] < self.lo[k]:
                v += self.lo[k] - cnt[k]
            elif cnt[k] > self.hi[k]:
                v += cnt[k] - self.hi[k]
        return v

    def total_viol(self, seq: Sequence[str]) -> int:
        gc, au, gu, bad = self.count_pairs(seq)
        return self.pair_viol((gc, au, gu)) + self.consec_viol(seq) + 10 * bad + (0 if self.locks_ok(seq) else 100)

    def kind_allowed_single(self, old_k: int, new_k: int, cnt: Sequence[int]) -> bool:
        if new_k == old_k:
            return True
        if old_k < 0:
            return cnt[new_k] + 1 <= self.hi[new_k]
        c0, c1, c2 = cnt[0], cnt[1], cnt[2]
        nc = [c0, c1, c2]
        nc[old_k] -= 1
        nc[new_k] += 1
        return all(self.lo[k] <= nc[k] <= self.hi[k] for k in range(3))

    def half_locked_options(self, i: int) -> List[Tuple[int, str, str]]:
        j = self.tgt_pt[i]
        out: List[Tuple[int, str, str]] = []
        if self.locked[i] and not self.locked[j]:
            lb = self.begin[i]
            if lb == "G":
                out = [(0, "G", "C"), (2, "G", "U")]
            elif lb == "U":
                out = [(1, "U", "A"), (2, "U", "G")]
        elif self.locked[j] and not self.locked[i]:
            lb = self.begin[j]
            if lb == "G":
                out = [(0, "C", "G"), (2, "U", "G")]
            elif lb == "U":
                out = [(1, "A", "U"), (2, "G", "U")]
        return [x for x in out if self.hi[x[0]] > 0]


# ---------------------------------------------------------------------------
# Properly initialized Vienna 1.8.5 Boltzmann + dangles=1 MFE Engine
# ---------------------------------------------------------------------------
class BoltzmannVienna1:
    def __init__(self, spec: PuzzleSpec):
        work = _resolve_inv_rna_work()
        if not work:
            raise RuntimeError("INV_RNA_WORK not found")
        if work not in sys.path:
            sys.path.insert(0, work)
        import core._vienna as V  # noqa: E402
        self.V = V
        self.lib = V._lib
        self.spec = spec
        self.dangles = V._dangles
        self.temperature = V._temperature
        self.pf_scale = V._pf_scale
        self.eos_debug = V._ints["eos_debug"]
        self.fold_constrained = V._ints["fold_constrained"]
        self.pr = V._pr
        self.iindx = V._iindx
        self.libc = V._libc
        self.has_pf_update = hasattr(self.lib, "update_pf_params")
        if self.has_pf_update:
            self.lib.update_pf_params.argtypes = [ctypes.c_int]
        self.kT = (37.0 + 273.15) * 1.98717 / 1000.0
        self.triu_i, self.triu_j = np.triu_indices(spec.n, k=1)

        # Optional libRNA_eterna.so for exact fv>=2 aptamer fold_with_binding_site
        self.apt_lib = None
        if spec.site_loop and spec.bonus_dcal:
            lv1 = _resolve_libv1_eterna()
            if lv1:
                al = ctypes.CDLL(lv1)
                al.fold_with_binding_site.argtypes = [ctypes.c_char_p, ctypes.c_char_p] + [ctypes.c_int] * 5
                al.fold_with_binding_site.restype = ctypes.c_float
                al.energy_of_struct.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
                al.energy_of_struct.restype = ctypes.c_float
                self.apt_lib = al
                self.apt_dangles = ctypes.c_int.in_dll(al, "dangles")
                self.apt_temp = ctypes.c_double.in_dll(al, "temperature")
                self.apt_fc = ctypes.c_int.in_dll(al, "fold_constrained")
                self.apt_eos = ctypes.c_int.in_dll(al, "eos_debug")
        self.pf_calls = 0
        self.fold_calls = 0
        # Target pair mask & unpaired mask for fast vectorized NED
        n = spec.n
        self.tgt_pair_mask = np.zeros((n, n), dtype=np.float64)
        for i, j in spec.tgt_pairs:
            self.tgt_pair_mask[i, j] = 1.0
            self.tgt_pair_mask[j, i] = 1.0
        self.is_unp = np.array([1.0 if spec.tgt_pt[i] < 0 else 0.0 for i in range(n)], dtype=np.float64)
        self.is_pair = 1.0 - self.is_unp

    def _reset_d1(self) -> None:
        self.V.restore_judge_settings()
        self.dangles.value = 1
        self.temperature.value = 37.0
        self.fold_constrained.value = 0
        self.eos_debug.value = -1

    def fold_d1(self, seq: str) -> Tuple[str, float]:
        self.fold_calls += 1
        sb = seq.encode()
        if self.apt_lib is not None and self.spec.site_loop:
            self.apt_dangles.value = 1
            self.apt_temp.value = 37.0
            self.apt_fc.value = 0
            self.apt_eos.value = -1
            buf = ctypes.create_string_buffer(len(sb) + 1)
            i, p, j, q = self.spec.site_loop
            e = self.apt_lib.fold_with_binding_site(sb, buf, i, p, j, q, int(self.spec.bonus_dcal))
            return buf.value.decode(), round(float(e), 2)
        self._reset_d1()
        buf = ctypes.create_string_buffer(len(sb) + 1)
        e = self.lib.fold(sb, buf)
        return buf.value.decode(), round(float(e), 2)

    def energy_d1(self, seq: str, ss: str) -> float:
        sb = seq.encode()
        ssb = ss.encode()
        if self.apt_lib is not None and self.spec.site_loop:
            self.apt_dangles.value = 1
            self.apt_temp.value = 37.0
            self.apt_fc.value = 0
            self.apt_eos.value = -1
            e = float(self.apt_lib.energy_of_struct(sb, ssb))
            if has_site_loop(pair_table(ss), self.spec.site_loop):
                e -= self.spec.bonus_dcal * 0.01
            return round(e, 2)
        self._reset_d1()
        return round(float(self.lib.energy_of_struct(sb, ssb)), 2)

    def energy_d2(self, seq: str, ss: str) -> float:
        self._reset_d1()
        self.dangles.value = 2
        try:
            return float(self.lib.energy_of_struct(seq.encode(), ss.encode()))
        finally:
            self.dangles.value = 1

    def safe_partition(self, seq: str, mfe_hint_d1: Optional[str] = None) -> Optional[Tuple[float, np.ndarray, float, float, np.ndarray]]:
        """Properly initialized partition function with explicit update_pf_params(n) & overflow guard.

        Returns (dG_ens, bpp, ned, nll_tgt, pos_defect) or None on numerical failure.
        """
        self.pf_calls += 1
        n = len(seq)
        sb = seq.encode()
        self._reset_d1()
        if mfe_hint_d1 is None:
            mfe_hint_d1, _ = self.fold_d1(seq)
        e_mfe_d2 = self.energy_d2(seq, mfe_hint_d1)
        e_tgt_d2 = self.energy_d2(seq, self.spec.target)
        ref_e = min(e_mfe_d2, e_tgt_d2, -0.5)

        for sfact in (1.07, 1.15, 1.25, 1.40):
            expo = -(sfact * ref_e) / self.kT / max(1, n)
            expo = max(-400.0, min(400.0, expo))
            self._reset_d1()
            self.pf_scale.value = math.exp(expo)
            self.lib.init_pf_fold(n)
            if self.has_pf_update:
                self.lib.update_pf_params(n)
            try:
                buf = ctypes.create_string_buffer(n + 1)
                dg_ens = float(self.lib.pf_fold(sb, buf))
                if not math.isfinite(dg_ens):
                    continue
                iindx = np.ctypeslib.as_array(self.iindx, shape=(n + 1,))
                pr = np.ctypeslib.as_array(self.pr, shape=((n + 1) * (n + 2) // 2,))
                bpp = np.zeros((n, n), dtype=np.float64)
                bpp[self.triu_i, self.triu_j] = pr[iindx[self.triu_i + 1] - (self.triu_j + 1)]
                bpp += bpp.T
                if np.isnan(bpp).any() or np.isinf(bpp).any():
                    continue
                row_sum = bpp.sum(axis=1)
                if row_sum.max() > 1.02 or bpp.min() < -1e-4:
                    continue
                bpp = np.clip(bpp, 0.0, 1.0)
                row_sum = np.clip(bpp.sum(axis=1), 0.0, 1.0)
                # Exact positional ensemble defect: paired -> 1 - p(i, j*), unpaired -> sum_j p(i, j)
                p_tgt_pair = (bpp * self.tgt_pair_mask).sum(axis=1)
                pos_def = self.is_pair * (1.0 - p_tgt_pair) + self.is_unp * row_sum
                ned = float(pos_def.mean())
                nll_tgt = max(0.0, (e_tgt_d2 - dg_ens) / self.kT)
                return dg_ens, bpp, ned, nll_tgt, pos_def
            finally:
                self.lib.free_pf_arrays()
        return None


# ---------------------------------------------------------------------------
# Smooth Boltzmann objective + BPP-targeted search
# ---------------------------------------------------------------------------
class State:
    __slots__ = ("seq", "pred", "pred_pt", "bp", "gap", "e_tgt", "tviol", "ned", "nll", "bpp", "pos_def", "obj")

    def __init__(self, seq: str, pred: str, pred_pt: List[int], bp: int, gap: float, e_tgt: float,
                 tviol: int, ned: float, nll: float, bpp: np.ndarray, pos_def: np.ndarray, obj: float):
        self.seq = seq
        self.pred = pred
        self.pred_pt = pred_pt
        self.bp = bp
        self.gap = gap
        self.e_tgt = e_tgt
        self.tviol = tviol
        self.ned = ned
        self.nll = nll
        self.bpp = bpp
        self.pos_def = pos_def
        self.obj = obj


def compute_bp(pred_pt: Sequence[int], tgt_pt: Sequence[int]) -> int:
    return sum(1 for a, b in zip(pred_pt, tgt_pt) if a != b) // 2


def compute_obj(spec: PuzzleSpec, pred_pt: Sequence[int], bp: int, gap: float,
                ned: float, nll: float, pos_def: np.ndarray, tviol: int,
                smooth_only: bool = False) -> float:
    # Smooth Boltzmann objective: NED + -log P(target)/n + targeted failing-position ensemble defect
    # In smooth_only mode, remove discrete bp/gap cliffs so SA climbs smoothly across bp=1->3->0 barriers!
    fail_sum = 0.0
    fail_cnt = 0
    for i in range(spec.n):
        if pred_pt[i] != spec.tgt_pt[i]:
            fail_sum += float(pos_def[i])
            fail_cnt += 1
    local_def = fail_sum / max(1, fail_cnt)
    if smooth_only:
        return 1.00 * ned + 0.14 * (nll / max(1, spec.n)) + 0.10 * local_def + 0.50 * tviol
    return (
        1.00 * ned
        + 0.12 * (nll / max(1, spec.n))
        + 0.10 * local_def
        + 0.004 * max(0.0, gap)
        + 0.004 * bp
        + 0.50 * tviol
    )


def make_quota_thermo_opening(spec: PuzzleSpec, rng: random.Random) -> str:
    """Fresh quota-feasible thermodynamic opening for escaping dead-end Pass-3 Boltzmann basins."""
    n = spec.n
    seq = ["A"] * n
    for i in range(n):
        if spec.locked[i]:
            seq[i] = spec.begin[i]
    # Assign pair kinds respecting lo/hi/locks
    fixed = [0, 0, 0]
    free_prs = []
    for i, j in spec.tgt_pairs:
        if spec.locked[i] and spec.locked[j]:
            pk = PAIR_MAP.get((seq[i], seq[j]), -1)
            if pk >= 0:
                fixed[pk] += 1
        elif spec.locked[i] != spec.locked[j]:
            opts = spec.half_locked_options(i)
            pk, a, b = rng.choice(opts) if opts else (1, "A", "U")
            seq[i], seq[j] = a, b
            fixed[pk] += 1
        else:
            free_prs.append((i, j))
    # Compute pair priority: closing/short/lone pairs prefer GC; long interior stems accept GU/AU!
    def pair_prio(pr: Tuple[int, int]) -> float:
        i, j = pr
        has_in = (i + 1 < j - 1 and spec.tgt_pt[i + 1] == j - 1)
        has_out = (i > 0 and spec.tgt_pt[i - 1] == j + 1)
        is_tri = (j - i - 1 == 3)
        is_lone = (not has_in and not has_out)
        return (3.0 if is_lone else 0.0) + (1.5 if is_tri else 0.0) + (1.2 if (not has_in or not has_out) else 0.0) + rng.random() * 0.8

    free_prs.sort(key=pair_prio, reverse=True)
    rem_tot = len(free_prs)
    rem_lo = [max(0, spec.lo[k] - fixed[k]) for k in range(3)]
    rem_hi = [max(0, spec.hi[k] - fixed[k]) for k in range(3)]
    # Reserve GU/AU at end (inside long interior stems!) and GC at front (closing/lone pairs!)
    n_gc = min(rem_hi[0], max(rem_lo[0], rem_tot - rem_lo[1] - rem_lo[2]))
    n_gu = min(rem_hi[2], max(rem_lo[2], rem_tot - n_gc - rem_hi[1]))
    n_au = max(0, rem_tot - n_gc - n_gu)
    if n_au < rem_lo[1]:
        take = rem_lo[1] - n_au
        t_gc = min(take, max(0, n_gc - rem_lo[0]))
        n_gc -= t_gc
        n_au += t_gc
        t_gu = min(rem_lo[1] - n_au, max(0, n_gu - rem_lo[2]))
        n_gu -= t_gu
        n_au += t_gu
    # Place GC on front (highest priority), AU in middle, GU on back (deepest interior stems!)
    kinds = ([0] * n_gc) + ([1] * n_au) + ([2] * n_gu)
    while len(kinds) < rem_tot:
        kinds.append(1)
    for pr, pk in zip(free_prs, kinds[:rem_tot]):
        i, j = pr
        a, b = rng.choice(KP[pk])
        seq[i], seq[j] = a, b
    # Unpaired: avoid G/C poisoning when GC=0; sprinkle tetraloops on 4-nt hairpins!
    unp_alpha = ("A", "A", "A", "U", "C") if (spec.hi[0] == 0 and spec.hi[2] == 0) else ("A", "A", "A", "U", "G", "C")
    for u in spec.free_unp:
        seq[u] = rng.choice(unp_alpha)
    for i, j in spec.tgt_pairs:
        if j - i - 1 == 4 and all(spec.tgt_pt[x] < 0 and not spec.locked[x] for x in range(i + 1, j)):
            tl = rng.choice(("GAAA", "UUCG", "GCAA", "CUUG")) if spec.hi[0] > 0 else "AAAA"
            for o, ch in enumerate(tl):
                seq[i + 1 + o] = ch
    return "".join(seq)


def eval_mfe_only(eng: BoltzmannVienna1, spec: PuzzleSpec, seq_str: str) -> Tuple[str, List[int], int, float, float, int]:
    pred, emfe = eng.fold_d1(seq_str)
    e_tgt = eng.energy_d1(seq_str, spec.target)
    ppt = pair_table(pred)
    bp = compute_bp(ppt, spec.tgt_pt)
    gap = round(e_tgt - emfe, 4)
    tviol = spec.total_viol(seq_str)
    return pred, ppt, bp, gap, e_tgt, tviol


def eval_full(eng: BoltzmannVienna1, spec: PuzzleSpec, seq_str: str,
              rivals: Optional[List[Tuple[str, float]]] = None,
              smooth_only: bool = False) -> Optional[State]:
    pred, ppt, bp, gap, e_tgt, tviol = eval_mfe_only(eng, spec, seq_str)
    if rivals is not None and pred != spec.target:
        if all(r != pred for r, _ in rivals):
            rivals.append((pred, 0.0))
            if len(rivals) > 64:
                rivals.pop(0)
    pf = eng.safe_partition(seq_str, mfe_hint_d1=pred)
    if pf is None:
        return None
    _, bpp, ned, nll, pos_def = pf
    obj = compute_obj(spec, ppt, bp, gap, ned, nll, pos_def, tviol, smooth_only=smooth_only)
    return State(seq_str, pred, ppt, bp, gap, e_tgt, tviol, ned, nll, bpp, pos_def, obj)


def is_better_discrete(a: State, b: Optional[State]) -> bool:
    if b is None:
        return True
    if (a.tviol == 0) != (b.tviol == 0):
        return a.tviol == 0
    if a.tviol != b.tviol:
        return a.tviol < b.tviol
    if a.bp != b.bp:
        return a.bp < b.bp
    if abs(a.gap - b.gap) > 1e-5:
        return a.gap < b.gap
    return a.ned < b.ned


def rival_screen_d1(eng: BoltzmannVienna1, spec: PuzzleSpec, seq_str: str, rivals: Sequence[str]) -> Tuple[float, float]:
    e_tgt = eng.energy_d1(seq_str, spec.target)
    best_r = e_tgt + 100.0
    for rss in rivals:
        er = eng.energy_d1(seq_str, rss)
        if er < best_r:
            best_r = er
    return e_tgt - best_r, e_tgt


def gen_bpp_moves(spec: PuzzleSpec, st: State, rng: random.Random, max_moves: int = 48) -> List[str]:
    """Generate diverse BPP-targeted, quota-preserving, lock-safe, CONSECUTIVE-safe candidate mutations."""
    seq = list(st.seq)
    n = spec.n
    tpt = spec.tgt_pt
    cnt = list(spec.count_pairs(seq)[:3])
    bpp = st.bpp
    pdef = st.pos_def
    unp_alpha = ("A", "C", "U") if (spec.hi[0] == 0 and spec.hi[2] == 0) else BASES
    seen: Set[str] = {st.seq}
    out: List[str] = []

    def try_emit(chars: List[str]) -> bool:
        if len(out) >= max_moves:
            return False
        s = "".join(chars)
        if s in seen:
            return False
        if spec.has_consec and spec.consec_viol(chars) > spec.consec_viol(seq):
            return False
        seen.add(s)
        out.append(s)
        return True

    # Classify failing / high-defect pairs & unpaired bases
    pair_scores: List[Tuple[float, int]] = []
    donor_pool: List[List[Tuple[float, int]]] = [[], [], []]
    for i, j in spec.tgt_pairs:
        pk = PAIR_MAP.get((seq[i], seq[j]), -1)
        is_fail = (st.pred_pt[i] != j) or (st.pred_pt[j] != i)
        if not spec.locked[i] and not spec.locked[j]:
            dscore = float(1.0 - bpp[i, j]) + (1.5 if is_fail else 0.0)
            pair_scores.append((dscore, i))
            if pk >= 0:
                # High-bpp donor stems are rock-solid and ideal to borrow GC/AU/GU from!
                donor_pool[pk].append((float(bpp[i, j]) * (0.2 if is_fail else 1.0), i))
        elif spec.locked[i] != spec.locked[j]:
            opts = spec.half_locked_options(i)
            if len(opts) > 1:
                dscore = float(1.0 - bpp[i, j]) + (1.5 if is_fail else 0.0)
                pair_scores.append((dscore, i))

    pair_scores.sort(reverse=True)
    for k in range(3):
        donor_pool[k].sort(reverse=True)

    unp_scores: List[Tuple[float, int]] = []
    for u in spec.free_unp:
        p_err = float(bpp[u].sum())
        is_fail = st.pred_pt[u] != -1
        unp_scores.append((p_err + (1.2 if is_fail else 0.0), u))
    unp_scores.sort(reverse=True)

    # 1. Targeted defect-pair flips, slack changes, rock-solid donor swaps & 2-hop swaps
    top_pairs = [i for _, i in pair_scores[:6]]
    if pair_scores:
        # Also sample 2 random moderate-defect pairs for diversity
        rest = [i for sc, i in pair_scores[6:] if sc > 0.05]
        if rest:
            top_pairs.extend(rng.sample(rest, min(2, len(rest))))

    for i1 in top_pairs:
        j1 = tpt[i1]
        k1 = PAIR_MAP.get((seq[i1], seq[j1]), -1)
        if k1 < 0:
            continue
        is_free1 = (not spec.locked[i1]) and (not spec.locked[j1])
        if is_free1:
            # Orientation flip
            if seq[i1] != seq[j1]:
                c = list(seq)
                c[i1], c[j1] = c[j1], c[i1]
                try_emit(c)
            # Slack kind change
            for nk in range(3):
                if nk == k1 or spec.hi[nk] <= 0:
                    continue
                if spec.kind_allowed_single(k1, nk, cnt) or st.tviol > 0:
                    for a, b in KP[nk]:
                        c = list(seq)
                        c[i1], c[j1] = a, b
                        try_emit(c)
            # Quota-preserving donor swaps: high-BPP donors + 1-2 hop stem neighbors!
            for nk in range(3):
                if nk == k1 or not donor_pool[nk]:
                    continue
                cands_d = [d for _, d in donor_pool[nk][:8] if d != i1]
                # Add stem neighbors within 2 hops
                for _, d in donor_pool[nk]:
                    if d != i1 and d not in cands_d:
                        if abs(d - i1) <= 3 or abs(tpt[d] - j1) <= 3:
                            cands_d.append(d)
                if len(donor_pool[nk]) > 8:
                    cands_d.append(rng.choice(donor_pool[nk][:min(24, len(donor_pool[nk]))])[1])
                for i2 in cands_d[:6]:
                    if i2 == i1:
                        continue
                    j2 = tpt[i2]
                    a1, b1, a2, b2 = seq[i1], seq[j1], seq[i2], seq[j2]
                    fls = [(0, 0), (1, 0), (0, 1), (1, 1)]
                    rng.shuffle(fls)
                    for f1, f2 in fls[:3]:
                        c = list(seq)
                        c[i1], c[j1] = (b2, a2) if f1 else (a2, b2)
                        c[i2], c[j2] = (b1, a1) if f2 else (a1, b1)
                        try_emit(c)
            # Coupled defect-pair flip + flanking linker edit (breaks dangles=1 compensation!)
            flanks = [x for x in (i1 - 1, i1 + 1, j1 - 1, j1 + 1) if 0 <= x < n and tpt[x] < 0 and not spec.locked[x]]
            if flanks and seq[i1] != seq[j1]:
                fx = rng.choice(flanks)
                for ch in unp_alpha:
                    if ch != seq[fx]:
                        c = list(seq)
                        c[i1], c[j1] = c[j1], c[i1]
                        c[fx] = ch
                        try_emit(c)
        else:
            # Half-locked wobble
            for nk, na, nb in spec.half_locked_options(i1):
                if nk == k1:
                    continue
                if spec.kind_allowed_single(k1, nk, cnt) or st.tviol > 0:
                    c = list(seq)
                    c[i1], c[j1] = na, nb
                    try_emit(c)
                elif donor_pool[nk]:
                    i2 = rng.choice(donor_pool[nk][:min(10, len(donor_pool[nk]))])[1]
                    if i2 != i1:
                        j2 = tpt[i2]
                        for a2, b2 in KP[k1]:
                            c = list(seq)
                            c[i1], c[j1] = na, nb
                            c[i2], c[j2] = a2, b2
                            try_emit(c)

    # 2. High-pairing-prob unpaired base edits (smashing top rival bpp[u, v]!)
    for _, u in unp_scores[:8]:
        v = int(np.argmax(bpp[u]))
        vb = seq[v] if bpp[u, v] > 0.05 else ""
        # Prioritize non-complementary bases against top BPP rival partner v
        cands_b = list(unp_alpha)
        rng.shuffle(cands_b)
        cands_b.sort(key=lambda ch: 1 if (vb and (ch, vb) in PAIR_MAP) else 0)
        for ch in cands_b:
            if ch != seq[u]:
                c = list(seq)
                c[u] = ch
                try_emit(c)
        # Joint smash (u, v) if both unpaired & unlocked
        if bpp[u, v] > 0.10 and tpt[v] < 0 and not spec.locked[v] and v != u:
            for nu, nv in (("G", "A"), ("A", "G"), ("U", "U"), ("C", "U"), ("A", "C")):
                if nu in unp_alpha and nv in unp_alpha and (nu != seq[u] or nv != seq[v]):
                    c = list(seq)
                    c[u], c[v] = nu, nv
                    try_emit(c)
        # Or flip v's target pair if v is paired & unlocked!
        elif bpp[u, v] > 0.10 and tpt[v] >= 0:
            l, r = min(v, tpt[v]), max(v, tpt[v])
            if not spec.locked[l] and not spec.locked[r] and seq[l] != seq[r]:
                c = list(seq)
                c[l], c[r] = c[r], c[l]
                try_emit(c)

    # 3. 3-cycle donor swap for tight quota puzzles
    if all(donor_pool[k] for k in range(3)) and top_pairs:
        i0 = rng.choice(top_pairs[:3])
        if not spec.locked[i0] and not spec.locked[tpt[i0]]:
            j0 = tpt[i0]
            k0 = PAIR_MAP.get((seq[i0], seq[j0]), -1)
            if k0 >= 0:
                k1 = (k0 + 1) % 3
                k2 = (k0 + 2) % 3
                for _ in range(4):
                    i1 = rng.choice(donor_pool[k1][:min(10, len(donor_pool[k1]))])[1]
                    i2 = rng.choice(donor_pool[k2][:min(10, len(donor_pool[k2]))])[1]
                    if len({i0, i1, i2}) < 3:
                        continue
                    j1, j2 = tpt[i1], tpt[i2]
                    a0, b0, a1, b1, a2, b2 = seq[i0], seq[j0], seq[i1], seq[j1], seq[i2], seq[j2]
                    c = list(seq)
                    c[i0], c[j0] = (b1, a1) if rng.random() < 0.5 else (a1, b1)
                    c[i1], c[j1] = (b2, a2) if rng.random() < 0.5 else (a2, b2)
                    c[i2], c[j2] = (b0, a0) if rng.random() < 0.5 else (a0, b0)
                    try_emit(c)

    # 4. Random 2-pos perturbation for escaping smooth NED local minima
    if len(out) < max_moves and pair_scores:
        for _ in range(6):
            c = list(seq)
            i1 = rng.choice(top_pairs) if top_pairs else rng.randrange(n)
            if tpt[i1] >= 0 and not spec.locked[i1] and not spec.locked[tpt[i1]]:
                j1 = tpt[i1]
                if seq[i1] != seq[j1]:
                    c[i1], c[j1] = c[j1], c[i1]
            if spec.free_unp:
                u = rng.choice([x for _, x in unp_scores[:min(12, len(unp_scores))]]) if unp_scores else rng.choice(spec.free_unp)
                c[u] = rng.choice([ch for ch in unp_alpha if ch != c[u]] or [c[u]])
            try_emit(c)

    return out


def solve_boltz_bpp(
    spec: PuzzleSpec,
    init_seqs: Sequence[str],
    seconds: float,
    seed: int,
) -> dict:
    t0 = time.monotonic()
    deadline = t0 + max(0.5, seconds)
    if spec.has_old_apt:
        return {"puzzle_id": spec.puzzle_id, "solved": False, "sequence": init_seqs[0] if init_seqs else "",
                "bp": 999, "gap": 999.0, "mode": "boltz_unsupported_apt0", "elapsed_s": 0.0}

    rng = random.Random(seed)
    eng = BoltzmannVienna1(spec)
    rivals: List[Tuple[str, float]] = []

    def solved_check(seq_str: str, pred: str, bp: int, tviol: int) -> bool:
        return pred == spec.target and bp == 0 and tviol == 0

    best_disc: Optional[State] = None
    top_pool: List[State] = []
    seen_eval: Set[str] = set()
    best_ned = 1.0
    best_nll = 1e9

    def register_state(st: State) -> None:
        nonlocal best_disc, best_ned, best_nll
        if st.tviol == 0 and st.ned < best_ned:
            best_ned = st.ned
        if st.tviol == 0 and st.nll < best_nll:
            best_nll = st.nll
        if is_better_discrete(st, best_disc):
            best_disc = st
        if st.tviol == 0 and st.bp <= 3:
            if all(x.seq != st.seq for x in top_pool):
                top_pool.append(st)
                top_pool.sort(key=lambda x: (x.bp, x.gap, x.ned))
                if len(top_pool) > 10:
                    top_pool.pop()

    # Load and evaluate seeds
    seeds_clean: List[str] = []
    for raw in init_seqs:
        s = raw.strip().upper().replace("T", "U")
        if len(s) == spec.n and s not in seeds_clean:
            seeds_clean.append(s)
    if not seeds_clean:
        return {"puzzle_id": spec.puzzle_id, "solved": False, "sequence": "", "bp": 999, "gap": 999.0,
                "mode": "boltz_no_seed", "elapsed_s": round(time.monotonic() - t0, 3)}

    start_states: List[State] = []
    for s in seeds_clean:
        if s in seen_eval:
            continue
        seen_eval.add(s)
        st = eval_full(eng, spec, s, rivals)
        if st is None:
            continue
        register_state(st)
        if solved_check(st.seq, st.pred, st.bp, st.tviol):
            return {
                "puzzle_id": spec.puzzle_id, "solved": True, "sequence": st.seq, "bp": 0, "gap": 0.0,
                "ned": round(st.ned, 5), "nll": round(st.nll, 3), "pf_calls": eng.pf_calls,
                "fold_calls": eng.fold_calls, "mode": "boltz_init_solved",
                "elapsed_s": round(time.monotonic() - t0, 3),
            }
        start_states.append(st)

    if not start_states:
        return {"puzzle_id": spec.puzzle_id, "solved": False, "sequence": seeds_clean[0], "bp": 999,
                "gap": 999.0, "mode": "boltz_pf_fail", "elapsed_s": round(time.monotonic() - t0, 3)}

    smooth_mode = True
    # Optional BPP-guided quota repair if starting seed has bp<=2 and small tviol>0
    repaired_starts: List[State] = []
    for st0 in start_states:
        if st0.tviol > 0 and st0.bp <= 2 and st0.tviol <= 10 and time.monotonic() < deadline - 0.5:
            cur_r = st0
            for _ in range(st0.tviol + 1):
                if cur_r.tviol == 0 or time.monotonic() >= deadline:
                    break
                seq = list(cur_r.seq)
                cnt = list(spec.count_pairs(seq)[:3])
                pv = spec.pair_viol(cnt)
                if pv == 0:
                    break
                # Rank violation-reducing pair conversions by BPP-robustness (high intact bpp on rest + stem diversity)
                q_cands: List[Tuple[float, str]] = []
                for i, j in spec.tgt_pairs:
                    ok = PAIR_MAP.get((seq[i], seq[j]), -1)
                    if ok < 0:
                        continue
                    if not spec.locked[i] and not spec.locked[j]:
                        opts = [(nk, a, b) for nk in range(3) if nk != ok and spec.hi[nk] > 0 for a, b in KP[nk]]
                    elif spec.locked[i] != spec.locked[j]:
                        opts = [(nk, a, b) for nk, a, b in spec.half_locked_options(i) if nk != ok]
                    else:
                        continue
                    for nk, a, b in opts:
                        tc = list(cnt)
                        tc[ok] -= 1
                        tc[nk] += 1
                        if spec.pair_viol(tc) >= pv:
                            continue
                        c = list(seq)
                        c[i], c[j] = a, b
                        cs = "".join(c)
                        if cs in seen_eval:
                            continue
                        de_tgt = eng.energy_d1(cs, spec.target) - cur_r.e_tgt
                        cv_pen = 3.0 * max(0, spec.consec_viol(c) - spec.consec_viol(seq))
                        # Prefer converting lower-stress pairs inside long stems (high neighbor bpp!)
                        nb_bpp = 0.0
                        for x, y in ((i - 1, j + 1), (i + 1, j - 1)):
                            if 0 <= x < y < spec.n and spec.tgt_pt[x] == y:
                                nb_bpp += float(cur_r.bpp[x, y])
                        sc = de_tgt + cv_pen - 0.35 * nb_bpp
                        q_cands.append((sc, cs))
                q_cands.sort(key=lambda x: x[0])
                best_step: Optional[State] = None
                for _, cs in q_cands[:6]:
                    if time.monotonic() >= deadline:
                        break
                    seen_eval.add(cs)
                    ns = eval_full(eng, spec, cs, rivals, smooth_only=smooth_mode)
                    if ns is None:
                        continue
                    register_state(ns)
                    if solved_check(ns.seq, ns.pred, ns.bp, ns.tviol):
                        return {
                            "puzzle_id": spec.puzzle_id, "solved": True, "sequence": ns.seq, "bp": 0, "gap": 0.0,
                            "ned": round(ns.ned, 5), "nll": round(ns.nll, 3), "pf_calls": eng.pf_calls,
                            "fold_calls": eng.fold_calls, "mode": "boltz_bp0_quota_repair",
                            "elapsed_s": round(time.monotonic() - t0, 3),
                        }
                    if best_step is None or is_better_discrete(ns, best_step):
                        best_step = ns
                if best_step is None:
                    break
                cur_r = best_step
            repaired_starts.append(cur_r)

    work_starts = repaired_starts + start_states
    cur = min(work_starts, key=lambda x: (x.tviol > 0, x.tviol, x.obj))
    if smooth_mode:
        cur.obj = compute_obj(spec, cur.pred_pt, cur.bp, cur.gap, cur.ned, cur.nll, cur.pos_def, cur.tviol, smooth_only=True)

    # Adaptive partition-function budget: pre-screen via fast d1 rival energy when L >= 180
    use_prescreen = spec.n >= 180
    pf_batch = 5 if spec.n <= 120 else (4 if spec.n <= 240 else 3)
    temp = 0.015  # in smooth obj units (NED is in [0, 1])
    stale = 0
    iters = 0
    restart_idx = 0

    while time.monotonic() < deadline:
        iters += 1
        cands = gen_bpp_moves(spec, cur, rng, max_moves=48 if spec.n <= 220 else 36)
        if not cands:
            stale += 1
        else:
            # Fast dangles=1 rival screen + instant MFE check on any zero-gap / low-gap candidate!
            riv_list = [r for r, _ in rivals[-24:]]
            scored_cands: List[Tuple[float, str]] = []
            for cs in cands:
                if cs in seen_eval:
                    continue
                if use_prescreen or riv_list:
                    gp, et = rival_screen_d1(eng, spec, cs, riv_list)
                    # Instant MFE check if candidate looks competitive under dangles=1!
                    if gp <= 0.02:
                        seen_eval.add(cs)
                        ns = eval_full(eng, spec, cs, rivals, smooth_only=smooth_mode)
                        if ns is None:
                            continue
                        register_state(ns)
                        if solved_check(ns.seq, ns.pred, ns.bp, ns.tviol):
                            return {
                                "puzzle_id": spec.puzzle_id, "solved": True, "sequence": ns.seq, "bp": 0, "gap": 0.0,
                                "ned": round(ns.ned, 5), "nll": round(ns.nll, 3), "pf_calls": eng.pf_calls,
                                "fold_calls": eng.fold_calls, "mode": "boltz_zero_gap_hit",
                                "elapsed_s": round(time.monotonic() - t0, 3),
                            }
                        if ns.obj < cur.obj - 1e-6 or (ns.tviol == cur.tviol and ns.bp < cur.bp):
                            cur = ns
                            stale = 0
                            break
                        scored_cands = []  # move on if we already checked a zero-gap candidate
                        continue
                    scored_cands.append((gp + 0.02 * (et - cur.e_tgt), cs))
                else:
                    scored_cands.append((rng.random(), cs))
            else:
                # Score top batch with true Boltzmann partition() (smooth NED + -log P(target))
                scored_cands.sort(key=lambda x: x[0])
                # Mix top energy-screened + 1 random diverse candidate
                pick = [s for _, s in scored_cands[:pf_batch]]
                if len(scored_cands) > pf_batch + 2:
                    pick.append(rng.choice(scored_cands[pf_batch:min(len(scored_cands), 18)])[1])

                best_nb: Optional[State] = None
                accepted = False
                for cs in pick:
                    if time.monotonic() >= deadline or cs in seen_eval:
                        break
                    seen_eval.add(cs)
                    ns = eval_full(eng, spec, cs, rivals, smooth_only=smooth_mode)
                    if ns is None:
                        continue
                    register_state(ns)
                    if solved_check(ns.seq, ns.pred, ns.bp, ns.tviol):
                        return {
                            "puzzle_id": spec.puzzle_id, "solved": True, "sequence": ns.seq, "bp": 0, "gap": 0.0,
                            "ned": round(ns.ned, 5), "nll": round(ns.nll, 3), "pf_calls": eng.pf_calls,
                            "fold_calls": eng.fold_calls, "mode": "boltz_ned_descent",
                            "elapsed_s": round(time.monotonic() - t0, 3),
                        }
                    if best_nb is None or ns.obj < best_nb.obj:
                        best_nb = ns
                if best_nb is not None:
                    d_obj = best_nb.obj - cur.obj
                    if d_obj < -1e-6 or is_better_discrete(best_nb, cur):
                        cur = best_nb
                        stale = 0
                        accepted = True
                    elif d_obj < 0.08 and rng.random() < math.exp(-d_obj / max(1e-4, temp)):
                        cur = best_nb
                        stale += 1
                        accepted = True
                if not accepted:
                    stale += 1

        # Cooling & restart with basin kick OR fresh thermo opening (escaping dead-end Pass-3 basins!)
        frac = min(1.0, (time.monotonic() - t0) / max(0.5, seconds))
        temp = 0.035 * (0.08 ** (frac * 2.5 % 1.0)) + 0.003
        if stale >= (8 if spec.n <= 200 else 6) and time.monotonic() < deadline:
            stale = 0
            restart_idx += 1
            if restart_idx % 3 == 0 and spec.n <= 240:
                # Fresh thermo-quota opening optimizing smooth NED + -log P(target) from a brand-new basin!
                ks = make_quota_thermo_opening(spec, rng)
                if ks not in seen_eval:
                    seen_eval.add(ks)
                    kst = eval_full(eng, spec, ks, rivals, smooth_only=True)
                    if kst is not None:
                        register_state(kst)
                        if solved_check(kst.seq, kst.pred, kst.bp, kst.tviol):
                            return {
                                "puzzle_id": spec.puzzle_id, "solved": True, "sequence": kst.seq, "bp": 0, "gap": 0.0,
                                "ned": round(kst.ned, 5), "nll": round(kst.nll, 3), "pf_calls": eng.pf_calls,
                                "fold_calls": eng.fold_calls, "mode": "boltz_fresh_hit",
                                "elapsed_s": round(time.monotonic() - t0, 3),
                            }
                        cur = kst
                        continue
            base = rng.choice(top_pool) if (top_pool and restart_idx % 2 == 1) else (best_disc if best_disc else cur)
            # Ruin-and-recreate kick: flip/swap 3-6 pairs around highest-defect positions (ignoring discrete bp barrier!)
            kick_s = list(base.seq)
            defect_pairs = [i for i, j in spec.tgt_pairs if (base.pred_pt[i] != j or base.bpp[i, j] < 0.70) and not spec.locked[i] and not spec.locked[j]]
            free_pairs = spec.free_pl
            for _ in range(rng.randint(3, 6)):
                if defect_pairs and rng.random() < 0.6:
                    i1 = rng.choice(defect_pairs)
                elif free_pairs:
                    i1 = rng.choice(free_pairs)
                else:
                    break
                j1 = spec.tgt_pt[i1]
                k1 = PAIR_MAP.get((kick_s[i1], kick_s[j1]), -1)
                if k1 < 0:
                    continue
                if rng.random() < 0.5 and kick_s[i1] != kick_s[j1]:
                    kick_s[i1], kick_s[j1] = kick_s[j1], kick_s[i1]
                elif free_pairs:
                    i2 = rng.choice(free_pairs)
                    j2 = spec.tgt_pt[i2]
                    if i2 != i1:
                        a1, b1, a2, b2 = kick_s[i1], kick_s[j1], kick_s[i2], kick_s[j2]
                        if rng.random() < 0.5:
                            kick_s[i1], kick_s[j1], kick_s[i2], kick_s[j2] = a2, b2, a1, b1
                        else:
                            kick_s[i1], kick_s[j1], kick_s[i2], kick_s[j2] = b2, a2, b1, a1
            if spec.free_unp and rng.random() < 0.7:
                for _ in range(rng.randint(1, 3)):
                    u = rng.choice(spec.free_unp)
                    alpha = ("A", "C", "U") if (spec.hi[0] == 0 and spec.hi[2] == 0) else BASES
                    kick_s[u] = rng.choice(alpha)
            ks = "".join(kick_s)
            if spec.consec_viol(kick_s) <= spec.consec_viol(base.seq) and ks not in seen_eval:
                seen_eval.add(ks)
                kst = eval_full(eng, spec, ks, rivals, smooth_only=True)
                if kst is not None:
                    register_state(kst)
                    if solved_check(kst.seq, kst.pred, kst.bp, kst.tviol):
                        return {
                            "puzzle_id": spec.puzzle_id, "solved": True, "sequence": kst.seq, "bp": 0, "gap": 0.0,
                            "ned": round(kst.ned, 5), "nll": round(kst.nll, 3), "pf_calls": eng.pf_calls,
                            "fold_calls": eng.fold_calls, "mode": "boltz_kick_hit",
                            "elapsed_s": round(time.monotonic() - t0, 3),
                        }
                    cur = kst
            else:
                cur = base

    bd = best_disc
    assert bd is not None
    return {
        "puzzle_id": spec.puzzle_id,
        "solved": False,
        "sequence": bd.seq,
        "bp": bd.bp,
        "gap": round(bd.gap, 4),
        "tviol": bd.tviol,
        "ned": round(bd.ned, 5),
        "best_ned": round(best_ned, 5),
        "nll": round(bd.nll, 3),
        "best_nll": round(best_nll, 3),
        "pf_calls": eng.pf_calls,
        "fold_calls": eng.fold_calls,
        "iters": iters,
        "pool": [x.seq for x in top_pool[:6]],
        "mode": "boltz_bpp_best",
        "elapsed_s": round(time.monotonic() - t0, 3),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--init-seq", default="", help="Comma-separated seed sequence(s)")
    ap.add_argument("--seeds-json", default="", help="Optional pass3_seeds.json path")
    ap.add_argument("--seconds", type=float, default=20.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    rows = {str(r["puzzle_id"]): r for r in csv.DictReader(open(args.csv))}
    row = rows[str(args.puzzle_id)]
    spec = PuzzleSpec(row)
    spec.apply_raw_constraints_exact(row)

    init_seqs: List[str] = [x.strip() for x in args.init_seq.split(",") if x.strip()]
    if args.seeds_json and os.path.exists(args.seeds_json):
        sd = json.load(open(args.seeds_json)).get(str(args.puzzle_id), {})
        for k in ("best_feas_seq", "best_near_seq"):
            v = (sd.get(k) or "").strip()
            if v and v not in init_seqs:
                init_seqs.append(v)

    if args.self_test:
        eng = BoltzmannVienna1(spec)
        s = init_seqs[0]
        pf = eng.safe_partition(s)
        assert pf is not None, "partition failed!"
        dg, bpp, ned, nll, pdef = pf
        pred, emfe = eng.fold_d1(s)
        etgt = eng.energy_d1(s, spec.target)
        print(json.dumps({
            "puzzle_id": spec.puzzle_id, "L": spec.n, "dG_ens": round(dg, 3),
            "ned": round(ned, 5), "nll_tgt": round(nll, 3),
            "sum_bpp_max": round(float(bpp.sum(axis=1).max()), 5),
            "nan": bool(np.isnan(bpp).any()), "gap_d1": round(etgt - emfe, 3),
            "tviol": spec.total_viol(s),
        }))
        return 0

    res = solve_boltz_bpp(spec, init_seqs, seconds=args.seconds, seed=args.seed)
    print(json.dumps(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
