#!/usr/bin/env python3
"""Exact Coupled-Motif CEGAR + Exact Local Motif BnB + OR-Tools CP-SAT solver/polisher.

Targets lone pairs, 1x1 / 1x2 / 2x1 / 2x2 / 1-nt bulge / multiloop coupled neighborhoods,
and gap == 0.0 tie-breaks (strict integer dcal/mol cut: E(target) <= E(rival) - 1) on BOTH:
  - Vienna 1.8.5 (dangles=1, Turner 1999) via libRNA_eterna.so (incl. fv>=2 aptamer bonus)
  - Vienna 2.1.9 (dangles=2, Turner 2004) via libRNA_v2_eterna.so (incl. Triloop/Tetraloop/Hexaloop)

Supports locks, GC/GU/AU quotas (and GCMIN/GUMAX/AUMAX), and CONSECUTIVE_<B>,<K>.

Three-layer architecture (single-core, num_search_workers=1):
  1. Exact Local Coupled-Motif Branch-and-Bound (exact_local_bnb):
     Given a bp>=1 near-miss seed, identifies the exact symmetric-difference factor
     neighborhood between target T and MFE rival R (6-14 coupled variables: closing pair,
     flanking outer/inner pairs, ALL loop bases, dangles). Exhaustively searches all
     quota-feasible assignments satisfying E(T) <= E(R_k) - 1 using exact suffix energy
     bounds, updating the rival list live as candidates fold. If a block yields 0 solves,
     expands 1 hop along the most frequent blocking rival (e.g. bulge-slip pair).
  2. Hybrid Coupled-Motif CP-SAT CEGAR:
     Exact E(T) <= E(R) - 1 cuts for tight rivals (|R \\ T| <= 3, all lone-pair drops &
     gap == 0.0 ties); compact helix-breaker clauses (break >=1 pair in R \\ T) for large
     competing helices (|R \\ T| >= 4) with exact-cut fallback on INFEASIBLE; soft
     anti-bulge-slip & anti-homopolymer terms; coupled quota donor-pair unlocking.
  3. Fast Anti-Slippage SA Basin-Hopper -> Exact BnB callback:
     Generates diverse low-bp near-miss basins (with non-repetitive alternating stems,
     GU/AU/GC quota preservation, and targeted pair flips on missing/extra pairs) and
     invokes exact_local_bnb on every new distinct bp <= 2 motif encountered.

Dependencies: stdlib + ortools + existing libRNA_eterna.so / libRNA_v2_eterna.so.
Sherlock-portable: resolves library paths from the same env vars as rnanvil_omni.py.

CLI:
  python motif_cegar.py --csv PUZZLES.csv --puzzle-id PID [--init-seq SEQ]
                        [--seconds 30] [--seed 0] [--json]
  python motif_cegar.py --self-test [--csv dev40_vmotif.csv]
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import math
import os
import random
import select
import signal
import subprocess
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from ortools.sat.python import cp_model

# ---------------------------------------------------------------------------
# Constants & nucleotide encoding
# ---------------------------------------------------------------------------
BASES = "ACGU"
BASE_TO_ID = {"A": 0, "C": 1, "G": 2, "U": 3, "T": 3}
ID_TO_BASE = ("A", "C", "G", "U")
BIDX = (1, 2, 3, 4)

# Canonical pair codes 0..5 matching ViennaRNA pair_type - 1:
#   0: CG (pt=1), 1: GC (pt=2), 2: GU (pt=3), 3: UG (pt=4), 4: AU (pt=5), 5: UA (pt=6)
PAIRS_BY_CODE = ((1, 2), (2, 1), (2, 3), (3, 2), (0, 3), (3, 0))
PAIR_CODE_MAP = {p: c for c, p in enumerate(PAIRS_BY_CODE)}
PAIR_STR_TO_CODE = {"CG": 0, "GC": 1, "GU": 2, "UG": 3, "AU": 4, "UA": 5}
CANON_STR = frozenset(PAIR_STR_TO_CODE)
REV_CODE = (1, 0, 3, 2, 5, 4)
GC_CODES = (0, 1)
GU_CODES = (2, 3)
AU_CODES = (4, 5)
COMP_MATES = {0: (3,), 1: (2,), 2: (1, 3), 3: (0, 2)}

PAIR_TABLE_16 = [(bi, bj, PAIR_CODE_MAP.get((bi, bj), 6)) for bi in range(4) for bj in range(4)]
PAIR_TABLE_6 = [(bi, bj, c) for c, (bi, bj) in enumerate(PAIRS_BY_CODE)]


# ---------------------------------------------------------------------------
# Portable path resolution (matches rnanvil_omni.py env vars)
# ---------------------------------------------------------------------------
def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_libs() -> Tuple[str, str, str]:
    here = Path(__file__).resolve()
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rnanvil_candidates = [str(here.parents[up]) for up in (2, 3) if len(here.parents) > up]
    libv1 = _first_existing(
        os.environ.get("SWITCH_LIBRNA", ""),
        os.environ.get("RNANVIL_LIBV1", ""),
        f"{eng_dir}/libRNA_eterna.so" if eng_dir else "",
        *[f"{rd}/engines/libRNA_eterna.so" for rd in rnanvil_candidates],
        f"{ghome}/rhiju/rnanvil/engines/libRNA_eterna.so",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
    )
    libv2 = _first_existing(
        os.environ.get("SWITCH_LIBRNA2", ""),
        os.environ.get("RNANVIL_LIBV2", ""),
        f"{eng_dir}/libRNA_v2_eterna.so" if eng_dir else "",
        *[f"{rd}/engines/libRNA_v2_eterna.so" for rd in rnanvil_candidates],
        f"{ghome}/rhiju/rnanvil/engines/libRNA_v2_eterna.so",
        f"{home}/src/eterna_engines/libRNA_v2_eterna.so",
    )
    v2site = _first_existing(
        os.environ.get("VIENNA2_SITE", ""),
        os.environ.get("RNANVIL_V2SITE", ""),
        f"{eng_dir}/vienna2_site" if eng_dir else "",
        *[f"{rd}/engines/vienna2_site" for rd in rnanvil_candidates],
        f"{ghome}/rhiju/rnanvil/engines/vienna2_site",
        f"{home}/src/eterna_engines/vienna2_site",
    )
    return libv1, libv2, v2site


# ---------------------------------------------------------------------------
# ctypes parameter structs matching exact C ABI
# ---------------------------------------------------------------------------
_NB, _ML = 7, 30
_GQUAD_STACK, _GQUAD_LINKER = 7, 15


class _ParamT1(ctypes.Structure):
    _fields_ = [
        ("id", ctypes.c_int),
        ("stack", ctypes.c_int * (_NB + 1) * (_NB + 1)),
        ("hairpin", ctypes.c_int * 31),
        ("bulge", ctypes.c_int * (_ML + 1)),
        ("internal_loop", ctypes.c_int * (_ML + 1)),
        ("mismatchI", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchH", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchM", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("dangle5", ctypes.c_int * 5 * (_NB + 1)),
        ("dangle3", ctypes.c_int * 5 * (_NB + 1)),
        ("int11", ctypes.c_int * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("int21", ctypes.c_int * 5 * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("int22", ctypes.c_int * 5 * 5 * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("F_ninio", ctypes.c_int * 5),
        ("lxc", ctypes.c_double),
        ("MLbase", ctypes.c_int),
        ("MLintern", ctypes.c_int * (_NB + 1)),
        ("MLclosing", ctypes.c_int),
        ("TerminalAU", ctypes.c_int),
        ("DuplexInit", ctypes.c_int),
        ("TETRA_ENERGY", ctypes.c_int * 200),
        ("Tetraloops", ctypes.c_char * 1401),
        ("Triloop_E", ctypes.c_int * 40),
        ("Triloops", ctypes.c_char * 241),
        ("temperature", ctypes.c_double),
    ]


class _ModelDetailsT2(ctypes.Structure):
    _fields_ = [
        ("dangles", ctypes.c_int),
        ("special_hp", ctypes.c_int),
        ("noLP", ctypes.c_int),
        ("noGU", ctypes.c_int),
        ("noGUclosure", ctypes.c_int),
        ("logML", ctypes.c_int),
        ("circ", ctypes.c_int),
        ("gquad", ctypes.c_int),
        ("canonicalBPonly", ctypes.c_int),
    ]


class _ParamT2(ctypes.Structure):
    _fields_ = [
        ("id", ctypes.c_int),
        ("stack", ctypes.c_int * (_NB + 1) * (_NB + 1)),
        ("hairpin", ctypes.c_int * 31),
        ("bulge", ctypes.c_int * (_ML + 1)),
        ("internal_loop", ctypes.c_int * (_ML + 1)),
        ("mismatchExt", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchI", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatch1nI", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatch23I", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchH", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchM", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("dangle5", ctypes.c_int * 5 * (_NB + 1)),
        ("dangle3", ctypes.c_int * 5 * (_NB + 1)),
        ("int11", ctypes.c_int * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("int21", ctypes.c_int * 5 * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("int22", ctypes.c_int * 5 * 5 * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("ninio", ctypes.c_int * 5),
        ("lxc", ctypes.c_double),
        ("MLbase", ctypes.c_int),
        ("MLintern", ctypes.c_int * (_NB + 1)),
        ("MLclosing", ctypes.c_int),
        ("TerminalAU", ctypes.c_int),
        ("DuplexInit", ctypes.c_int),
        ("Tetraloop_E", ctypes.c_int * 200),
        ("Tetraloops", ctypes.c_char * 1401),
        ("Triloop_E", ctypes.c_int * 40),
        ("Triloops", ctypes.c_char * 241),
        ("Hexaloop_E", ctypes.c_int * 40),
        ("Hexaloops", ctypes.c_char * 1801),
        ("TripleC", ctypes.c_int),
        ("MultipleCA", ctypes.c_int),
        ("MultipleCB", ctypes.c_int),
        ("gquad", ctypes.c_int * (3 * _GQUAD_LINKER + 1) * (_GQUAD_STACK + 1)),
        ("temperature", ctypes.c_double),
        ("model_details", _ModelDetailsT2),
    ]


class _Solution(ctypes.Structure):
    _fields_ = [("energy", ctypes.c_float), ("structure", ctypes.c_void_p)]


def _parse_special_loops(raw_bytes: bytes, energies, width: int) -> Dict[Tuple[int, ...], int]:
    s = raw_bytes.decode(errors="ignore")
    out: Dict[Tuple[int, ...], int] = {}
    step = width + 1
    for off in range(0, len(s), step):
        tok = s[off : off + width]
        if len(tok) == width and all(ch in BASE_TO_ID for ch in tok):
            out[tuple(BASE_TO_ID[ch] for ch in tok)] = int(energies[off // step])
    return out


# ---------------------------------------------------------------------------
# Structure helpers
# ---------------------------------------------------------------------------
def pair_table(ss: str) -> List[int]:
    pt = [-1] * len(ss)
    st: List[int] = []
    for i, c in enumerate(ss):
        if c == "(":
            st.append(i)
        elif c == ")":
            j = st.pop()
            pt[i] = j
            pt[j] = i
    if st:
        raise ValueError("unbalanced dot-bracket structure")
    return pt


def pairs_set(ss: str) -> Set[Tuple[int, int]]:
    pt = pair_table(ss)
    return {(i, j) for i, j in enumerate(pt) if j > i}


def has_site_loop(pt: Sequence[int], loop_1b: Optional[Tuple[int, int, int, int]]) -> bool:
    if not loop_1b:
        return False
    i, p, j, q = (x - 1 for x in loop_1b)
    if i < 0 or j >= len(pt) or pt[i] != j or pt[p] != q:
        return False
    for k in range(i + 1, p):
        if pt[k] >= 0:
            return False
    for k in range(q + 1, j):
        if pt[k] >= 0:
            return False
    return True


def is_lone_pair(pt: Sequence[int], i: int, j: int) -> bool:
    n = len(pt)
    out_ok = i > 0 and j + 1 < n and pt[i - 1] == j + 1
    in_ok = i + 1 < j - 1 and pt[i + 1] == j - 1
    return not out_ok and not in_ok


def bulge_slip_pairs(pt: Sequence[int], tgt_pairs: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Return (pair_base, bulge_base) positions where a 1-nt bulge or 1x1/1x2 neighbor could slip."""
    n = len(pt)
    out: Set[Tuple[int, int]] = set()
    for i, j in tgt_pairs:
        # 1-nt bulge inside (i, j)
        if i + 2 < j - 1 and pt[i + 2] == j - 1 and pt[i + 1] < 0:
            out.add((min(i + 1, j), max(i + 1, j)))
            out.add((min(i, i + 1), max(i, i + 1))) if i + 1 - i >= 4 else None
        if i + 1 < j - 2 and pt[i + 1] == j - 2 and pt[j - 1] < 0:
            out.add((min(i, j - 1), max(i, j - 1)))
        # Flanking unpaired base immediately outside (i, j) that could extend (i, j)
        if i > 0 and j + 1 < n and pt[i - 1] < 0 and pt[j + 1] < 0:
            out.add((i - 1, j + 1))
        # Adjacent interior loop bases (i+1, j-1)
        if i + 1 < j - 1 and pt[i + 1] < 0 and pt[j - 1] < 0 and (j - 1) - (i + 1) >= 4:
            out.add((i + 1, j - 1))
    return sorted(out)


def _site_loop_from_site(site: Sequence[int]) -> Optional[Tuple[int, int, int, int]]:
    if not site:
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
    return runs[0][0] + 1, runs[0][-1] + 1, runs[1][-1] + 1, runs[1][0] + 1


# ---------------------------------------------------------------------------
# Engine wrapper (exact Vienna 1.8.5 d1 / Vienna 2.1.9 d2, integer dcal/mol)
# ---------------------------------------------------------------------------
class ViennaEngine:
    def __init__(self, version: int):
        if version not in (1, 2):
            raise ValueError(f"unsupported Vienna version {version!r}")
        self.version = version
        self.dangles = 1 if version == 1 else 2
        libv1, libv2, v2site = _resolve_libs()
        self.lib_path = libv1 if version == 1 else libv2
        self.v2site_path = v2site
        if not self.lib_path or not os.path.exists(self.lib_path):
            raise RuntimeError(f"Vienna{version} shared library not found: {self.lib_path!r}")
        self._libc = ctypes.CDLL(None)
        self._libc.fflush.argtypes = [ctypes.c_void_p]
        self._libc.fdopen.argtypes = [ctypes.c_int, ctypes.c_char_p]
        self._libc.fdopen.restype = ctypes.c_void_p
        self._libc.fclose.argtypes = [ctypes.c_void_p]
        self._libc.setvbuf.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_size_t]

        lib = ctypes.CDLL(self.lib_path)
        self._lib = lib
        lib.fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.fold.restype = ctypes.c_float
        lib.update_fold_params.argtypes = []
        lib.scale_parameters.argtypes = []
        self._has_subopt = hasattr(lib, "subopt")
        if self._has_subopt:
            lib.subopt.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_void_p]
            lib.subopt.restype = ctypes.POINTER(_Solution)
            self._subopt_sorted = ctypes.c_int.in_dll(lib, "subopt_sorted")
            self._print_energy = ctypes.c_double.in_dll(lib, "print_energy")
        else:
            self._subopt_sorted = None
            self._print_energy = None
        self._fc = ctypes.c_int.in_dll(lib, "fold_constrained")
        self._dangles = ctypes.c_int.in_dll(lib, "dangles")
        self._temp = ctypes.c_double.in_dll(lib, "temperature")
        self._max_ninio = ctypes.c_int.in_dll(lib, "MAX_NINIO")
        self._v2site_proc: Optional[subprocess.Popen] = None
        self._devnull = os.open(os.devnull, os.O_WRONLY)

        if version == 1:
            lib.energy_of_struct.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
            lib.energy_of_struct.restype = ctypes.c_float
            lib.fold_with_binding_site.argtypes = [ctypes.c_char_p, ctypes.c_char_p] + [ctypes.c_int] * 5
            lib.fold_with_binding_site.restype = ctypes.c_float
            lib.scale_parameters.restype = ctypes.POINTER(_ParamT1)
        else:
            lib.energy_of_structure.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
            lib.energy_of_structure.restype = ctypes.c_float
            lib.scale_parameters.restype = ctypes.POINTER(_ParamT2)

        self._restore()
        lib.update_fold_params()
        self.params = self._extract_params()
        self.fold_count = 0

    def _restore(self) -> None:
        self._dangles.value = self.dangles
        self._temp.value = 37.0
        self._fc.value = 0

    def _extract_params(self) -> dict:
        p = self._lib.scale_parameters().contents
        def cpy2(a, d1, d2):
            return [[int(a[x][y]) for y in range(d2)] for x in range(d1)]
        def cpy3(a, d1, d2, d3):
            return [[[int(a[x][y][z]) for z in range(d3)] for y in range(d2)] for x in range(d1)]
        def cpy4(a, d1, d2, d3, d4):
            return [cpy3(a[x], d2, d3, d4) for x in range(d1)]
        def cpy5(a, d1, d2, d3, d4, d5):
            return [cpy4(a[x], d2, d3, d4, d5) for x in range(d1)]
        def cpy6(a, d1, d2, d3, d4, d5, d6):
            return [cpy5(a[x], d2, d3, d4, d5, d6) for x in range(d1)]

        out = {
            "stack": cpy2(p.stack, 8, 8),
            "hairpin": [int(p.hairpin[x]) for x in range(31)],
            "bulge": [int(p.bulge[x]) for x in range(31)],
            "internal_loop": [int(p.internal_loop[x]) for x in range(31)],
            "mismatchI": cpy3(p.mismatchI, 8, 5, 5),
            "mismatchH": cpy3(p.mismatchH, 8, 5, 5),
            "mismatchM": cpy3(p.mismatchM, 8, 5, 5),
            "dangle5": cpy2(p.dangle5, 8, 5),
            "dangle3": cpy2(p.dangle3, 8, 5),
            "int11": cpy4(p.int11, 8, 8, 5, 5),
            "int21": cpy5(p.int21, 8, 8, 5, 5, 5),
            "int22": cpy6(p.int22, 8, 8, 5, 5, 5, 5),
            "ninio2": int(p.F_ninio[2] if self.version == 1 else p.ninio[2]),
            "MAX_NINIO": int(self._max_ninio.value),
            "lxc": float(p.lxc),
            "MLbase": int(p.MLbase),
            "MLintern": [int(p.MLintern[x]) for x in range(8)],
            "MLclosing": int(p.MLclosing),
            "TerminalAU": int(p.TerminalAU),
        }
        if self.version == 1:
            out["tetraloops"] = _parse_special_loops(p.Tetraloops, p.TETRA_ENERGY, 6)
            out["triloops"] = {}
            out["hexaloops"] = {}
            out["mismatchExt"] = None
            out["mismatch1nI"] = None
            out["mismatch23I"] = None
        else:
            out["tetraloops"] = _parse_special_loops(p.Tetraloops, p.Tetraloop_E, 6)
            out["triloops"] = _parse_special_loops(p.Triloops, p.Triloop_E, 5)
            out["hexaloops"] = _parse_special_loops(p.Hexaloops, p.Hexaloop_E, 8)
            out["mismatchExt"] = cpy3(p.mismatchExt, 8, 5, 5)
            out["mismatch1nI"] = cpy3(p.mismatch1nI, 8, 5, 5)
            out["mismatch23I"] = cpy3(p.mismatch23I, 8, 5, 5)
        return out

    def extrap(self, table: str, sz: int) -> int:
        tbl = self.params[table]
        if sz <= 30:
            return tbl[sz]
        return tbl[30] + int(self.params["lxc"] * math.log(sz / 30.0))

    def fold(self, seq: str, site_loop: Optional[Tuple[int, int, int, int]] = None, bonus_dcal: int = 0) -> Tuple[str, int]:
        self._restore()
        self.fold_count += 1
        sb = seq.encode()
        if site_loop and bonus_dcal:
            i, p, j, q = site_loop
            if self.version == 1:
                buf = ctypes.create_string_buffer(len(sb) + 1)
                e = self._lib.fold_with_binding_site(sb, buf, i, p, j, q, int(bonus_dcal))
                return buf.value.decode(), int(round(float(e) * 100.0))
            if self._v2site_proc is None or self._v2site_proc.poll() is not None:
                if not self.v2site_path or not os.path.exists(self.v2site_path):
                    raise RuntimeError("Vienna2 aptamer state requires vienna2_site")
                self._v2site_proc = subprocess.Popen(
                    ["stdbuf", "-oL", self.v2site_path],
                    stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                    text=True, bufsize=1, cwd="/tmp",
                )
            self._v2site_proc.stdin.write(f"{seq} {i} {p} {j} {q} {int(bonus_dcal)}\n")
            self._v2site_proc.stdin.flush()
            st, e_s = self._v2site_proc.stdout.readline().split()
            return st, int(round(float(e_s) * 100.0))
        buf = ctypes.create_string_buffer(len(sb) + 1)
        e = self._lib.fold(sb, buf)
        return buf.value.decode(), int(round(float(e) * 100.0))

    def energy_dcal(self, seq: str, ss: str, site_loop: Optional[Tuple[int, int, int, int]] = None, bonus_dcal: int = 0) -> int:
        self._restore()
        sb = seq.encode()
        ssb = ss.encode()
        if self.version == 1:
            e = self._lib.energy_of_struct(sb, ssb)
        else:
            e = self._lib.energy_of_structure(sb, ssb, 0)
        dcal = int(round(float(e) * 100.0))
        if site_loop and bonus_dcal and has_site_loop(pair_table(ss), site_loop):
            dcal -= int(bonus_dcal)
        return dcal

    def suboptimal(self, seq: str, delta_dcal: int, max_structs: int = 24, max_seconds: float = 0.15) -> List[Tuple[str, int]]:
        if not self._has_subopt or len(seq) > 80 or delta_dcal < 0:
            return []
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:
            os.close(r)
            try:
                os.dup2(self._devnull, 2)
                self._restore()
                self._subopt_sorted.value = 0
                self._print_energy.value = (delta_dcal / 100.0) + 0.001
                fp = self._libc.fdopen(w, b"w")
                self._libc.setvbuf(fp, None, 1, 0)
                sb = seq.encode()
                buf = ctypes.create_string_buffer(len(sb) + 1)
                self._lib.subopt(sb, buf, int(delta_dcal), fp)
                self._libc.fflush(None)
                self._libc.fclose(fp)
            finally:
                os._exit(0)
        os.close(w)
        out: List[Tuple[str, int]] = []
        data = b""
        done = False
        header = True
        deadline = time.monotonic() + max_seconds
        while not done:
            left = deadline - time.monotonic()
            if left <= 0:
                break
            ready, _, _ = select.select([r], [], [], left)
            if not ready:
                break
            chunk = os.read(r, 1 << 16)
            if not chunk:
                done = True
            data += chunk
            lines = data.split(b"\n")
            data = lines.pop() if not done else b""
            for line in lines + ([data] if done and data else []):
                parts = line.decode(errors="replace").split()
                if header:
                    header = False
                    continue
                if len(parts) >= 2 and len(parts[0]) == len(seq) and set(parts[0]) <= {"(", ")", "."}:
                    try:
                        out.append((parts[0], int(round(float(parts[1]) * 100.0))))
                    except ValueError:
                        continue
                    if len(out) >= max_structs:
                        done = True
                        break
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        os.close(r)
        os.waitpid(pid, 0)
        return out

    def close(self) -> None:
        if self._v2site_proc is not None and self._v2site_proc.poll() is None:
            try:
                self._v2site_proc.terminate()
                self._v2site_proc.wait(timeout=1.0)
            except Exception:
                try:
                    self._v2site_proc.kill()
                except Exception:
                    pass
        self._v2site_proc = None
        if self._devnull >= 0:
            try:
                os.close(self._devnull)
            except OSError:
                pass
            self._devnull = -1


# ---------------------------------------------------------------------------
# Puzzle specification & constraints
# ---------------------------------------------------------------------------
@dataclass
class PuzzleSpec:
    puzzle_id: str
    folder: str
    version: int
    target: str
    locks_raw: str
    begin_seq: str
    locked: Dict[int, int] = field(default_factory=dict)
    max_gc: Optional[int] = None
    min_gc: Optional[int] = None
    min_gu: Optional[int] = None
    max_gu: Optional[int] = None
    min_au: Optional[int] = None
    max_au: Optional[int] = None
    max_consec: Dict[int, int] = field(default_factory=dict)
    site_loop: Optional[Tuple[int, int, int, int]] = None
    bonus_dcal: int = 0
    unsupported_reason: str = ""

    @property
    def n(self) -> int:
        return len(self.target)

    @property
    def has_quota(self) -> bool:
        return any(x is not None for x in (self.max_gc, self.min_gc, self.min_gu, self.max_gu, self.min_au, self.max_au))


def parse_puzzle_row(row: dict) -> PuzzleSpec:
    folder = (row.get("folder") or "Vienna").strip()
    if folder == "Vienna1":
        folder = "Vienna"
    if folder not in ("Vienna", "Vienna2"):
        raise ValueError(f"motif_cegar supports Vienna/Vienna2 only, got {folder!r}")
    version = 1 if folder == "Vienna" else 2
    target = (row.get("structure") or "").strip()
    n = len(target)
    locks_raw = (row.get("locks") or "").strip()
    begin_seq = (row.get("begin_sequence") or "").strip().upper().replace("T", "U")
    spec = PuzzleSpec(
        puzzle_id=str(row.get("puzzle_id", "")),
        folder=folder,
        version=version,
        target=target,
        locks_raw=locks_raw,
        begin_seq=begin_seq,
    )
    if len(locks_raw) == n and len(begin_seq) == n:
        for i, lk in enumerate(locks_raw):
            if lk == "x":
                ch = begin_seq[i]
                if ch not in BASE_TO_ID:
                    spec.unsupported_reason = f"invalid locked base {ch!r} at {i}"
                else:
                    spec.locked[i] = BASE_TO_ID[ch]

    raw_con = (row.get("constraints") or "SHAPE,0").strip()
    toks = [t.strip() for t in raw_con.split(",") if t.strip()]
    for i in range(0, len(toks) - 1, 2):
        k, v = toks[i], toks[i + 1]
        if k == "SHAPE":
            continue
        try:
            iv = int(v)
        except ValueError:
            spec.unsupported_reason = f"non-integer constraint {k}={v}"
            continue
        if k == "GC":
            spec.max_gc = iv
        elif k == "GCMIN":
            spec.min_gc = iv
        elif k == "GU":
            spec.min_gu = iv
        elif k == "GUMAX":
            spec.max_gu = iv
        elif k == "AU":
            spec.min_au = iv
        elif k == "AUMAX":
            spec.max_au = iv
        elif k.startswith("CONSECUTIVE_") and len(k) == 13 and k[-1] in BASE_TO_ID:
            b = BASE_TO_ID[k[-1]]
            # Eterna validator semantics: longest run of base X MUST be strictly < iv (run >= iv fails).
            max_run = iv - 1
            if max_run < 0:
                spec.unsupported_reason = f"impossible constraint {k},{iv}"
            else:
                spec.max_consec[b] = min(spec.max_consec[b], max_run) if b in spec.max_consec else max_run
        else:
            spec.unsupported_reason = f"unsupported constraint {k},{v}"

    raw_states = (row.get("states") or "").strip()
    if raw_states:
        try:
            sts = json.loads(raw_states)
        except Exception as e:
            spec.unsupported_reason = f"bad states JSON: {e}"
            sts = []
        if isinstance(sts, list) and sts:
            if len(sts) != 1:
                spec.unsupported_reason = f"multi-state ({len(sts)}) unsupported"
            else:
                st0 = sts[0]
                if st0.get("type") == "aptamer":
                    if int(st0.get("fold_version", 1)) >= 2 and st0.get("site"):
                        lp = _site_loop_from_site(st0["site"])
                        if lp is None:
                            spec.unsupported_reason = "non-two-run aptamer site"
                        else:
                            conc = float(st0.get("concentration", 0))
                            spec.site_loop = lp
                            spec.bonus_dcal = int(0.6 * math.log(conc / 3.0) * 100.0)
                    else:
                        spec.unsupported_reason = "legacy fold_version<2 aptamer unsupported"
                elif st0.get("type") not in ("single", "", None):
                    spec.unsupported_reason = f"unsupported state type {st0.get('type')!r}"
    return spec


def count_pair_classes(sids: Sequence[int], tgt_pairs: Sequence[Tuple[int, int]]) -> Tuple[int, int, int, int]:
    n_gc = n_gu = n_au = bad = 0
    for i, j in tgt_pairs:
        c = PAIR_CODE_MAP.get((sids[i], sids[j]), -1)
        if c < 0:
            bad += 1
        elif c < 2:
            n_gc += 1
        elif c < 4:
            n_gu += 1
        else:
            n_au += 1
    return n_gc, n_gu, n_au, bad


def check_constraints_ids(spec: PuzzleSpec, sids: Sequence[int], tgt_pairs: Sequence[Tuple[int, int]]) -> List[str]:
    reasons: List[str] = []
    if len(sids) != spec.n:
        return ["invalid len"]
    for i, bid in spec.locked.items():
        if sids[i] != bid:
            reasons.append(f"lock@{i}")
            break
    n_gc, n_gu, n_au, bad = count_pair_classes(sids, tgt_pairs)
    if bad:
        reasons.append(f"noncanon={bad}")
    if spec.max_gc is not None and n_gc > spec.max_gc:
        reasons.append(f"GC:{n_gc}>{spec.max_gc}")
    if spec.min_gc is not None and n_gc < spec.min_gc:
        reasons.append(f"GCMIN:{n_gc}<{spec.min_gc}")
    if spec.min_gu is not None and n_gu < spec.min_gu:
        reasons.append(f"GU:{n_gu}<{spec.min_gu}")
    if spec.max_gu is not None and n_gu > spec.max_gu:
        reasons.append(f"GUMAX:{n_gu}>{spec.max_gu}")
    if spec.min_au is not None and n_au < spec.min_au:
        reasons.append(f"AU:{n_au}<{spec.min_au}")
    if spec.max_au is not None and n_au > spec.max_au:
        reasons.append(f"AUMAX:{n_au}>{spec.max_au}")
    for bid, lim in spec.max_consec.items():
        run = 0
        for b in sids:
            if b == bid:
                run += 1
                if run > lim:
                    reasons.append(f"CONSEC_{ID_TO_BASE[bid]}>{lim}")
                    break
            else:
                run = 0
    return reasons


def check_constraints(spec: PuzzleSpec, seq: str, tgt_pairs: Sequence[Tuple[int, int]]) -> List[str]:
    if len(seq) != spec.n or any(c not in BASE_TO_ID for c in seq):
        return ["invalid sequence"]
    return check_constraints_ids(spec, [BASE_TO_ID[c] for c in seq], tgt_pairs)


def consec_violation_cost(spec: PuzzleSpec, sids: Sequence[int]) -> int:
    if not spec.max_consec:
        return 0
    cost = 0
    for bid, lim in spec.max_consec.items():
        run = 0
        for b in sids:
            if b == bid:
                run += 1
                if run > lim:
                    cost += 1
            else:
                run = 0
    return cost


def quota_violation_cost(spec: PuzzleSpec, n_gc: int, n_gu: int, n_au: int) -> int:
    v = 0
    if spec.max_gc is not None and n_gc > spec.max_gc:
        v += n_gc - spec.max_gc
    if spec.min_gc is not None and n_gc < spec.min_gc:
        v += spec.min_gc - n_gc
    if spec.min_gu is not None and n_gu < spec.min_gu:
        v += spec.min_gu - n_gu
    if spec.max_gu is not None and n_gu > spec.max_gu:
        v += n_gu - spec.max_gu
    if spec.min_au is not None and n_au < spec.min_au:
        v += spec.min_au - n_au
    if spec.max_au is not None and n_au > spec.max_au:
        v += n_au - spec.max_au
    return v


# ---------------------------------------------------------------------------
# Exact Additive Loop-Factor Decomposition (0 dcal error on V1 & V2)
# ---------------------------------------------------------------------------
def decompose_structure(ss: str, eng: ViennaEngine,
                        site_loop: Optional[Tuple[int, int, int, int]] = None,
                        bonus_dcal: int = 0) -> Tuple[int, Counter]:
    pt = pair_table(ss)
    n = len(ss)
    ver = eng.version
    const = 0
    facs: Counter = Counter()
    p = eng.params

    if site_loop and bonus_dcal and has_site_loop(pt, site_loop):
        const -= int(bonus_dcal)

    def add_loop_chain(closing: Optional[Tuple[int, int]], branches: List[Tuple[int, int]]):
        nonlocal const
        ext = closing is None
        if not ext:
            i, j = closing
            u_tot = (branches[0][0] - i - 1) + (j - branches[-1][1] - 1)
            for k in range(len(branches) - 1):
                u_tot += branches[k + 1][0] - branches[k][1] - 1
            const += p["MLclosing"] + u_tot * p["MLbase"]
        if ver == 2:
            for bp, bq in branches:
                s5 = bp - 1 if bp > 0 else -1
                s3 = bq + 1 if bq < n - 1 else -1
                facs[("v2_stem", ext, bp, bq, s5, s3)] += 1
            if not ext:
                i, j = closing
                facs[("v2_stem", False, j, i, j - 1, i + 1)] += 1
        else:
            helices: List[Tuple[Optional[Tuple[int, int]], int, int]] = []
            if ext:
                helices.append((None, -1, -1))
            else:
                i, j = closing
                facs[("v1_mlin", j, i)] += 1
                helices.append(((j, i), i, i))
            for bp, bq in branches:
                if ext:
                    facs[("v1_tau", bp, bq)] += 1
                else:
                    facs[("v1_mlin", bp, bq)] += 1
                helices.append(((bp, bq), bq, bp))
            if ext:
                helices.append((None, n, n))
            else:
                i, j = closing
                helices.append(((j, i), j, j))

            for k in range(len(helices) - 1):
                hp, p3, _ = helices[k]
                hn, _, n5 = helices[k + 1]
                u = n5 - p3 - 1
                if u <= 0:
                    continue
                if u == 1:
                    pos = p3 + 1
                    if hp is None and hn is None:
                        continue
                    elif hp is None:
                        facs[("v1_d5", hn[0], hn[1], pos)] += 1
                    elif hn is None:
                        facs[("v1_d3", hp[0], hp[1], pos)] += 1
                    else:
                        facs[("v1_gap1", hp[0], hp[1], hn[0], hn[1], pos)] += 1
                else:
                    if hp is not None:
                        facs[("v1_d3", hp[0], hp[1], p3 + 1)] += 1
                    if hn is not None:
                        facs[("v1_d5", hn[0], hn[1], n5 - 1)] += 1

    top_branches: List[Tuple[int, int]] = []
    q = 0
    while q < n:
        if pt[q] > q:
            top_branches.append((q, pt[q]))
            q = pt[q] + 1
        else:
            q += 1
    if top_branches:
        add_loop_chain(None, top_branches)

    stack = list(top_branches)
    while stack:
        i, j = stack.pop()
        branches: List[Tuple[int, int]] = []
        k = i + 1
        while k < j:
            if pt[k] > k:
                branches.append((k, pt[k]))
                k = pt[k] + 1
            else:
                k += 1
        if not branches:
            sz = j - i - 1
            if sz == 3:
                facs[("hp_tri_base", i, j)] += 1
                if ver == 2 and p["triloops"]:
                    facs[("hp_tri_delta", i, j)] += 1
            else:
                facs[("hp_mm", i, j, sz, i + 1, j - 1)] += 1
                if sz == 4 and p["tetraloops"]:
                    facs[("hp_tetra_delta", i, j)] += 1
                elif sz == 6 and ver == 2 and p["hexaloops"]:
                    facs[("hp_hexa_delta", i, j)] += 1
        elif len(branches) == 1:
            pp, qq = branches[0]
            stack.append((pp, qq))
            n1 = pp - i - 1
            n2 = j - qq - 1
            nl = n1 if n1 > n2 else n2
            ns = n2 if n1 > n2 else n1
            if nl == 0:
                facs[("stack", i, j, pp, qq)] += 1
            elif ns == 0:
                if nl == 1:
                    facs[("bulge1", i, j, pp, qq)] += 1
                else:
                    const += eng.extrap("bulge", nl)
                    facs[("v1_tau", i, j)] += 1
                    facs[("v1_tau", qq, pp)] += 1
            elif ns == 1 and nl == 1:
                facs[("int11", i, j, pp, qq, i + 1, j - 1)] += 1
            elif ns == 1 and nl == 2:
                if n1 == 1:
                    facs[("int21", i, j, qq, pp, i + 1, qq + 1, j - 1)] += 1
                else:
                    facs[("int21", qq, pp, i, j, qq + 1, i + 1, pp - 1)] += 1
            elif ns == 2 and nl == 2:
                facs[("int22", i, j, pp, qq, i + 1, pp - 1, qq + 1, j - 1)] += 1
            else:
                if ver == 2 and ns == 1:
                    const += eng.extrap("internal_loop", nl + 1)
                    const += min(p["MAX_NINIO"], (nl - ns) * p["ninio2"])
                    mkind = "1nI"
                elif ver == 2 and ns == 2 and nl == 3:
                    const += p["internal_loop"][5] + p["ninio2"]
                    mkind = "23I"
                else:
                    const += eng.extrap("internal_loop", n1 + n2)
                    const += min(p["MAX_NINIO"], (nl - ns) * p["ninio2"])
                    mkind = "I"
                facs[("mm_i", mkind, i, j, i + 1, j - 1)] += 1
                facs[("mm_i", mkind, qq, pp, qq + 1, pp - 1)] += 1
        else:
            add_loop_chain((i, j), branches)
            stack.extend(branches)

    return const, facs


def eval_factor_dcal(fac: tuple, seq_ids: Sequence[int], eng: ViennaEngine) -> int:
    p = eng.params
    ver = eng.version
    kind = fac[0]

    def pt_of(a: int, b: int) -> int:
        c = PAIR_CODE_MAP.get((seq_ids[a], seq_ids[b]), -1)
        if c < 0:
            return -1
        return c + 1

    if kind == "stack":
        _, i, j, pp, qq = fac
        t1, t2 = pt_of(i, j), pt_of(qq, pp)
        return 100000 if (t1 < 0 or t2 < 0) else p["stack"][t1][t2]
    if kind == "bulge1":
        _, i, j, pp, qq = fac
        t1, t2 = pt_of(i, j), pt_of(qq, pp)
        return 100000 if (t1 < 0 or t2 < 0) else (p["bulge"][1] + p["stack"][t1][t2])
    if kind == "v1_tau":
        _, a, b = fac
        t = pt_of(a, b)
        return 100000 if t < 0 else (p["TerminalAU"] if t > 2 else 0)
    if kind == "v1_mlin":
        _, a, b = fac
        t = pt_of(a, b)
        return 100000 if t < 0 else p["MLintern"][t]
    if kind == "v1_d3":
        _, a, b, pos = fac
        t = pt_of(a, b)
        return 100000 if t < 0 else p["dangle3"][t][BIDX[seq_ids[pos]]]
    if kind == "v1_d5":
        _, a, b, pos = fac
        t = pt_of(a, b)
        return 100000 if t < 0 else p["dangle5"][t][BIDX[seq_ids[pos]]]
    if kind == "v1_gap1":
        _, a1, b1, a2, b2, pos = fac
        t1, t2 = pt_of(a1, b1), pt_of(a2, b2)
        if t1 < 0 or t2 < 0:
            return 100000
        b = BIDX[seq_ids[pos]]
        return min(p["dangle3"][t1][b], p["dangle5"][t2][b])
    if kind == "v2_stem":
        _, ext, a, b, s5, s3 = fac
        t = pt_of(a, b)
        if t < 0:
            return 100000
        e = p["TerminalAU"] if t > 2 else 0
        if not ext:
            e += p["MLintern"][t]
        if s5 >= 0 and s3 >= 0:
            tbl = p["mismatchExt"] if ext else p["mismatchM"]
            e += tbl[t][BIDX[seq_ids[s5]]][BIDX[seq_ids[s3]]]
        elif s5 >= 0:
            e += p["dangle5"][t][BIDX[seq_ids[s5]]]
        elif s3 >= 0:
            e += p["dangle3"][t][BIDX[seq_ids[s3]]]
        return e
    if kind == "hp_tri_base":
        _, i, j = fac
        t = pt_of(i, j)
        return 100000 if t < 0 else (p["hairpin"][3] + (p["TerminalAU"] if t > 2 else 0))
    if kind == "hp_tri_delta":
        _, i, j = fac
        key = tuple(seq_ids[i : j + 1])
        te = p["triloops"].get(key)
        if te is None:
            return 0
        t = pt_of(i, j)
        if t < 0:
            return 0
        base_e = p["hairpin"][3] + (p["TerminalAU"] if t > 2 else 0)
        return te - base_e
    if kind == "hp_mm":
        _, i, j, sz, s1, s2 = fac
        t = pt_of(i, j)
        return 100000 if t < 0 else (eng.extrap("hairpin", sz) + p["mismatchH"][t][BIDX[seq_ids[s1]]][BIDX[seq_ids[s2]]])
    if kind == "hp_tetra_delta":
        _, i, j = fac
        key = tuple(seq_ids[i : j + 1])
        te = p["tetraloops"].get(key)
        if te is None:
            return 0
        if ver == 1:
            return te
        t = pt_of(i, j)
        if t < 0:
            return 0
        base_e = p["hairpin"][4] + p["mismatchH"][t][BIDX[seq_ids[i + 1]]][BIDX[seq_ids[j - 1]]]
        return te - base_e
    if kind == "hp_hexa_delta":
        _, i, j = fac
        key = tuple(seq_ids[i : j + 1])
        he = p["hexaloops"].get(key)
        if he is None:
            return 0
        t = pt_of(i, j)
        if t < 0:
            return 0
        base_e = p["hairpin"][6] + p["mismatchH"][t][BIDX[seq_ids[i + 1]]][BIDX[seq_ids[j - 1]]]
        return he - base_e
    if kind == "int11":
        _, i, j, pp, qq, si1, sj1 = fac
        t1, t2 = pt_of(i, j), pt_of(qq, pp)
        return 100000 if (t1 < 0 or t2 < 0) else p["int11"][t1][t2][BIDX[seq_ids[si1]]][BIDX[seq_ids[sj1]]]
    if kind == "int21":
        _, a, b, c, d, s1, s2, s3 = fac
        t1, t2 = pt_of(a, b), pt_of(c, d)
        return 100000 if (t1 < 0 or t2 < 0) else p["int21"][t1][t2][BIDX[seq_ids[s1]]][BIDX[seq_ids[s2]]][BIDX[seq_ids[s3]]]
    if kind == "int22":
        _, i, j, pp, qq, si1, sp1, sq1, sj1 = fac
        t1, t2 = pt_of(i, j), pt_of(qq, pp)
        return 100000 if (t1 < 0 or t2 < 0) else p["int22"][t1][t2][BIDX[seq_ids[si1]]][BIDX[seq_ids[sp1]]][BIDX[seq_ids[sq1]]][BIDX[seq_ids[sj1]]]
    if kind == "mm_i":
        _, mkind, a, b, s1, s2 = fac
        t = pt_of(a, b)
        if t < 0:
            return 100000
        tbl = p["mismatchI"] if mkind == "I" else (p["mismatch1nI"] if mkind == "1nI" else p["mismatch23I"])
        return tbl[t][BIDX[seq_ids[s1]]][BIDX[seq_ids[s2]]]
    raise ValueError(f"unknown factor kind {kind!r}")


def factor_positions(fac: tuple) -> Tuple[int, ...]:
    kind = fac[0]
    if kind in ("stack", "bulge1"):
        return fac[1:5]
    if kind in ("v1_tau", "v1_mlin", "hp_tri_base"):
        return fac[1:3]
    if kind in ("v1_d3", "v1_d5"):
        return fac[1:4]
    if kind == "v1_gap1":
        return fac[1:6]
    if kind == "v2_stem":
        _, _, a, b, s5, s3 = fac
        res = [a, b]
        if s5 >= 0:
            res.append(s5)
        if s3 >= 0:
            res.append(s3)
        return tuple(res)
    if kind in ("hp_tri_delta", "hp_tetra_delta", "hp_hexa_delta"):
        return tuple(range(fac[1], fac[2] + 1))
    if kind == "hp_mm":
        return (fac[1], fac[2], fac[4], fac[5])
    if kind == "int11":
        return fac[1:7]
    if kind == "int21":
        return fac[1:8]
    if kind == "int22":
        return fac[1:9]
    if kind == "mm_i":
        return fac[2:6]
    raise ValueError(f"unknown factor kind {kind!r}")


# ---------------------------------------------------------------------------
# Layer 1: Exact Local Coupled-Motif Branch-and-Bound (ultra-fast on bp=1..2)
# ---------------------------------------------------------------------------
def _exact_local_bnb(
    spec: PuzzleSpec,
    eng: ViennaEngine,
    base_seq: str,
    tgt_pt: Sequence[int],
    tgt_pairs: List[Tuple[int, int]],
    tgt_pairs_set: Set[Tuple[int, int]],
    tgt_const: int,
    tgt_facs: Counter,
    rival_ss: str,
    rival_cache: Dict[str, Tuple[Set[Tuple[int, int]], int, Counter]],
    deadline: float,
    extra_pos: Sequence[int] = (),
    max_space: int = 200000,
    max_folds: int = 400,
    extra_rivals_filter: Optional[List[str]] = None,
    cut_slack: int = -1,
    only_pos: Optional[Set[int]] = None,
) -> Tuple[Optional[str], int, List[Tuple[str, int]], int]:
    """Exhaustively search all assignments on the exact T-vs-rival diff block (plus extra_pos).

    Uses exact suffix-minimum lower bounds over diff factors to prune instantly and live
    rival updates on every folded candidate. cut_slack=-1 enforces strict E(T) <= E(R)-1;
    cut_slack=0 also checks exact energy ties (where Vienna traceback may pick target).
    If only_pos is given, restricts the search to that subset (e.g. breaking a multiloop-wrapping rival).
    Returns (solved_seq_or_None, n_folds, top_blocking_rivals, n_checked_beat).
    """
    if rival_ss not in rival_cache:
        rc, rf = decompose_structure(rival_ss, eng, spec.site_loop, spec.bonus_dcal)
        rival_cache[rival_ss] = (pairs_set(rival_ss), rc, rf)
    r_ps, r_const, r_facs = rival_cache[rival_ss]
    diff_items = []
    for fac in set(tgt_facs) | set(r_facs):
        c = tgt_facs.get(fac, 0) - r_facs.get(fac, 0)
        if c:
            diff_items.append((fac, c))
    if only_pos is not None:
        dpos_set = set(only_pos) - set(spec.locked)
    else:
        dpos_set = ({x for f, _ in diff_items for x in factor_positions(f)} | set(extra_pos)) - set(spec.locked)
    if not dpos_set:
        return None, 0, [], 0
    dpos = sorted(dpos_set)
    # Also ensure rival-only pairs are tracked cleanly (if non-canonical, rival is dead!)
    r_only = sorted(r_ps - tgt_pairs_set)
    sids = [BASE_TO_ID[c] for c in base_seq]

    # Build atomic variable units (target pairs together -> only 6 canonical states!)
    units: List[Tuple[Tuple[int, ...], Tuple[Tuple[int, ...], ...]]] = []
    used: Set[int] = set()
    for p in dpos:
        if p in used:
            continue
        q = tgt_pt[p]
        if q in dpos_set and q > p:
            units.append(((p, q), PAIRS_BY_CODE))
            used.add(p)
            used.add(q)
        elif q >= 0:
            fb = sids[q]
            units.append(((p,), tuple((m,) for m in COMP_MATES[fb])))
            used.add(p)
        else:
            units.append(((p,), ((0,), (1,), (2,), (3,))))
            used.add(p)

    space = 1
    for _, dom in units:
        space *= len(dom)
        if space > max_space:
            return None, 0, [], 0

    # Precompute fixed quota counts outside units
    unit_pos_set = {p for pos_t, _ in units for p in pos_t}
    fixed_gc = fixed_gu = fixed_au = 0
    for i, j in tgt_pairs:
        if i not in unit_pos_set and j not in unit_pos_set:
            c = PAIR_CODE_MAP.get((sids[i], sids[j]), -1)
            if c < 2:
                fixed_gc += 1
            elif c < 4:
                fixed_gu += 1
            else:
                fixed_au += 1

    # Map each unit -> positions covered; schedule factors at earliest unit index covering all their variable pos
    pos_to_unit = {}
    for u_idx, (pos_t, _) in enumerate(units):
        for p in pos_t:
            pos_to_unit[p] = u_idx

    const_diff = tgt_const - r_const
    # Filter only factors touching unit_pos_set (others go into const_diff)
    # Also attach any rival-only pair touching unit_pos_set: if non-canonical, rival is immediately dead!
    unit_r_only: List[List[Tuple[int, int]]] = [[] for _ in range(len(units))]
    rival_always_dead = False
    for a, b in r_only:
        ua = pos_to_unit.get(a, -1)
        ub = pos_to_unit.get(b, -1)
        if ua < 0 and ub < 0:
            if (sids[a], sids[b]) not in PAIR_CODE_MAP:
                rival_always_dead = True
                break
        else:
            unit_r_only[max(ua, ub)].append((a, b))

    # Active filter rivals (pre-compiled diff lists for fast live checking!)
    live_rivals: List[Tuple[int, list, List[Tuple[int, int]]]] = []

    def compile_rival(rss: str):
        if rss not in rival_cache:
            rc2, rf2 = decompose_structure(rss, eng, spec.site_loop, spec.bonus_dcal)
            rival_cache[rss] = (pairs_set(rss), rc2, rf2)
        rps2, rc2, rf2 = rival_cache[rss]
        cd = tgt_const - rc2
        dlist = []
        for fac in set(tgt_facs) | set(rf2):
            c = tgt_facs.get(fac, 0) - rf2.get(fac, 0)
            if not c:
                continue
            if any(p in unit_pos_set for p in factor_positions(fac)):
                dlist.append((fac, c))
            else:
                cd += c * eval_factor_dcal(fac, sids, eng)
        ro2 = [pr for pr in (rps2 - tgt_pairs_set) if pr[0] in unit_pos_set or pr[1] in unit_pos_set]
        # Skip if any fixed-outside rival pair is non-canonical
        for a, b in (rps2 - tgt_pairs_set):
            if a not in unit_pos_set and b not in unit_pos_set and (sids[a], sids[b]) not in PAIR_CODE_MAP:
                return None
        return (cd, dlist, ro2)

    if extra_rivals_filter:
        for rss in extra_rivals_filter:
            if rss == spec.target or rss == rival_ss:
                continue
            cr = compile_rival(rss)
            if cr is not None:
                live_rivals.append(cr)

    unit_factors: List[List[Tuple[tuple, int]]] = [[] for _ in range(len(units))]
    fac_min_at_unit = [0] * len(units)
    for fac, c in diff_items:
        fps = factor_positions(fac)
        max_u = max((pos_to_unit.get(p, -1) for p in fps), default=-1)
        if max_u < 0:
            const_diff += c * eval_factor_dcal(fac, sids, eng)
        else:
            unit_factors[max_u].append((fac, c))

    # Conservative lower bound per factor (computed only over allowed domain when small)
    for u_idx, flist in enumerate(unit_factors):
        lb = 0
        for fac, c in flist:
            # Sample min/max fast? Wait: for exactness, compute exact min over the factor's free positions
            f_free = sorted({p for p in factor_positions(fac) if p in unit_pos_set})
            if len(f_free) <= 4:
                # Exact min over allowed values (max 4^4=256)
                orig = [(p, sids[p]) for p in f_free]
                # Collect free units involved
                sub_us = sorted({pos_to_unit[p] for p in f_free})
                sub_dom = [units[su][1] for su in sub_us]
                best_v = 10**9
                sz_sub = 1
                for sd in sub_dom:
                    sz_sub *= len(sd)
                if sz_sub <= 1296:
                    import itertools
                    for combo in itertools.product(*sub_dom):
                        for su, vt in zip(sub_us, combo):
                            for pp0, vv0 in zip(units[su][0], vt):
                                sids[pp0] = vv0
                        # Only valid if all canonical for target factors
                        val = c * eval_factor_dcal(fac, sids, eng)
                        if val < best_v:
                            best_v = val
                    lb += best_v
                    for p0, v0 in orig:
                        sids[p0] = v0
                else:
                    lb += -1200 * abs(c)
            else:
                lb += -1200 * abs(c)
        fac_min_at_unit[u_idx] = lb

    suf_min = [0] * (len(units) + 1)
    for u_idx in range(len(units) - 1, -1, -1):
        suf_min[u_idx] = suf_min[u_idx + 1] + fac_min_at_unit[u_idx]

    # Track per-unit pair class (0=none, 1=GC, 2=GU, 3=AU) for exact quota pruning
    unit_pair_kind = []  # list of dict val_tuple -> (dgc, dgu, dau)
    for pos_t, dom in units:
        if len(pos_t) == 2:
            mp = {}
            for vt in dom:
                c = PAIR_CODE_MAP[vt]
                mp[vt] = (1, 0, 0) if c < 2 else ((0, 1, 0) if c < 4 else (0, 0, 1))
            unit_pair_kind.append(mp)
        elif tgt_pt[pos_t[0]] >= 0:
            q = tgt_pt[pos_t[0]]
            i0, j0 = (pos_t[0], q) if pos_t[0] < q else (q, pos_t[0])
            mp = {}
            for vt in dom:
                bi = vt[0] if pos_t[0] < q else sids[q]
                bj = sids[q] if pos_t[0] < q else vt[0]
                c = PAIR_CODE_MAP[(bi, bj)]
                mp[vt] = (1, 0, 0) if c < 2 else ((0, 1, 0) if c < 4 else (0, 0, 1))
            unit_pair_kind.append(mp)
        else:
            unit_pair_kind.append({vt: (0, 0, 0) for vt in dom})

    # Remaining max possible pairs of each class for quota pruning
    rem_gc = [0] * (len(units) + 1)
    rem_gu = [0] * (len(units) + 1)
    rem_au = [0] * (len(units) + 1)
    for u_idx in range(len(units) - 1, -1, -1):
        vals = unit_pair_kind[u_idx].values()
        rem_gc[u_idx] = rem_gc[u_idx + 1] + max(v[0] for v in vals)
        rem_gu[u_idx] = rem_gu[u_idx + 1] + max(v[1] for v in vals)
        rem_au[u_idx] = rem_au[u_idx + 1] + max(v[2] for v in vals)

    # Order domain preferring seed base first (so minimal edits are tested first!) and GC/CG pairs
    orig_sids = list(sids)
    ordered_doms = []
    for pos_t, dom in units:
        def dkey(vt):
            same = sum(1 for pp0, vv0 in zip(pos_t, vt) if vv0 == orig_sids[pp0])
            is_gc = 1 if (len(pos_t) == 2 and PAIR_CODE_MAP[vt] < 2) else 0
            return (-is_gc, -same)
        ordered_doms.append(sorted(dom, key=dkey))

    n_folds = 0
    n_beat = 0
    rival_counts: Counter = Counter()
    solved_seq: Optional[str] = None
    has_q = spec.has_quota
    has_consec = bool(spec.max_consec)
    seen_live_ss: Set[str] = {rival_ss}
    if extra_rivals_filter:
        seen_live_ss.update(extra_rivals_filter)

    # Pre-check fast CONSECUTIVE windows touching unit_pos_set
    consec_checks: List[Tuple[int, int, int, int]] = []  # (bid, lim, s, e)
    for bid, lim in spec.max_consec.items():
        wlen = lim + 1
        for s in range(max(0, spec.n - wlen + 1)):
            if any(p in unit_pos_set for p in range(s, s + wlen)):
                consec_checks.append((bid, lim, s, s + wlen))

    def dfs(u_idx: int, cur_d: int, r_dead: bool, ngc: int, ngu: int, nau: int) -> None:
        nonlocal n_folds, n_beat, solved_seq
        if solved_seq is not None or n_folds >= max_folds or time.monotonic() >= deadline:
            return
        if not r_dead and cur_d + suf_min[u_idx] > cut_slack:
            return
        if has_q:
            if spec.max_gc is not None and ngc > spec.max_gc:
                return
            if spec.min_gc is not None and ngc + rem_gc[u_idx] < spec.min_gc:
                return
            if spec.min_gu is not None and ngu + rem_gu[u_idx] < spec.min_gu:
                return
            if spec.max_gu is not None and ngu > spec.max_gu:
                return
            if spec.min_au is not None and nau + rem_au[u_idx] < spec.min_au:
                return
            if spec.max_au is not None and nau > spec.max_au:
                return

        if u_idx == len(units):
            if not r_dead and cur_d > cut_slack:
                return
            # Check CONSECUTIVE_*
            if has_consec:
                for bid, lim, ws, we in consec_checks:
                    if sum(1 for k in range(ws, we) if sids[k] == bid) > lim:
                        return
            # Check against live rival list (skip if any rival is alive and >= target!)
            for cd_r, dl_r, ro_r in live_rivals:
                dead_r = False
                for a, b in ro_r:
                    if (sids[a], sids[b]) not in PAIR_CODE_MAP:
                        dead_r = True
                        break
                if dead_r:
                    continue
                dv = cd_r
                for fac, c in dl_r:
                    dv += c * eval_factor_dcal(fac, sids, eng)
                    if dv > 20000:
                        break
                if dv > cut_slack:
                    return
            n_beat += 1
            cs = "".join(ID_TO_BASE[b] for b in sids)
            pred, _ = eng.fold(cs, spec.site_loop, spec.bonus_dcal)
            n_folds += 1
            if pred == spec.target:
                solved_seq = cs
                return
            rival_counts[pred] += 1
            if pred not in seen_live_ss and len(live_rivals) < 40:
                seen_live_ss.add(pred)
                cr = compile_rival(pred)
                if cr is not None:
                    live_rivals.append(cr)
            return

        pos_t = units[u_idx][0]
        flist = unit_factors[u_idx]
        ro_here = unit_r_only[u_idx]
        pk_map = unit_pair_kind[u_idx]
        for vt in ordered_doms[u_idx]:
            for pp0, vv0 in zip(pos_t, vt):
                sids[pp0] = vv0
            nd = r_dead
            if not nd and ro_here:
                for a, b in ro_here:
                    if (sids[a], sids[b]) not in PAIR_CODE_MAP:
                        nd = True
                        break
            nc = cur_d
            if not nd and flist:
                for fac, c in flist:
                    nc += c * eval_factor_dcal(fac, sids, eng)
            dgc, dgu, dau = pk_map[vt]
            dfs(u_idx + 1, nc, nd, ngc + dgc, ngu + dgu, nau + dau)
            if solved_seq is not None or n_folds >= max_folds:
                return

    dfs(0, const_diff, rival_always_dead, fixed_gc, fixed_gu, fixed_au)
    return solved_seq, n_folds, rival_counts.most_common(5), n_beat


# ---------------------------------------------------------------------------
# Layer 2: Hybrid Coupled-Motif CP-SAT CEGAR
# ---------------------------------------------------------------------------
class _CPSATBlockModel:
    """Hybrid CP-SAT model: exact E(T) <= E(R)-1 for tight rivals, compact breaker for big rivals."""

    def __init__(
        self,
        spec: PuzzleSpec,
        eng: ViennaEngine,
        base_ids: List[int],
        active: List[int],
        tgt_pairs: List[Tuple[int, int]],
        tgt_const: int,
        tgt_facs: Counter,
        rivals: List[Tuple[str, Set[Tuple[int, int]], int, Counter]],
        rng: random.Random,
        mode: str = "hamming",
        jitter: int = 0,
        smash_rival: Optional[str] = None,
        exact_all_rivals: bool = False,
        big_rival_thresh: int = 4,
        anti_slip_w: int = 12,
        anti_repeat_w: int = 18,
    ):
        self.spec = spec
        self.eng = eng
        self.p = eng.params
        self.base_ids = base_ids
        self.active = sorted(active)
        self.active_set = set(self.active)
        self.tgt_pairs_set = set(tgt_pairs)
        self.model = cp_model.CpModel()
        m = self.model

        self._pair_canon_var: Dict[Tuple[int, int], object] = {}
        self._pair_is_canon: Dict[Tuple[int, int], cp_model.IntVar] = {}
        self._pair_rev_cache: Dict[Tuple[int, int], object] = {}
        self._base_is: Dict[Tuple[int, int], cp_model.IntVar] = {}
        self._fac_cache: Dict[tuple, object] = {}
        self._var_domains: Dict[int, Tuple[int, ...]] = {}

        self.x: Dict[int, cp_model.IntVar] = {}
        for i in self.active:
            v = m.NewIntVar(0, 3, f"x{i}")
            self.x[i] = v
            self._var_domains[id(v)] = (0, 1, 2, 3)

        self._tgt_pair_vars: Dict[Tuple[int, int], object] = {}
        for i, j in tgt_pairs:
            self._tgt_pair_vars[(i, j)] = self._get_canon_pair(i, j, must_be_canon=True)

        self._add_quotas(tgt_pairs)
        self._add_consecutive()

        t_terms = []
        for fac, mult in tgt_facs.items():
            e = self._encode_factor(fac)
            if not isinstance(e, int):
                t_terms.append(mult * e)

        self.n_exact_cuts = 0
        self.n_breaker_cuts = 0
        self.used_approx = False
        for r_ss, r_pairs, r_const, r_facs in rivals:
            r_only = r_pairs - self.tgt_pairs_set
            dead = False
            canon_bools = []
            for a, b in r_only:
                if a not in self.active_set and b not in self.active_set:
                    if (self.base_ids[a], self.base_ids[b]) not in PAIR_CODE_MAP:
                        dead = True
                        break
                else:
                    canon_bools.append(self._ensure_rival_pair(a, b))
            if dead:
                continue

            # Explicit smash cut: force rival invalid!
            if smash_rival is not None and r_ss == smash_rival and canon_bools:
                m.AddBoolOr([cb.Not() for cb in canon_bools])
                self.n_breaker_cuts += 1
                self.used_approx = True
                continue

            # Hybrid speed optimization: for large rival helices (|r_only| >= big_rival_thresh),
            # emit a compact 1-clause helix-breaker (no int21/int22 blowup!).
            if (not exact_all_rivals) and len(r_only) >= big_rival_thresh and canon_bools:
                m.AddBoolOr([cb.Not() for cb in canon_bools])
                self.n_breaker_cuts += 1
                self.used_approx = True
                continue

            # Exact E(T) <= E(R) - 1 cut (strictly defeating gap == 0.0!)
            diff_facs: Dict[tuple, int] = {}
            for fac, cnt in tgt_facs.items():
                d = cnt - r_facs.get(fac, 0)
                if d:
                    diff_facs[fac] = d
            for fac, cnt in r_facs.items():
                if fac not in tgt_facs:
                    diff_facs[fac] = -cnt
            d_const = tgt_const - r_const
            d_terms = []
            for fac, mult in diff_facs.items():
                e = self._encode_factor(fac)
                if isinstance(e, int):
                    d_const += mult * e
                else:
                    d_terms.append(mult * e)

            if not canon_bools:
                if not d_terms:
                    if d_const > -1:
                        m.AddBoolOr([])
                else:
                    m.Add(sum(d_terms) + d_const <= -1)
            else:
                if len(canon_bools) == 1:
                    valid_r = canon_bools[0]
                else:
                    valid_r = m.NewBoolVar(f"vr{self.n_exact_cuts}")
                    for cb in canon_bools:
                        m.AddImplication(valid_r, cb)
                    m.AddBoolOr([cb.Not() for cb in canon_bools] + [valid_r])
                if not d_terms:
                    if d_const > -1:
                        m.Add(valid_r == 0)
                else:
                    m.Add(sum(d_terms) + d_const <= -1).OnlyEnforceIf(valid_r)
            self.n_exact_cuts += 1

        # Objective (anti-slippage + anti-homopolymer prevent GC-bomb rivals!)
        obj_terms = []
        if mode == "hamming":
            for i in self.active:
                obj_terms.append(-80 * self._get_base_is(i, self.base_ids[i]))
            obj_terms.extend(t_terms)
        elif mode == "feas":
            pass
        elif mode == "min_et_safe":
            obj_terms.extend(t_terms)
        elif mode == "jitter":
            obj_terms.extend(t_terms)
            for i in self.active:
                for b in range(4):
                    c = rng.randint(-jitter, jitter) if jitter > 0 else 0
                    if c:
                        obj_terms.append(c * self._get_base_is(i, b))

        if mode != "feas":
            # Soft anti-bulge-slip penalty (prevents bulge bases from pairing with closing partner!)
            if anti_slip_w > 0:
                tgt_pt = pair_table(spec.target)
                for a, b in bulge_slip_pairs(tgt_pt, tgt_pairs):
                    if a in self.active_set or b in self.active_set:
                        ic = self._ensure_rival_pair(a, b)
                        obj_terms.append(anti_slip_w * ic)
            # Soft anti-repeat penalty on consecutive identical bases (stops GGG/CCC slippage!)
            if anti_repeat_w > 0:
                for i in range(spec.n - 1):
                    if i not in self.active_set and (i + 1) not in self.active_set:
                        continue
                    for b in range(4):
                        w = anti_repeat_w * (2 if b in (1, 2) else 1)  # extra penalty on CC/GG
                        if i in self.active_set and (i + 1) in self.active_set:
                            sa = m.NewBoolVar("")
                            bi1 = self._get_base_is(i, b)
                            bi2 = self._get_base_is(i + 1, b)
                            m.AddBoolAnd([bi1, bi2]).OnlyEnforceIf(sa)
                            m.AddBoolOr([bi1.Not(), bi2.Not()]).OnlyEnforceIf(sa.Not())
                            obj_terms.append(w * sa)
                        elif i in self.active_set and self.base_ids[i + 1] == b:
                            obj_terms.append(w * self._get_base_is(i, b))
                        elif (i + 1) in self.active_set and self.base_ids[i] == b:
                            obj_terms.append(w * self._get_base_is(i + 1, b))

        if obj_terms:
            m.Minimize(sum(obj_terms))
        for i in self.active:
            m.AddHint(self.x[i], self.base_ids[i])

    def _get_base_is(self, pos: int, b: int) -> cp_model.IntVar:
        key = (pos, b)
        v = self._base_is.get(key)
        if v is None:
            v = self.model.NewBoolVar(f"b{pos}_{b}")
            self.model.Add(self.x[pos] == b).OnlyEnforceIf(v)
            self.model.Add(self.x[pos] != b).OnlyEnforceIf(v.Not())
            self._base_is[key] = v
        return v

    def _ensure_rival_pair(self, a: int, b: int) -> cp_model.IntVar:
        if a > b:
            a, b = b, a
        key = (a, b)
        ic = self._pair_is_canon.get(key)
        if ic is not None:
            return ic
        m = self.model
        a_act = a in self.active_set
        b_act = b in self.active_set
        ic = m.NewBoolVar(f"ic_{a}_{b}")
        pe = m.NewIntVar(0, 5, f"pr_{a}_{b}")
        self._var_domains[id(pe)] = (0, 1, 2, 3, 4, 5)
        if a_act and b_act:
            raw = m.NewIntVar(0, 6, f"raw_{a}_{b}")
            m.AddAllowedAssignments([self.x[a], self.x[b], raw], PAIR_TABLE_16)
        elif a_act:
            fb = self.base_ids[b]
            rows = [(bi, PAIR_CODE_MAP.get((bi, fb), 6)) for bi in range(4)]
            raw = m.NewIntVar(0, 6, f"raw_{a}_{b}")
            m.AddAllowedAssignments([self.x[a], raw], rows)
        else:
            fa = self.base_ids[a]
            rows = [(bj, PAIR_CODE_MAP.get((fa, bj), 6)) for bj in range(4)]
            raw = m.NewIntVar(0, 6, f"raw_{a}_{b}")
            m.AddAllowedAssignments([self.x[b], raw], rows)
        m.Add(raw != 6).OnlyEnforceIf(ic)
        m.Add(raw == 6).OnlyEnforceIf(ic.Not())
        m.Add(pe == raw).OnlyEnforceIf(ic)
        self._pair_is_canon[key] = ic
        self._pair_canon_var[key] = pe
        return ic

    def _get_canon_pair(self, a: int, b: int, must_be_canon: bool = False):
        rev = a > b
        key = (b, a) if rev else (a, b)
        v = self._pair_canon_var.get(key)
        if v is None:
            i, j = key
            i_act = i in self.active_set
            j_act = j in self.active_set
            if not i_act and not j_act:
                v = PAIR_CODE_MAP[(self.base_ids[i], self.base_ids[j])]
            elif must_be_canon:
                m = self.model
                if i_act and j_act:
                    v = m.NewIntVar(0, 5, f"pt_{i}_{j}")
                    m.AddAllowedAssignments([self.x[i], self.x[j], v], PAIR_TABLE_6)
                    self._var_domains[id(v)] = (0, 1, 2, 3, 4, 5)
                elif i_act:
                    fb = self.base_ids[j]
                    rows = [(bi, PAIR_CODE_MAP[(bi, fb)]) for bi in COMP_MATES[fb]]
                    if len(rows) == 1:
                        m.Add(self.x[i] == rows[0][0])
                        v = rows[0][1]
                    else:
                        dom = tuple(r[1] for r in rows)
                        v = m.NewIntVarFromDomain(cp_model.Domain.FromValues(list(dom)), f"pt_{i}_{j}")
                        m.AddAllowedAssignments([self.x[i], v], rows)
                        self._var_domains[id(v)] = dom
                else:
                    fa = self.base_ids[i]
                    rows = [(bj, PAIR_CODE_MAP[(fa, bj)]) for bj in COMP_MATES[fa]]
                    if len(rows) == 1:
                        m.Add(self.x[j] == rows[0][0])
                        v = rows[0][1]
                    else:
                        dom = tuple(r[1] for r in rows)
                        v = m.NewIntVarFromDomain(cp_model.Domain.FromValues(list(dom)), f"pt_{i}_{j}")
                        m.AddAllowedAssignments([self.x[j], v], rows)
                        self._var_domains[id(v)] = dom
            else:
                self._ensure_rival_pair(i, j)
                v = self._pair_canon_var[key]
            self._pair_canon_var[key] = v
        if not rev:
            return v
        if isinstance(v, int):
            return REV_CODE[v]
        rv = self._pair_rev_cache.get(key)
        if rv is None:
            dom = self._var_domains[id(v)]
            rdom = tuple(REV_CODE[c] for c in dom)
            rv = self.model.NewIntVar(0, 5, f"rev_{key[0]}_{key[1]}")
            self.model.AddAllowedAssignments([v, rv], [(c, REV_CODE[c]) for c in dom])
            self._var_domains[id(rv)] = rdom
            self._pair_rev_cache[key] = rv
        return rv

    def _base_or_const(self, pos: int):
        return self.x[pos] if pos in self.active_set else self.base_ids[pos]

    def _add_quotas(self, tgt_pairs: List[Tuple[int, int]]) -> None:
        sp = self.spec
        if not sp.has_quota:
            return
        m = self.model
        fixed_gc = fixed_gu = fixed_au = 0
        gc_vars, gu_vars, au_vars = [], [], []
        for i, j in tgt_pairs:
            pv = self._tgt_pair_vars[(i, j)]
            if isinstance(pv, int):
                if pv < 2:
                    fixed_gc += 1
                elif pv < 4:
                    fixed_gu += 1
                else:
                    fixed_au += 1
            else:
                if sp.max_gc is not None or sp.min_gc is not None:
                    b = m.NewBoolVar("")
                    m.Add(pv <= 1).OnlyEnforceIf(b)
                    m.Add(pv >= 2).OnlyEnforceIf(b.Not())
                    gc_vars.append(b)
                if sp.min_gu is not None or sp.max_gu is not None:
                    b = m.NewBoolVar("")
                    m.AddLinearConstraint(pv, 2, 3).OnlyEnforceIf(b)
                    m.AddAllowedAssignments([pv], [(0,), (1,), (4,), (5,)]).OnlyEnforceIf(b.Not())
                    gu_vars.append(b)
                if sp.min_au is not None or sp.max_au is not None:
                    b = m.NewBoolVar("")
                    m.Add(pv >= 4).OnlyEnforceIf(b)
                    m.Add(pv <= 3).OnlyEnforceIf(b.Not())
                    au_vars.append(b)
        if sp.max_gc is not None:
            m.Add(sum(gc_vars) <= sp.max_gc - fixed_gc)
        if sp.min_gc is not None:
            m.Add(sum(gc_vars) >= sp.min_gc - fixed_gc)
        if sp.min_gu is not None:
            m.Add(sum(gu_vars) >= sp.min_gu - fixed_gu)
        if sp.max_gu is not None:
            m.Add(sum(gu_vars) <= sp.max_gu - fixed_gu)
        if sp.min_au is not None:
            m.Add(sum(au_vars) >= sp.min_au - fixed_au)
        if sp.max_au is not None:
            m.Add(sum(au_vars) <= sp.max_au - fixed_au)

    def _add_consecutive(self) -> None:
        sp = self.spec
        if not sp.max_consec:
            return
        m = self.model
        for bid, lim in sp.max_consec.items():
            wlen = lim + 1
            for s in range(max(0, sp.n - wlen + 1)):
                act_pos = []
                fix_match = 0
                impossible = False
                for pos in range(s, s + wlen):
                    if pos in self.active_set:
                        act_pos.append(pos)
                    elif self.base_ids[pos] == bid:
                        fix_match += 1
                    else:
                        impossible = True
                        break
                if impossible or not act_pos:
                    continue
                rhs = lim - fix_match
                if rhs < 0:
                    m.AddBoolOr([])
                elif rhs < len(act_pos):
                    m.Add(sum(self._get_base_is(pos, bid) for pos in act_pos) <= rhs)

    def _make_table_var(self, args: list, table_fn):
        var_idx = [k for k, a in enumerate(args) if not isinstance(a, int)]
        if not var_idx:
            return int(table_fn(args))
        domains = [self._var_domains[id(args[k])] for k in var_idx]
        rows = []
        vals_cur = list(args)
        lo = 10**9
        hi = -10**9

        def rec(d_idx: int):
            nonlocal lo, hi
            if d_idx == len(var_idx):
                e = int(table_fn(vals_cur))
                if e < lo:
                    lo = e
                if e > hi:
                    hi = e
                rows.append(tuple(vals_cur[var_idx[k]] for k in range(len(var_idx))) + (e,))
                return
            pos_k = var_idx[d_idx]
            for v in domains[d_idx]:
                vals_cur[pos_k] = v
                rec(d_idx + 1)

        rec(0)
        if lo == hi:
            return lo
        ev = self.model.NewIntVar(lo, hi, "")
        self.model.AddAllowedAssignments([args[k] for k in var_idx] + [ev], rows)
        return ev

    def _encode_special_delta(self, i: int, j: int, loop_map: Dict[Tuple[int, ...], int], kind: str):
        positions = list(range(i, j + 1))
        if all(pos not in self.active_set for pos in positions):
            key = tuple(self.base_ids[pos] for pos in positions)
            te = loop_map.get(key)
            if te is None:
                return 0
            if kind == "tetra" and self.eng.version == 1:
                return te
            t = PAIR_CODE_MAP[(key[0], key[-1])] + 1
            if kind == "tri":
                base_e = self.p["hairpin"][3] + (self.p["TerminalAU"] if t > 2 else 0)
            elif kind == "tetra":
                base_e = self.p["hairpin"][4] + self.p["mismatchH"][t][BIDX[key[1]]][BIDX[key[-2]]]
            else:
                base_e = self.p["hairpin"][6] + self.p["mismatchH"][t][BIDX[key[1]]][BIDX[key[-2]]]
            return te - base_e

        terms = []
        m = self.model
        for seq_tup, te in loop_map.items():
            compat = True
            conds = []
            for off, pos in enumerate(positions):
                want = seq_tup[off]
                if pos not in self.active_set:
                    if self.base_ids[pos] != want:
                        compat = False
                        break
                else:
                    conds.append(self._get_base_is(pos, want))
            if not compat:
                continue
            if kind == "tetra" and self.eng.version == 1:
                delta = te
            else:
                t = PAIR_CODE_MAP[(seq_tup[0], seq_tup[-1])] + 1
                if kind == "tri":
                    base_e = self.p["hairpin"][3] + (self.p["TerminalAU"] if t > 2 else 0)
                elif kind == "tetra":
                    base_e = self.p["hairpin"][4] + self.p["mismatchH"][t][BIDX[seq_tup[1]]][BIDX[seq_tup[-2]]]
                else:
                    base_e = self.p["hairpin"][6] + self.p["mismatchH"][t][BIDX[seq_tup[1]]][BIDX[seq_tup[-2]]]
                delta = te - base_e
            if delta == 0:
                continue
            if not conds:
                terms.append(delta)
            elif len(conds) == 1:
                terms.append(delta * conds[0])
            else:
                hit = m.NewBoolVar("")
                m.AddBoolAnd(conds).OnlyEnforceIf(hit)
                m.AddBoolOr([c.Not() for c in conds] + [hit])
                terms.append(delta * hit)
        return sum(terms) if terms else 0

    def _encode_factor(self, fac: tuple):
        cached = self._fac_cache.get(fac)
        if cached is not None:
            return cached
        p = self.p
        kind = fac[0]
        if kind == "stack":
            _, i, j, pp, qq = fac
            res = self._make_table_var([self._get_canon_pair(i, j), self._get_canon_pair(qq, pp)],
                                       lambda a: p["stack"][a[0] + 1][a[1] + 1])
        elif kind == "bulge1":
            _, i, j, pp, qq = fac
            b1 = p["bulge"][1]
            res = self._make_table_var([self._get_canon_pair(i, j), self._get_canon_pair(qq, pp)],
                                       lambda a: b1 + p["stack"][a[0] + 1][a[1] + 1])
        elif kind == "v1_tau":
            _, a, b = fac
            tau = p["TerminalAU"]
            res = self._make_table_var([self._get_canon_pair(a, b)], lambda x: tau if x[0] >= 2 else 0)
        elif kind == "v1_mlin":
            _, a, b = fac
            ml = p["MLintern"]
            res = self._make_table_var([self._get_canon_pair(a, b)], lambda x: ml[x[0] + 1])
        elif kind == "v1_d3":
            _, a, b, pos = fac
            d3 = p["dangle3"]
            res = self._make_table_var([self._get_canon_pair(a, b), self._base_or_const(pos)],
                                       lambda x: d3[x[0] + 1][BIDX[x[1]]])
        elif kind == "v1_d5":
            _, a, b, pos = fac
            d5 = p["dangle5"]
            res = self._make_table_var([self._get_canon_pair(a, b), self._base_or_const(pos)],
                                       lambda x: d5[x[0] + 1][BIDX[x[1]]])
        elif kind == "v1_gap1":
            _, a1, b1, a2, b2, pos = fac
            d3, d5 = p["dangle3"], p["dangle5"]
            res = self._make_table_var(
                [self._get_canon_pair(a1, b1), self._get_canon_pair(a2, b2), self._base_or_const(pos)],
                lambda x: min(d3[x[0] + 1][BIDX[x[2]]], d5[x[1] + 1][BIDX[x[2]]]),
            )
        elif kind == "v2_stem":
            _, ext, a, b, s5, s3 = fac
            v1 = self._get_canon_pair(a, b)
            tau, ml = p["TerminalAU"], p["MLintern"]
            if s5 >= 0 and s3 >= 0:
                tbl = p["mismatchExt"] if ext else p["mismatchM"]
                res = self._make_table_var(
                    [v1, self._base_or_const(s5), self._base_or_const(s3)],
                    lambda x: (tau if x[0] >= 2 else 0) + (0 if ext else ml[x[0] + 1]) + tbl[x[0] + 1][BIDX[x[1]]][BIDX[x[2]]],
                )
            elif s5 >= 0:
                d5 = p["dangle5"]
                res = self._make_table_var(
                    [v1, self._base_or_const(s5)],
                    lambda x: (tau if x[0] >= 2 else 0) + (0 if ext else ml[x[0] + 1]) + d5[x[0] + 1][BIDX[x[1]]],
                )
            elif s3 >= 0:
                d3 = p["dangle3"]
                res = self._make_table_var(
                    [v1, self._base_or_const(s3)],
                    lambda x: (tau if x[0] >= 2 else 0) + (0 if ext else ml[x[0] + 1]) + d3[x[0] + 1][BIDX[x[1]]],
                )
            else:
                res = self._make_table_var([v1], lambda x: (tau if x[0] >= 2 else 0) + (0 if ext else ml[x[0] + 1]))
        elif kind == "hp_tri_base":
            _, i, j = fac
            h3, tau = p["hairpin"][3], p["TerminalAU"]
            res = self._make_table_var([self._get_canon_pair(i, j)], lambda x: h3 + (tau if x[0] >= 2 else 0))
        elif kind == "hp_tri_delta":
            res = self._encode_special_delta(fac[1], fac[2], p["triloops"], "tri")
        elif kind == "hp_mm":
            _, i, j, sz, s1, s2 = fac
            base_e = self.eng.extrap("hairpin", sz)
            mmh = p["mismatchH"]
            res = self._make_table_var(
                [self._get_canon_pair(i, j), self._base_or_const(s1), self._base_or_const(s2)],
                lambda x: base_e + mmh[x[0] + 1][BIDX[x[1]]][BIDX[x[2]]],
            )
        elif kind == "hp_tetra_delta":
            res = self._encode_special_delta(fac[1], fac[2], p["tetraloops"], "tetra")
        elif kind == "hp_hexa_delta":
            res = self._encode_special_delta(fac[1], fac[2], p["hexaloops"], "hexa")
        elif kind == "int11":
            _, i, j, pp, qq, si1, sj1 = fac
            tbl = p["int11"]
            res = self._make_table_var(
                [self._get_canon_pair(i, j), self._get_canon_pair(qq, pp),
                 self._base_or_const(si1), self._base_or_const(sj1)],
                lambda x: tbl[x[0] + 1][x[1] + 1][BIDX[x[2]]][BIDX[x[3]]],
            )
        elif kind == "int21":
            _, a, b, c, d, s1, s2, s3 = fac
            tbl = p["int21"]
            res = self._make_table_var(
                [self._get_canon_pair(a, b), self._get_canon_pair(c, d),
                 self._base_or_const(s1), self._base_or_const(s2), self._base_or_const(s3)],
                lambda x: tbl[x[0] + 1][x[1] + 1][BIDX[x[2]]][BIDX[x[3]]][BIDX[x[4]]],
            )
        elif kind == "int22":
            _, i, j, pp, qq, si1, sp1, sq1, sj1 = fac
            tbl = p["int22"]
            res = self._make_table_var(
                [self._get_canon_pair(i, j), self._get_canon_pair(qq, pp),
                 self._base_or_const(si1), self._base_or_const(sp1),
                 self._base_or_const(sq1), self._base_or_const(sj1)],
                lambda x: tbl[x[0] + 1][x[1] + 1][BIDX[x[2]]][BIDX[x[3]]][BIDX[x[4]]][BIDX[x[5]]],
            )
        elif kind == "mm_i":
            _, mkind, a, b, s1, s2 = fac
            tbl = p["mismatchI"] if mkind == "I" else (p["mismatch1nI"] if mkind == "1nI" else p["mismatch23I"])
            res = self._make_table_var(
                [self._get_canon_pair(a, b), self._base_or_const(s1), self._base_or_const(s2)],
                lambda x: tbl[x[0] + 1][BIDX[x[1]]][BIDX[x[2]]],
            )
        else:
            raise ValueError(f"unknown factor {fac!r}")
        self._fac_cache[fac] = res
        return res

    def solve(self, timeout_s: float, seed: int) -> Tuple[Optional[str], str]:
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.max_time_in_seconds = max(0.05, float(timeout_s))
        solver.parameters.random_seed = int(seed) & 0x7FFFFFFF
        status = solver.Solve(self.model)
        sname = solver.StatusName(status)
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            out = list(self.base_ids)
            for i in self.active:
                out[i] = int(solver.Value(self.x[i]))
            return "".join(ID_TO_BASE[b] for b in out), sname
        return None, sname


# ---------------------------------------------------------------------------
# Coupled-Motif Block Selection & Defect Clustering
# ---------------------------------------------------------------------------
def _positions_in_loops_touching(pos_seed: Set[int], tgt_facs: Counter) -> Set[int]:
    out = set(pos_seed)
    for fac in tgt_facs:
        fps = factor_positions(fac)
        if any(p in pos_seed for p in fps):
            out.update(fps)
    return out


def _defect_components(tgt_pairs: Set[Tuple[int, int]], pred_pairs: Set[Tuple[int, int]],
                       tgt_pt: Sequence[int]) -> List[Set[int]]:
    diff_pairs = tgt_pairs ^ pred_pairs
    if not diff_pairs:
        return []
    pos_list = sorted({x for a, b in diff_pairs for x in (a, b)})
    parent = {x: x for x in pos_list}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for a, b in diff_pairs:
        union(a, b)
    for k in range(len(pos_list) - 1):
        if pos_list[k + 1] - pos_list[k] <= 3:
            union(pos_list[k], pos_list[k + 1])
    for x in pos_list:
        y = tgt_pt[x]
        if y in parent:
            union(x, y)
    comps: Dict[int, Set[int]] = defaultdict(set)
    for x in pos_list:
        comps[find(x)].add(x)
    return sorted(comps.values(), key=len)


def _select_coupled_block(
    spec: PuzzleSpec,
    tgt_pt: Sequence[int],
    tgt_pairs: Set[Tuple[int, int]],
    tgt_facs: Counter,
    pred_pairs: Set[Tuple[int, int]],
    extra_rivals: List[Set[Tuple[int, int]]],
    shell: int,
    max_vars: int,
    comp_seed: Optional[Set[int]] = None,
    add_donors: bool = False,
    base_seq: str = "",
) -> List[int]:
    if comp_seed is not None:
        core = set(comp_seed)
    else:
        diff_pairs = tgt_pairs ^ pred_pairs
        core = {x for a, b in diff_pairs for x in (a, b)}
    if not core:
        core = {i for i in range(spec.n) if i not in spec.locked}

    expanded = set(core)
    for i, j in tgt_pairs:
        if (i in expanded or j in expanded) and is_lone_pair(tgt_pt, i, j):
            expanded.add(i)
            expanded.add(j)
            for d in (-1, 1):
                for p0 in (i + d, j + d):
                    if 0 <= p0 < spec.n:
                        expanded.add(p0)

    for s in range(shell + 1):
        nxt = _positions_in_loops_touching(expanded, tgt_facs)
        if s >= 1:
            for r_ps in extra_rivals:
                for a, b in (r_ps - tgt_pairs):
                    if a in nxt or b in nxt:
                        nxt.add(a)
                        nxt.add(b)
        if len(nxt - set(spec.locked)) <= max_vars:
            expanded = nxt
        else:
            prio = sorted(
                nxt - set(spec.locked),
                key=lambda x: (
                    0 if x in core else (1 if x in expanded else 2),
                    min(abs(x - c) for c in core),
                ),
            )
            expanded = set(prio[:max_vars])
            break

    block = {x for x in expanded if x not in spec.locked}
    if add_donors and spec.has_quota and base_seq:
        def is_safe_interior(i: int, j: int) -> bool:
            if i in block or j in block or i in spec.locked or j in spec.locked:
                return False
            return (i > 0 and j + 1 < spec.n and tgt_pt[i - 1] == j + 1 and
                    i + 1 < j - 1 and tgt_pt[i + 1] == j - 1)
        gc_d, au_d, gu_d = [], [], []
        for i, j in sorted(tgt_pairs):
            if not is_safe_interior(i, j):
                continue
            c = PAIR_STR_TO_CODE.get(base_seq[i] + base_seq[j], -1)
            dist = min(abs(i - x) for x in block) if block else 0
            if c in GC_CODES:
                gc_d.append((dist, i, j))
            elif c in AU_CODES:
                au_d.append((dist, i, j))
            elif c in GU_CODES:
                gu_d.append((dist, i, j))
        for lst, k in ((gc_d, 2), (au_d, 1), (gu_d, 1)):
            lst.sort(reverse=True)
            for _, di, dj in lst[:k]:
                block.add(di)
                block.add(dj)
    return sorted(block)


# ---------------------------------------------------------------------------
# Quota-aware diverse anti-repeat seed generator
# ---------------------------------------------------------------------------
def _make_initial_seed(spec: PuzzleSpec, tgt_pairs: List[Tuple[int, int]],
                       tgt_pt: Sequence[int], rng: random.Random,
                       variant: int = 0) -> str:
    n = spec.n
    seq = [ID_TO_BASE[spec.locked[i]] if i in spec.locked else "A" for i in range(n)]
    free_pairs = [(i, j) for i, j in tgt_pairs if not (i in spec.locked and j in spec.locked)]

    def pair_prio(pr):
        i, j = pr
        lp = 1 if is_lone_pair(tgt_pt, i, j) else 0
        tri = 1 if (j - i - 1 == 3) else 0
        hl = 1 if (i in spec.locked or j in spec.locked) else 0
        end_p = 1 if (i == 0 or j == n - 1 or tgt_pt[i + 1] != j - 1 or (i > 0 and tgt_pt[i - 1] != j + 1)) else 0
        return (-hl, -lp, -tri, -end_p, i)

    ordered = sorted(free_pairs, key=pair_prio)
    n_gc = n_gu = n_au = 0
    for i, j in tgt_pairs:
        if i in spec.locked and j in spec.locked:
            c = PAIR_STR_TO_CODE.get(seq[i] + seq[j], -1)
            if c in GC_CODES:
                n_gc += 1
            elif c in GU_CODES:
                n_gu += 1
            elif c in AU_CODES:
                n_au += 1

    need_gu = max(0, (spec.min_gu or 0) - n_gu)
    need_au = max(0, (spec.min_au or 0) - n_au)
    max_gc = spec.max_gc if spec.max_gc is not None else len(tgt_pairs)
    assigned: Set[Tuple[int, int]] = set()

    # Half-locked pairs first
    for i, j in ordered:
        li, lj = i in spec.locked, j in spec.locked
        if li and lj:
            assigned.add((i, j))
            continue
        if li or lj:
            lk_b = BASE_TO_ID[seq[i if li else j]]
            mates = COMP_MATES[lk_b]
            cands = [(PAIR_CODE_MAP[(lk_b, m) if li else (m, lk_b)], m) for m in mates]
            cands.sort(key=lambda x: (0 if (x[0] < 2 and n_gc < max_gc) else (1 if x[0] >= 4 else 2)))
            code, pick = cands[0]
            seq[j if li else i] = ID_TO_BASE[pick]
            if code < 2:
                n_gc += 1
            elif code < 4:
                n_gu += 1
            else:
                n_au += 1
            assigned.add((i, j))

    # Reserve strictly interior pairs for GU & AU quotas
    interior = [pr for pr in tgt_pairs if pr not in assigned and not is_lone_pair(tgt_pt, pr[0], pr[1])]
    rng.shuffle(interior)
    interior.sort(key=lambda pr: (
        0 if (pr[0] > 0 and pr[1] + 1 < n and tgt_pt[pr[0] - 1] == pr[1] + 1 and
              pr[0] + 1 < pr[1] - 1 and tgt_pt[pr[0] + 1] == pr[1] - 1) else 1,
        rng.random(),
    ))
    for pr in interior:
        if need_gu > 0:
            seq[pr[0]], seq[pr[1]] = ("G", "U") if rng.random() < 0.5 else ("U", "G")
            need_gu -= 1
            n_gu += 1
            assigned.add(pr)
        elif need_au > 0:
            seq[pr[0]], seq[pr[1]] = ("A", "U") if rng.random() < 0.5 else ("U", "A")
            need_au -= 1
            n_au += 1
            assigned.add(pr)

    # Alternate GC / CG (avoiding homopolymers!) along stems; occasional AU on interior stems
    for idx, pr in enumerate(ordered):
        if pr in assigned:
            continue
        i, j = pr
        use_gc = (n_gc < max_gc)
        if use_gc and variant >= 2 and not is_lone_pair(tgt_pt, i, j) and rng.random() < 0.25:
            use_gc = False
        if use_gc:
            # Flip polarity relative to outer stacked neighbor to break GGG/CCC runs!
            if i + 1 < j - 1 and (i + 1, j - 1) in assigned and seq[i + 1] in ("G", "C"):
                if rng.random() < 0.8:
                    seq[i], seq[j] = ("C", "G") if seq[i + 1] == "G" else ("G", "C")
                else:
                    seq[i], seq[j] = ("G", "C") if seq[i + 1] == "G" else ("C", "G")
            else:
                seq[i], seq[j] = ("G", "C") if (idx + variant + rng.randrange(2)) % 2 == 0 else ("C", "G")
            n_gc += 1
        elif need_au > 0:
            seq[i], seq[j] = ("A", "U") if rng.random() < 0.5 else ("U", "A")
            need_au -= 1
            n_au += 1
        elif need_gu > 0:
            seq[i], seq[j] = ("G", "U") if rng.random() < 0.5 else ("U", "G")
            need_gu -= 1
            n_gu += 1
        else:
            seq[i], seq[j] = ("A", "U") if rng.random() < 0.5 else ("U", "A")
            n_au += 1

    # Tetraloop & interior-loop thermodynamic boosting:
    # - GNRA (GAAA) / UNCG (UUCG) on 4-nt hairpins
    # - G-G mismatch in 1x1 loops closed by GC/CG (-2.1 kcal/mol in V1 / -2.2 in V2!)
    # - Non-canonical bulge bases on 1-nt bulges (prevents bulge-slip!)
    for i, j in tgt_pairs:
        if j - i - 1 == 4 and all(p not in spec.locked for p in range(i + 1, j)):
            if seq[i] == "C" and seq[j] == "G" and variant % 2 == 1:
                seq[i + 1 : j] = list("UUCG")
            elif seq[i] == "G" and seq[j] == "C" and rng.random() < 0.6:
                seq[i + 1 : j] = list("GAAA")
            else:
                for p in range(i + 1, j):
                    seq[p] = "A"
        elif j - i - 1 >= 5:
            for p in range(i + 1, j):
                if tgt_pt[p] < 0 and p not in spec.locked:
                    seq[p] = "A"
    # Boost 1x1 loops with G-G or A-G (respecting CONSECUTIVE_G and locks)
    if 2 not in spec.max_consec:
        for i, j in tgt_pairs:
            if i + 2 < j - 2 and tgt_pt[i + 2] == j - 2 and tgt_pt[i + 1] < 0 and tgt_pt[j - 1] < 0:
                if (i + 1) not in spec.locked and (j - 1) not in spec.locked:
                    if variant % 3 == 0:
                        seq[i + 1], seq[j - 1] = "G", "G"
                    elif variant % 3 == 1:
                        seq[i + 1], seq[j - 1] = "G", "A"
            # 1x2 loop boost: A/G-A or A/G-G (int21 best entries!)
            if i + 2 < j - 3 and tgt_pt[i + 2] == j - 3 and tgt_pt[i + 1] < 0 and tgt_pt[j - 1] < 0 and tgt_pt[j - 2] < 0:
                if (i + 1) not in spec.locked and (j - 1) not in spec.locked and (j - 2) not in spec.locked:
                    if variant % 2 == 0:
                        seq[i + 1], seq[j - 1], seq[j - 2] = "G", "G", "A"
                    else:
                        seq[i + 1], seq[j - 1], seq[j - 2] = "A", "A", "G"
            if i + 3 < j - 2 and tgt_pt[i + 3] == j - 2 and tgt_pt[i + 1] < 0 and tgt_pt[i + 2] < 0 and tgt_pt[j - 1] < 0:
                if (i + 1) not in spec.locked and (i + 2) not in spec.locked and (j - 1) not in spec.locked:
                    if variant % 2 == 0:
                        seq[i + 1], seq[i + 2], seq[j - 1] = "G", "A", "G"
                    else:
                        seq[i + 1], seq[i + 2], seq[j - 1] = "A", "G", "A"

    # Anti-bulge-slip check on 1-nt bulges (ensure unpaired bulge base cannot pair with closing base!)
    for i, j in tgt_pairs:
        if i + 2 < j - 1 and tgt_pt[i + 2] == j - 1 and tgt_pt[i + 1] < 0 and (i + 1) not in spec.locked:
            bad_m = set(COMP_MATES[BASE_TO_ID[seq[j]]])
            if BASE_TO_ID[seq[i + 1]] in bad_m:
                opts = [ID_TO_BASE[b] for b in range(4) if b not in bad_m and b not in spec.max_consec]
                if opts:
                    seq[i + 1] = opts[0]
        if i + 1 < j - 2 and tgt_pt[i + 1] == j - 2 and tgt_pt[j - 1] < 0 and (j - 1) not in spec.locked:
            bad_m = set(COMP_MATES[BASE_TO_ID[seq[i]]])
            if BASE_TO_ID[seq[j - 1]] in bad_m:
                opts = [ID_TO_BASE[b] for b in range(4) if b not in bad_m and b not in spec.max_consec]
                if opts:
                    seq[j - 1] = opts[0]

    # Respect unpaired bases: mostly A (lowest pairing propensity), or alternating A/U/C if CONSECUTIVE_A
    for i in range(n):
        if tgt_pt[i] >= 0 or i in spec.locked:
            continue
        if 0 in spec.max_consec and seq[i] == "A":
            seq[i] = ("A", "U", "C")[i % 3]
        elif variant % 3 == 2 and rng.random() < 0.15 and seq[i] == "A":
            seq[i] = "U"
    return "".join(seq)


# ---------------------------------------------------------------------------
# Main Driver combining Layer 1 (Exact Local BnB), Layer 2 (Hybrid CP-SAT),
# and Layer 3 (Anti-Slippage SA Basin-Hopper -> Exact BnB)
# ---------------------------------------------------------------------------
def solve_motif_cegar(
    row: dict,
    init_seq: Optional[str] = None,
    seconds: float = 30.0,
    seed: int = 0,
    global_thresh: int = 55,
    max_block: int = 32,
    use_subopt: bool = False,
    ddg_clamps: int = 4,
    verbose: bool = False,
) -> dict:
    t0 = time.monotonic()
    deadline = t0 + max(0.5, float(seconds))
    spec = parse_puzzle_row(row)
    pid = spec.puzzle_id
    if spec.unsupported_reason:
        return {
            "puzzle_id": pid, "folder": spec.folder, "solved": False,
            "bp": None, "gap": None, "iters": 0, "folds": 0, "elapsed_s": 0.0,
            "reasons": [spec.unsupported_reason], "sequence": "", "mode": "unsupported",
        }

    eng = ViennaEngine(spec.version)
    try:
        tgt_pt = pair_table(spec.target)
        tgt_pairs_set = {(i, j) for i, j in enumerate(tgt_pt) if j > i}
        tgt_pairs = sorted(tgt_pairs_set)
        tgt_const, tgt_facs = decompose_structure(spec.target, eng, spec.site_loop, spec.bonus_dcal)
        rng = random.Random(seed)

        rivals_map: Dict[str, Tuple[str, Set[Tuple[int, int]], int, Counter]] = {}
        rival_cache: Dict[str, Tuple[Set[Tuple[int, int]], int, Counter]] = {}
        seen_seqs: Set[str] = set()
        tested_bnb_keys: Set[Tuple[str, str]] = set()
        iters = 0
        bnb_calls = 0
        best_seq = ""
        best_key = (999999, 999999999)
        best_bp = 999999
        best_gap_dcal = 999999999
        best_reasons: List[str] = []
        best_pred = ""

        def register_rival(ss: str) -> None:
            if ss == spec.target or ss in rivals_map:
                return
            rc, rf = decompose_structure(ss, eng, spec.site_loop, spec.bonus_dcal)
            ps = pairs_set(ss)
            rivals_map[ss] = (ss, ps, rc, rf)
            rival_cache[ss] = (ps, rc, rf)

        def eval_cand(cand: str) -> Tuple[bool, int, int, str, List[str]]:
            nonlocal best_seq, best_key, best_bp, best_gap_dcal, best_reasons, best_pred
            c_reasons = check_constraints(spec, cand, tgt_pairs)
            if any(r.startswith("noncanon=") or r.startswith("lock@") for r in c_reasons):
                return False, 999999, 999999999, "", c_reasons
            pred, mfe_dcal = eng.fold(cand, spec.site_loop, spec.bonus_dcal)
            et_dcal = eng.energy_dcal(cand, spec.target, spec.site_loop, spec.bonus_dcal)
            gap_dcal = max(0, et_dcal - mfe_dcal)
            p_pairs = pairs_set(pred)
            bp = len(tgt_pairs_set ^ p_pairs)
            if pred != spec.target:
                register_rival(pred)
                reasons = list(c_reasons) + [f"SHAPE,0: pred != target (bp={bp}, gap={gap_dcal/100:.2f})"]
            else:
                reasons = list(c_reasons)
            viol_pen = len(c_reasons) * 10
            key = (bp + viol_pen, gap_dcal)
            if key < best_key:
                best_key = key
                best_seq = cand
                best_bp = bp
                best_gap_dcal = gap_dcal
                best_reasons = reasons
                best_pred = pred
            solved = (pred == spec.target and not c_reasons)
            return solved, bp, gap_dcal, pred, reasons

        def make_result(solved_seq: str, mode_name: str) -> dict:
            # Final authoritative self-check (zero-FP gate)
            c_r = check_constraints(spec, solved_seq, tgt_pairs)
            pr, _ = eng.fold(solved_seq, spec.site_loop, spec.bonus_dcal)
            assert pr == spec.target and not c_r, f"Internal FP guard caught mismatch: {c_r}"
            return {
                "puzzle_id": pid, "folder": spec.folder, "solved": True,
                "bp": 0, "gap": 0.0, "iters": iters, "bnb_calls": bnb_calls,
                "folds": eng.fold_count, "elapsed_s": round(time.monotonic() - t0, 3),
                "reasons": [], "sequence": solved_seq, "mode": mode_name,
                "rivals": len(rivals_map),
            }

        def try_bnb_on_seed(sq: str, pr: str, budget_s: float, max_folds: int = 250,
                            do_expand: bool = True, try_tie: bool = True) -> Optional[str]:
            nonlocal bnb_calls
            if pr == spec.target or not pr:
                return None
            bkey = (sq, pr)
            if bkey in tested_bnb_keys:
                return None
            tested_bnb_keys.add(bkey)
            bnb_calls += 1
            dl = min(deadline, time.monotonic() + budget_s)
            # First pass: strictly beat rivals (E(T) <= E(R) - 1 dcal/mol)
            sol, nf, top_r, nb = _exact_local_bnb(
                spec, eng, sq, tgt_pt, tgt_pairs, tgt_pairs_set, tgt_const, tgt_facs,
                pr, rival_cache, dl, max_space=200000, max_folds=max_folds, cut_slack=-1,
            )
            if sol:
                return sol
            # If full diff exceeded max_space (e.g. bp>=2 separate lone pairs or multiloop-wrapping rival),
            # try each defect component separately (and bare missing/extra + +-1 neighbors)!
            if nf == 0 and nb == 0 and time.monotonic() < dl - 0.05:
                if pr not in rival_cache:
                    rc2, rf2 = decompose_structure(pr, eng, spec.site_loop, spec.bonus_dcal)
                    rival_cache[pr] = (pairs_set(pr), rc2, rf2)
                pr_ps = rival_cache[pr][0]
                comps = _defect_components(tgt_pairs_set, pr_ps, tgt_pt)
                for comp in comps[:4]:
                    if time.monotonic() >= dl - 0.03:
                        break
                    focus = set(comp)
                    for x in list(comp):
                        for d in (-1, 1):
                            if 0 <= x + d < spec.n:
                                focus.add(x + d)
                    if len(focus) > 10:
                        focus = set(sorted(comp)[:8])
                    sol_c, _, _, _ = _exact_local_bnb(
                        spec, eng, sq, tgt_pt, tgt_pairs, tgt_pairs_set, tgt_const, tgt_facs,
                        pr, rival_cache, dl, max_space=200000, max_folds=max(60, max_folds // 2),
                        cut_slack=-1, only_pos=focus,
                    )
                    if sol_c:
                        return sol_c
            if do_expand and top_r and time.monotonic() < dl - 0.05:
                if pr not in rival_cache:
                    rc2, rf2 = decompose_structure(pr, eng, spec.site_loop, spec.bonus_dcal)
                    rival_cache[pr] = (pairs_set(pr), rc2, rf2)
                base_diff_ps = tgt_pairs_set ^ rival_cache[pr][0]
                base_pos = {x for a, b in base_diff_ps for x in (a, b)}
                extra_pos: Set[int] = set()
                for tr_ss, _ in top_r[:3]:
                    tr_ps = pairs_set(tr_ss)
                    for a, b in (tr_ps - tgt_pairs_set):
                        if a in base_pos or b in base_pos:
                            extra_pos.add(a)
                            extra_pos.add(b)
                            if len(extra_pos) >= 4:
                                break
                    if len(extra_pos) >= 4:
                        break
                if extra_pos:
                    sol2, _, _, _ = _exact_local_bnb(
                        spec, eng, sq, tgt_pt, tgt_pairs, tgt_pairs_set, tgt_const, tgt_facs,
                        pr, rival_cache, dl, extra_pos=sorted(extra_pos),
                        max_space=250000, max_folds=max_folds,
                        extra_rivals_filter=[tr for tr, _ in top_r[:5]], cut_slack=-1,
                    )
                    if sol2:
                        return sol2
            # Optional exact tie-break check (E(T) == E(R) where Vienna traceback picks target!)
            if try_tie and time.monotonic() < dl - 0.03:
                sol_t, _, _, _ = _exact_local_bnb(
                    spec, eng, sq, tgt_pt, tgt_pairs, tgt_pairs_set, tgt_const, tgt_facs,
                    pr, rival_cache, dl, max_space=150000, max_folds=max(40, max_folds // 3),
                    cut_slack=0,
                )
                if sol_t:
                    return sol_t
            return None

        # Evaluate init_seq (or build initial diverse seed)
        if init_seq:
            seed_seq = init_seq.strip().upper().replace("T", "U")
            if len(seed_seq) == spec.n:
                sl = list(seed_seq)
                for i, bid in spec.locked.items():
                    sl[i] = ID_TO_BASE[bid]
                seed_seq = "".join(sl)
        else:
            seed_seq = _make_initial_seed(spec, tgt_pairs, tgt_pt, rng, variant=0)

        if len(seed_seq) == spec.n:
            ok, bp, gd, pred, _ = eval_cand(seed_seq)
            seen_seqs.add(seed_seq)
            if ok:
                return make_result(seed_seq, "init_already_solved")
        if not best_seq:
            seed_seq = _make_initial_seed(spec, tgt_pairs, tgt_pt, rng, variant=0)
            ok, bp, gd, pred, _ = eval_cand(seed_seq)
            seen_seqs.add(seed_seq)
            if ok:
                return make_result(seed_seq, "seed_solved")

        # Stage 1b: Component-wise 1-nt & 1-pair exhaustive polish on bp <= 5 seeds
        # (Wait: runs in ~20ms for L<=300 and catches any missing-pair/dangle/bulge fix!)
        if best_bp <= 5 and time.monotonic() < deadline - 0.2:
            cur_pr_ps = pairs_set(best_pred) if best_pred else set()
            diff_ps = tgt_pairs_set ^ cur_pr_ps
            # Target positions: diff pairs +/- 2
            cand_pos = sorted({x + d for a, b in diff_ps for x in (a, b) for d in (-2, -1, 0, 1, 2) if 0 <= x + d < spec.n and x + d not in spec.locked})
            cur_ids = [BASE_TO_ID[c] for c in best_seq]
            seen_pairs: Set[Tuple[int, int]] = set()
            for p0 in cand_pos:
                if time.monotonic() >= deadline - 0.15:
                    break
                q0 = tgt_pt[p0]
                if q0 < 0:
                    orig = cur_ids[p0]
                    for b in range(4):
                        if b == orig:
                            continue
                        cur_ids[p0] = b
                        cs = "".join(ID_TO_BASE[x] for x in cur_ids)
                        if not check_constraints_ids(spec, cur_ids, tgt_pairs):
                            pr2, m2 = eng.fold(cs, spec.site_loop, spec.bonus_dcal)
                            if pr2 == spec.target:
                                return make_result(cs, "local_1nt_polish")
                            et2 = eng.energy_dcal(cs, spec.target, spec.site_loop, spec.bonus_dcal)
                            bp2 = len(tgt_pairs_set ^ pairs_set(pr2))
                            k2 = (bp2, max(0, et2 - m2))
                            if k2 < best_key:
                                best_key = k2
                                best_seq, best_bp, best_gap_dcal, best_pred = cs, bp2, max(0, et2 - m2), pr2
                    cur_ids[p0] = orig
                elif q0 not in spec.locked:
                    pr_k = (p0, q0) if p0 < q0 else (q0, p0)
                    if pr_k in seen_pairs:
                        continue
                    seen_pairs.add(pr_k)
                    oi, oj = cur_ids[pr_k[0]], cur_ids[pr_k[1]]
                    for bi, bj in PAIRS_BY_CODE:
                        if bi == oi and bj == oj:
                            continue
                        cur_ids[pr_k[0]], cur_ids[pr_k[1]] = bi, bj
                        cs = "".join(ID_TO_BASE[x] for x in cur_ids)
                        if not check_constraints_ids(spec, cur_ids, tgt_pairs):
                            pr2, m2 = eng.fold(cs, spec.site_loop, spec.bonus_dcal)
                            if pr2 == spec.target:
                                return make_result(cs, "local_1pair_polish")
                            et2 = eng.energy_dcal(cs, spec.target, spec.site_loop, spec.bonus_dcal)
                            bp2 = len(tgt_pairs_set ^ pairs_set(pr2))
                            k2 = (bp2, max(0, et2 - m2))
                            if k2 < best_key:
                                best_key = k2
                                best_seq, best_bp, best_gap_dcal, best_pred = cs, bp2, max(0, et2 - m2), pr2
                    cur_ids[pr_k[0]], cur_ids[pr_k[1]] = oi, oj

        # ------------------------------------------------------------------
        # Phase 1: Exact Local Coupled-Motif BnB on initial near-miss seed
        # ------------------------------------------------------------------
        if best_bp <= 3 and time.monotonic() < deadline - 0.3:
            sol = try_bnb_on_seed(best_seq, best_pred, budget_s=min(2.5, (deadline - time.monotonic()) * 0.35), max_folds=600)
            if sol:
                return make_result(sol, "exact_local_bnb")
            if verbose:
                print(f"  [bnb] initial bp={best_bp} gap={best_gap_dcal/100:.2f} -> 0 solves in {time.monotonic()-t0:.2f}s", file=sys.stderr, flush=True)

        # ------------------------------------------------------------------
        # Phase 1c: Exact min-ddG Non-Slip Clamp-and-Gap-Repair (for bp=1..2)
        #   Solves argmin_{dpos} (E(T) - E(R_0)) subject to E(T) <= E(R_0) - 1
        #   and hard non-slip constraints on 1-nt bulges (unlike min E(T), this
        #   discovers weak-inner-pair / negative-design motifs such as AU/GU or
        #   16=U bulge flanking). Hard-clamps dpos while SA minimizes gap = E(T)-MFE
        #   outside dpos to break collateral rival helices without falling back
        #   into the broken bp=1 basin.
        # ------------------------------------------------------------------
        def run_min_ddg_clamp_repair(sq: str, pr: str, budget_s: float) -> Optional[str]:
            nonlocal best_seq, best_key, best_bp, best_gap_dcal, best_reasons, best_pred
            if not pr or pr == spec.target or ddg_clamps <= 0:
                return None
            dl_cr = min(deadline - 0.2, time.monotonic() + budget_s)
            if time.monotonic() >= dl_cr:
                return None
            if pr not in rival_cache:
                rc0, rf0 = decompose_structure(pr, eng, spec.site_loop, spec.bonus_dcal)
                rival_cache[pr] = (pairs_set(pr), rc0, rf0)
            r_ps0, r_const0, r_facs0 = rival_cache[pr]
            diff_keys = [f for f in (set(tgt_facs) | set(r_facs0)) if tgt_facs.get(f, 0) != r_facs0.get(f, 0)]
            dpos_set = ({x for f in diff_keys for x in factor_positions(f)}) - set(spec.locked)
            if not dpos_set or len(dpos_set) > 20:
                return None
            dpos = sorted(dpos_set)
            base_ids = [BASE_TO_ID[c] for c in sq]
            bslips = bulge_slip_pairs(tgt_pt, tgt_pairs)

            clamps: List[Tuple[str, List[int], int]] = []
            banned: List[List[Tuple[int, int]]] = []
            for k in range(ddg_clamps):
                if time.monotonic() >= dl_cr - 0.2:
                    break
                bm = _CPSATBlockModel(
                    spec, eng, base_ids, dpos, tgt_pairs, tgt_const, tgt_facs, [], rng,
                    mode="feas", exact_all_rivals=True, anti_slip_w=0, anti_repeat_w=0,
                )
                m = bm.model
                d_terms = []
                d_const = tgt_const - r_const0
                for f in diff_keys:
                    c = tgt_facs.get(f, 0) - r_facs0.get(f, 0)
                    if not c:
                        continue
                    e = bm._encode_factor(f)
                    if isinstance(e, int):
                        d_const += c * e
                    else:
                        d_terms.append(c * e)
                # Hard-forbid 1-nt bulge-slip canonical pairs touching dpos (fallback soft on k>=2)
                if k < max(1, ddg_clamps - 1):
                    for a, b in bslips:
                        if (a in dpos_set or b in dpos_set) and ((tgt_pt[a] < 0 and tgt_pt[b] >= 0) or (tgt_pt[b] < 0 and tgt_pt[a] >= 0)):
                            m.Add(bm._ensure_rival_pair(a, b) == 0)
                for prev in banned:
                    m.AddBoolOr([bm._get_base_is(p, v).Not() for p, v in prev])
                if not d_terms:
                    break
                ddg_expr = sum(d_terms) + d_const
                m.Add(ddg_expr <= -1)
                m.Minimize(ddg_expr)
                sl = cp_model.CpSolver()
                sl.parameters.num_search_workers = 1
                sl.parameters.max_time_in_seconds = min(0.6, max(0.1, (dl_cr - time.monotonic()) * 0.2))
                sl.parameters.random_seed = (seed + k * 43 + 7) & 0x7FFFFFFF
                st = sl.Solve(m)
                if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                    if k == 0:
                        continue
                    break
                out = list(base_ids)
                for p in dpos:
                    out[p] = int(sl.Value(bm.x[p]))
                clamps.append(("".join(ID_TO_BASE[x] for x in out), out, int(sl.Value(ddg_expr))))
                banned.append([(p, out[p]) for p in dpos])

            if not clamps:
                return None
            out_pairs = [(i, j) for i, j in tgt_pairs
                         if i not in dpos_set and j not in dpos_set and i not in spec.locked and j not in spec.locked]
            out_unp = [i for i in range(spec.n) if tgt_pt[i] < 0 and i not in dpos_set and i not in spec.locked]
            if not out_pairs and not out_unp:
                return None

            per_c = max(0.25, (dl_cr - time.monotonic()) / len(clamps))
            for ci, (cs0, cur, ddg_v) in enumerate(clamps):
                dl_c = min(dl_cr, time.monotonic() + per_c)
                cur = list(cur)
                pr_c, mfe_c = eng.fold(cs0, spec.site_loop, spec.bonus_dcal)
                if pr_c == spec.target and not check_constraints_ids(spec, cur, tgt_pairs):
                    return cs0
                pps = pairs_set(pr_c)
                bp_c = len(tgt_pairs_set ^ pps)
                et_c = eng.energy_dcal(cs0, spec.target, spec.site_loop, spec.bonus_dcal)
                gap_c = max(0, et_c - mfe_c)
                cur_cost = gap_c * 10 + bp_c
                step = 0
                while time.monotonic() < dl_c:
                    step += 1
                    extra = [x for x in (pps - tgt_pairs_set)]
                    changes: List[Tuple[int, int]] = []
                    if extra and rng.random() < 0.72:
                        ea, eb = rng.choice(extra)
                        cands_e = [p for p in (ea, eb) if p not in dpos_set and p not in spec.locked]
                        if cands_e:
                            pe = rng.choice(cands_e)
                            qe = tgt_pt[pe]
                            if qe < 0:
                                other = eb if pe == ea else ea
                                bad_m = set(COMP_MATES[cur[other]])
                                opts = [b for b in range(4) if b not in bad_m]
                                if opts:
                                    changes.append((pe, rng.choice(opts)))
                            elif qe not in spec.locked and qe not in dpos_set:
                                i0, j0 = (pe, qe) if pe < qe else (qe, pe)
                                bi, bj = PAIRS_BY_CODE[rng.randrange(6)]
                                changes = [(i0, bi), (j0, bj)]
                    if not changes:
                        if spec.has_quota and len(out_pairs) >= 2 and rng.random() < 0.5:
                            p1, p2 = rng.sample(out_pairs, 2)
                            c1 = PAIR_CODE_MAP[(cur[p1[0]], cur[p1[1]])]
                            c2 = PAIR_CODE_MAP[(cur[p2[0]], cur[p2[1]])]
                            bi1, bj1 = PAIRS_BY_CODE[c2 ^ rng.randrange(2)]
                            bi2, bj2 = PAIRS_BY_CODE[c1 ^ rng.randrange(2)]
                            changes = [(p1[0], bi1), (p1[1], bj1), (p2[0], bi2), (p2[1], bj2)]
                        elif out_pairs and rng.random() < 0.65:
                            i0, j0 = rng.choice(out_pairs)
                            bi, bj = PAIRS_BY_CODE[rng.randrange(6)]
                            changes = [(i0, bi), (j0, bj)]
                        elif out_unp:
                            changes = [(rng.choice(out_unp), rng.randrange(4))]
                    if not changes:
                        continue
                    old: Dict[int, int] = {}
                    for p, v in changes:
                        if p not in old:
                            old[p] = cur[p]
                        cur[p] = v
                    if all(cur[p] == ov for p, ov in old.items()):
                        continue
                    if (spec.has_quota or spec.max_consec) and check_constraints_ids(spec, cur, tgt_pairs):
                        for p, ov in old.items():
                            cur[p] = ov
                        continue
                    cs = "".join(ID_TO_BASE[x] for x in cur)
                    pr2, m2 = eng.fold(cs, spec.site_loop, spec.bonus_dcal)
                    if pr2 == spec.target and not check_constraints_ids(spec, cur, tgt_pairs):
                        return cs
                    pps2 = pairs_set(pr2)
                    bp2 = len(tgt_pairs_set ^ pps2)
                    et2 = eng.energy_dcal(cs, spec.target, spec.site_loop, spec.bonus_dcal)
                    gap2 = max(0, et2 - m2)
                    c2 = gap2 * 10 + bp2
                    T = max(15.0, 350.0 * max(0.05, (dl_c - time.monotonic()) / per_c))
                    if c2 <= cur_cost or rng.random() < math.exp(-(c2 - cur_cost) / T):
                        pr_c, pps, bp_c, gap_c, cur_cost = pr2, pps2, bp2, gap2, c2
                        k2 = (bp2, gap2)
                        if k2 < best_key:
                            best_key = k2
                            best_seq, best_bp, best_gap_dcal, best_pred = cs, bp2, gap2, pr2
                        if bp2 <= 2 and time.monotonic() < dl_c - 0.08:
                            sol_b = try_bnb_on_seed(cs, pr2, budget_s=0.15, max_folds=80, do_expand=False, try_tie=True)
                            if sol_b:
                                return sol_b
                    else:
                        for p, ov in old.items():
                            cur[p] = ov
                if verbose:
                    print(f"  [ddg_clamp {ci}] ddG={ddg_v/100:+.2f} vars={len(dpos)} best_bp={best_bp} best_gap={best_gap_dcal/100:.2f}", file=sys.stderr, flush=True)
            return None

        if best_bp <= 2 and ddg_clamps > 0 and time.monotonic() < deadline - 0.5:
            sol_cr = run_min_ddg_clamp_repair(best_seq, best_pred, budget_s=min(6.0, (deadline - time.monotonic()) * 0.30))
            if sol_cr:
                return make_result(sol_cr, "min_ddg_clamp_repair")

        # ------------------------------------------------------------------
        # Phase 2: Fast Anti-Slippage SA Basin-Hopper + Exact BnB on every bp<=2 motif!
        # (Runs fast in C: ~10k-20k/s on V1, ~1k-3k/s on V2 for small L!)
        # ------------------------------------------------------------------
        def run_sa_escape(budget_s: float) -> Optional[str]:
            nonlocal best_seq, best_key, best_bp, best_gap_dcal, best_reasons, best_pred
            end_sa = min(deadline - 0.2, time.monotonic() + budget_s)
            n = spec.n
            free_pairs = [(i, j) for i, j in tgt_pairs if not (i in spec.locked and j in spec.locked)]
            free_unp = [i for i in range(n) if tgt_pt[i] < 0 and i not in spec.locked]
            if not free_pairs and not free_unp:
                return None

            restart = 0
            while time.monotonic() < end_sa:
                # Restart 0: from current best_seq (if valid), then fresh diverse alternating seeds!
                if restart == 0 and best_seq:
                    cur = [BASE_TO_ID[c] for c in best_seq]
                else:
                    cur = [BASE_TO_ID[c] for c in _make_initial_seed(spec, tgt_pairs, tgt_pt, rng, variant=restart)]
                n_gc, n_gu, n_au, bad = count_pair_classes(cur, tgt_pairs)
                if bad:
                    restart += 1
                    continue
                cur_s = "".join(ID_TO_BASE[b] for b in cur)
                cur_pred, cur_mfe = eng.fold(cur_s, spec.site_loop, spec.bonus_dcal)
                cur_et = eng.energy_dcal(cur_s, spec.target, spec.site_loop, spec.bonus_dcal)
                cur_gap = max(0, cur_et - cur_mfe)
                cur_p_ps = pairs_set(cur_pred)
                cur_bp = len(tgt_pairs_set ^ cur_p_ps)
                cur_qv = quota_violation_cost(spec, n_gc, n_gu, n_au)
                cur_cv = consec_violation_cost(spec, cur)
                if cur_bp == 0 and cur_qv == 0 and cur_cv == 0:
                    return cur_s
                if cur_pred != spec.target and cur_bp <= 4 and len(rivals_map) < 80:
                    register_rival(cur_pred)
                cur_cost = (cur_bp + (cur_qv + cur_cv) * 5) * 100 + min(cur_gap, 900)
                if (cur_bp + (cur_qv + cur_cv) * 10, cur_gap) < best_key:
                    best_key = (cur_bp + (cur_qv + cur_cv) * 10, cur_gap)
                    best_seq, best_bp, best_gap_dcal, best_pred = cur_s, cur_bp, cur_gap, cur_pred
                if cur_bp <= 2 and cur_qv == 0 and cur_cv == 0:
                    sol_b = try_bnb_on_seed(cur_s, cur_pred, budget_s=min(0.45, max(0.12, end_sa - time.monotonic())), max_folds=160, do_expand=True, try_tie=True)
                    if sol_b:
                        return sol_b

                max_steps = 1200 if (spec.version == 1 and n <= 120) else (400 if n <= 120 else (120 if n <= 400 else 35))
                temp0 = 180.0
                for step in range(max_steps):
                    if step & 15 == 0 and time.monotonic() >= end_sa:
                        break
                    # Targeted move selection: defect-focused, coupled 2-pair, and quota-preserving swaps!
                    changes: List[Tuple[int, int]] = []
                    diff_pairs = tgt_pairs_set ^ cur_p_ps
                    defect_pos = sorted({x for a, b in diff_pairs for x in (a, b)})
                    mv = rng.random()
                    if spec.has_quota and mv < 0.22 and len(free_pairs) >= 2:
                        # Coupled quota-preserving swap: swap pair classes between defect pair and safe interior donor!
                        miss = [pr for pr in (tgt_pairs_set - cur_p_ps) if pr[0] not in spec.locked and pr[1] not in spec.locked]
                        p1 = rng.choice(miss) if miss else rng.choice([pr for pr in free_pairs if pr[0] not in spec.locked and pr[1] not in spec.locked] or free_pairs)
                        p2 = rng.choice([pr for pr in free_pairs if pr != p1 and pr[0] not in spec.locked and pr[1] not in spec.locked] or free_pairs)
                        if p1 != p2 and p1[0] not in spec.locked and p1[1] not in spec.locked and p2[0] not in spec.locked and p2[1] not in spec.locked:
                            c1 = PAIR_CODE_MAP[(cur[p1[0]], cur[p1[1]])]
                            c2 = PAIR_CODE_MAP[(cur[p2[0]], cur[p2[1]])]
                            if (c1 // 2) != (c2 // 2):
                                bi1, bj1 = PAIRS_BY_CODE[c2 ^ rng.randrange(2)]
                                bi2, bj2 = PAIRS_BY_CODE[c1 ^ rng.randrange(2)]
                                changes = [(p1[0], bi1), (p1[1], bj1), (p2[0], bi2), (p2[1], bj2)]
                    elif defect_pos and mv < 0.78:
                        if mv < 0.35:
                            # Mutate a defect pair (or its immediate stacked/lone neighbor)
                            p0 = rng.choice(defect_pos)
                            # Include neighbor with 30% prob
                            if rng.random() < 0.30:
                                p0 = max(0, min(n - 1, p0 + rng.choice((-1, 1))))
                            if p0 in spec.locked:
                                continue
                            q0 = tgt_pt[p0]
                            if q0 >= 0:
                                if q0 in spec.locked:
                                    mates = COMP_MATES[cur[q0]]
                                    nb = rng.choice(mates)
                                    if nb != cur[p0]:
                                        changes.append((p0, nb))
                                else:
                                    i0, j0 = (p0, q0) if p0 < q0 else (q0, p0)
                                    cur_code = PAIR_CODE_MAP[(cur[i0], cur[j0])]
                                    # Try flipping polarity or switching class
                                    new_code = rng.choice([c for c in range(6) if c != cur_code])
                                    bi, bj = PAIRS_BY_CODE[new_code]
                                    changes = [(i0, bi), (j0, bj)]
                            else:
                                nb = rng.randrange(4)
                                if nb != cur[p0]:
                                    changes.append((p0, nb))
                        else:
                            # Coupled 2-pair OR closing-pair + adjacent bulge/loop base move!
                            extra_p = [pr for pr in (cur_p_ps - tgt_pairs_set)]
                            if extra_p and rng.random() < 0.6:
                                ea, eb = rng.choice(extra_p)
                                target_e = ea if ea not in spec.locked else eb
                                if target_e not in spec.locked:
                                    qe = tgt_pt[target_e]
                                    if qe < 0:
                                        bad_mates = set(COMP_MATES[cur[eb if target_e == ea else ea]])
                                        choices = [b for b in range(4) if b not in bad_mates]
                                        if choices:
                                            changes.append((target_e, rng.choice(choices)))
                                    elif qe not in spec.locked:
                                        # Flip the pair to break extra pair (ea, eb)
                                        i0, j0 = (target_e, qe) if target_e < qe else (qe, target_e)
                                        bi, bj = PAIRS_BY_CODE[rng.randrange(6)]
                                        changes = [(i0, bi), (j0, bj)]
                            if not changes:
                                # Pick a missing pair + 1 adjacent unpaired base (bulge/mismatch/dangle)
                                miss = [pr for pr in (tgt_pairs_set - cur_p_ps) if not (pr[0] in spec.locked and pr[1] in spec.locked)]
                                if miss:
                                    mi, mj = rng.choice(miss)
                                    if mi not in spec.locked and mj not in spec.locked:
                                        bi, bj = PAIRS_BY_CODE[rng.choice((0, 1, 4, 5) if (spec.max_gc is None or n_gc < spec.max_gc) else (4, 5, 2, 3))]
                                        changes = [(mi, bi), (mj, bj)]
                                    for d in (-1, 1):
                                        for p_adj in (mi + d, mj + d):
                                            if 0 <= p_adj < n and tgt_pt[p_adj] < 0 and p_adj not in spec.locked and rng.random() < 0.45:
                                                changes.append((p_adj, rng.randrange(4)))
                    else:
                        if free_pairs and (not free_unp or rng.random() < 0.6):
                            i0, j0 = rng.choice(free_pairs)
                            if i0 in spec.locked:
                                changes.append((j0, rng.choice(COMP_MATES[cur[i0]])))
                            elif j0 in spec.locked:
                                changes.append((i0, rng.choice(COMP_MATES[cur[j0]])))
                            else:
                                bi, bj = PAIRS_BY_CODE[rng.randrange(6)]
                                changes = [(i0, bi), (j0, bj)]
                        elif free_unp:
                            pu = rng.choice(free_unp)
                            changes.append((pu, rng.randrange(4)))

                    if not changes:
                        continue
                    # Apply & deduplicate
                    old_vals: Dict[int, int] = {}
                    for pos, val in changes:
                        if pos not in old_vals:
                            old_vals[pos] = cur[pos]
                        cur[pos] = val
                    if all(cur[p] == ov for p, ov in old_vals.items()):
                        continue

                    # Fast quota update
                    if spec.has_quota:
                        ng2, nu2, na2, b2 = count_pair_classes(cur, tgt_pairs)
                        qv2 = quota_violation_cost(spec, ng2, nu2, na2)
                        if b2:
                            for p, ov in old_vals.items():
                                cur[p] = ov
                            continue
                        # Reject moves worsening quota violation unless rare
                        if qv2 > cur_qv and rng.random() > 0.08:
                            for p, ov in old_vals.items():
                                cur[p] = ov
                            continue
                    else:
                        ng2, nu2, na2, qv2 = n_gc, n_gu, n_au, 0
                    cv2 = consec_violation_cost(spec, cur)
                    if cv2 > cur_cv and rng.random() > 0.08:
                        for p, ov in old_vals.items():
                            cur[p] = ov
                        continue

                    cand_s = "".join(ID_TO_BASE[b] for b in cur)
                    pred2, mfe2 = eng.fold(cand_s, spec.site_loop, spec.bonus_dcal)
                    et2 = eng.energy_dcal(cand_s, spec.target, spec.site_loop, spec.bonus_dcal)
                    gap2 = max(0, et2 - mfe2)
                    p2_ps = pairs_set(pred2)
                    bp2 = len(tgt_pairs_set ^ p2_ps)
                    if bp2 == 0 and qv2 == 0 and cv2 == 0:
                        return cand_s
                    if pred2 != spec.target and bp2 <= 4 and len(rivals_map) < 80:
                        register_rival(pred2)
                    cand_cost = (bp2 + (qv2 + cv2) * 5) * 100 + min(gap2, 900)
                    delta = cand_cost - cur_cost
                    T = max(8.0, temp0 * (1.0 - step / max_steps))
                    if delta <= 0 or rng.random() < math.exp(-delta / T):
                        cur_s, cur_pred, cur_p_ps = cand_s, pred2, p2_ps
                        cur_bp, cur_gap, cur_cost = bp2, gap2, cand_cost
                        n_gc, n_gu, n_au, cur_qv, cur_cv = ng2, nu2, na2, qv2, cv2
                        k2 = (bp2 + (qv2 + cv2) * 10, gap2)
                        if k2 < best_key:
                            best_key = k2
                            best_seq, best_bp, best_gap_dcal, best_pred = cand_s, bp2, gap2, pred2
                            best_reasons = [f"SHAPE,0: pred != target (bp={bp2}, gap={gap2/100:.2f})"]
                        # Every time we enter a fresh bp <= 2 basin, unleash Exact Local Motif BnB!
                        if bp2 <= 2 and qv2 == 0 and cv2 == 0 and time.monotonic() < end_sa - 0.12:
                            sol_b = try_bnb_on_seed(
                                cand_s, pred2,
                                budget_s=min(0.4, max(0.08, end_sa - time.monotonic())),
                                max_folds=160, do_expand=True, try_tie=True,
                            )
                            if sol_b:
                                return sol_b
                    else:
                        for p, ov in old_vals.items():
                            cur[p] = ov
                restart += 1
            return None

        # Allocate first ~40% of remaining budget to fast SA basin-hopper + Exact BnB
        # (especially dominant for Vienna 1.8.5 & L <= 150!)
        rem0 = deadline - time.monotonic()
        if rem0 > 0.6:
            sa_frac = 0.50 if (spec.version == 1 or spec.n <= 120) else 0.30
            sol_sa = run_sa_escape(rem0 * sa_frac)
            if sol_sa:
                return make_result(sol_sa, "sa_bnb_coupled")
            if verbose:
                print(f"  [sa+bnb] best bp={best_bp} gap={best_gap_dcal/100:.2f} bnb={bnb_calls} folds={eng.fold_count} t={time.monotonic()-t0:.2f}s", file=sys.stderr, flush=True)

        # ------------------------------------------------------------------
        # Phase 3: Hybrid Coupled-Motif CP-SAT CEGAR (exact + helix-breaker)
        # ------------------------------------------------------------------
        def run_cpsat_round(anchor_seq: str, active: List[int], max_iters: int, iter_to: float,
                            obj_mode: str, jitter: int = 0, smash_rival: Optional[str] = None,
                            exact_all: bool = False) -> Tuple[Optional[str], str]:
            nonlocal iters
            cur_seq = anchor_seq
            cur_ids = [BASE_TO_ID[c] for c in cur_seq]
            last_st = "NONE"
            local_rivals_limit = 60
            for k in range(max_iters):
                rem = deadline - time.monotonic()
                if rem <= 0.15:
                    return None, "DEADLINE"
                all_r = list(rivals_map.values())
                if len(all_r) > local_rivals_limit:
                    act_s = set(active)
                    touch = [r for r in all_r if any(p in act_s for pr in (r[1] ^ tgt_pairs_set) for p in pr)]
                    keep = touch[-local_rivals_limit:]
                    if len(keep) < local_rivals_limit:
                        ks = {r[0] for r in keep}
                        for r in reversed(all_r):
                            if r[0] not in ks:
                                keep.append(r)
                                if len(keep) >= local_rivals_limit:
                                    break
                    rivals_use = keep
                else:
                    rivals_use = all_r
                bm = _CPSATBlockModel(
                    spec, eng, cur_ids, active, tgt_pairs, tgt_const, tgt_facs,
                    rivals_use, rng, mode=obj_mode, jitter=jitter,
                    smash_rival=smash_rival, exact_all_rivals=exact_all,
                )
                cand, sname = bm.solve(min(iter_to, rem), seed + iters * 97 + k)
                iters += 1
                last_st = sname
                if cand is None:
                    # If heuristic helix-breakers made block UNSAT, retry once with exact cuts only
                    if bm.used_approx and not exact_all and sname == "INFEASIBLE":
                        exact_all = True
                        smash_rival = None
                        continue
                    return None, sname
                if cand in seen_seqs:
                    return None, "REPEAT"
                seen_seqs.add(cand)
                prev_k = best_key
                ok, bp, gd, pred, _ = eval_cand(cand)
                if verbose:
                    print(f"  [cpsat {iters}] mode={obj_mode} vars={len(active)} ex={bm.n_exact_cuts} br={bm.n_breaker_cuts} "
                          f"st={sname} bp={bp} gap={gd/100:.2f}", file=sys.stderr, flush=True)
                if ok:
                    return cand, "SOLVED"
                if bp <= 2 and gd <= 120 and time.monotonic() < deadline - 0.2:
                    sol_b = try_bnb_on_seed(cand, pred, budget_s=min(0.4, deadline - time.monotonic()), max_folds=140)
                    if sol_b:
                        return sol_b, "SOLVED"
                if best_key < prev_k:
                    cur_seq = cand
                    cur_ids = [BASE_TO_ID[c] for c in cur_seq]
                    smash_rival = None
            return None, last_st

        round_idx = 0
        while time.monotonic() < deadline - 0.25:
            cur_pred_pairs = pairs_set(best_pred) if best_pred else set()
            extra_rps = [r[1] for r in list(rivals_map.values())[-8:]]
            if spec.n <= global_thresh and round_idx % 2 == 1:
                active = [i for i in range(spec.n) if i not in spec.locked]
            else:
                shell = min(2, round_idx % 3)
                mv = min(max_block, 14 + 8 * shell)
                comps = _defect_components(tgt_pairs_set, cur_pred_pairs, tgt_pt) if best_bp >= 2 else []
                cseed = comps[round_idx % len(comps)] if comps else None
                active = _select_coupled_block(
                    spec, tgt_pt, tgt_pairs_set, tgt_facs, cur_pred_pairs, extra_rps,
                    shell=shell, max_vars=mv, comp_seed=cseed,
                    add_donors=(spec.has_quota and round_idx % 2 == 1),
                    base_seq=best_seq,
                )
            if not active:
                break
            om = ("hamming", "min_et_safe", "jitter", "feas")[round_idx % 4]
            jit = 20 if om == "jitter" else 0
            sm = best_pred if (round_idx % 4 == 0 and best_pred != spec.target) else None
            sol, _ = run_cpsat_round(
                best_seq, active, max_iters=10,
                iter_to=min(1.0, max(0.25, (deadline - time.monotonic()) * 0.2)),
                obj_mode=om, jitter=jit, smash_rival=sm,
            )
            if sol:
                return make_result(sol, f"hybrid_cpsat_r{round_idx}_{om}")
            # Final burst: alternate back to fast SA + BnB on fresh restart if time remains
            if round_idx % 2 == 1 and deadline - time.monotonic() > 0.8:
                sol_sa2 = run_sa_escape(min(2.5, (deadline - time.monotonic()) * 0.45))
                if sol_sa2:
                    return make_result(sol_sa2, f"sa_bnb_r{round_idx}")
            round_idx += 1

        return {
            "puzzle_id": pid, "folder": spec.folder, "solved": False,
            "bp": best_bp if best_bp < 999999 else None,
            "gap": round(best_gap_dcal / 100.0, 2) if best_gap_dcal < 999999999 else None,
            "iters": iters, "bnb_calls": bnb_calls, "folds": eng.fold_count,
            "elapsed_s": round(time.monotonic() - t0, 3),
            "reasons": best_reasons[:5], "sequence": best_seq,
            "mode": "unsolved", "rivals": len(rivals_map),
        }
    finally:
        eng.close()


# ---------------------------------------------------------------------------
# Self-test: verify 0 dcal/mol exactness of factor decomposition on V1 & V2
# ---------------------------------------------------------------------------
def run_self_test(csv_path: Optional[str] = None) -> int:
    rng = random.Random(12345)
    synthetics = [
        "(((((...)))))", "(((((....)))))", "(((((......)))))",
        "((((.((....)).))))", "((((..((....)).))))", "((((.((....))..))))",
        "((((..((....))..))))", "((((.((....))...))))", "((((..((....))...))))",
        "((((...((....))....))))", "((((.(((....))).))))",
        "(((((...))).))", "(((((...))..)))",
        "(((...))((...)))", "(((...)).((...)).)", ".(((...))..((...))...)",
        "((...))((...)).((...))", "(((...)).((...))..((...))...)",
        "..((((((...))).((....)).((...))...)))..",
        ".....(.(.(.(.(....).)..).)..)..",
        "..(((((...(.(........)).((....).).)))))..",
    ]

    def rand_canon_seq(ss: str) -> str:
        pt = pair_table(ss)
        out = [ID_TO_BASE[rng.randrange(4)] for _ in range(len(ss))]
        for i, j in enumerate(pt):
            if j > i:
                bi, bj = PAIRS_BY_CODE[rng.randrange(6)]
                out[i], out[j] = ID_TO_BASE[bi], ID_TO_BASE[bj]
        return "".join(out)

    def check_one(eng: ViennaEngine, ss: str, seq: str, site_loop=None, bonus=0) -> Tuple[bool, int, int]:
        c_val, facs = decompose_structure(ss, eng, site_loop, bonus)
        sids = [BASE_TO_ID[c] for c in seq]
        py_e = c_val + sum(mult * eval_factor_dcal(f, sids, eng) for f, mult in facs.items())
        c_e = eng.energy_dcal(seq, ss, site_loop, bonus)
        return (py_e == c_e), py_e, c_e

    total_fail = 0
    for ver in (1, 2):
        eng = ViennaEngine(ver)
        try:
            checked = fails = 0
            for ss in synthetics:
                for _ in range(8):
                    sq = rand_canon_seq(ss)
                    ok, pe, ce = check_one(eng, ss, sq)
                    checked += 1
                    if not ok:
                        fails += 1
                        if fails <= 5:
                            print(f"FAIL V{ver} {ss} {sq}: py={pe} c={ce}")
            for loop_map, sz in (
                (eng.params["triloops"], 3),
                (eng.params["tetraloops"], 4),
                (eng.params["hexaloops"], 6),
            ):
                ss = "(" + "." * sz + ")"
                for key in list(loop_map.keys())[:20]:
                    sq = "".join(ID_TO_BASE[b] for b in key)
                    ok, pe, ce = check_one(eng, ss, sq)
                    checked += 1
                    if not ok:
                        fails += 1
                        print(f"FAIL V{ver} special {ss} {sq}: py={pe} c={ce}")
            if csv_path and os.path.exists(csv_path):
                for row in csv.DictReader(open(csv_path)):
                    sp = parse_puzzle_row(row)
                    if sp.version != ver:
                        continue
                    for _ in range(2):
                        sq = rand_canon_seq(sp.target)
                        ok, pe, ce = check_one(eng, sp.target, sq, sp.site_loop, sp.bonus_dcal)
                        checked += 1
                        if not ok:
                            fails += 1
                            if fails <= 5:
                                print(f"FAIL V{ver} pid={sp.puzzle_id}: py={pe} c={ce}")
                        pred, _ = eng.fold(sq, sp.site_loop, sp.bonus_dcal)
                        ok2, pe2, ce2 = check_one(eng, pred, sq, sp.site_loop, sp.bonus_dcal)
                        checked += 1
                        if not ok2:
                            fails += 1
                            if fails <= 5:
                                print(f"FAIL V{ver} pid={sp.puzzle_id} pred: py={pe2} c={ce2}")
            print(f"SELF-TEST V{ver} (dangles={eng.dangles}): {checked - fails}/{checked} EXACT dcal match (fails={fails})")
            total_fail += fails
        finally:
            eng.close()
    return 0 if total_fail == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Exact Coupled-Motif CEGAR + BnB + CP-SAT solver for Vienna 1.8.5 & 2.1.9")
    ap.add_argument("--csv", default="", help="Input puzzles CSV")
    ap.add_argument("--puzzle-id", default="", help="Puzzle ID to solve")
    ap.add_argument("--init-seq", default="", help="Optional initial seed sequence")
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--global-thresh", type=int, default=55)
    ap.add_argument("--max-block", type=int, default=32)
    ap.add_argument("--ddg-clamps", type=int, default=4)
    ap.add_argument("--no-subopt", action="store_true")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return run_self_test(args.csv or None)

    if not args.csv or not args.puzzle_id:
        ap.error("--csv and --puzzle-id are required (unless --self-test)")

    row = None
    with open(args.csv) as fh:
        for r in csv.DictReader(fh):
            if str(r["puzzle_id"]) == str(args.puzzle_id):
                row = r
                break
    if row is None:
        print(json.dumps({"puzzle_id": args.puzzle_id, "solved": False, "error": "puzzle_id not found"}))
        return 2

    res = solve_motif_cegar(
        row,
        init_seq=args.init_seq or None,
        seconds=args.seconds,
        seed=args.seed,
        global_thresh=args.global_thresh,
        max_block=args.max_block,
        use_subopt=not args.no_subopt,
        ddg_clamps=args.ddg_clamps,
        verbose=args.verbose,
    )
    if args.json:
        print(json.dumps(res), flush=True)
    else:
        print(f"pid={res['puzzle_id']} ({res['folder']}) solved={res['solved']} bp={res['bp']} gap={res['gap']} "
              f"mode={res['mode']} iters={res['iters']} bnb={res.get('bnb_calls',0)} folds={res['folds']} "
              f"rivals={res.get('rivals',0)} t={res['elapsed_s']}s")
        if res["solved"]:
            print(res["sequence"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
