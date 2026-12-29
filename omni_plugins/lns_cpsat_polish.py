#!/usr/bin/env python3
"""Large Neighborhood Search (LNS) OR-Tools CP-SAT + CEGAR polisher for Vienna 1.8.5 (dangles=1).

Key ideas:
1. Exact Turner 1999 (dangles=1, temperature=37.0 C) additive loop energy tables extracted
   directly from libRNA_eterna.so / libRNA.so (verified 0 dcal error via --self-test).
2. Unfreezes the 2-3 hop defect junction (15-35 nt: closing/inner/sibling pairs + linkers)
   PLUS 10-25 distant pure-stack donor pairs so CP-SAT jointly reallocates global GC/GU/AU
   quotas, breaks dangles=1 dangle-stealing, respects locks & CONSECUTIVE_*, and enforces
   strict E(target) <= E(rival) - 1 (in centi-kcal/mol, breaking exact gap==0.0 ties!).
3. Dedicated bp=0 quota-repair LNS mode (GC: 1..5 over quota, GU/AU shortfalls).
4. Uses inv_rna's libRNA.so (with eos_debug=-1 to prevent stderr spam) for subopt rival
   cuts and supports Vienna fv>=2 aptamers via libRNA_eterna.so fold_with_binding_site.
5. Never calls v.Proto() (avoids OR-Tools 9.15 / Python 3.14 double-free!).
6. Sherlock-portable: resolves libs via rnanvil_omni.py env vars; never modifies inv_rna
   on disk; never mixes autokit_switch and inv_rna in one Python process.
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
import sys
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from ortools.sat.python import cp_model

ID_TO_BASE = ("A", "C", "G", "U")
BASE_TO_ID = {"A": 0, "C": 1, "G": 2, "U": 3, "T": 3}
BIDX = (1, 2, 3, 4)  # Vienna encoding: A=1, C=2, G=3, U=4
PAIR_CODES = ((1, 2), (2, 1), (2, 3), (3, 2), (0, 3), (3, 0))  # CG, GC, GU, UG, AU, UA -> 0..5
# Note Vienna pair type is t = PAIR_CODE_MAP[(a, b)] + 1 (1=CG, 2=GC, 3=GU, 4=UG, 5=AU, 6=UA)
PAIR_CODE_MAP: Dict[Tuple[int, int], int] = {p: k for k, p in enumerate(PAIR_CODES)}
PAIR_CLASS_MAP: Dict[Tuple[int, int], int] = {  # 0=GC, 1=GU, 2=AU
    (1, 2): 0, (2, 1): 0,
    (2, 3): 1, (3, 2): 1,
    (0, 3): 2, (3, 0): 2,
}
PAIR_CLASS_OF_CODE = (0, 0, 1, 1, 2, 2)


# ---------------------------------------------------------------------------
# Portable path resolution (matches rnanvil_omni.py env vars)
# ---------------------------------------------------------------------------
def _first_existing(*cands: str) -> str:
    for c in cands:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_libs() -> Tuple[str, str]:
    here = Path(__file__).resolve()
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rns = [str(here.parents[u]) for u in (1, 2, 3) if len(here.parents) > u]
    lib_eterna = _first_existing(
        os.environ.get("SWITCH_LIBRNA", ""),
        os.environ.get("RNANVIL_LIBV1", ""),
        f"{eng_dir}/libRNA_eterna.so" if eng_dir else "",
        *[f"{rd}/engines/libRNA_eterna.so" for rd in rns],
        f"{ghome}/rhiju/rnanvil/engines/libRNA_eterna.so",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
    )
    inv_work = _first_existing(
        os.environ.get("INV_RNA_WORK", ""),
        f"{ghome}/rhiju/eterna_hard_autokit/external/work",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/work",
        f"{ghome}/rhiju/autokit/evolved_kits/inv_rna/external/work",
        f"{ghome}/rnanvil/inv_rna/external/work",
    )
    lib_subopt = _first_existing(
        os.environ.get("RNANVIL_LIBV1_SUBOPT", ""),
        f"{inv_work}/third_party/ViennaRNA-1.8.5/build/lib/libRNA.so" if inv_work else "",
        f"{eng_dir}/libRNA.so" if eng_dir else "",
        lib_eterna,
    )
    return lib_eterna, lib_subopt


# ---------------------------------------------------------------------------
# ViennaRNA 1.8.5 exact paramT struct ABI
# ---------------------------------------------------------------------------
_NB, _ML = 7, 30


class _Solution(ctypes.Structure):
    _fields_ = [("energy", ctypes.c_float), ("structure", ctypes.c_void_p)]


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


def _parse_special_loops(raw_bytes: bytes, energies, width: int) -> Dict[Tuple[int, ...], int]:
    out: Dict[Tuple[int, ...], int] = {}
    s = raw_bytes.decode("ascii", errors="ignore")
    parts = [s[k:k + width] for k in range(0, len(s), width + 1)]
    for idx, tok in enumerate(parts):
        if len(tok) != width or idx >= len(energies):
            continue
        tok = tok.strip().upper().replace("T", "U")
        if len(tok) != width or any(c not in BASE_TO_ID for c in tok):
            continue
        out[tuple(BASE_TO_ID[c] for c in tok)] = int(energies[idx])
    return out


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


def pairs_set(ss: str) -> Set[Tuple[int, int]]:
    pt = pair_table(ss)
    return {(i, j) for i, j in enumerate(pt) if j > i}


def _site_loop_from_site(site: Sequence[int]) -> Optional[Tuple[int, int, int, int]]:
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
    return (i, p, j, q) if (i < p < q < j) else None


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


def bulge_slip_pairs(pt: Sequence[int], tgt_pairs: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    for i, j in tgt_pairs:
        if i + 1 < j and pt[i + 1] > i + 1 and pt[pt[i + 1]] == j - 2 and pt[j - 1] == -1:
            out.append((i, j - 1))
        if j - 1 > i and pt[j - 1] >= 0 and pt[j - 1] == i + 2 and pt[i + 1] == -1:
            out.append((i + 1, j))
    return out


class Vienna1Engine:
    """Exact ViennaRNA 1.8.5 dangles=1 engine with silent rival energy & subopt."""

    def __init__(self):
        lib_eterna, lib_subopt = _resolve_libs()
        main_path = lib_eterna or lib_subopt
        if not main_path:
            raise RuntimeError("No Vienna 1.8.5 shared library found")
        self._libc = ctypes.CDLL(None)
        self._libc.fflush.argtypes = [ctypes.c_void_p]
        self._libc.fdopen.argtypes = [ctypes.c_int, ctypes.c_char_p]
        self._libc.fdopen.restype = ctypes.c_void_p
        self._libc.fclose.argtypes = [ctypes.c_void_p]
        self._libc.setvbuf.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_size_t]

        lib = ctypes.CDLL(main_path)
        self._lib = lib
        self._has_site = hasattr(lib, "fold_with_binding_site")
        lib.fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.fold.restype = ctypes.c_float
        lib.energy_of_struct.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.energy_of_struct.restype = ctypes.c_float
        lib.update_fold_params.argtypes = []
        lib.scale_parameters.argtypes = []
        lib.scale_parameters.restype = ctypes.POINTER(_ParamT1)
        if self._has_site:
            lib.fold_with_binding_site.argtypes = [ctypes.c_char_p, ctypes.c_char_p] + [ctypes.c_int] * 5
            lib.fold_with_binding_site.restype = ctypes.c_float
        self._dangles = ctypes.c_int.in_dll(lib, "dangles")
        self._temp = ctypes.c_double.in_dll(lib, "temperature")
        self._fc = ctypes.c_int.in_dll(lib, "fold_constrained")
        self._eos = ctypes.c_int.in_dll(lib, "eos_debug")
        self._max_ninio = ctypes.c_int.in_dll(lib, "MAX_NINIO")
        self._restore()
        lib.update_fold_params()
        self.params = self._extract_params()
        self.fold_count = 0

        # Separate handle for subopt (inv_rna's libRNA.so has subopt; libRNA_eterna.so omits it)
        self._sub_lib = None
        if lib_subopt and os.path.exists(lib_subopt):
            sl = lib if lib_subopt == main_path else ctypes.CDLL(lib_subopt)
            if hasattr(sl, "subopt"):
                sl.subopt.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_void_p]
                sl.subopt.restype = ctypes.POINTER(_Solution)
                sl.update_fold_params.argtypes = []
                self._sub_lib = sl
                self._sub_dangles = ctypes.c_int.in_dll(sl, "dangles")
                self._sub_temp = ctypes.c_double.in_dll(sl, "temperature")
                self._sub_fc = ctypes.c_int.in_dll(sl, "fold_constrained")
                self._sub_eos = ctypes.c_int.in_dll(sl, "eos_debug")
                self._sub_sorted = ctypes.c_int.in_dll(sl, "subopt_sorted")
                self._sub_print_e = ctypes.c_double.in_dll(sl, "print_energy")

    def _restore(self) -> None:
        self._dangles.value = 1
        self._temp.value = 37.0
        self._fc.value = 0
        self._eos.value = -1  # silence invalid-pair stderr spam!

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

        return {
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
            "ninio2": int(p.F_ninio[2]),
            "MAX_NINIO": int(self._max_ninio.value),
            "lxc": float(p.lxc),
            "MLbase": int(p.MLbase),
            "MLintern": [int(p.MLintern[x]) for x in range(8)],
            "MLclosing": int(p.MLclosing),
            "TerminalAU": int(p.TerminalAU),
            "tetraloops": _parse_special_loops(p.Tetraloops, p.TETRA_ENERGY, 6),
        }

    def extrap(self, table: str, sz: int) -> int:
        tbl = self.params[table]
        if sz <= 30:
            return tbl[sz]
        return tbl[30] + int(self.params["lxc"] * math.log(sz / 30.0))

    def fold(self, seq: str, site_loop: Optional[Tuple[int, int, int, int]] = None, bonus_dcal: int = 0) -> Tuple[str, int]:
        self._restore()
        self.fold_count += 1
        sb = seq.encode()
        buf = ctypes.create_string_buffer(len(sb) + 1)
        if site_loop and bonus_dcal:
            if not self._has_site:
                raise RuntimeError("fold_with_binding_site missing in Vienna library")
            i, p, j, q = site_loop
            e = self._lib.fold_with_binding_site(sb, buf, i, p, j, q, int(bonus_dcal))
        else:
            e = self._lib.fold(sb, buf)
        return buf.value.decode(), int(round(float(e) * 100.0))

    def energy_dcal(self, seq: str, ss: str, site_loop: Optional[Tuple[int, int, int, int]] = None, bonus_dcal: int = 0) -> int:
        self._restore()
        e = self._lib.energy_of_struct(seq.encode(), ss.encode())
        dcal = int(round(float(e) * 100.0))
        if site_loop and bonus_dcal and has_site_loop(pair_table(ss), site_loop):
            dcal -= int(bonus_dcal)
        return dcal

    def suboptimal(self, seq: str, delta_dcal: int, max_structs: int = 80, max_seconds: float = 0.25) -> List[Tuple[str, int]]:
        if self._sub_lib is None:
            return []
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:
            os.close(r)
            try:
                self._sub_dangles.value = 1
                self._sub_temp.value = 37.0
                self._sub_fc.value = 0
                self._sub_eos.value = -1
                self._sub_sorted.value = 0
                self._sub_print_e.value = (delta_dcal / 100.0) + 0.001
                self._sub_lib.update_fold_params()
                fp = self._libc.fdopen(w, b"w")
                self._libc.setvbuf(fp, None, 1, 0)
                sb = seq.encode()
                buf = ctypes.create_string_buffer(len(sb) + 1)
                devnull = os.open(os.devnull, os.O_WRONLY)
                os.dup2(devnull, 2)
                self._sub_lib.subopt(sb, buf, int(delta_dcal), fp)
                self._libc.fflush(None)
                self._libc.fclose(fp)
            except Exception:
                pass
            finally:
                os._exit(0)
        os.close(w)
        out: List[Tuple[str, int]] = []
        data = b""
        deadline = time.monotonic() + max_seconds
        header = True
        done = False
        while not done:
            left = deadline - time.monotonic()
            ready, _, _ = select.select([r], [], [], max(0.0, left))
            if not ready:
                break
            chunk = os.read(r, 1 << 16)
            if not chunk:
                done = True
            data += chunk
            lines = data.split(b"\n")
            data = lines.pop() if not done else b""
            for ln in lines + ([data] if done and data else []):
                parts = ln.decode(errors="ignore").split()
                if header:
                    header = False
                    continue
                if len(parts) >= 2 and set(parts[0]) <= set("().") and len(parts[0]) == len(seq):
                    out.append((parts[0], int(round(float(parts[1]) * 100.0))))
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


# ---------------------------------------------------------------------------
# Puzzle parsing & constraint checks
# ---------------------------------------------------------------------------
@dataclass
class PuzzleSpec:
    puzzle_id: str
    target: str
    tgt_pt: List[int]
    tgt_pairs: List[Tuple[int, int]]
    tgt_pairs_set: Set[Tuple[int, int]]
    locked: Dict[int, int] = field(default_factory=dict)
    max_gc: Optional[int] = None
    min_gc: Optional[int] = None
    min_gu: Optional[int] = None
    max_gu: Optional[int] = None
    min_au: Optional[int] = None
    max_au: Optional[int] = None
    max_consec: Dict[int, int] = field(default_factory=dict)  # base_id -> max allowed run len (v - 1)
    site_loop: Optional[Tuple[int, int, int, int]] = None
    bonus_dcal: int = 0
    unsupported: str = ""

    @property
    def n(self) -> int:
        return len(self.target)

    @property
    def has_quota(self) -> bool:
        return any(x is not None for x in (self.max_gc, self.min_gc, self.min_gu, self.max_gu, self.min_au, self.max_au))


def parse_puzzle_row(row: dict) -> PuzzleSpec:
    tgt = (row.get("structure") or "").strip()
    n = len(tgt)
    pt = pair_table(tgt)
    tprs = [(i, j) for i, j in enumerate(pt) if j > i]
    spec = PuzzleSpec(puzzle_id=str(row["puzzle_id"]), target=tgt, tgt_pt=pt, tgt_pairs=tprs, tgt_pairs_set=set(tprs))
    lks = (row.get("locks") or "").strip()
    bseq = (row.get("begin_sequence") or "").strip().upper().replace("T", "U")
    if len(lks) == n and len(bseq) == n:
        for i, c in enumerate(lks):
            if c == "x":
                ch = bseq[i]
                if ch not in BASE_TO_ID:
                    spec.unsupported = f"bad lock char {ch!r}"
                else:
                    spec.locked[i] = BASE_TO_ID[ch]
    toks = [t.strip().upper() for t in (row.get("constraints") or "SHAPE,0").split(",") if t.strip()]
    for i in range(0, len(toks) - 1, 2):
        k, vs = toks[i], toks[i + 1]
        if k == "SHAPE":
            continue
        try:
            v = int(float(vs))
        except ValueError:
            spec.unsupported = f"bad constraint {k}={vs}"
            continue
        if k == "GC":
            spec.max_gc = v
        elif k == "GCMIN":
            spec.min_gc = v
        elif k == "GU":
            spec.min_gu = v
        elif k == "GUMAX":
            spec.max_gu = v
        elif k == "AU":
            spec.min_au = v
        elif k == "AUMAX":
            spec.max_au = v
        elif k.startswith("CONSECUTIVE_") and len(k) == 13 and k[-1] in BASE_TO_ID:
            b = BASE_TO_ID[k[-1]]
            mr = v - 1
            if mr < 0:
                spec.unsupported = f"impossible {k},{v}"
            else:
                spec.max_consec[b] = min(spec.max_consec[b], mr) if b in spec.max_consec else mr
        else:
            spec.unsupported = f"unsupported {k},{v}"

    raw_st = (row.get("states") or "").strip()
    if raw_st:
        try:
            sts = json.loads(raw_st)
        except Exception as e:
            spec.unsupported = f"bad states: {e}"
            sts = []
        if len(sts) > 1:
            spec.unsupported = "multi-state unsupported"
        elif len(sts) == 1 and sts[0].get("type") == "aptamer":
            st0 = sts[0]
            if int(st0.get("fold_version", 1) or 1) >= 2 and st0.get("site"):
                lp = _site_loop_from_site(st0["site"])
                if lp is None:
                    spec.unsupported = "bad aptamer site"
                else:
                    spec.site_loop = lp
                    spec.bonus_dcal = int(0.6 * math.log(float(st0.get("concentration", 0)) / 3.0) * 100.0)
            else:
                spec.unsupported = "legacy fv<2 aptamer"
    return spec


def count_classes(sids: Sequence[int], tgt_pairs: Sequence[Tuple[int, int]]) -> Tuple[int, int, int, int]:
    ngc = ngu = nau = bad = 0
    for i, j in tgt_pairs:
        cls = PAIR_CLASS_MAP.get((sids[i], sids[j]), -1)
        if cls == 0:
            ngc += 1
        elif cls == 1:
            ngu += 1
        elif cls == 2:
            nau += 1
        else:
            bad += 1
    return ngc, ngu, nau, bad


def viol_count(spec: PuzzleSpec, sids: Sequence[int]) -> int:
    v = 0
    for i, b in spec.locked.items():
        if sids[i] != b:
            v += 50
    ngc, ngu, nau, bad = count_classes(sids, spec.tgt_pairs)
    v += 10 * bad
    if spec.max_gc is not None and ngc > spec.max_gc:
        v += ngc - spec.max_gc
    if spec.min_gc is not None and ngc < spec.min_gc:
        v += spec.min_gc - ngc
    if spec.max_gu is not None and ngu > spec.max_gu:
        v += ngu - spec.max_gu
    if spec.min_gu is not None and ngu < spec.min_gu:
        v += spec.min_gu - ngu
    if spec.max_au is not None and nau > spec.max_au:
        v += nau - spec.max_au
    if spec.min_au is not None and nau < spec.min_au:
        v += spec.min_au - nau
    if spec.max_consec:
        prev = -1
        run = 0
        for b in sids:
            if b == prev:
                run += 1
            else:
                prev = b
                run = 1
            mr = spec.max_consec.get(b)
            if mr is not None and run > mr:
                v += 1
    return v


# ---------------------------------------------------------------------------
# Exact Vienna 1.8.5 dangles=1 additive factor decomposition (0 dcal error)
# ---------------------------------------------------------------------------
def decompose_v1(ss: str, eng: Vienna1Engine,
                 site_loop: Optional[Tuple[int, int, int, int]] = None,
                 bonus_dcal: int = 0) -> Tuple[int, Counter]:
    pt = pair_table(ss)
    n = len(ss)
    p = eng.params
    const = -int(bonus_dcal) if (site_loop and bonus_dcal and has_site_loop(pt, site_loop)) else 0
    facs: Counter = Counter()

    def add_loop_chain(closing: Optional[Tuple[int, int]], branches: List[Tuple[int, int]]):
        nonlocal const
        ext = closing is None
        helices: List[Tuple[Optional[Tuple[int, int]], int, int]] = []
        if ext:
            helices.append((None, -1, -1))
        else:
            i, j = closing
            u_tot = (branches[0][0] - i - 1) + (j - branches[-1][1] - 1)
            for k in range(len(branches) - 1):
                u_tot += branches[k + 1][0] - branches[k][1] - 1
            const += p["MLclosing"] + u_tot * p["MLbase"]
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

    top: List[Tuple[int, int]] = []
    q = 0
    while q < n:
        if pt[q] > q:
            top.append((q, pt[q]))
            q = pt[q] + 1
        else:
            q += 1
    if top:
        add_loop_chain(None, top)
    sk = list(top)
    while sk:
        i, j = sk.pop()
        br: List[Tuple[int, int]] = []
        k = i + 1
        while k < j:
            if pt[k] > k:
                br.append((k, pt[k]))
                k = pt[k] + 1
            else:
                k += 1
        if not br:
            sz = j - i - 1
            if sz == 3:
                facs[("hp_tri_base", i, j)] += 1
            else:
                facs[("hp_mm", i, j, sz, i + 1, j - 1)] += 1
                if sz == 4 and p["tetraloops"]:
                    facs[("hp_tetra_delta", i, j)] += 1
        elif len(br) == 1:
            pp, qq = br[0]
            sk.append((pp, qq))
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
                const += eng.extrap("internal_loop", n1 + n2)
                const += min(p["MAX_NINIO"], (nl - ns) * p["ninio2"])
                facs[("mm_i", i, j, i + 1, j - 1)] += 1
                facs[("mm_i", qq, pp, qq + 1, pp - 1)] += 1
        else:
            add_loop_chain((i, j), br)
            sk.extend(br)
    return const, facs


def factor_positions(fac: tuple) -> Tuple[int, ...]:
    k = fac[0]
    if k in ("stack", "bulge1"):
        return (fac[1], fac[2], fac[3], fac[4])
    if k in ("v1_tau", "v1_mlin", "hp_tri_base"):
        return (fac[1], fac[2])
    if k in ("v1_d3", "v1_d5"):
        return (fac[1], fac[2], fac[3])
    if k == "v1_gap1":
        return (fac[1], fac[2], fac[3], fac[4], fac[5])
    if k == "hp_mm":
        return (fac[1], fac[2], fac[4], fac[5])
    if k == "hp_tetra_delta":
        return tuple(range(fac[1], fac[2] + 1))
    if k == "int11":
        return (fac[1], fac[2], fac[3], fac[4], fac[5], fac[6])
    if k == "int21":
        return (fac[1], fac[2], fac[3], fac[4], fac[5], fac[6], fac[7])
    if k == "int22":
        return (fac[1], fac[2], fac[3], fac[4], fac[5], fac[6], fac[7], fac[8])
    if k == "mm_i":
        return (fac[1], fac[2], fac[3], fac[4])
    return ()


def eval_factor_dcal(fac: tuple, sids: Sequence[int], eng: Vienna1Engine) -> int:
    p = eng.params
    k = fac[0]

    def pt_of(a: int, b: int) -> int:
        return PAIR_CODE_MAP[(sids[a], sids[b])] + 1

    if k == "stack":
        return p["stack"][pt_of(fac[1], fac[2])][pt_of(fac[4], fac[3])]
    if k == "bulge1":
        return p["bulge"][1] + p["stack"][pt_of(fac[1], fac[2])][pt_of(fac[4], fac[3])]
    if k == "v1_tau":
        return p["TerminalAU"] if pt_of(fac[1], fac[2]) > 2 else 0
    if k == "v1_mlin":
        return p["MLintern"][pt_of(fac[1], fac[2])]
    if k == "v1_d3":
        return p["dangle3"][pt_of(fac[1], fac[2])][BIDX[sids[fac[3]]]]
    if k == "v1_d5":
        return p["dangle5"][pt_of(fac[1], fac[2])][BIDX[sids[fac[3]]]]
    if k == "v1_gap1":
        b = BIDX[sids[fac[5]]]
        return min(p["dangle3"][pt_of(fac[1], fac[2])][b], p["dangle5"][pt_of(fac[3], fac[4])][b])
    if k == "hp_tri_base":
        return p["hairpin"][3] + (p["TerminalAU"] if pt_of(fac[1], fac[2]) > 2 else 0)
    if k == "hp_mm":
        return eng.extrap("hairpin", fac[3]) + p["mismatchH"][pt_of(fac[1], fac[2])][BIDX[sids[fac[4]]]][BIDX[sids[fac[5]]]]
    if k == "hp_tetra_delta":
        return p["tetraloops"].get(tuple(sids[x] for x in range(fac[1], fac[2] + 1)), 0)
    if k == "int11":
        return p["int11"][pt_of(fac[1], fac[2])][pt_of(fac[4], fac[3])][BIDX[sids[fac[5]]]][BIDX[sids[fac[6]]]]
    if k == "int21":
        return p["int21"][pt_of(fac[1], fac[2])][pt_of(fac[3], fac[4])][BIDX[sids[fac[5]]]][BIDX[sids[fac[6]]]][BIDX[sids[fac[7]]]]
    if k == "int22":
        return p["int22"][pt_of(fac[1], fac[2])][pt_of(fac[4], fac[3])][BIDX[sids[fac[5]]]][BIDX[sids[fac[6]]]][BIDX[sids[fac[7]]]][BIDX[sids[fac[8]]]]
    if k == "mm_i":
        return p["mismatchI"][pt_of(fac[1], fac[2])][BIDX[sids[fac[3]]]][BIDX[sids[fac[4]]]]
    raise ValueError(f"unknown factor {k}")


# ---------------------------------------------------------------------------
# LNS CP-SAT Model (ZERO v.Proto() calls — safe on OR-Tools 9.15 / Py 3.14!)
# ---------------------------------------------------------------------------
class LNSModel:
    def __init__(
        self,
        spec: PuzzleSpec,
        eng: Vienna1Engine,
        base_ids: List[int],
        active: List[int],
        tgt_const: int,
        tgt_facs: Counter,
        rivals: List[Tuple[str, Set[Tuple[int, int]], int, Counter]],
        rng: random.Random,
        mode: str = "hamming",
        jitter: int = 0,
        smash_rival: Optional[str] = None,
        exact_all_rivals: bool = False,
        big_rival_thresh: int = 7,
        anti_slip_w: int = 10,
        anti_repeat_w: int = 16,
        exact_mode_pairs: Optional[Set[str]] = None,
    ):
        self.spec = spec
        self.eng = eng
        self.p = eng.params
        self.base_ids = base_ids
        self.active = sorted(active)
        self.active_set = set(self.active)
        self.model = cp_model.CpModel()
        m = self.model

        self._pair_canon_var: Dict[Tuple[int, int], object] = {}
        self._pair_is_canon: Dict[Tuple[int, int], cp_model.IntVar] = {}
        self._base_is: Dict[Tuple[int, int], cp_model.IntVar] = {}
        self._fac_cache: Dict[tuple, object] = {}
        self._var_domains: Dict[int, Tuple[int, ...]] = {}
        self._var_by_obj: Dict[int, cp_model.IntVar] = {}

        # Variables (locked positions NEVER in active!)
        self.x: Dict[int, cp_model.IntVar] = {}
        for i in self.active:
            v = m.NewIntVar(0, 3, f"x{i}")
            self.x[i] = v
            self._var_domains[id(v)] = (0, 1, 2, 3)

        # Target pairs forced canonical
        for i, j in spec.tgt_pairs:
            if i in self.active_set or j in self.active_set:
                self._get_canon_pair(i, j, must_be_canon=True)

        self._add_quotas()
        self._add_consecutive()

        # Target energy expression (only factors touching active)
        t_terms = []
        for fac, mult in tgt_facs.items():
            if not any(pos in self.active_set for pos in factor_positions(fac)):
                continue
            e = self._encode_factor(fac)
            if not isinstance(e, int):
                t_terms.append(mult * e)

        # Rival cuts: exact E(T) <= E(R) - 1 (breaks gap==0.0 ties!) or helix-breaker
        self.n_exact = 0
        self.n_breaker = 0
        self.used_approx = False
        exact_set = exact_mode_pairs or set()

        for r_ss, r_pairs, r_const, r_facs in rivals:
            r_only = r_pairs - spec.tgt_pairs_set
            dead = False
            canon_bools: List[cp_model.IntVar] = []
            for a, b in r_only:
                if a not in self.active_set and b not in self.active_set:
                    if (base_ids[a], base_ids[b]) not in PAIR_CODE_MAP:
                        dead = True
                        break
                else:
                    canon_bools.append(self._ensure_rival_pair(a, b))
            if dead:
                continue

            if smash_rival is not None and r_ss == smash_rival and canon_bools:
                m.AddBoolOr([cb.Not() for cb in canon_bools])
                self.n_breaker += 1
                self.used_approx = True
                continue

            force_exact = exact_all_rivals or (r_ss in exact_set)
            if (not force_exact) and len(r_only) >= big_rival_thresh and canon_bools:
                m.AddBoolOr([cb.Not() for cb in canon_bools])
                self.n_breaker += 1
                self.used_approx = True
                continue

            # Exact E(T) - E(R) <= -1 (in dcal/mol!)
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
            too_big = False
            for fac, mult in diff_facs.items():
                fps = factor_positions(fac)
                if not any(pos in self.active_set for pos in fps):
                    d_const += mult * eval_factor_dcal(fac, base_ids, eng)
                    continue
                # Guard against accidental huge int22 rival table blowup
                n_act = sum(1 for pos in set(fps) if pos in self.active_set)
                if fac[0] == "int22" and n_act >= 6 and (not force_exact) and canon_bools:
                    too_big = True
                    break
                e = self._encode_factor(fac)
                if isinstance(e, int):
                    d_const += mult * e
                else:
                    d_terms.append(mult * e)
            if too_big:
                m.AddBoolOr([cb.Not() for cb in canon_bools])
                self.n_breaker += 1
                self.used_approx = True
                continue

            if not canon_bools:
                if not d_terms:
                    if d_const > -1:
                        m.AddBoolOr([])  # UNSAT
                else:
                    m.Add(sum(d_terms) + d_const <= -1)
            else:
                if len(canon_bools) == 1:
                    vr = canon_bools[0]
                else:
                    vr = m.NewBoolVar(f"vr{self.n_exact}")
                    for cb in canon_bools:
                        m.AddImplication(vr, cb)
                    m.AddBoolOr([cb.Not() for cb in canon_bools] + [vr])
                if not d_terms:
                    if d_const > -1:
                        m.Add(vr == 0)
                else:
                    m.Add(sum(d_terms) + d_const <= -1).OnlyEnforceIf(vr)
            self.n_exact += 1

        # Objective
        obj_terms = []
        if mode == "hamming":
            for i in self.active:
                obj_terms.append(-65 * self._get_base_is(i, base_ids[i]))
            obj_terms.extend(t_terms)
        elif mode == "min_et_safe":
            obj_terms.extend(t_terms)
        elif mode == "jitter":
            obj_terms.extend(t_terms)
            for i in self.active:
                for b in range(4):
                    c = rng.randint(-jitter, jitter) if jitter > 0 else 0
                    if c:
                        obj_terms.append(c * self._get_base_is(i, b))
        elif mode == "feas":
            pass

        if mode != "feas":
            if anti_slip_w > 0:
                for a, b in bulge_slip_pairs(spec.tgt_pt, spec.tgt_pairs):
                    if a in self.active_set or b in self.active_set:
                        obj_terms.append(anti_slip_w * self._ensure_rival_pair(a, b))
            if anti_repeat_w > 0:
                for i in range(spec.n - 1):
                    if i not in self.active_set and (i + 1) not in self.active_set:
                        continue
                    for b in range(4):
                        w = anti_repeat_w * (2 if b in (1, 2) else 1)
                        if i in self.active_set and (i + 1) in self.active_set:
                            sa = m.NewBoolVar("")
                            b1 = self._get_base_is(i, b)
                            b2 = self._get_base_is(i + 1, b)
                            m.AddBoolAnd([b1, b2]).OnlyEnforceIf(sa)
                            m.AddBoolOr([b1.Not(), b2.Not()]).OnlyEnforceIf(sa.Not())
                            obj_terms.append(w * sa)
                        elif i in self.active_set and base_ids[i + 1] == b:
                            obj_terms.append(w * self._get_base_is(i, b))
                        elif (i + 1) in self.active_set and base_ids[i] == b:
                            obj_terms.append(w * self._get_base_is(i + 1, b))

        if obj_terms:
            m.Minimize(sum(obj_terms))
        for i in self.active:
            m.AddHint(self.x[i], base_ids[i])

    def _get_base_is(self, pos: int, b: int) -> cp_model.IntVar:
        key = (pos, b)
        v = self._base_is.get(key)
        if v is None:
            v = self.model.NewBoolVar("")
            self.model.Add(self.x[pos] == b).OnlyEnforceIf(v)
            self.model.Add(self.x[pos] != b).OnlyEnforceIf(v.Not())
            self._base_is[key] = v
        return v

    def _base_or_const(self, pos: int):
        return self.x[pos] if pos in self.active_set else self.base_ids[pos]

    def _ensure_rival_pair(self, a: int, b: int) -> cp_model.IntVar:
        key = (a, b) if a < b else (b, a)
        v = self._pair_is_canon.get(key)
        if v is not None:
            return v
        ia, ib = key
        m = self.model
        in_a, in_b = ia in self.active_set, ib in self.active_set
        if not in_a and not in_b:
            ok = 1 if (self.base_ids[ia], self.base_ids[ib]) in PAIR_CODE_MAP else 0
            v = m.NewConstant(ok)
            self._pair_is_canon[key] = v
            return v
        v = m.NewBoolVar("")
        if in_a and in_b:
            rows = [(x, y, 1 if (x, y) in PAIR_CODE_MAP else 0) for x in range(4) for y in range(4)]
            m.AddAllowedAssignments([self.x[ia], self.x[ib], v], rows)
        elif in_a:
            yb = self.base_ids[ib]
            rows = [(x, 1 if (x, yb) in PAIR_CODE_MAP else 0) for x in range(4)]
            m.AddAllowedAssignments([self.x[ia], v], rows)
        else:
            xa = self.base_ids[ia]
            rows = [(y, 1 if (xa, y) in PAIR_CODE_MAP else 0) for y in range(4)]
            m.AddAllowedAssignments([self.x[ib], v], rows)
        self._pair_is_canon[key] = v
        return v

    def _get_canon_pair(self, a: int, b: int, must_be_canon: bool = False):
        key = (a, b)
        if key in self._pair_canon_var:
            return self._pair_canon_var[key]
        in_a, in_b = a in self.active_set, b in self.active_set
        if not in_a and not in_b:
            c = PAIR_CODE_MAP.get((self.base_ids[a], self.base_ids[b]), -1)
            if c < 0:
                raise ValueError(f"fixed non-canonical pair {(a, b)}")
            self._pair_canon_var[key] = c
            return c
        m = self.model
        pv = m.NewIntVar(0, 5, "")
        rows = []
        as_ = range(4) if in_a else (self.base_ids[a],)
        bs_ = range(4) if in_b else (self.base_ids[b],)
        for xa in as_:
            for yb in bs_:
                c = PAIR_CODE_MAP.get((xa, yb))
                if c is not None:
                    if in_a and in_b:
                        rows.append((xa, yb, c))
                    elif in_a:
                        rows.append((xa, c))
                    else:
                        rows.append((yb, c))
        if not rows:
            m.AddBoolOr([])
            self._pair_canon_var[key] = 0
            return 0
        vars_in = ([self.x[a]] if in_a else []) + ([self.x[b]] if in_b else []) + [pv]
        if must_be_canon:
            m.AddAllowedAssignments(vars_in, rows)
            dom = tuple(sorted({r[-1] for r in rows}))
        else:
            # Rival pair may be non-canonical (pv only read when valid_r == 1!)
            ic = self._ensure_rival_pair(a, b)
            all_rows = []
            for xa in as_:
                for yb in bs_:
                    c = PAIR_CODE_MAP.get((xa, yb))
                    if c is not None:
                        tup = ((xa,) if in_a else ()) + ((yb,) if in_b else ()) + (c,)
                        all_rows.append(tup)
                    else:
                        tup = ((xa,) if in_a else ()) + ((yb,) if in_b else ()) + (0,)
                        all_rows.append(tup)
            m.AddAllowedAssignments(vars_in, all_rows)
            dom = tuple(sorted({r[-1] for r in all_rows}))
            _ = ic
        self._var_domains[id(pv)] = dom
        self._pair_canon_var[key] = pv
        return pv

    def _add_quotas(self) -> None:
        sp = self.spec
        if not sp.has_quota:
            return
        fixed = [0, 0, 0]
        terms = [[], [], []]
        m = self.model
        for i, j in sp.tgt_pairs:
            if i not in self.active_set and j not in self.active_set:
                cls = PAIR_CLASS_MAP.get((self.base_ids[i], self.base_ids[j]))
                if cls is not None:
                    fixed[cls] += 1
            else:
                pv = self._get_canon_pair(i, j, must_be_canon=True)
                if isinstance(pv, int):
                    fixed[PAIR_CLASS_OF_CODE[pv]] += 1
                else:
                    for cls, codes in ((0, (0, 1)), (1, (2, 3)), (2, (4, 5))):
                        dom = self._var_domains[id(pv)]
                        hits = [c for c in codes if c in dom]
                        if not hits:
                            continue
                        if len(hits) == len(dom):
                            fixed[cls] += 1
                            continue
                        bv = m.NewBoolVar("")
                        m.AddAllowedAssignments([pv, bv], [(c, 1 if c in hits else 0) for c in dom])
                        terms[cls].append(bv)
        bounds = ((sp.min_gc, sp.max_gc), (sp.min_gu, sp.max_gu), (sp.min_au, sp.max_au))
        for cls, (lo, hi) in enumerate(bounds):
            if lo is not None:
                if terms[cls]:
                    m.Add(sum(terms[cls]) >= lo - fixed[cls])
                elif fixed[cls] < lo:
                    m.AddBoolOr([])
            if hi is not None:
                if terms[cls]:
                    m.Add(sum(terms[cls]) <= hi - fixed[cls])
                elif fixed[cls] > hi:
                    m.AddBoolOr([])

    def _add_consecutive(self) -> None:
        sp = self.spec
        if not sp.max_consec:
            return
        m = self.model
        n = sp.n
        for b, max_run in sp.max_consec.items():
            win = max_run + 1
            for s in range(0, n - win + 1):
                end = s + win
                if not any(pos in self.active_set for pos in range(s, end)):
                    continue
                lits = []
                impossible = False
                for pos in range(s, end):
                    if pos not in self.active_set:
                        if self.base_ids[pos] != b:
                            impossible = True
                            break
                    else:
                        lits.append(self._get_base_is(pos, b).Not())
                if impossible:
                    continue
                if not lits:
                    m.AddBoolOr([])
                else:
                    m.AddBoolOr(lits)

    def _make_table_var(self, args: list, table_fn):
        var_idx = [k for k, a in enumerate(args) if not isinstance(a, int)]
        if not var_idx:
            return int(table_fn(args))
        domains = [self._var_domains[id(args[k])] for k in var_idx]
        rows = []
        vals_cur = list(args)
        lo = 10**9
        hi = -10**9

        def rec(di: int):
            nonlocal lo, hi
            if di == len(var_idx):
                e = int(table_fn(vals_cur))
                if e < lo:
                    lo = e
                if e > hi:
                    hi = e
                rows.append(tuple(vals_cur[var_idx[k]] for k in range(len(var_idx))) + (e,))
                return
            pk = var_idx[di]
            for v in domains[di]:
                vals_cur[pk] = v
                rec(di + 1)

        rec(0)
        if lo == hi:
            return lo
        ev = self.model.NewIntVar(lo, hi, "")
        self.model.AddAllowedAssignments([args[k] for k in var_idx] + [ev], rows)
        return ev

    def _encode_tetra_delta(self, i: int, j: int):
        positions = list(range(i, j + 1))
        tmap = self.p["tetraloops"]
        if all(pos not in self.active_set for pos in positions):
            return tmap.get(tuple(self.base_ids[pos] for pos in positions), 0)
        terms = []
        m = self.model
        for seq_tup, te in tmap.items():
            if te == 0:
                continue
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
            if not conds:
                terms.append(te)
            elif len(conds) == 1:
                terms.append(te * conds[0])
            else:
                hit = m.NewBoolVar("")
                m.AddBoolAnd(conds).OnlyEnforceIf(hit)
                m.AddBoolOr([c.Not() for c in conds] + [hit])
                terms.append(te * hit)
        return sum(terms) if terms else 0

    def _encode_factor(self, fac: tuple):
        cached = self._fac_cache.get(fac)
        if cached is not None:
            return cached
        p = self.p
        k = fac[0]
        if k == "stack":
            _, i, j, pp, qq = fac
            res = self._make_table_var([self._get_canon_pair(i, j), self._get_canon_pair(qq, pp)],
                                       lambda a: p["stack"][a[0] + 1][a[1] + 1])
        elif k == "bulge1":
            _, i, j, pp, qq = fac
            b1 = p["bulge"][1]
            res = self._make_table_var([self._get_canon_pair(i, j), self._get_canon_pair(qq, pp)],
                                       lambda a: b1 + p["stack"][a[0] + 1][a[1] + 1])
        elif k == "v1_tau":
            _, a, b = fac
            tau = p["TerminalAU"]
            res = self._make_table_var([self._get_canon_pair(a, b)], lambda x: tau if x[0] >= 2 else 0)
        elif k == "v1_mlin":
            _, a, b = fac
            ml = p["MLintern"]
            res = self._make_table_var([self._get_canon_pair(a, b)], lambda x: ml[x[0] + 1])
        elif k == "v1_d3":
            _, a, b, pos = fac
            d3 = p["dangle3"]
            res = self._make_table_var([self._get_canon_pair(a, b), self._base_or_const(pos)],
                                       lambda x: d3[x[0] + 1][BIDX[x[1]]])
        elif k == "v1_d5":
            _, a, b, pos = fac
            d5 = p["dangle5"]
            res = self._make_table_var([self._get_canon_pair(a, b), self._base_or_const(pos)],
                                       lambda x: d5[x[0] + 1][BIDX[x[1]]])
        elif k == "v1_gap1":
            _, a1, b1, a2, b2, pos = fac
            d3, d5 = p["dangle3"], p["dangle5"]
            res = self._make_table_var(
                [self._get_canon_pair(a1, b1), self._get_canon_pair(a2, b2), self._base_or_const(pos)],
                lambda x: min(d3[x[0] + 1][BIDX[x[2]]], d5[x[1] + 1][BIDX[x[2]]]),
            )
        elif k == "hp_tri_base":
            _, i, j = fac
            h3, tau = p["hairpin"][3], p["TerminalAU"]
            res = self._make_table_var([self._get_canon_pair(i, j)], lambda x: h3 + (tau if x[0] >= 2 else 0))
        elif k == "hp_mm":
            _, i, j, sz, s1, s2 = fac
            be = self.eng.extrap("hairpin", sz)
            mmh = p["mismatchH"]
            res = self._make_table_var(
                [self._get_canon_pair(i, j), self._base_or_const(s1), self._base_or_const(s2)],
                lambda x: be + mmh[x[0] + 1][BIDX[x[1]]][BIDX[x[2]]],
            )
        elif k == "hp_tetra_delta":
            res = self._encode_tetra_delta(fac[1], fac[2])
        elif k == "int11":
            _, i, j, pp, qq, si1, sj1 = fac
            tbl = p["int11"]
            res = self._make_table_var(
                [self._get_canon_pair(i, j), self._get_canon_pair(qq, pp),
                 self._base_or_const(si1), self._base_or_const(sj1)],
                lambda x: tbl[x[0] + 1][x[1] + 1][BIDX[x[2]]][BIDX[x[3]]],
            )
        elif k == "int21":
            _, a, b, c, d, s1, s2, s3 = fac
            tbl = p["int21"]
            res = self._make_table_var(
                [self._get_canon_pair(a, b), self._get_canon_pair(c, d),
                 self._base_or_const(s1), self._base_or_const(s2), self._base_or_const(s3)],
                lambda x: tbl[x[0] + 1][x[1] + 1][BIDX[x[2]]][BIDX[x[3]]][BIDX[x[4]]],
            )
        elif k == "int22":
            _, i, j, pp, qq, si1, sp1, sq1, sj1 = fac
            tbl = p["int22"]
            res = self._make_table_var(
                [self._get_canon_pair(i, j), self._get_canon_pair(qq, pp),
                 self._base_or_const(si1), self._base_or_const(sp1),
                 self._base_or_const(sq1), self._base_or_const(sj1)],
                lambda x: tbl[x[0] + 1][x[1] + 1][BIDX[x[2]]][BIDX[x[3]]][BIDX[x[4]]][BIDX[x[5]]],
            )
        elif k == "mm_i":
            _, a, b, s1, s2 = fac
            tbl = p["mismatchI"]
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
        solver.parameters.relative_gap_limit = 0.08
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
# LNS Neighborhood Selection: 2-3 hop defect junction + 10-25 donor pairs
# ---------------------------------------------------------------------------
def _build_pure_stack_donors(spec: PuzzleSpec, tgt_facs: Counter) -> List[Tuple[int, int]]:
    """Pairs whose target factors contain NO int21/int22 (so unfreezing them adds only tiny stack tables!)."""
    heavy: Set[int] = set()
    for fac in tgt_facs:
        if fac[0] in ("int22", "int21", "hp_tetra_delta"):
            heavy.update(factor_positions(fac))
    pure = [(i, j) for i, j in spec.tgt_pairs if i not in spec.locked and j not in spec.locked and i not in heavy and j not in heavy]
    fallback = [(i, j) for i, j in spec.tgt_pairs if i not in spec.locked and j not in spec.locked and (i, j) not in pure]
    return pure + fallback


def _select_lns_active(
    spec: PuzzleSpec,
    base_ids: List[int],
    pred_ss: str,
    tgt_facs: Counter,
    rng: random.Random,
    hops: int,
    n_donors: int,
    max_junc: int,
    quota_repair: bool = False,
) -> List[int]:
    n = spec.n
    tpt = spec.tgt_pt
    ppt = pair_table(pred_ss)
    active: Set[int] = set()

    def add_pos(p: int):
        if 0 <= p < n and p not in spec.locked:
            active.add(p)
            if tpt[p] >= 0 and tpt[p] not in spec.locked:
                active.add(tpt[p])

    if quota_repair:
        # Unfreeze excess-kind pairs (diverse across stems!) + 1-hop neighbors + deficient-kind donors
        ngc, ngu, nau, _ = count_classes(base_ids, spec.tgt_pairs)
        excess_cls: Set[int] = set()
        if spec.max_gc is not None and ngc > spec.max_gc:
            excess_cls.add(0)
        if spec.max_gu is not None and ngu > spec.max_gu:
            excess_cls.add(1)
        if spec.max_au is not None and nau > spec.max_au:
            excess_cls.add(2)
        if not excess_cls:
            if spec.min_gu is not None and ngu < spec.min_gu:
                excess_cls.add(2)
                excess_cls.add(0)
            if spec.min_au is not None and nau < spec.min_au:
                excess_cls.add(0)
                excess_cls.add(1)
            if spec.min_gc is not None and ngc < spec.min_gc:
                excess_cls.add(2)
                excess_cls.add(1)
        donors_all = _build_pure_stack_donors(spec, tgt_facs)
        cand_pairs = [(i, j) for i, j in donors_all if PAIR_CLASS_MAP.get((base_ids[i], base_ids[j]), -1) in excess_cls]
        if not cand_pairs:
            cand_pairs = list(donors_all)
        # Prioritize pure-stack pairs deeply buried in stems (least destabilizing when converted!)
        buried = []
        exposed = []
        for i, j in cand_pairs:
            in_stem = (i > 0 and tpt[i - 1] == j + 1) and (i + 1 < j - 1 and tpt[i + 1] == j - 1)
            if in_stem:
                buried.append((i, j))
            else:
                exposed.append((i, j))
        rng.shuffle(buried)
        rng.shuffle(exposed)
        picked = (buried + exposed)[:max(12, n_donors)]
        for i, j in picked:
            add_pos(i)
            add_pos(j)
            # Expand 1-2 sequence neighbors + touching target factors (crucial for triloop GC pairs like 3269701!)
            for p in (i, j):
                for q in (p - 2, p - 1, p + 1, p + 2):
                    if 0 <= q < n and tpt[q] < 0 and len(active) < max_junc + 2 * n_donors:
                        add_pos(q)
            if i + 1 < j - 1 and tpt[i + 1] == j - 1:
                add_pos(i + 1)
            if i > 0 and tpt[i - 1] == j + 1:
                add_pos(i - 1)
        # Also include touching loop/dangle/multiloop factors around each excess pair
        fac_list = list(tgt_facs.keys())
        seed_a = set(active)
        for fac in fac_list:
            if fac[0] == "int22":
                continue
            fps = factor_positions(fac)
            if any(p in seed_a for p in fps):
                for p in fps:
                    if len(active) >= max_junc + 2 * n_donors:
                        break
                    add_pos(p)
        # Also unfreeze any CONSECUTIVE_* violating positions
        if spec.max_consec:
            prev = -1
            run = 0
            for idx, b in enumerate(base_ids):
                if b == prev:
                    run += 1
                else:
                    prev = b
                    run = 1
                mr = spec.max_consec.get(b)
                if mr is not None and run > mr:
                    for q in range(max(0, idx - 2), min(n, idx + 2)):
                        add_pos(q)
        return sorted(active)

    # Normal defect-centered 2-3 hop junction window (15-35 nt)
    defects: Set[int] = set()
    for i in range(n):
        if ppt[i] != tpt[i]:
            defects.add(i)
            if tpt[i] >= 0:
                defects.add(tpt[i])
            if ppt[i] >= 0:
                defects.add(ppt[i])
    if not defects:
        # Fallback: pick random free pair
        if spec.tgt_pairs:
            i, j = rng.choice(spec.tgt_pairs)
            defects.update((i, j))

    # Focus on one defect cluster if multiple far-apart defects exist
    d_list = sorted(defects)
    if len(d_list) > 8:
        seed_p = rng.choice(d_list)
        defects = {p for p in d_list if abs(p - seed_p) <= 18 or (tpt[p] >= 0 and abs(tpt[p] - seed_p) <= 18)}
        if not defects:
            defects = {seed_p}

    # Build adjacency from target loops (touching factors share a junction!)
    frontier = set(defects)
    for p in frontier:
        add_pos(p)

    # Hop 1: immediate +/-1 sequence neighbors + all factors touching frontier
    fac_list = list(tgt_facs.keys())
    for h in range(hops):
        if len(active) >= max_junc:
            break
        cur = set(frontier)
        nxt: Set[int] = set()
        for p in cur:
            for q in (p - 1, p + 1):
                if 0 <= q < n and q not in spec.locked:
                    nxt.add(q)
        # Touching factors (skip huge int22 expansion on hop >= 2 if already big)
        for fac in fac_list:
            if h >= 1 and fac[0] == "int22" and len(active) >= 16:
                continue
            fps = factor_positions(fac)
            if any(q in cur for q in fps):
                for q in fps:
                    if q not in spec.locked:
                        nxt.add(q)
        # Shuffle additions slightly on later hops so restarts cover different sibling branches!
        cand_list = list(nxt - active)
        rng.shuffle(cand_list)
        for q in cand_list:
            if len(active) >= max_junc:
                break
            add_pos(q)
        frontier = active | nxt

    # Enforce pair-closure (never leave half of a target pair frozen if the other half is active? actually half is OK,
    # and for donor pairs we explicitly add both!). Now add 10-25 diverse distant pure-stack donor pairs!
    if n_donors > 0:
        donors_all = _build_pure_stack_donors(spec, tgt_facs)
        by_cls: List[List[Tuple[int, int]]] = [[], [], []]
        for i, j in donors_all:
            if i in active and j in active:
                continue
            if i in spec.locked or j in spec.locked:
                continue
            cls = PAIR_CLASS_MAP.get((base_ids[i], base_ids[j]), -1)
            if cls >= 0:
                by_cls[cls].append((i, j))
        # Prioritize 1-2 hop stem-neighbor donors first, then round-robin across GC/GU/AU!
        picked_d: List[Tuple[int, int]] = []
        used_d: Set[Tuple[int, int]] = set()
        for cls in range(3):
            near = [pr for pr in by_cls[cls] if any(abs(pr[0] - d) <= 4 or abs(pr[1] - d) <= 4 for d in defects)]
            rng.shuffle(near)
            for pr in near[:max(2, n_donors // 4)]:
                if len(picked_d) < n_donors and pr not in used_d:
                    picked_d.append(pr)
                    used_d.add(pr)
        for cls in range(3):
            rng.shuffle(by_cls[cls])
        idx_c = [0, 0, 0]
        while len(picked_d) < n_donors:
            prog = False
            for cls in (0, 1, 2):  # balanced GC, GU, AU reallocation!
                if len(picked_d) >= n_donors:
                    break
                while idx_c[cls] < len(by_cls[cls]) and by_cls[cls][idx_c[cls]] in used_d:
                    idx_c[cls] += 1
                if idx_c[cls] < len(by_cls[cls]):
                    pr = by_cls[cls][idx_c[cls]]
                    idx_c[cls] += 1
                    picked_d.append(pr)
                    used_d.add(pr)
                    prog = True
            if not prog:
                break
        for i, j in picked_d:
            active.add(i)
            active.add(j)

    return sorted(active)


# ---------------------------------------------------------------------------
# Quick 1-pos / 1-pair dangles=1 polish after any CP-SAT bp<=2 improvement
# ---------------------------------------------------------------------------
def _quick_1pos_polish(spec: PuzzleSpec, eng: Vienna1Engine, seq_s: str, cur_bp: int, cur_gap: int,
                       deadline: float) -> Tuple[bool, str, int, int, str]:
    sids = [BASE_TO_ID[c] for c in seq_s]
    pred, emfe = eng.fold(seq_s, spec.site_loop, spec.bonus_dcal)
    etgt = eng.energy_dcal(seq_s, spec.target, spec.site_loop, spec.bonus_dcal)
    ppt = pair_table(pred)
    tpt = spec.tgt_pt
    defs = {i for i in range(spec.n) if ppt[i] != tpt[i]}
    if not defs:
        if viol_count(spec, sids) == 0:
            return True, seq_s, 0, 0, pred
        return False, seq_s, 0, 0, pred

    cand_pos = set()
    for p in defs:
        for q in range(max(0, p - 2), min(spec.n, p + 3)):
            if q not in spec.locked:
                cand_pos.add(q)

    best_s, best_bp, best_gap, best_pred = seq_s, cur_bp, cur_gap, pred
    if viol_count(spec, sids) > 0:
        return False, best_s, best_bp, best_gap, best_pred

    # Check 1-base edits & 1-pair flips around defect
    tested: Set[str] = {seq_s}
    cands: List[str] = []
    for p in sorted(cand_pos):
        if tpt[p] < 0:
            for b in range(4):
                if b != sids[p]:
                    ns = list(sids)
                    ns[p] = b
                    if viol_count(spec, ns) == 0:
                        st = "".join(ID_TO_BASE[x] for x in ns)
                        if st not in tested:
                            tested.add(st)
                            cands.append(st)
        else:
            i, j = min(p, tpt[p]), max(p, tpt[p])
            if i not in spec.locked and j not in spec.locked and sids[i] != sids[j]:
                ns = list(sids)
                ns[i], ns[j] = ns[j], ns[i]
                if viol_count(spec, ns) == 0:
                    st = "".join(ID_TO_BASE[x] for x in ns)
                    if st not in tested:
                        tested.add(st)
                        cands.append(st)

    # Screen against current rival `pred` first
    scored = []
    for cs in cands:
        et = eng.energy_dcal(cs, spec.target, spec.site_loop, spec.bonus_dcal)
        er = eng.energy_dcal(cs, pred, spec.site_loop, spec.bonus_dcal)
        if et <= er + 10:
            scored.append((et - er, et, cs))
    scored.sort()
    for _, _, cs in scored[:20]:
        if time.monotonic() >= deadline:
            break
        pr, em = eng.fold(cs, spec.site_loop, spec.bonus_dcal)
        et = eng.energy_dcal(cs, spec.target, spec.site_loop, spec.bonus_dcal)
        bp = sum(1 for a, b in zip(pair_table(pr), tpt) if a != b) // 2
        gap = et - em
        if bp == 0 and pr == spec.target:
            return True, cs, 0, 0, pr
        if bp < best_bp or (bp == best_bp and gap < best_gap):
            best_s, best_bp, best_gap, best_pred = cs, bp, gap, pr
    return False, best_s, best_bp, best_gap, best_pred


def _build_bp0_per_locus_solve(
    spec: PuzzleSpec,
    eng: Vienna1Engine,
    base_seq: str,
    tgt_const: int,
    tgt_facs: Counter,
    deadline: float,
    seed: int,
    max_iters_per_locus: int = 32,
) -> Tuple[bool, str, int, int, int, int]:
    """Per-excess-pair recursive LNS CEGAR solver for bp=0 quota-only misses (GC 1..5 over, GU/AU short).

    Sweeps every excess-kind pair (gi, gj) (or deficient-kind convertible pair) inside its exact
    20-26 nt local stem+loop window using pure real-fold CEGAR (no noisy subopt cuts!).
    Whenever converting 1 pair stays bp=0 while reducing tviol by 1, recursively steps down
    from the new bp=0 sequence until tviol == 0 (SOLVED)!
    """
    tpt = spec.tgt_pt
    cur_seq = base_seq
    cur_ids = [BASE_TO_ID[c] for c in cur_seq]
    cur_tv = viol_count(spec, cur_ids)
    best_tv, best_bp, best_gap, best_seq = cur_tv, 0, 0, cur_seq
    cegar_tot = 0
    visited_bp0: Set[str] = {cur_seq}

    # First check if a single violation-reducing conversion yields bp=0 directly or small-bp window
    for step in range(cur_tv + 1):
        if cur_tv == 0 or time.monotonic() >= deadline - 0.3:
            break
        ngc, ngu, nau, _ = count_classes(cur_ids, spec.tgt_pairs)
        src_classes: Set[int] = set()
        if spec.max_gc is not None and ngc > spec.max_gc:
            src_classes.add(0)
        if spec.max_gu is not None and ngu > spec.max_gu:
            src_classes.add(1)
        if spec.max_au is not None and nau > spec.max_au:
            src_classes.add(2)
        if not src_classes:
            # Shortfall mode (e.g. GU: 34 < 38 -> convert AU or GC pairs into GU!)
            if spec.min_gu is not None and ngu < spec.min_gu:
                src_classes.update((2, 0))
            if spec.min_au is not None and nau < spec.min_au:
                src_classes.update((0, 1))
            if spec.min_gc is not None and ngc < spec.min_gc:
                src_classes.update((2, 1))
        # Candidate pairs ordered by lowest single-conversion target energy bump
        cand_prs: List[Tuple[int, int, int]] = []
        for i, j in spec.tgt_pairs:
            if i in spec.locked and j in spec.locked:
                continue
            cls = PAIR_CLASS_MAP.get((cur_ids[i], cur_ids[j]), -1)
            if cls in src_classes:
                # Score by whether pair is buried in a stem (easier to swap without popping helix!)
                buried = 0 if (i > 0 and tpt[i - 1] == j + 1 and i + 1 < j - 1 and tpt[i + 1] == j - 1) else 1
                cand_prs.append((buried, i, j))
        cand_prs.sort()

        # Pass A (fast 10-iter screen across ALL excess loci) -> Pass B (deep 36-iter on lowest-gap/bp loci!)
        loci_scores: List[Tuple[int, int, int, int, List[int]]] = []
        advanced = False
        # Relax spec for step-down: allow remaining excess minus 1 so CP-SAT focuses on fixing ONE pair cleanly at bp=0!
        step_spec = PuzzleSpec(
            spec.puzzle_id, spec.target, spec.tgt_pt, spec.tgt_pairs, spec.tgt_pairs_set,
            locked=spec.locked,
            max_gc=max(spec.max_gc, ngc - 1) if (spec.max_gc is not None and ngc > spec.max_gc) else spec.max_gc,
            min_gc=min(spec.min_gc, ngc + 1) if (spec.min_gc is not None and ngc < spec.min_gc) else spec.min_gc,
            min_gu=min(spec.min_gu, ngu + 1) if (spec.min_gu is not None and ngu < spec.min_gu) else spec.min_gu,
            max_gu=max(spec.max_gu, ngu - 1) if (spec.max_gu is not None and ngu > spec.max_gu) else spec.max_gu,
            min_au=min(spec.min_au, nau + 1) if (spec.min_au is not None and nau < spec.min_au) else spec.min_au,
            max_au=max(spec.max_au, nau - 1) if (spec.max_au is not None and nau > spec.max_au) else spec.max_au,
            max_consec=spec.max_consec, site_loop=spec.site_loop, bonus_dcal=spec.bonus_dcal,
        )

        # Build local windows for every candidate locus
        fac_list = list(tgt_facs.keys())
        windows: List[Tuple[int, int, List[int]]] = []
        for _, gi, gj in cand_prs:
            act: Set[int] = {gi, gj}
            for d in range(-4, 5):
                for p in (gi + d, gj - d):
                    if 0 <= p < spec.n and p not in spec.locked:
                        act.add(p)
                        if tpt[p] >= 0 and tpt[p] not in spec.locked:
                            act.add(tpt[p])
            for fac in fac_list:
                if fac[0] == "int22":
                    continue
                fps = factor_positions(fac)
                if any(x in act for x in fps):
                    for x in fps:
                        if x not in spec.locked:
                            act.add(x)
            act_l = sorted(act)
            if len(act_l) > 26:
                act_l = sorted(act_l, key=lambda p: min(abs(p - gi), abs(p - gj)))[:26]
                act_l.sort()
            windows.append((gi, gj, act_l))

        # Two passes: fast 10-iter screen across up to 24 loci, then deep 36-iter on top 8 (ranked by min gap, then bp!)
        for pass_idx, (n_it, max_w) in enumerate(((10, 24), (max_iters_per_locus, 8))):
            if advanced or time.monotonic() >= deadline - 0.3:
                break
            use_wins = windows[:max_w] if pass_idx == 0 else [(g1, g2, w) for _, _, g1, g2, w in sorted(loci_scores)[:max_w]]
            if not use_wins:
                break
            for w_idx, (gi, gj, act_l) in enumerate(use_wins):
                if time.monotonic() >= deadline - 0.3:
                    break
                rivals: List[Tuple[str, Set[Tuple[int, int]], int, Counter]] = []
                seen_loc: Set[str] = {cur_seq}
                loc_best_bp, loc_best_gap = 999, 99999
                for it in range(n_it):
                    if time.monotonic() >= deadline - 0.2:
                        break
                    cegar_tot += 1
                    mode = "min_et_safe" if it % 3 == 0 else ("hamming" if it % 3 == 1 else "jitter")
                    try:
                        mdl = LNSModel(
                            step_spec, eng, cur_ids, act_l, tgt_const, tgt_facs, rivals[-24:],
                            random.Random(seed + step * 5003 + pass_idx * 997 + gi * 31 + it),
                            mode=mode, jitter=20, big_rival_thresh=7, anti_slip_w=12, anti_repeat_w=16,
                        )
                    except ValueError:
                        break
                    cand, _ = mdl.solve(timeout_s=min(0.45, max(0.12, deadline - time.monotonic())), seed=seed + cegar_tot)
                    if cand is None:
                        if len(rivals) > 3:
                            rivals = rivals[-3:]
                            continue
                        break
                    if cand in seen_loc:
                        continue
                    seen_loc.add(cand)
                    pr, em = eng.fold(cand, spec.site_loop, spec.bonus_dcal)
                    et = eng.energy_dcal(cand, spec.target, spec.site_loop, spec.bonus_dcal)
                    bp = sum(1 for a, b in zip(pair_table(pr), tpt) if a != b) // 2
                    gap = et - em
                    cids = [BASE_TO_ID[c] for c in cand]
                    tv_full = viol_count(spec, cids)
                    if tv_full == 0 and bp == 0 and pr == spec.target:
                        return True, cand, 0, 0, 0, cegar_tot
                    if (tv_full == 0, -tv_full, -bp, -gap) > (best_tv == 0, -best_tv, -best_bp, -best_gap):
                        best_tv, best_bp, best_gap, best_seq = tv_full, bp, gap, cand
                    if bp < loc_best_bp or (bp == loc_best_bp and gap < loc_best_gap):
                        loc_best_bp, loc_best_gap = bp, gap
                    # Recursive step-down if we reduced real tviol while keeping bp == 0!
                    if bp == 0 and tv_full < cur_tv and cand not in visited_bp0:
                        visited_bp0.add(cand)
                        cur_seq, cur_ids, cur_tv = cand, cids, tv_full
                        advanced = True
                        break
                    # Quick 1-pos polish on exact-quota bp<=2 hit!
                    if tv_full == 0 and bp <= 2 and time.monotonic() < deadline - 0.1:
                        ok_q, ps, pbp, pgap, _ = _quick_1pos_polish(spec, eng, cand, bp, gap, min(deadline, time.monotonic() + 0.5))
                        if ok_q:
                            return True, ps, 0, 0, 0, cegar_tot
                        if (pbp, pgap) < (best_bp, best_gap) and best_tv == 0:
                            best_bp, best_gap, best_seq = pbp, pgap, ps
                    rc, rf = decompose_v1(pr, eng, spec.site_loop, spec.bonus_dcal)
                    rivals.append((pr, pairs_set(pr), rc, rf))
                if advanced:
                    break
                if pass_idx == 0:
                    # Rank deep pass by min gap FIRST (proved decisive on 3332396: (81,128) had bp=17, gap=0.80!), then bp!
                    loci_scores.append((loc_best_gap, loc_best_bp, gi, gj, act_l))
        if not advanced:
            break
    return False, best_seq, best_bp, best_gap, best_tv, cegar_tot


# ---------------------------------------------------------------------------
# Main Iterative LNS CP-SAT CEGAR Loop
# ---------------------------------------------------------------------------
def solve_lns_cpsat(spec: PuzzleSpec, init_seqs: Sequence[str], seconds: float, seed: int) -> dict:
    t0 = time.monotonic()
    deadline = t0 + max(1.0, seconds)
    if spec.unsupported:
        return {"puzzle_id": spec.puzzle_id, "solved": False, "sequence": init_seqs[0] if init_seqs else "",
                "bp": 999, "gap": 999.0, "mode": f"lns_unsupported:{spec.unsupported}", "elapsed_s": 0.0}

    eng = Vienna1Engine()
    rng = random.Random(seed)
    tgt_const, tgt_facs = decompose_v1(spec.target, eng, spec.site_loop, spec.bonus_dcal)

    def eval_seq(s: str) -> Tuple[str, int, int, int, int]:
        pred, emfe = eng.fold(s, spec.site_loop, spec.bonus_dcal)
        etgt = eng.energy_dcal(s, spec.target, spec.site_loop, spec.bonus_dcal)
        bp = sum(1 for a, b in zip(pair_table(pred), spec.tgt_pt) if a != b) // 2
        sids = [BASE_TO_ID[c] for c in s]
        tv = viol_count(spec, sids)
        return pred, bp, etgt - emfe, tv, etgt

    seeds_clean = []
    for raw in init_seqs:
        s = raw.strip().upper().replace("T", "U")
        if len(s) == spec.n and s not in seeds_clean:
            seeds_clean.append(s)
    if not seeds_clean:
        return {"puzzle_id": spec.puzzle_id, "solved": False, "sequence": "", "bp": 999, "gap": 999.0,
                "mode": "lns_no_seed", "elapsed_s": round(time.monotonic() - t0, 3)}

    def is_better(a, b) -> bool:
        # tuple: (tv, bp, gap_dcal, etgt_dcal)
        if (a[0] == 0) != (b[0] == 0):
            return a[0] == 0
        return a < b

    best_seq = seeds_clean[0]
    best_pred, best_bp, best_gap, best_tv, best_et = eval_seq(best_seq)
    if best_tv == 0 and best_bp == 0 and best_pred == spec.target:
        return {"puzzle_id": spec.puzzle_id, "solved": True, "sequence": best_seq, "bp": 0, "gap": 0.0,
                "tviol": 0, "mode": "lns_init_solved", "folds": eng.fold_count, "elapsed_s": round(time.monotonic() - t0, 3)}

    seed_infos = [(best_tv, best_bp, best_gap, best_et, best_seq, best_pred)]
    for s in seeds_clean[1:]:
        pr, bp, gap, tv, et = eval_seq(s)
        if tv == 0 and bp == 0 and pr == spec.target:
            return {"puzzle_id": spec.puzzle_id, "solved": True, "sequence": s, "bp": 0, "gap": 0.0,
                    "tviol": 0, "mode": "lns_init_solved", "folds": eng.fold_count, "elapsed_s": round(time.monotonic() - t0, 3)}
        seed_infos.append((tv, bp, gap, et, s, pr))
        if is_better((tv, bp, gap, et), (best_tv, best_bp, best_gap, best_et)):
            best_tv, best_bp, best_gap, best_et, best_seq, best_pred = tv, bp, gap, et, s, pr

    # Global rival cache: ss -> (pairs_set, const, facs)
    rival_cache: Dict[str, Tuple[Set[Tuple[int, int]], int, Counter]] = {}
    rival_order: List[str] = []

    def add_rival(rss: str) -> bool:
        if not rss or rss == spec.target or rss in rival_cache:
            return False
        rc, rf = decompose_v1(rss, eng, spec.site_loop, spec.bonus_dcal)
        rival_cache[rss] = (pairs_set(rss), rc, rf)
        rival_order.append(rss)
        return True

    for info in seed_infos:
        add_rival(info[5])

    # Dedicated fast recursive per-locus LNS CEGAR for bp=0 quota-only misses (GC 1..5 over, GU/AU short)!
    if best_tv > 0 and best_bp == 0 and best_tv <= 8 and time.monotonic() < deadline - 1.0:
        bp0_dl = min(deadline, time.monotonic() + max(5.0, (deadline - time.monotonic()) * 0.85))
        ok0, s0, bp0, gap0, tv0, cit0 = _build_bp0_per_locus_solve(
            spec, eng, best_seq, tgt_const, tgt_facs, bp0_dl, seed, max_iters_per_locus=36
        )
        cegar_iters_total += cit0
        if ok0:
            return {
                "puzzle_id": spec.puzzle_id, "solved": True, "sequence": s0, "bp": 0, "gap": 0.0,
                "tviol": 0, "mode": "lns_bp0_per_locus", "cegar_iters": cegar_iters_total,
                "folds": eng.fold_count, "elapsed_s": round(time.monotonic() - t0, 3),
            }
        if (tv0 == 0 and is_better((tv0, bp0, gap0, best_et), (best_tv, best_bp, best_gap, best_et))) or (bp0 <= 3 and best_bp > 10):
            best_tv, best_bp, best_gap, best_seq = tv0, bp0, gap0, s0
            best_pred, _ = eng.fold(best_seq, spec.site_loop, spec.bonus_dcal)
            add_rival(best_pred)

    # Pre-seed subopt rivals only when NOT using pure-local mode (big L keeps pure real-fold CEGAR crisp!)
    if spec.n <= 200 and not spec.site_loop and best_tv == 0:
        sub_delta = 100 if spec.n <= 120 else 60
        subs = eng.suboptimal(best_seq, sub_delta, max_structs=32, max_seconds=0.20)
        for st_s, _ in subs:
            if st_s != spec.target:
                add_rival(st_s)
                if len(rival_order) >= 16:
                    break

    # Build LNS schedule tailored to seed regime
    cegar_iters_total = 0
    blocks_run = 0
    feas_pool: List[Tuple[int, int, str]] = []  # (bp, gap_dcal, seq)
    seen_pool: Set[str] = set()
    cur_seq, cur_pred, cur_bp, cur_gap, cur_tv, cur_et = best_seq, best_pred, best_bp, best_gap, best_tv, best_et
    if best_tv == 0 and best_bp <= 3:
        feas_pool.append((best_bp, best_gap, best_seq))
        seen_pool.add(best_seq)
    unsat_blocks = 0

    while time.monotonic() < deadline:
        blocks_run += 1
        rem_total = deadline - time.monotonic()
        if rem_total < 0.25:
            break

        # Choose strategy
        if cur_tv > 0 and cur_bp <= 1:
            strat = "bp0_quota"
            hops, n_donors, max_junc = 2, (12 if blocks_run % 2 == 1 else 20), (24 if blocks_run % 2 == 1 else 36)
            obj_mode = "min_et_safe" if blocks_run % 2 == 1 else "hamming"
            smash = None
        else:
            extra_pairs = pairs_set(cur_pred) - spec.tgt_pairs_set
            cycle = blocks_run % 6
            if cycle == 1:
                # Pure local 24-nt defect window (0 distant donors, pure real-fold CEGAR — won 3332396!)
                strat = "pure_local_24"
                hops, n_donors, max_junc = 3, 0, 26
                obj_mode = "min_et_safe"
                smash = None
            elif cycle == 2:
                strat = "tight_1hop_donors"
                hops, n_donors, max_junc = 1, 6, 16
                obj_mode = "hamming"
                smash = cur_pred if (extra_pairs and not (spec.tgt_pairs_set - pairs_set(cur_pred))) else None
            elif cycle == 3:
                strat = "pure_local_jitter"
                hops, n_donors, max_junc = 3, 0, 26
                obj_mode = "jitter"
                smash = None
            elif cycle == 4:
                strat = "tight_2hop_donors"
                hops, n_donors, max_junc = 2, 12, 22
                obj_mode = "hamming"
                smash = None
            elif cycle == 5:
                strat = "wide_3hop_donors"
                hops, n_donors, max_junc = 3, 18, 30
                obj_mode = "min_et_safe"
                smash = cur_pred if extra_pairs else None
            else:
                strat = "surgical_tight"
                hops, n_donors, max_junc = 2, 10, 20
                obj_mode = "jitter"
                smash = cur_pred if extra_pairs else None

        # Switch between best_seq and other seed occasionally
        if blocks_run > 1 and blocks_run % 4 == 0 and len(seed_infos) > 1:
            si = rng.choice(seed_infos)
            cur_tv, cur_bp, cur_gap, cur_et, cur_seq, cur_pred = si
        else:
            cur_tv, cur_bp, cur_gap, cur_et, cur_seq, cur_pred = best_tv, best_bp, best_gap, best_et, best_seq, best_pred

        base_ids = [BASE_TO_ID[c] for c in cur_seq]
        active = _select_lns_active(
            spec, base_ids, cur_pred, tgt_facs, rng,
            hops=hops, n_donors=n_donors, max_junc=max_junc,
            quota_repair=(strat == "bp0_quota"),
        )
        if not active:
            continue

        # Local CEGAR loop for this LNS block
        block_dl = min(deadline, time.monotonic() + min(5.5, max(1.2, rem_total * 0.30)))
        # Keep rivals relevant to current sequence + most recent rivals (cap <= 28 for crisp solve times)
        local_rivals_ss: List[str] = []
        if cur_pred != spec.target:
            local_rivals_ss.append(cur_pred)
        for rss in reversed(rival_order):
            if rss not in local_rivals_ss:
                local_rivals_ss.append(rss)
            if len(local_rivals_ss) >= 26:
                break
        exact_set: Set[str] = {cur_pred} if cur_pred != spec.target else set()
        exact_all = False
        seen_block: Set[str] = {cur_seq}
        max_cegar = 18 if strat != "bp0_quota" else 12
        unsat_streak = 0
        block_got_cand = False

        for cit in range(max_cegar):
            if time.monotonic() >= block_dl:
                break
            cegar_iters_total += 1
            riv_tuples = [(rs, *rival_cache[rs]) for rs in local_rivals_ss if rs in rival_cache]
            per_step_s = min(0.75, max(0.18, (block_dl - time.monotonic()) / max(1, min(5, max_cegar - cit))))
            try:
                mdl = LNSModel(
                    spec, eng, base_ids, active, tgt_const, tgt_facs, riv_tuples, rng,
                    mode=obj_mode, jitter=18 if obj_mode == "jitter" else 0,
                    smash_rival=smash, exact_all_rivals=exact_all,
                    big_rival_thresh=7,
                    anti_slip_w=10, anti_repeat_w=16,
                    exact_mode_pairs=exact_set,
                )
            except ValueError:
                break
            cand, sname = mdl.solve(timeout_s=per_step_s, seed=seed + blocks_run * 1009 + cit * 37)
            if cand is None:
                unsat_streak += 1
                if smash is not None:
                    smash = None
                    continue
                if mdl.used_approx and not exact_all:
                    exact_all = True
                    continue
                if strat == "bp0_quota" and len(active) < 52 and unsat_streak <= 2:
                    # Expand around active bases by 1 hop so triloop/multiloop quota fixes gain freedom!
                    act_set = set(active)
                    for p in list(act_set):
                        for q in (p - 1, p + 1):
                            if 0 <= q < spec.n and q not in spec.locked:
                                act_set.add(q)
                                if spec.tgt_pt[q] >= 0 and spec.tgt_pt[q] not in spec.locked:
                                    act_set.add(spec.tgt_pt[q])
                    active = sorted(act_set)[:56]
                    continue
                if len(local_rivals_ss) > 2:
                    local_rivals_ss = ([r for r in local_rivals_ss if r == cur_pred][:1] +
                                       local_rivals_ss[1:max(2, len(local_rivals_ss) // 2)])
                    exact_all = False
                    continue
                if strat == "bp0_quota" and local_rivals_ss:
                    local_rivals_ss = []
                    exact_all = False
                    continue
                if strat != "bp0_quota" and unsat_streak >= 2 and cit <= 1:
                    # Force next cycle block (e.g. wide_3hop_donors) when tight block is instantaneously UNSAT!
                    break
                break
            unsat_streak = 0
            block_got_cand = True

            if cand in seen_block:
                break
            seen_block.add(cand)

            pr, bp, gap, tv, et = eval_seq(cand)
            if tv == 0 and bp <= 3 and cand not in seen_pool:
                seen_pool.add(cand)
                feas_pool.append((bp, gap, cand))
                feas_pool.sort()
                if len(feas_pool) > 8:
                    feas_pool.pop()
            if tv == 0 and bp == 0 and pr == spec.target:
                return {
                    "puzzle_id": spec.puzzle_id,
                    "solved": True,
                    "sequence": cand,
                    "bp": 0,
                    "gap": 0.0,
                    "tviol": 0,
                    "mode": f"lns_{strat}",
                    "active_n": len(active),
                    "blocks": blocks_run,
                    "cegar_iters": cegar_iters_total,
                    "folds": eng.fold_count,
                    "elapsed_s": round(time.monotonic() - t0, 3),
                }

            improved = is_better((tv, bp, gap, et), (best_tv, best_bp, best_gap, best_et))
            if improved:
                best_tv, best_bp, best_gap, best_et, best_seq, best_pred = tv, bp, gap, et, cand, pr
                cur_tv, cur_bp, cur_gap, cur_et, cur_seq, cur_pred = tv, bp, gap, et, cand, pr
                # Quick 1-pos dangles=1 polish on any new bp<=2 feasible state!
                if tv == 0 and bp <= 2 and time.monotonic() < deadline - 0.1:
                    ok_p, ps, pbp, pgap, ppr = _quick_1pos_polish(spec, eng, cand, bp, gap, min(deadline, time.monotonic() + 0.6))
                    if ok_p:
                        return {
                            "puzzle_id": spec.puzzle_id,
                            "solved": True,
                            "sequence": ps,
                            "bp": 0,
                            "gap": 0.0,
                            "tviol": 0,
                            "mode": f"lns_{strat}+q1",
                            "active_n": len(active),
                            "blocks": blocks_run,
                            "cegar_iters": cegar_iters_total,
                            "folds": eng.fold_count,
                            "elapsed_s": round(time.monotonic() - t0, 3),
                        }
                    if pbp < best_bp or (pbp == best_bp and pgap < best_gap):
                        best_bp, best_gap, best_seq, best_pred = pbp, pgap, ps, ppr
                        cur_bp, cur_gap, cur_seq, cur_pred = pbp, pgap, ps, ppr
                        if ps not in seen_pool:
                            seen_pool.add(ps)
                            feas_pool.append((pbp, pgap, ps))
                            feas_pool.sort()
                            if len(feas_pool) > 8:
                                feas_pool.pop()
                        add_rival(ppr)
                        if ppr not in local_rivals_ss:
                            local_rivals_ss.insert(0, ppr)
                            exact_set.add(ppr)
                # Refresh subopt rivals when we achieve a big improvement (e.g. bp0_quota!)
                if bp <= 1 and tv == 0 and spec.n <= 260 and not spec.site_loop:
                    subs = eng.suboptimal(cur_seq, 100, max_structs=20, max_seconds=0.15)
                    for st_s, _ in subs:
                        if st_s != spec.target:
                            add_rival(st_s)
                if strat == "bp0_quota" and tv == 0:
                    break

            add_rival(pr)
            if pr not in local_rivals_ss:
                local_rivals_ss.insert(0, pr)
                exact_set.add(pr)
                if len(local_rivals_ss) > 28:
                    local_rivals_ss.pop()
            else:
                if pr not in exact_set:
                    exact_set.add(pr)
                else:
                    obj_mode = "jitter"

        if block_got_cand:
            unsat_blocks = 0
        else:
            unsat_blocks += 1
            if unsat_blocks >= 12 and strat != "bp0_quota":
                break

    return {
        "puzzle_id": spec.puzzle_id,
        "solved": False,
        "sequence": best_seq,
        "bp": best_bp,
        "gap": round(best_gap / 100.0, 4),
        "tviol": best_tv,
        "mode": "lns_cpsat_best",
        "blocks": blocks_run,
        "cegar_iters": cegar_iters_total,
        "rivals_seen": len(rival_order),
        "folds": eng.fold_count,
        "pool": [x[2] for x in feas_pool[:6]],
        "elapsed_s": round(time.monotonic() - t0, 3),
    }


def run_self_test(csv_path: str, seeds_json: str) -> int:
    eng = Vienna1Engine()
    rows = list(csv.DictReader(open(csv_path)))
    seeds = json.load(open(seeds_json)) if seeds_json and os.path.exists(seeds_json) else {}
    checked = 0
    fails = 0
    for r in rows:
        pid = str(r["puzzle_id"])
        spec = parse_puzzle_row(r)
        if spec.unsupported:
            continue
        sd = seeds.get(pid, {})
        seq = (sd.get("best_near_seq") or sd.get("best_feas_seq") or "").strip().upper().replace("T", "U")
        if len(seq) != spec.n:
            continue
        sids = [BASE_TO_ID[c] for c in seq]
        pred, _ = eng.fold(seq, spec.site_loop, spec.bonus_dcal)
        for ss in (spec.target, pred):
            ref = eng.energy_dcal(seq, ss, spec.site_loop, spec.bonus_dcal)
            c, facs = decompose_v1(ss, eng, spec.site_loop, spec.bonus_dcal)
            got = c + sum(m * eval_factor_dcal(f, sids, eng) for f, m in facs.items())
            checked += 1
            if got != ref:
                fails += 1
                print(f"MISMATCH {pid} ref={ref} got={got} diff={got - ref}")
    print(f"SELF_TEST: {checked - fails}/{checked} EXACT dcal (fails={fails})")
    return 0 if fails == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", default="")
    ap.add_argument("--init-seq", default="", help="Comma-separated seed sequence(s)")
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--seconds", type=float, default=25.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return run_self_test(args.csv, args.seeds_json)

    rows = {str(r["puzzle_id"]): r for r in csv.DictReader(open(args.csv))}
    row = rows[str(args.puzzle_id)]
    spec = parse_puzzle_row(row)
    init_seqs = [x.strip() for x in args.init_seq.split(",") if x.strip()]
    if args.seeds_json and os.path.exists(args.seeds_json):
        sd = json.load(open(args.seeds_json)).get(str(args.puzzle_id), {})
        for k in ("best_feas_seq", "best_near_seq"):
            v = (sd.get(k) or "").strip()
            if v and v not in init_seqs:
                init_seqs.append(v)

    res = solve_lns_cpsat(spec, init_seqs, seconds=args.seconds, seed=args.seed)
    print(json.dumps(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
