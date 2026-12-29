#!/usr/bin/env python3
"""Native EternaFold / LinearFoldE drop-in replacement for inv_rna's `core._vienna`.

Backed by `libefold_fast.so` (C++ wrapper over live rnanvil/src/engine_efold.hpp)
and, for LinearFoldE mode, persistent `omni_plugins/lfe_driver.py` (`linearfold_e`).

Zero on-disk edits to `inv_rna`. Installs strictly inside the child process via
`sys.modules["core._vienna"] = mod` BEFORE importing `core`.

Sign convention:
  - `libefold_fast.so` returns raw EternaFold log-odds score (HIGHER = more stable).
  - `core._vienna` returns energy (LOWER = more stable), so energy = -score.
"""
from __future__ import annotations

import ctypes
import functools
import heapq
import math
import os
import sys
import threading
import types
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
BASES = "ACGU"
BI = {"A": 0, "C": 1, "G": 2, "U": 3}
# Canonical pairs: (G,C), (C,G), (A,U), (U,A), (G,U), (U,G)
PAIRS_INT = ((2, 1), (1, 2), (0, 3), (3, 0), (2, 3), (3, 2))
PAIRS_STR = ("CG", "GC", "GU", "UG", "AU", "UA")  # Vienna 1..6 pair type order
LOCK = threading.RLock()

SETTING_NAMES = {
    "temperature": "temperature",
    "dangles": "dangles",
    "no_lonely_pairs": "noLonelyPairs",
    "no_gu": "noGU",
    "no_closing_gu": "no_closingGU",
    "tetraloops": "tetra_loop",
}

JUDGE_SETTINGS = dict(
    dangles=1, fold_constrained=0, noLonelyPairs=0, noGU=0, no_closingGU=0,
    tetra_loop=1, energy_set=0, eos_debug=0, give_up=0, do_backtrack=1,
    james_rule=1, cut_point=-1, subopt_sorted=0, edit_backtrack=0, st_back=0,
    inv_verbose=0, temperature=37.0, backtrack_type=b"F",
)

_KIND_NAMES = ("external", "stack", "interior", "hairpin", "multi")


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def resolve_libefold() -> str:
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    return _first_existing(
        os.environ.get("RNANVIL_LIBEF", ""),
        f"{eng_dir}/libefold_fast.so" if eng_dir else "",
        str(HERE / "libefold_fast.so"),
        str(HERE.parent / "engines" / "libefold_fast.so"),
        f"{ghome}/rhiju/rnanvil/engines/libefold_fast.so" if ghome else "",
    )


def resolve_ef_params() -> str:
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    return _first_existing(
        os.environ.get("RNANVIL_EFPARAMS", ""),
        os.environ.get("ETERNAFOLD_PARAMS", ""),
        f"{eng_dir}/EternaFoldParams.v1" if eng_dir else "",
        f"{ghome}/rhiju/rnanvil/engines/EternaFoldParams.v1" if ghome else "",
        f"{home}/src/eterna_engines/EternaFold/parameters/EternaFoldParams.v1" if home else "",
    )


def resolve_contrafold() -> str:
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    return _first_existing(
        os.environ.get("RNANVIL_CFBIN", ""),
        os.environ.get("ETERNAFOLD", ""),
        f"{eng_dir}/contrafold" if eng_dir else "",
        f"{ghome}/rhiju/rnanvil/engines/contrafold" if ghome else "",
        f"{home}/src/eterna_engines/EternaFold/src/contrafold" if home else "",
    )


def resolve_omni_plugins() -> str:
    ghome = os.environ.get("GROUP_HOME", "")
    for c in (
        os.environ.get("RNANVIL_OMNI_PLUGINS", ""),
        str(HERE),
        str(HERE.parent / "omni_plugins"),
        f"{ghome}/rhiju/rnanvil/omni_plugins" if ghome else "",
    ):
        if c and os.path.exists(os.path.join(c, "lfe_driver.py")):
            return c
    return ""


@dataclass
class Ensemble:
    energy: float
    bpp: np.ndarray
    centroid: str
    centroid_distance: float
    diversity: float
    mfe_frequency: float


class LibraryError(RuntimeError):
    pass


class EternaFoldLib:
    """Thin fork-safe ctypes binding to `libefold_fast.so`."""

    def __init__(self, so_path: Optional[str] = None, params_path: Optional[str] = None, cf_bin: Optional[str] = None):
        self.so_path = so_path or resolve_libefold()
        self.params_path = params_path or resolve_ef_params()
        self.cf_bin = cf_bin if cf_bin is not None else resolve_contrafold()
        if not self.so_path or not os.path.exists(self.so_path):
            raise FileNotFoundError(f"libefold_fast.so not found: {self.so_path!r}")
        if not self.params_path or not os.path.exists(self.params_path):
            raise FileNotFoundError(f"EternaFoldParams.v1 not found: {self.params_path!r}")

        lib = ctypes.CDLL(self.so_path)
        lib.ef_init.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.ef_init.restype = ctypes.c_int
        lib.ef_is_loaded.argtypes = []
        lib.ef_is_loaded.restype = ctypes.c_int
        lib.ef_viterbi_fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.ef_viterbi_fold.restype = ctypes.c_double
        lib.ef_viterbi_fold_exact.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.ef_viterbi_fold_exact.restype = ctypes.c_double
        lib.ef_target_score.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.ef_target_score.restype = ctypes.c_double
        lib.ef_loop_scores.argtypes = [
            ctypes.c_char_p, ctypes.c_char_p,
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ]
        lib.ef_loop_scores.restype = ctypes.c_int
        lib.ef_posteriors.argtypes = [
            ctypes.c_char_p, ctypes.c_double,
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double), ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.ef_posteriors.restype = ctypes.c_int
        lib.ef_contrafold_viterbi.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        lib.ef_contrafold_viterbi.restype = ctypes.c_int
        lib.ef_adaptive_walk.argtypes = [
            ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p,
            ctypes.c_int, ctypes.c_int, ctypes.c_uint, ctypes.c_int, ctypes.c_char_p,
        ]
        lib.ef_adaptive_walk.restype = ctypes.c_int
        lib.ef_export_params.argtypes = [ctypes.POINTER(ctypes.c_double)] * 11
        lib.ef_export_params.restype = ctypes.c_int

        rc = lib.ef_init(self.params_path.encode(), (self.cf_bin or "").encode())
        if rc != 0:
            raise RuntimeError(f"ef_init failed rc={rc} params={self.params_path}")
        self.lib = lib
        self._load_tables()

    def _load_tables(self) -> None:
        bp = (ctypes.c_double * 25)()
        hc = (ctypes.c_double * 25)()
        st = (ctypes.c_double * 625)()
        mm = (ctypes.c_double * 625)()
        dl = (ctypes.c_double * 125)()
        dr = (ctypes.c_double * 125)()
        bul = (ctypes.c_double * 5)()
        in11 = (ctypes.c_double * 25)()
        hp = (ctypes.c_double * 31)()
        sl = (ctypes.c_double * 961)()
        sc = (ctypes.c_double * 5)()
        assert self.lib.ef_export_params(bp, hc, st, mm, dl, dr, bul, in11, hp, sl, sc) == 0
        self.bp = np.array(bp, dtype=np.float64).reshape(5, 5)
        self.hc = np.array(hc, dtype=np.float64).reshape(5, 5)
        self.stack = np.array(st, dtype=np.float64).reshape(5, 5, 5, 5)
        self.mm = np.array(mm, dtype=np.float64).reshape(5, 5, 5, 5)
        self.dl = np.array(dl, dtype=np.float64).reshape(5, 5, 5)
        self.dr = np.array(dr, dtype=np.float64).reshape(5, 5, 5)
        self.bul = np.array(bul, dtype=np.float64)
        self.in11 = np.array(in11, dtype=np.float64).reshape(5, 5)
        self.hp = np.array(hp, dtype=np.float64)
        self.sl = np.array(sl, dtype=np.float64).reshape(31, 31)
        self.mb, self.mp, self.mu, self.ep, self.eu = [float(x) for x in sc]
        self.v64_A = self.hc[:, :, None, None] + self.dl[:, :, :, None] + self.dr[:, :, None, :]
        self.v64_B = self.hc[:, :, None, None] + self.mm

    def viterbi_fold(self, seq: str, exact: bool = True) -> Tuple[str, float]:
        s = seq.upper().replace("T", "U")
        buf = ctypes.create_string_buffer(len(s) + 1)
        if exact:
            sc = self.lib.ef_viterbi_fold_exact(s.encode(), buf)
        else:
            sc = self.lib.ef_viterbi_fold(s.encode(), buf)
        return buf.value.decode(), float(sc)

    def target_score(self, seq: str, structure: str) -> float:
        s = seq.upper().replace("T", "U")
        return float(self.lib.ef_target_score(s.encode(), structure.encode()))

    def loop_scores(self, seq: str, structure: str) -> List[Tuple[str, Optional[Tuple[int, int]], Optional[Tuple[int, int]], float]]:
        s = seq.upper().replace("T", "U")
        mx = len(s) + 16
        k_a = (ctypes.c_int * mx)()
        ci = (ctypes.c_int * mx)()
        cj = (ctypes.c_int * mx)()
        ii = (ctypes.c_int * mx)()
        ij = (ctypes.c_int * mx)()
        sa = (ctypes.c_double * mx)()
        nt = self.lib.ef_loop_scores(s.encode(), structure.encode(), k_a, ci, cj, ii, ij, sa, mx)
        if nt < 0:
            raise ValueError(f"ef_loop_scores failed len={len(s)}")
        if nt > mx:
            mx = nt + 4
            k_a = (ctypes.c_int * mx)()
            ci = (ctypes.c_int * mx)()
            cj = (ctypes.c_int * mx)()
            ii = (ctypes.c_int * mx)()
            ij = (ctypes.c_int * mx)()
            sa = (ctypes.c_double * mx)()
            nt = self.lib.ef_loop_scores(s.encode(), structure.encode(), k_a, ci, cj, ii, ij, sa, mx)
        out = []
        for idx in range(nt):
            kind = _KIND_NAMES[k_a[idx]]
            closing = (int(ci[idx]), int(cj[idx])) if ci[idx] >= 0 else None
            inner = (int(ii[idx]), int(ij[idx])) if ii[idx] >= 0 else None
            out.append((kind, closing, inner, float(sa[idx])))
        return out

    def posteriors(self, seq: str, cutoff: float = 1e-4) -> Tuple[float, List[Tuple[int, int, float]]]:
        s = seq.upper().replace("T", "U")
        n = len(s)
        mx = max(256, min(n * n // 2 + 16, 400000))
        oi = (ctypes.c_int * mx)()
        oj = (ctypes.c_int * mx)()
        op = (ctypes.c_double * mx)()
        lz = ctypes.c_double(0.0)
        nt = self.lib.ef_posteriors(s.encode(), float(cutoff), oi, oj, op, mx, ctypes.byref(lz))
        if nt < 0:
            raise RuntimeError(f"ef_posteriors failed len={n}")
        cp = min(nt, mx)
        hits = [(int(oi[k]) - 1, int(oj[k]) - 1, float(op[k])) for k in range(cp)]
        return float(lz.value), hits

    def contrafold_viterbi(self, seq: str) -> str:
        s = seq.upper().replace("T", "U")
        buf = ctypes.create_string_buffer(len(s) + 1)
        rc = self.lib.ef_contrafold_viterbi(s.encode(), buf)
        if rc != 0:
            raise RuntimeError(f"contrafold failed len={len(s)}")
        return buf.value.decode()

    def adaptive_walk(self, start: str, target: str, locked: Sequence[int] = (), max_steps: int = 2000,
                      max_ms: int = 3000, seed: int = 0, give_up: bool = False) -> Tuple[str, int]:
        s = start.upper().replace("T", "U")
        n = len(s)
        lmask = None
        if locked:
            arr = ["0"] * n
            for i in locked:
                if 0 <= int(i) < n:
                    arr[int(i)] = "1"
            lmask = "".join(arr).encode()
        out = ctypes.create_string_buffer(n + 1)
        bp = self.lib.ef_adaptive_walk(
            s.encode(), target.encode(), lmask,
            int(max_steps), int(max_ms), int(seed) & 0xFFFFFFFF, 1 if give_up else 0, out,
        )
        if bp < 0:
            raise ValueError("ef_adaptive_walk failed")
        return out.value.decode(), int(bp)

    def build_raw_params_vienna(self) -> Dict[str, Any]:
        """Export EternaFold weights (negated, centi-kcal ints) in Vienna 1.8.5 `raw_params()` layout."""
        def c(val: float) -> int:
            return int(round(-100.0 * float(val)))

        T = {pr: t for t, pr in enumerate(PAIRS_STR, 1)}
        B = {b: k for k, b in enumerate(BASES, 1)}
        stack = np.full((8, 8), 1000000, dtype=np.int32)
        mmH = np.zeros((8, 5, 5), dtype=np.int32)
        mmI = np.zeros((8, 5, 5), dtype=np.int32)
        mmM = np.zeros((8, 5, 5), dtype=np.int32)
        d5 = np.zeros((8, 5), dtype=np.int32)
        d3 = np.zeros((8, 5), dtype=np.int32)
        int11 = np.full((8, 8, 5, 5), 1000000, dtype=np.int32)
        int21 = np.full((8, 8, 5, 5, 5), 1000000, dtype=np.int32)
        int22 = np.full((8, 8, 5, 5, 5, 5), 1000000, dtype=np.int32)

        for a in PAIRS_STR:
            ai, aj = BI[a[0]], BI[a[1]]
            ta = T[a]
            for x in BASES:
                xi = BI[x]
                bx = B[x]
                d5[ta, bx] = c(self.dl[ai, aj, xi])
                d3[ta, bx] = c(self.dr[ai, aj, xi])
                for y in BASES:
                    yi = BI[y]
                    by = B[y]
                    v = c(self.v64_B[ai, aj, xi, yi])
                    mmH[ta, bx, by] = v
                    mmI[ta, bx, by] = v
                    mmM[ta, bx, by] = c(self.v64_A[ai, aj, xi, yi])
            for b in PAIRS_STR:
                # Vienna stack[outer][inner_rev]: outer=(a0,a1), inner=(b1,b0)
                bi_in, bj_in = BI[b[1]], BI[b[0]]
                tb = T[b]
                stack[ta, tb] = c(self.stack[ai, aj, bi_in, bj_in] + self.bp[bi_in, bj_in])
                for x in BASES:
                    xi = BI[x]
                    bx = B[x]
                    for y in BASES:
                        yi = BI[y]
                        by = B[y]
                        int11[ta, tb, bx, by] = c(
                            self.bp[bi_in, bj_in]
                            + self.v64_B[ai, aj, xi, yi]
                            + self.v64_B[b0 := BI[b[0]], b1 := BI[b[1]], yi, xi]
                            + self.sl[1, 1] + self.in11[xi, yi]
                        )

        hairpin = np.full(31, 1000000, dtype=np.int32)
        bulge = np.full(31, 1000000, dtype=np.int32)
        interior = np.full(31, 1000000, dtype=np.int32)
        for k in range(31):
            hairpin[k] = c(self.hp[k])
            if k >= 1:
                bulge[k] = c(self.sl[k, 0])
            if k >= 2:
                interior[k] = c(self.sl[k // 2, k - k // 2])

        # Populate int21 / int22 cleanly from additive mismatch decomposition
        for a in PAIRS_STR:
            ta = T[a]
            ai, aj = BI[a[0]], BI[a[1]]
            for b in PAIRS_STR:
                tb = T[b]
                b0, b1 = BI[b[0]], BI[b[1]]
                bp_in = self.bp[b1, b0]
                for x in range(4):
                    for y in range(4):
                        base_xy = bp_in + self.v64_B[ai, aj, x, y]
                        for z in range(4):
                            int21[ta, tb, x + 1, y + 1, z + 1] = c(
                                base_xy + self.v64_B[b0, b1, z, x] + self.sl[1, 2]
                            )
                            for w in range(4):
                                int22[ta, tb, x + 1, y + 1, z + 1, w + 1] = c(
                                    bp_in + self.v64_B[ai, aj, x, w]
                                    + self.v64_B[b0, b1, z, y] + self.sl[2, 2]
                                )

        return dict(
            stack=stack, hairpin=hairpin, bulge=bulge, internal_loop=interior,
            mismatchH=mmH, mismatchI=mmI, mismatchM=mmM,
            dangle5=d5, dangle3=d3, int11=int11, int21=int21, int22=int22,
            F_ninio=np.array([0, 0, 0, 0, 0], dtype=np.int32),
            MLintern=np.array([c(self.mp)] * 8, dtype=np.int32),
            TETRA_ENERGY=np.zeros(200, dtype=np.int32),
            Triloop_E=np.zeros(40, dtype=np.int32),
            lxc=0.0, MLbase=c(self.mu), MLclosing=c(self.mb),
            TerminalAU=0, DuplexInit=0, Tetraloops="", Triloops="",
            temperature=37.0, MAX_NINIO=0, tetra_loop=0, dangles=1,
        )

    def min_energy_sequences(self, target: str, fixed: Optional[str] = None, k: int = 1,
                             free_base: str = "A", lfe_cgua_fix: bool = False) -> List[Tuple[str, float]]:
        """Fast, exact-on-pairs tree DP producing low-energy (high-score) EternaFold sequences."""
        n = len(target)
        pt = [-1] * n
        stk: List[int] = []
        kids: Dict[int, List[int]] = {-1: []}
        for i, ch in enumerate(target):
            if ch == "(":
                par = stk[-1] if stk else -1
                kids.setdefault(par, []).append(i)
                kids[i] = []
                stk.append(i)
            elif ch == ")":
                j = stk.pop()
                pt[i] = j
                pt[j] = i

        allowed: List[Tuple[int, ...]] = []
        for i in range(n):
            fch = fixed[i].upper().replace("T", "U") if (fixed and i < len(fixed)) else "N"
            if fch in BI:
                allowed.append((BI[fch],))
            else:
                allowed.append((0, 1, 2, 3))

        def best_mm(a: int, b: int, p_l: int, p_r: int, table: np.ndarray) -> Tuple[float, int, int]:
            best = -1e30
            bl, br = 0, 0
            al = allowed[p_l] if 0 <= p_l < n else (4,)
            ar = allowed[p_r] if 0 <= p_r < n else (4,)
            for x in al:
                for y in ar:
                    v = float(table[a, b, x, y])
                    if v > best:
                        best = v
                        bl, br = x, y
            return best, bl, br

        # Compute DP bottom-up over pair nodes (state = (bi, bj) canonical pair)
        # Note: use iterative postorder to avoid recursion limits on L=4000!
        order: List[int] = []
        q = list(kids[-1])
        idx = 0
        while idx < len(q):
            u = q[idx]
            idx += 1
            order.append(u)
            q.extend(kids[u])
        order.reverse()

        fb_idx = BI.get(free_base.upper(), 0)
        dp_val: Dict[int, Dict[Tuple[int, int], float]] = {}
        dp_choice: Dict[int, Dict[Tuple[int, int], List[Tuple[int, int]]]] = {}
        dp_sub: Dict[int, Dict[Tuple[int, int], List[Tuple[int, int, int]]]] = {}

        def pair_opts(i: int, j: int) -> List[Tuple[int, int]]:
            ai, aj = set(allowed[i]), set(allowed[j])
            opts = [(a, b) for a, b in PAIRS_INT if a in ai and b in aj]
            return opts if opts else [(2, 1)]

        hp_cap = 30
        for i in order:
            j = pt[i]
            ch = kids[i]
            opts = pair_opts(i, j)
            vals: Dict[Tuple[int, int], float] = {}
            choices: Dict[Tuple[int, int], List[Tuple[int, int]]] = {}
            subs: Dict[Tuple[int, int], List[Tuple[int, int, int]]] = {}

            if not ch:
                hp_s = float(self.hp[min(j - i - 1, hp_cap)])
                for a, b in opts:
                    sc_mm, xl, xr = best_mm(a, b, i + 1, j - 1, self.v64_B)
                    vals[(a, b)] = float(self.bp[a, b]) + hp_s + sc_mm
                    cl = []
                    if i + 1 < j:
                        cl.append((i + 1, xl))
                    if j - 1 > i + 1:
                        cl.append((j - 1, xr))
                    choices[(a, b)] = cl
                    subs[(a, b)] = []
            elif len(ch) == 1:
                p = ch[0]
                q_ = pt[p]
                la = p - i - 1
                lb = j - q_ - 1
                sub_v = dp_val[p]
                for a, b in opts:
                    best_sc = -1e30
                    best_cl: List[Tuple[int, int]] = []
                    best_sp: Tuple[int, int, int] = (p, 2, 1)
                    for (c_, d_), inner_sc in sub_v.items():
                        if la == 0 and lb == 0:
                            st_v = float(self.stack[a, b, c_, d_])
                            if lfe_cgua_fix and (a, b, c_, d_) == (1, 2, 3, 0):
                                st_v = 0.4696145329
                            tot = float(self.bp[a, b]) + st_v + inner_sc
                            if tot > best_sc:
                                best_sc = tot
                                best_cl = []
                                best_sp = (p, c_, d_)
                        else:
                            sl_v = float(self.sl[min(la, 30), min(lb, 30)]) if la + lb <= 30 else -1e9
                            base_sc = float(self.bp[a, b]) + sl_v + inner_sc
                            # Exact for (1,0), (0,1), (1,1) and general single loops
                            if la == 1 and lb == 0:
                                b_l = -1e30
                                best_x = 0
                                for x in allowed[i + 1]:
                                    vv = (float(self.v64_B[a, b, x, d_])
                                          + float(self.v64_B[d_, c_, b, x])
                                          + float(self.bul[x]))
                                    if vv > b_l:
                                        b_l = vv
                                        best_x = x
                                tot = base_sc + b_l
                                if tot > best_sc:
                                    best_sc = tot
                                    best_cl = [(i + 1, best_x)]
                                    best_sp = (p, c_, d_)
                            elif la == 0 and lb == 1:
                                b_r = -1e30
                                best_y = 0
                                for y in allowed[j - 1]:
                                    vv = (float(self.v64_B[a, b, c_, y])
                                          + float(self.v64_B[d_, c_, y, a])
                                          + float(self.bul[y]))
                                    if vv > b_r:
                                        b_r = vv
                                        best_y = y
                                tot = base_sc + b_r
                                if tot > best_sc:
                                    best_sc = tot
                                    best_cl = [(j - 1, best_y)]
                                    best_sp = (p, c_, d_)
                            elif la == 1 and lb == 1:
                                b_11 = -1e30
                                bx, by = 0, 0
                                for x in allowed[i + 1]:
                                    for y in allowed[j - 1]:
                                        vv = (float(self.v64_B[a, b, x, y])
                                              + float(self.v64_B[d_, c_, y, x])
                                              + float(self.in11[x, y]))
                                        if vv > b_11:
                                            b_11 = vv
                                            bx, by = x, y
                                tot = base_sc + b_11
                                if tot > best_sc:
                                    best_sc = tot
                                    best_cl = [(i + 1, bx), (j - 1, by)]
                                    best_sp = (p, c_, d_)
                            else:
                                # General internal / bulge loop: optimize outer & inner mismatches independently when disjoint
                                s_out, ox, oy = best_mm(a, b, i + 1, j - 1, self.v64_B) if (la > 0 and lb > 0) else (
                                    (float(self.v64_B[a, b, c_, 0]), c_, 0) if la == 0 else (float(self.v64_B[a, b, 0, d_]), 0, d_)
                                )
                                if la == 0:
                                    # lb >= 2: inner pair (d_, c_) sees (q_+1, i)
                                    b_l = -1e30
                                    by1, by2 = 0, 0
                                    for y1 in allowed[j - 1]:
                                        s1 = float(self.v64_B[a, b, c_, y1])
                                        if s1 + 10.0 < b_l:
                                            pass
                                        for y2 in allowed[q_ + 1]:
                                            vv = s1 + float(self.v64_B[d_, c_, y2, a])
                                            if vv > b_l:
                                                b_l = vv
                                                by1, by2 = y1, y2
                                    tot = base_sc + b_l
                                    if tot > best_sc:
                                        best_sc = tot
                                        best_cl = [(j - 1, by1), (q_ + 1, by2)]
                                        best_sp = (p, c_, d_)
                                elif lb == 0:
                                    b_l = -1e30
                                    bx1, bx2 = 0, 0
                                    for x1 in allowed[i + 1]:
                                        s1 = float(self.v64_B[a, b, x1, d_])
                                        for x2 in allowed[p - 1]:
                                            vv = s1 + float(self.v64_B[d_, c_, b, x2])
                                            if vv > b_l:
                                                b_l = vv
                                                bx1, bx2 = x1, x2
                                    tot = base_sc + b_l
                                    if tot > best_sc:
                                        best_sc = tot
                                        best_cl = [(i + 1, bx1), (p - 1, bx2)]
                                        best_sp = (p, c_, d_)
                                else:
                                    s_in, iy, ix = best_mm(d_, c_, q_ + 1, p - 1, self.v64_B)
                                    tot = base_sc + s_out + s_in
                                    if tot > best_sc:
                                        best_sc = tot
                                        cl = []
                                        if la > 1 or lb >= 1:
                                            cl.append((i + 1, ox))
                                            cl.append((j - 1, oy))
                                        if q_ + 1 != j - 1:
                                            cl.append((q_ + 1, iy))
                                        if p - 1 != i + 1:
                                            cl.append((p - 1, ix))
                                        best_cl = cl
                                        best_sp = (p, c_, d_)
                    vals[(a, b)] = best_sc
                    choices[(a, b)] = best_cl
                    subs[(a, b)] = [best_sp]
            else:
                # Multiloop: greedy-exact per-branch A-dangle optimization (fast, near-exact)
                g_unp = 0
                prev_end = i
                for p in ch:
                    g_unp += max(0, p - prev_end - 1)
                    prev_end = pt[p]
                g_unp += max(0, j - prev_end - 1)
                branch_best: List[Tuple[int, int, int, float]] = []
                for p in ch:
                    q_ = pt[p]
                    bs = -1e30
                    bc, bd = 2, 1
                    for (c_, d_), inner_sc in dp_val[p].items():
                        sc_a, _, _ = best_mm(d_, c_, q_ + 1, p - 1, self.v64_A)
                        vv = inner_sc + sc_a + self.mp
                        if vv > bs:
                            bs = vv
                            bc, bd = c_, d_
                    branch_best.append((p, bc, bd, bs))
                sum_br = sum(x[3] for x in branch_best)
                subs_list = [(p, bc, bd) for p, bc, bd, _ in branch_best]
                for a, b in opts:
                    sc_cl, xl, xr = best_mm(a, b, i + 1, j - 1, self.v64_A)
                    vals[(a, b)] = float(self.bp[a, b]) + self.mb + self.mp + g_unp * self.mu + sc_cl + sum_br
                    cl = []
                    if pt[i + 1] < 0:
                        cl.append((i + 1, xl))
                    if pt[j - 1] < 0:
                        cl.append((j - 1, xr))
                    choices[(a, b)] = cl
                    subs[(a, b)] = subs_list

            dp_val[i] = vals
            dp_choice[i] = choices
            dp_sub[i] = subs

        # Backtrack best sequence (and optional k-1 perturbed near-optimal variants)
        results: List[Tuple[str, float]] = []
        seen_seqs = set()

        def build_one(force_root: Optional[Dict[int, Tuple[int, int]]] = None) -> str:
            arr = [allowed[idx][0] if len(allowed[idx]) == 1 else fb_idx for idx in range(n)]
            stack_bt: List[Tuple[int, int, int]] = []
            for p in kids[-1]:
                if force_root and p in force_root:
                    bc, bd = force_root[p]
                else:
                    bc, bd = max(dp_val[p], key=lambda ab: dp_val[p][ab])
                stack_bt.append((p, bc, bd))
            while stack_bt:
                p, a, b = stack_bt.pop()
                arr[p] = a
                arr[pt[p]] = b
                for pos, base_c in dp_choice[p][(a, b)]:
                    if 0 <= pos < n and len(allowed[pos]) > 1 and pt[pos] < 0:
                        arr[pos] = base_c
                for sp, sa, sb in dp_sub[p][(a, b)]:
                    stack_bt.append((sp, sa, sb))
            return "".join(BASES[x] for x in arr)

        seq0 = build_one()
        e0 = round(-self.target_score(seq0, target), 4)
        results.append((seq0, e0))
        seen_seqs.add(seq0)

        if k > 1 and kids[-1]:
            # Generate k-1 diverse root-pair alternatives
            for p in kids[-1]:
                if len(results) >= k:
                    break
                for ab, _ in sorted(dp_val[p].items(), key=lambda kv: -kv[1])[1:]:
                    sq = build_one({p: ab})
                    if sq not in seen_seqs:
                        seen_seqs.add(sq)
                        results.append((sq, round(-self.target_score(sq, target), 4)))
                        if len(results) >= k:
                            break
        return results[:k]


def term_positions_ef(kind: str, closing: Optional[Tuple[int, int]], inner: Optional[Tuple[int, int]], pt: Sequence[int]) -> Tuple[int, ...]:
    """Exact position dependencies for EternaFold / LinearFoldE loop terms."""
    n = len(pt)
    if kind == "stack" and closing and inner:
        return tuple(sorted({*closing, *inner}))
    if kind == "interior" and closing and inner:
        (i, j), (p, q) = closing, inner
        out = {i, j, p, q}
        for pos in (i + 1, j - 1, p - 1, q + 1):
            if 0 <= pos < n:
                out.add(pos)
        return tuple(sorted(out))
    if kind == "hairpin" and closing:
        i, j = closing
        return tuple(sorted({pos for pos in (i, i + 1, j - 1, j) if 0 <= pos < n}))

    def branches(lo: int, hi: int) -> List[Tuple[int, int]]:
        res, kk = [], lo + 1
        while kk < hi:
            if pt[kk] > kk:
                res.append((kk, pt[kk]))
                kk = pt[kk] + 1
            else:
                kk += 1
        return res

    lo, hi = closing if (kind == "multi" and closing) else (-1, n)
    out = set(closing) if (kind == "multi" and closing) else set()
    if kind == "multi":
        for pos in (lo + 1, hi - 1):
            if 0 <= pos < n:
                out.add(pos)
    for p, q in branches(lo, hi):
        out.add(p)
        out.add(q)
        for pos in (p - 1, q + 1):
            if 0 <= pos < n and lo < pos < hi:
                out.add(pos)
    return tuple(sorted(out))


def _make_common_vienna_module(
    ef: EternaFoldLib,
    fold_impl: Callable[[str], Tuple[str, float]],
    energy_impl: Callable[[str, str], float],
    loop_impl: Callable[[str, str], List[Tuple[str, Optional[Tuple[int, int]], Optional[Tuple[int, int]], float]]],
    lfe_cgua_fix: bool = False,
) -> types.ModuleType:
    mod = types.ModuleType("core._vienna")
    mod.LOCK = LOCK
    mod.JUDGE_SETTINGS = dict(JUDGE_SETTINGS)
    mod.SETTING_NAMES = dict(SETTING_NAMES)
    mod.Ensemble = Ensemble
    mod.LibraryError = LibraryError
    mod._ef = ef

    def settings():
        return dict(JUDGE_SETTINGS)

    def restore_judge_settings():
        return None

    def judged(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            with LOCK:
                return fn(*args, **kwargs)
        return wrapper

    def judged_variant(fn):
        @functools.wraps(fn)
        def wrapper(*args, settings=None, **kwargs):
            with LOCK:
                return fn(*args, **kwargs)
        return wrapper

    mod.settings = settings
    mod.restore_judge_settings = restore_judge_settings
    mod.judged = judged
    mod.judged_variant = judged_variant

    @judged
    def fold(seq: str) -> Tuple[str, float]:
        return fold_impl(seq)

    @judged
    def energy(seq: str, structure: str) -> float:
        return energy_impl(seq, structure)

    @judged
    def loop_energies(seq: str, structure: str):
        return loop_impl(seq, structure)

    # Preserve .__wrapped__ explicitly (inv_rna calls fold.__wrapped__ / loop_energies.__wrapped__)
    fold.__wrapped__ = fold_impl
    energy.__wrapped__ = energy_impl
    loop_energies.__wrapped__ = loop_impl

    @judged_variant
    def fold_variant(seq: str):
        return fold_impl(seq)

    @judged_variant
    def energy_variant(seq: str, structure: str):
        return energy_impl(seq, structure)

    @judged_variant
    def loop_energies_variant(seq: str, structure: str):
        return loop_impl(seq, structure)

    mod.fold = fold
    mod.energy = energy
    mod.loop_energies = loop_energies
    mod.fold_variant = fold_variant
    mod.energy_variant = energy_variant
    mod.loop_energies_variant = loop_energies_variant

    def _in_child(fn, *args, **kwargs):
        return fn(*args, **kwargs)

    mod.in_child = _in_child

    def _bpp_and_meta(seq: str, mea_gamma=None, profile=False):
        s = seq.upper().replace("T", "U")
        n = len(s)
        logZ, hits = ef.posteriors(s, cutoff=1e-4)
        bpp = np.zeros((n, n), dtype=np.float64)
        for i, j, p in hits:
            if 0 <= i < j < n:
                bpp[i, j] = p
                bpp[j, i] = p
        # Greedy centroid / MEA-like structure from BPP > 0.5 (or max-match for gamma)
        cen_pt = [-1] * n
        for i, j, p in sorted(hits, key=lambda x: -x[2]):
            if p <= 0.5:
                break
            if cen_pt[i] < 0 and cen_pt[j] < 0:
                cen_pt[i] = j
                cen_pt[j] = i
        cen = "".join("(" if cen_pt[i] > i else (")" if cen_pt[i] >= 0 else ".") for i in range(n))
        # EternaFold uses kT=1.0 log-odds units (P(st) = exp(score(st) - logZ) = exp((ens_e - e_st)))
        ens_e = round(-logZ, 4)
        st_mfe, e_mfe = fold_impl(s)
        mfe_freq = math.exp(max(-700.0, min(0.0, ens_e - e_mfe)))
        p_sum = bpp.sum(axis=1)
        p_unp = np.clip(1.0 - p_sum, 0.0, 1.0)
        c_dist = float(sum(
            (1.0 - bpp[i, cen_pt[i]]) if cen_pt[i] >= 0 else (1.0 - p_unp[i])
            for i in range(n)
        ))
        diversity = float(np.sum(bpp * (1.0 - bpp)))
        out: Dict[str, Any] = dict(
            energy=ens_e,
            bpp=bpp,
            centroid=cen,
            centroid_distance=c_dist,
            diversity=diversity,
            mfe_frequency=mfe_freq,
        )
        if profile:
            prof = []
            for i in range(n):
                p_open = float(bpp[i, i + 1:].sum()) if i + 1 < n else 0.0
                p_close = float(bpp[i, :i].sum()) if i > 0 else 0.0
                prof.append((p_open, p_close, float(p_unp[i])))
            out["profile"] = prof
        if mea_gamma is not None:
            out["mea"] = (cen, 0.0)
        return out

    @judged
    def partition(seq: str):
        d = _bpp_and_meta(seq)
        return Ensemble(
            energy=d["energy"], bpp=d["bpp"], centroid=d["centroid"],
            centroid_distance=d["centroid_distance"], diversity=d["diversity"],
            mfe_frequency=d["mfe_frequency"],
        )

    @judged_variant
    def partition_full(seq: str, mea_gamma=None, profile=False):
        return _bpp_and_meta(seq, mea_gamma=mea_gamma, profile=profile)

    @judged
    def probability(seq: str, structure: str, ensemble_energy: float) -> float:
        e_st = energy_impl(seq, structure)
        return math.exp(max(-700.0, min(0.0, float(ensemble_energy) - float(e_st))))

    mod.partition = partition
    mod.partition_full = partition_full
    mod.probability = probability

    @judged
    def inverse_fold(start: str, structure: str, locked=(), alphabet="AUGC", give_up=False, seed=None):
        s_out, bp = ef.adaptive_walk(
            start, structure, locked=locked or (),
            max_steps=max(400, min(3000, 6 * len(structure))),
            max_ms=2500 if len(structure) <= 450 else 4500,
            seed=int(seed or 0),
            give_up=bool(give_up),
        )
        return s_out, bp, None

    mod.inverse_fold = inverse_fold

    @judged_variant
    def sample_structures(seq: str, k: int, seed=None):
        # Lightweight deterministic fallback: return MFE structure (avoid crashes in solver_d)
        st, _ = fold_impl(seq)
        return [st] * max(1, int(k))

    @judged_variant
    def suboptimal(seq: str, delta: float, max_structures: int, max_seconds: float, settings=None):
        st, e = fold_impl(seq)
        return [(st, e)], False

    @judged_variant
    def fold_constrained(seq: str, constraint: str):
        return fold_impl(seq)

    @judged
    def distance(s1: str, s2: str, kind: str, alignment: bool):
        def _pt(st):
            pt = [-1] * len(st)
            stk = []
            for i, c in enumerate(st):
                if c == "(":
                    stk.append(i)
                elif c == ")" and stk:
                    j = stk.pop()
                    pt[i] = j
                    pt[j] = i
            return pt
        p1, p2 = _pt(s1), _pt(s2)
        d = sum(1 for i in range(len(p1)) if p1[i] > i and p2[i] != p1[i])
        d += sum(1 for i in range(len(p2)) if p2[i] > i and p1[i] != p2[i])
        return float(d), None

    def represent(structure: str, kind: str) -> str:
        return structure

    mod.sample_structures = sample_structures
    mod.suboptimal = suboptimal
    mod.fold_constrained = fold_constrained
    mod.distance = distance
    mod.represent = represent

    raw_p = ef.build_raw_params_vienna()

    @judged_variant
    def raw_params():
        return raw_p

    mod.raw_params = raw_params

    def min_energy_sequences(target: str, fixed=None, k: int = 1, free_base: str = "A"):
        return ef.min_energy_sequences(target, fixed=fixed, k=k, free_base=free_base, lfe_cgua_fix=lfe_cgua_fix)

    mod.min_energy_sequences = min_energy_sequences
    return mod


def _count_cgua_stacks(seq: str, structure: str) -> int:
    """Count stacked pairs where outer=(C,G) and inner=(U,A) (linearfold_e binary quirk)."""
    n = len(seq)
    if n != len(structure):
        return 0
    cnt = 0
    stk: List[int] = []
    pt = [-1] * n
    for j, c in enumerate(structure):
        if c == "(":
            stk.append(j)
        elif c == ")" and stk:
            i = stk.pop()
            pt[i] = j
            pt[j] = i
    for i in range(n - 1):
        j = pt[i]
        if j > i + 2 and pt[i + 1] == j - 1:
            if seq[i] == "C" and seq[j] == "G" and seq[i + 1] == "U" and seq[j - 1] == "A":
                cnt += 1
    return cnt


def make_efold_module(
    so_path: Optional[str] = None,
    params_path: Optional[str] = None,
    cf_bin: Optional[str] = None,
    target_for_cert: Optional[str] = None,
    use_f32_search: bool = False,
) -> types.ModuleType:
    """Create a complete EternaFold `core._vienna` drop-in module."""
    ef = EternaFoldLib(so_path=so_path, params_path=params_path, cf_bin=cf_bin)
    fold_cache: OrderedDict[str, Tuple[str, float]] = OrderedDict()
    cf_cache: Dict[str, str] = {}
    max_cache = 32768

    def fold_impl(seq: str) -> Tuple[str, float]:
        s = seq.upper().replace("T", "U")
        hit = fold_cache.get(s)
        if hit is not None:
            fold_cache.move_to_end(s)
            return hit
        st, sc = ef.viterbi_fold(s, exact=not use_f32_search)
        if target_for_cert and st == target_for_cert:
            # Always double-check exact float64, then external contrafold binary -> FP=0!
            if use_f32_search:
                st, sc = ef.viterbi_fold(s, exact=True)
            if st == target_for_cert and ef.cf_bin:
                cf_st = cf_cache.get(s)
                if cf_st is None:
                    cf_st = ef.contrafold_viterbi(s)
                    cf_cache[s] = cf_st
                if cf_st != st:
                    st = cf_st
                    sc = ef.target_score(s, cf_st)
        res = (st, round(-sc, 4))
        fold_cache[s] = res
        if len(fold_cache) > max_cache:
            fold_cache.popitem(last=False)
        return res

    def energy_impl(seq: str, structure: str) -> float:
        s = seq.upper().replace("T", "U")
        if len(s) != len(structure):
            raise ValueError(f"len mismatch {len(s)} != {len(structure)}")
        sc = ef.target_score(s, structure)
        if sc <= -1e20:
            return float("inf")
        return round(-sc, 4)

    def loop_impl(seq: str, structure: str):
        terms = ef.loop_scores(seq, structure)
        return [(k, cl, inn, round(-sc, 4)) for k, cl, inn, sc in terms]

    mod = _make_common_vienna_module(ef, fold_impl, energy_impl, loop_impl, lfe_cgua_fix=False)
    mod._cf_cache = cf_cache
    mod._fold_cache = fold_cache
    return mod


def make_lfe_module(
    lfe_pool: Any,
    so_path: Optional[str] = None,
    params_path: Optional[str] = None,
) -> types.ModuleType:
    """Create a complete LinearFoldE `core._vienna` drop-in module.

    `fold()` calls the REAL persistent `linearfold_e` binary (`lfe_pool`), while
    `energy()` and `loop_energies()` run at microsecond speed via `libefold_fast.so`
    (with the exact `C-G/U-A` stack delta applied to match `linearfold_e` scores).
    """
    ef = EternaFoldLib(so_path=so_path, params_path=params_path, cf_bin="")
    # Compute exact linearfold_e CGUA stack delta from EternaFoldParams.v1
    cgua_delta = 0.4696145329 - float(ef.stack[BI["C"], BI["G"], BI["U"], BI["A"]])
    score_cache: OrderedDict[str, Tuple[str, float]] = OrderedDict()
    max_cache = 32768

    def fold_impl(seq: str) -> Tuple[str, float]:
        s = seq.upper().replace("T", "U")
        hit = score_cache.get(s)
        if hit is not None:
            score_cache.move_to_end(s)
            return hit
        st, lfe_sc = lfe_pool.fold(s)
        res = (st, round(-float(lfe_sc), 4))
        score_cache[s] = res
        if len(score_cache) > max_cache:
            score_cache.popitem(last=False)
        return res

    def energy_impl(seq: str, structure: str) -> float:
        s = seq.upper().replace("T", "U")
        if len(s) != len(structure):
            raise ValueError(f"len mismatch {len(s)} != {len(structure)}")
        hit = score_cache.get(s)
        if hit is not None and hit[0] == structure:
            return hit[1]
        sc = ef.target_score(s, structure)
        if sc <= -1e20:
            return float("inf")
        n_q = _count_cgua_stacks(s, structure)
        if n_q:
            sc += n_q * cgua_delta
        return round(-sc, 4)

    def loop_impl(seq: str, structure: str):
        s = seq.upper().replace("T", "U")
        terms = ef.loop_scores(s, structure)
        out = []
        for k, cl, inn, sc in terms:
            if k == "stack" and cl and inn:
                if s[cl[0]] == "C" and s[cl[1]] == "G" and s[inn[0]] == "U" and s[inn[1]] == "A":
                    sc += cgua_delta
            out.append((k, cl, inn, round(-sc, 4)))
        return out

    mod = _make_common_vienna_module(ef, fold_impl, energy_impl, loop_impl, lfe_cgua_fix=True)
    mod._lfe_pool = lfe_pool
    mod._cgua_delta = cgua_delta
    return mod
