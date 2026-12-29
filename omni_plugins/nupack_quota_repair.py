#!/usr/bin/env python3
"""Sherlock-portable NuPACK 3.0.6 quota repair & nested polisher (`nupack_quota_repair.py`).

Targets:
  1. NuPACK nested `bp=0` quota-violating survivors (e.g. `GC` over quota from ext/ML GU rule,
     half-locked `G` stems, or `GU`/`AU` shortfalls) starting from Pass-3 `bp=0` or feasible seeds.
  2. NuPACK nested `bp=1-5` survivors (incl. extra pairs across large internal/multiloop gaps
     and tight quota bounds) via anti-pair loop flood + exact `np_energy`-screened P1/P2/SA polish.
  3. Optional `L <= 450` warm-started `run_inv_nupack_p4.py` (`solver_c`, `solver_a`, `p100b`) and
     live `rnanvil --init-seq --polish-only --threads 1` handoff.

Strictly obeys NUPACK 3.0.6 (`#define MATCH_PF`) exact rules:
  - Every pair bordering an exterior loop or multiloop forbids `GU`/`UG` (`+100k/+200k` penalty).
  - Half-locked ext/ML `G->C` and `U->A`; interior half-locked `G`/`U` wobble freely (`GC<->GU`, `UA<->UG`).
  - Enforces `GC`/`GU`/`AU`/`GCMIN`/`GUMAX`/`AUMAX` and `CONSECUTIVE_*` (`run < v`).
  - Sets `RLIMIT_CORE=0` defensively.
  - Verifies every claimed solve via isolated `autokit_switch/kit/core/judge.py` (`Judge`, `FP=0`)!
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import math
import os
import random
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CSV_FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}
KIND_OF = {"GC": 0, "CG": 0, "AU": 1, "UA": 1, "GU": 2, "UG": 2}
PAIRS_BY_KIND = (("GC", "CG"), ("AU", "UA"), ("GU", "UG"))


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return candidates[0] if candidates else ""


def detect_cfg(rnanvil_bin_override: str = "") -> dict[str, str]:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    base_root = str(HERE.parents[1]) if len(HERE.parents) >= 2 and HERE.parents[0].name == "upgrades" else str(HERE.parent)
    rn_root = _first_existing(base_root, f"{ghome}/rhiju/rnanvil", f"{home}/src/eterna_hard_setup/rnanvil")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{rn_root}/engines", f"{ghome}/rhiju/rnanvil/engines", f"{home}/src/eterna_engines",
    ))
    rn_bin = rnanvil_bin_override or _first_existing(
        os.environ.get("RNANVIL_BIN", ""),
        f"{rn_root}/rnanvil",
        str(HERE / "rnanvil"),
    )
    inv_np_py = _first_existing(
        str(HERE / "run_inv_nupack_p4.py"),
        os.environ.get("RNANVIL_INV_NP_RUNNER", ""),
        f"{rn_root}/omni_plugins/run_inv_nupack.py",
    )
    inv_work = os.environ.get("INV_RNA_WORK", _first_existing(
        f"{ghome}/rhiju/eterna_hard_autokit/external/work",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/work",
    ))
    inv_py = os.environ.get("INV_RNA_PY", _first_existing(
        f"{ghome}/rhiju/eterna_hard_autokit/external/venv/bin/python",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/venv/bin/python",
        sys.executable,
    ))
    sw_kit = os.environ.get("SWITCH_KIT_DIR", _first_existing(
        f"{rn_root}/autokit_switch/kit",
        f"{ghome}/rhiju/rnanvil/autokit_switch/kit",
        f"{home}/src/autokit_switch/kit",
    ))
    libv1 = os.environ.get("RNANVIL_LIBV1", _first_existing(
        f"{eng_dir}/libRNA_eterna.so",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
    ))
    libv2 = os.environ.get("RNANVIL_LIBV2", _first_existing(
        f"{eng_dir}/libRNA_v2_eterna.so",
        f"{home}/src/eterna_engines/libRNA_v2_eterna.so",
    ))
    v2site = os.environ.get("RNANVIL_V2SITE", _first_existing(
        f"{eng_dir}/vienna2_site",
        f"{home}/src/eterna_engines/vienna2_site",
    ))
    libnp = os.environ.get("RNANVIL_LIBNP", _first_existing(
        f"{eng_dir}/libnupack_eterna.so",
        f"{home}/src/eterna_engines/nupack_eterna/libnupack_eterna.so",
    ))
    nphome = os.environ.get("NUPACKHOME", _first_existing(
        f"{eng_dir}/nupack3.0.6",
        f"{home}/src/eterna_engines/nupack_eterna/nupack3.0.6",
    ))
    return {
        "RNANVIL_BIN": rn_bin,
        "RNANVIL_ENGINES_DIR": eng_dir,
        "INV_NP_RUNNER": inv_np_py,
        "INV_RNA_WORK": inv_work,
        "INV_RNA_PY": inv_py,
        "SWITCH_KIT_DIR": sw_kit,
        "RNANVIL_LIBV1": libv1,
        "RNANVIL_LIBV2": libv2,
        "RNANVIL_V2SITE": v2site,
        "RNANVIL_LIBNP": libnp,
        "NUPACKHOME": nphome,
        "SWITCH_LIBRNA": libv1,
        "SWITCH_LIBRNA2": libv2,
        "SWITCH_LIBNUPACK": libnp,
    }


def pair_table(st: str) -> list[int]:
    pt = [-1] * len(st)
    stk = []
    for i, c in enumerate(st):
        if c == "(":
            stk.append(i)
        elif c == ")":
            j = stk.pop()
            pt[i] = j
            pt[j] = i
    return pt


def compute_ext_ml_pairs(st: str) -> set[tuple[int, int]]:
    if any(c not in ".()" for c in st):
        return set()
    n = len(st)
    pt = pair_table(st)
    parent = [-1] * n
    n_child = [0] * n
    stk = [-1]
    for i in range(n):
        j = pt[i]
        if j > i:
            p = stk[-1]
            parent[i] = p
            if p >= 0:
                n_child[p] += 1
            stk.append(i)
        elif j >= 0:
            stk.pop()
    out = set()
    for i in range(n):
        j = pt[i]
        if j > i:
            p = parent[i]
            if p < 0 or n_child[i] >= 2 or (p >= 0 and n_child[p] >= 2):
                out.add((i, j))
    return out


def parse_constraints(raw: str) -> dict:
    # bounds: [GC, AU, GU] -> (lo, hi)
    lo = [0, 0, 0]
    hi = [10**9, 10**9, 10**9]
    max_consec: dict[str, int] = {}
    toks = [t.strip() for t in (raw or "").split(",") if t.strip()]
    for i in range(0, len(toks) - 1, 2):
        k, v = toks[i], toks[i + 1]
        try:
            iv = int(v)
        except Exception:
            continue
        if k == "GC":
            hi[0] = min(hi[0], iv)
        elif k == "GCMIN":
            lo[0] = max(lo[0], iv)
        elif k == "AU":
            lo[1] = max(lo[1], iv)
        elif k == "AUMAX":
            hi[1] = min(hi[1], iv)
        elif k == "GU":
            lo[2] = max(lo[2], iv)
        elif k == "GUMAX":
            hi[2] = min(hi[2], iv)
        elif k.startswith("CONSECUTIVE_") and len(k) == 13:
            max_consec[k[-1]] = iv
    return {"lo": lo, "hi": hi, "max_consec": max_consec}


def consec_viol(seq: str, max_consec: dict[str, int]) -> int:
    if not max_consec:
        return 0
    v = 0
    run_ch = ""
    run_len = 0
    for ch in seq:
        if ch == run_ch:
            run_len += 1
        else:
            run_ch = ch
            run_len = 1
        lim = max_consec.get(ch)
        if lim is not None and run_len >= lim:
            v += 1
    return v


def bp_dist_pt(pt1: list[int], pt2: list[int]) -> int:
    d = 0
    for i in range(len(pt1)):
        if pt1[i] > i and pt2[i] != pt1[i]:
            d += 1
        if pt2[i] > i and pt1[i] != pt2[i]:
            d += 1
    return d


class FastEngines:
    """In-process libnupack_eterna.so + libRNA_v2_eterna.so (surrogate) wrapper."""

    def __init__(self, cfg: dict[str, str]):
        os.environ["NUPACKHOME"] = cfg["NUPACKHOME"]
        self.np_lib = ctypes.CDLL(cfg["RNANVIL_LIBNP"])
        self.np_lib.np_set_home.argtypes = [ctypes.c_char_p]
        self.np_lib.np_fold.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.c_double,
                                        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double)]
        self.np_lib.np_fold.restype = ctypes.c_int
        self.np_lib.np_energy.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_double,
                                          ctypes.POINTER(ctypes.c_double)]
        self.np_lib.np_energy.restype = ctypes.c_int
        self.np_lib.np_set_home(cfg["NUPACKHOME"].encode())

        self.v2_lib = ctypes.CDLL(cfg["RNANVIL_LIBV2"])
        self.v2_lib.fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
        self.v2_lib.fold.restype = ctypes.c_float
        self.v2_lib.energy_of_struct_pt.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_short),
                                                    ctypes.POINTER(ctypes.c_short), ctypes.POINTER(ctypes.c_short)]
        self.v2_lib.energy_of_struct_pt.restype = ctypes.c_int
        self.v2_lib.energy_of_structure.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
        self.v2_lib.energy_of_structure.restype = ctypes.c_float
        try:
            ctypes.c_int.in_dll(self.v2_lib, "dangles").value = 2
            ctypes.c_double.in_dll(self.v2_lib, "temperature").value = 37.0
            ctypes.c_int.in_dll(self.v2_lib, "eos_debug").value = -1
        except Exception:
            pass
        self._np_fold_cache: dict[str, tuple[str, float]] = {}
        self._v2_fold_cache: dict[str, tuple[str, float]] = {}

    def np_fold(self, seq: str) -> tuple[str, float]:
        hit = self._np_fold_cache.get(seq)
        if hit is not None:
            return hit
        buf = ctypes.create_string_buffer(len(seq) + 16)
        e = ctypes.c_double(0.0)
        rc = self.np_lib.np_fold(seq.encode(), 0, 37.0, buf, ctypes.byref(e))
        res = (buf.value.decode(), round(float(e.value), 2)) if rc == 0 else ("." * len(seq), 999999.0)
        if len(self._np_fold_cache) > 16384:
            self._np_fold_cache.clear()
        self._np_fold_cache[seq] = res
        return res

    def np_energy(self, seq: str, st: str) -> float:
        e = ctypes.c_double(0.0)
        rc = self.np_lib.np_energy(seq.encode(), st.encode(), 37.0, ctypes.byref(e))
        return round(float(e.value), 2) if rc == 0 else 999999.0

    def v2_fold(self, seq: str) -> tuple[str, float]:
        hit = self._v2_fold_cache.get(seq)
        if hit is not None:
            return hit
        buf = ctypes.create_string_buffer(len(seq) + 8)
        e = float(self.v2_lib.fold(seq.encode(), buf))
        res = (buf.value.decode(), round(e, 2))
        if len(self._v2_fold_cache) > 16384:
            self._v2_fold_cache.clear()
        self._v2_fold_cache[seq] = res
        return res

    def v2_energy(self, seq: str, st: str) -> float:
        return round(float(self.v2_lib.energy_of_structure(seq.encode(), st.encode(), -1)), 2)


class SpecCtx:
    def __init__(self, row: dict):
        self.row = row
        self.pid = str(row["puzzle_id"])
        self.target = row["structure"]
        self.n = len(self.target)
        self.pt = pair_table(self.target)
        self.pairs = [(i, p) for i, p in enumerate(self.pt) if p > i]
        self.pair_idx = {(i, j): idx for idx, (i, j) in enumerate(self.pairs)}
        self.unpaired = [i for i in range(self.n) if self.pt[i] < 0]
        self.locks = row.get("locks") or "o" * self.n
        if len(self.locks) != self.n:
            self.locks = "o" * self.n
        self.begin = (row.get("begin_sequence") or "A" * self.n).upper().replace("T", "U")
        if len(self.begin) != self.n:
            self.begin = "A" * self.n
        self.em = compute_ext_ml_pairs(self.target)
        self.con = parse_constraints(row.get("constraints", ""))
        self.lo = self.con["lo"]
        self.hi = self.con["hi"]
        self.max_consec = self.con["max_consec"]

        # Classify every pair: locked, half-locked (wobblable vs forced), free
        self.free_pairs: list[tuple[int, int]] = []
        self.half_pairs: list[tuple[int, int, int, str]] = []  # (i, j, free_pos, locked_base)
        self.forced_base: dict[int, str] = {}
        self.em_free_pairs: set[tuple[int, int]] = set()
        for i in range(self.n):
            if self.locks[i] == "x":
                self.forced_base[i] = self.begin[i]
        for i, j in self.pairs:
            li = self.locks[i] == "x"
            lj = self.locks[j] == "x"
            is_em = (i, j) in self.em
            if li and lj:
                continue
            elif li != lj:
                lpos = i if li else j
                fpos = j if li else i
                lb = self.begin[lpos]
                if lb == "C":
                    self.forced_base[fpos] = "G"
                elif lb == "A":
                    self.forced_base[fpos] = "U"
                elif lb == "G":
                    if is_em:
                        self.forced_base[fpos] = "C"
                    else:
                        self.half_pairs.append((i, j, fpos, "G"))
                elif lb == "U":
                    if is_em:
                        self.forced_base[fpos] = "A"
                    else:
                        self.half_pairs.append((i, j, fpos, "U"))
            else:
                self.free_pairs.append((i, j))
                if is_em:
                    self.em_free_pairs.add((i, j))

        # Compute stem membership & leverage (distance from stem end / ext_ml / hairpin / bulge)
        self.stem_id = {}
        self.stems: list[list[tuple[int, int]]] = []
        seen_p = set()
        for i, j in self.pairs:
            if (i, j) in seen_p:
                continue
            stem = [(i, j)]
            seen_p.add((i, j))
            a, b = i, j
            while a + 1 < b - 1 and self.pt[a + 1] == b - 1:
                a += 1
                b -= 1
                stem.append((a, b))
                seen_p.add((a, b))
            sid = len(self.stems)
            self.stems.append(stem)
            for p in stem:
                self.stem_id[p] = sid

        # Detect interior-loop / hairpin / multiloop regions (for anti-pair loop flooding)
        self.loops: list[list[int]] = []
        self._build_loops()

        # Assign downgrade score: HIGHER = safer to downgrade from GC -> AU/GU first!
        self.downgrade_score: dict[tuple[int, int], float] = {}
        for sid, stem in enumerate(self.stems):
            slen = len(stem)
            for idx, (i, j) in enumerate(stem):
                if (i, j) in self.em:
                    sc = -50.0  # Keep GC on ext/ML closing/root/branch pairs when possible
                elif slen == 1:
                    sc = -40.0  # Lone pair
                elif slen == 2:
                    sc = -20.0
                else:
                    dist_end = min(idx, slen - 1 - idx)
                    # Check if closing a triloop
                    inner_span = j - i - 1
                    is_tri = (idx == slen - 1 and inner_span == 3)
                    is_end = (dist_end == 0)
                    sc = slen * 2.0 + dist_end * 5.0 - (12.0 if is_end else 0.0) - (30.0 if is_tri else 0.0)
                self.downgrade_score[(i, j)] = sc

        self.free_set = set(self.free_pairs)
        self.half_map = {(i, j): (fp, lb) for i, j, fp, lb in self.half_pairs}

    def _build_loops(self) -> None:
        # Collect unpaired indices grouped by enclosing closing pair (or -1 for ext)
        parent_of_u: dict[int, int] = {}
        stk = [-1]
        for i in range(self.n):
            p = self.pt[i]
            if p > i:
                stk.append(i)
            elif p >= 0:
                stk.pop()
            else:
                parent_of_u[i] = stk[-1]
        groups: dict[int, list[int]] = {}
        for u, par in parent_of_u.items():
            groups.setdefault(par, []).append(u)
        self.loops = [sorted(v) for v in groups.values() if len(v) >= 4]

    def count_kinds(self, seq: str) -> list[int]:
        c = [0, 0, 0]
        for i, j in self.pairs:
            k = KIND_OF.get(seq[i] + seq[j], -1)
            if k >= 0:
                c[k] += 1
        return c

    def quota_viol(self, seq: str) -> tuple[int, list[int]]:
        c = self.count_kinds(seq)
        v = 0
        for k in range(3):
            if c[k] < self.lo[k]:
                v += self.lo[k] - c[k]
            if c[k] > self.hi[k]:
                v += c[k] - self.hi[k]
        # ext/ML GU rule (+100 each)
        for i, j in self.em:
            if seq[i] + seq[j] in ("GU", "UG"):
                v += 100
        # canonical check
        for i, j in self.pairs:
            if seq[i] + seq[j] not in CANON:
                v += 100
        # lock check
        for pos, b in self.forced_base.items():
            if seq[pos] != b:
                v += 100
        v += consec_viol(seq, self.max_consec)
        return v, c

    def allowed_pair_choices(self, i: int, j: int) -> list[str]:
        is_em = (i, j) in self.em
        fi = self.forced_base.get(i)
        fj = self.forced_base.get(j)
        out = []
        for p in ("GC", "CG", "AU", "UA", "GU", "UG"):
            if is_em and p in ("GU", "UG"):
                continue
            if fi and p[0] != fi:
                continue
            if fj and p[1] != fj:
                continue
            out.append(p)
        return out

    def repair_locks_and_em(self, seq: str) -> str:
        s = list(seq.upper().replace("T", "U"))
        if len(s) != self.n:
            s = list(self.begin)
        for pos, b in self.forced_base.items():
            s[pos] = b
        for i, j in self.pairs:
            if s[i] + s[j] not in CANON or ((i, j) in self.em and s[i] + s[j] in ("GU", "UG")):
                opts = self.allowed_pair_choices(i, j)
                if opts:
                    s[i], s[j] = opts[0][0], opts[0][1]
        return "".join(s)


JUDGE_SCRIPT = r"""
import json, sys
sys.path.insert(0, sys.argv[1])
from core.judge import Judge
row = json.loads(sys.argv[2]); seq = sys.argv[3].strip().upper()
try:
    r = Judge(row).evaluate(seq)
    print("@@JUDGE@@" + json.dumps({"solved": bool(r["solved"]), "bp": r["bp"], "gap": r["gap"], "reasons": r["reasons"]}))
except BaseException as e:
    print("@@JUDGE@@" + json.dumps({"solved": False, "bp": 999999, "gap": 999999.0, "reasons": [str(e)]}))
"""


def judge_verify(cfg: dict[str, str], row: dict, seq: str) -> tuple[bool, int, float, list[str]]:
    if not seq:
        return False, 999999, 999999.0, ["empty"]
    env = dict(os.environ)
    env.update(cfg)
    p = subprocess.run(
        [cfg["INV_RNA_PY"], "-c", JUDGE_SCRIPT, cfg["SWITCH_KIT_DIR"], json.dumps(row), seq],
        env=env, capture_output=True, text=True, timeout=90,
    )
    for ln in reversed(p.stdout.splitlines()):
        if ln.startswith("@@JUDGE@@"):
            d = json.loads(ln[len("@@JUDGE@@"):])
            return bool(d["solved"]), int(d["bp"]), float(d["gap"]), list(d["reasons"])
    return False, 999999, 999999.0, ["no judge output"]


def build_v2_inv_rules(ctx: SpecCtx) -> dict:
    locks = list(ctx.locks)
    begin = list(ctx.begin)
    for pos, b in ctx.forced_base.items():
        locks[pos] = "x"
        begin[pos] = b
    return {
        "structure": ctx.target,
        "max_gc_pairs": ctx.hi[0] if ctx.hi[0] < 10**8 else None,
        "min_gu_pairs": ctx.lo[2] if ctx.lo[2] > 0 else None,
        "min_au_pairs": ctx.lo[1] if ctx.lo[1] > 0 else None,
        "locks": "".join(locks) if "x" in locks else None,
        "begin_sequence": "".join(begin) if "x" in locks else None,
        "max_consecutive": ctx.max_consec or None,
    }


def make_rnanvil_polish(cfg: dict[str, str], pcsv: Path, pid: str, seq: str,
                        seconds: float, seed: int, polish_only: bool = True) -> dict:
    env = dict(os.environ)
    env.update(cfg)
    cmd = [
        cfg["RNANVIL_BIN"], "--csv", str(pcsv), "--ids", pid,
        "--seconds", str(max(2.0, seconds)), "--threads", "1", "--seed", str(seed),
    ]
    if seq:
        cmd += ["--init-seq", seq]
    if polish_only:
        cmd += ["--polish-only"]
    try:
        p = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=int(seconds) + 60)
        for ln in reversed(p.stdout.splitlines()):
            if ln.strip().startswith("{"):
                return json.loads(ln.strip())
    except Exception:
        pass
    return {"solved": False, "bp": 999999, "gap": 999999.0, "sequence": ""}


def anti_pair_loop_flood(ctx: SpecCtx, seq: str, pred: str, eng: FastEngines, rng: random.Random) -> list[str]:
    """Fix extra pairs across large unpaired internal/multiloop regions by flooding unpaired bases."""
    ppt = pair_table(pred)
    extras = [(i, ppt[i]) for i in range(ctx.n) if ppt[i] > i and ctx.pt[i] != ppt[i]]
    if not extras:
        return []
    out: list[str] = []
    extra_pos = {i for a, b in extras for i in (a, b)}
    for lp in ctx.loops:
        if not (extra_pos & set(lp)):
            continue
        # Try filling ALL unlocked unpaired positions in this loop with single non-pairing alphabet
        for alpha in ("A", "C", "AC", "CA", "AG"):
            s = list(seq)
            for u in lp:
                if u not in ctx.forced_base:
                    s[u] = alpha[0] if len(alpha) == 1 else (alpha[0] if u < (lp[0] + lp[-1]) // 2 else alpha[1])
            ss = "".join(s)
            if ss != seq and consec_viol(ss, ctx.max_consec) <= consec_viol(seq, ctx.max_consec):
                out.append(ss)
        # Also try mutating loop bases AND flipping adjacent ext/ML closing pairs to remove U/G collisions
        s_a = list(seq)
        for u in lp:
            if u not in ctx.forced_base:
                s_a[u] = "A"
        out.append("".join(s_a))
        # Flip any pair bordering this loop (free pairs only) to CG/GC/AU/UA so U/G don't invade the loop
        adj_pairs = []
        lp_set = set(lp)
        for i, j in ctx.free_pairs:
            if (i - 1 in lp_set or i + 1 in lp_set or j - 1 in lp_set or j + 1 in lp_set):
                adj_pairs.append((i, j))
        for i, j in adj_pairs[:8]:
            sl = list(s_a)
            if sl[i] + sl[j] in ("GC", "CG", "AU", "UA"):
                sl[i], sl[j] = sl[j], sl[i]
                out.append("".join(sl))
        # Also try mutating just the extra pair endpoints + +/-2 neighbors to A/C
        s = list(seq)
        for a, b in extras:
            for p in range(max(0, a - 2), min(ctx.n, a + 3)):
                if ctx.pt[p] < 0 and p not in ctx.forced_base:
                    s[p] = "A"
            for p in range(max(0, b - 2), min(ctx.n, b + 3)):
                if ctx.pt[p] < 0 and p not in ctx.forced_base:
                    s[p] = "A"
        out.append("".join(s))
        # Also try breaking extra pairs by keeping A on one side and C on the other (so no AU/GC/GU!)
        for a, b in extras:
            for ba, bb in (("A", "C"), ("C", "A"), ("A", "A"), ("G", "G")):
                s1 = list(seq)
                if ctx.pt[a] < 0 and a not in ctx.forced_base:
                    s1[a] = ba
                if ctx.pt[b] < 0 and b not in ctx.forced_base:
                    s1[b] = bb
                out.append("".join(s1))
    # De-duplicate
    seen = set()
    uniq = []
    for c in out:
        if c not in seen and c != seq:
            seen.add(c)
            uniq.append(c)
    return uniq


def loop_mismatch_moves(ctx: SpecCtx, seq: str, pred: str, eng: FastEngines, rng: random.Random) -> list[str]:
    """Generate joint 2-nt and 4-nt internal-loop mismatch-boosting moves around defect pairs
    (e.g., breaking locked GU/UG zippers inside 2x2 / 3x3 internal loops)."""
    ppt = pair_table(pred)
    bad = set()
    for i in range(ctx.n):
        if ctx.pt[i] != ppt[i]:
            bad.add(i)
            if ctx.pt[i] >= 0:
                bad.add(ctx.pt[i])
            if ppt[i] >= 0:
                bad.add(ppt[i])
    out: list[str] = []
    # Find small unpaired runs (len <= 6) touching any defect base
    for lp in ctx.loops:
        if len(lp) > 10 or not (bad & set(lp)):
            continue
        free_u = [u for u in lp if u not in ctx.forced_base]
        if not free_u:
            continue
        # Exhaustive 2-nt GA/AG/GG/AA/UU/CC mismatch combos on opposite sides of defect
        if len(free_u) >= 2:
            for _ in range(min(48, len(free_u) * 8)):
                u1, u2 = rng.sample(free_u, 2)
                b1, b2 = rng.choice((("G", "A"), ("A", "G"), ("G", "G"), ("U", "U"), ("A", "A"), ("C", "U"), ("A", "C")))
                sl = list(seq)
                sl[u1], sl[u2] = b1, b2
                ss = "".join(sl)
                if consec_viol(ss, ctx.max_consec) == 0:
                    out.append(ss)
        # Joint 4-nt random GA/AA/GG/CU boosts for 3x3+ loops!
        if len(free_u) >= 3:
            k = min(4, len(free_u))
            for _ in range(64):
                us = rng.sample(free_u, k)
                sl = list(seq)
                for u in us:
                    sl[u] = rng.choice("AGCU")
                ss = "".join(sl)
                if consec_viol(ss, ctx.max_consec) == 0:
                    out.append(ss)
    return list(dict.fromkeys(c for c in out if c != seq))


def _apply_pair(s: list[str], i: int, j: int, pb: str) -> None:
    s[i], s[j] = pb[0], pb[1]


def _pick_tandem_gu(ctx: SpecCtx, seq: list[str], i: int, j: int, rng: random.Random) -> str:
    """Choose GU or UG to stack in tandem with adjacent GU/UG pair (-0.50 vs +0.60/+1.00!)."""
    if i > 0 and ctx.pt[i - 1] == j + 1:
        prv = seq[i - 1] + seq[j + 1]
        if prv in ("GU", "UG"):
            return prv
    if i + 1 < j - 1 and ctx.pt[i + 1] == j - 1:
        nxt = seq[i + 1] + seq[j - 1]
        if nxt in ("GU", "UG"):
            return nxt
    return "GU" if rng.random() < 0.5 else "UG"


def gradual_downgrade_to_feasible(
    ctx: SpecCtx, seed_seq: str, eng: FastEngines, deadline: float, rng: random.Random, beam_w: int = 4
) -> list[str]:
    """Convert an over-GC/under-GU/under-AU `bp=0` seed step-by-step to exact quota feasibility
    using Vienna2 fast surrogate screening and tandem GU stacking."""
    s0 = ctx.repair_locks_and_em(seed_seq)
    v0, c0 = ctx.quota_viol(s0)
    if v0 == 0:
        return [s0]

    # Order mutable pairs by downgrade safety (interior long stems first, ext/ML & short last)
    # Include both free pairs and interior half-locked G/U pairs!
    def pair_moves_to_kind(seq_l: list[str], target_k: int) -> list[tuple[float, int, int, str]]:
        cands = []
        for i, j in ctx.free_pairs:
            cur_p = seq_l[i] + seq_l[j]
            cur_k = KIND_OF.get(cur_p, -1)
            if cur_k == target_k:
                continue
            if target_k == 2 and (i, j) in ctx.em:
                continue
            # Prefer converting GC -> AU/GU, or AU -> GU
            sc = ctx.downgrade_score[(i, j)]
            if target_k == 2:
                # Favor interior pairs next to existing GU/UG for tandem stacking!
                if (i > 0 and ctx.pt[i - 1] == j + 1 and seq_l[i - 1] + seq_l[j + 1] in ("GU", "UG")) or \
                   (i + 1 < j - 1 and ctx.pt[i + 1] == j - 1 and seq_l[i + 1] + seq_l[j - 1] in ("GU", "UG")):
                    sc += 8.0
                # Slightly penalize stem ends for GU
                sid = ctx.stem_id[(i, j)]
                stem = ctx.stems[sid]
                if (i, j) == stem[0] or (i, j) == stem[-1]:
                    sc -= 14.0
                pb = _pick_tandem_gu(ctx, seq_l, i, j, rng)
            elif target_k == 1:
                pb = "AU" if rng.random() < 0.5 else "UA"
            else:
                pb = "GC" if rng.random() < 0.5 else "CG"
            cands.append((sc + rng.uniform(-1.5, 1.5), i, j, pb))
        for i, j, fp, lb in ctx.half_pairs:
            cur_p = seq_l[i] + seq_l[j]
            cur_k = KIND_OF.get(cur_p, -1)
            if cur_k == target_k:
                continue
            if lb == "G" and target_k in (0, 2):
                pb = ("GC" if i != fp else "CG") if target_k == 0 else ("GU" if i != fp else "UG")
            elif lb == "U" and target_k in (1, 2):
                pb = ("UA" if i != fp else "AU") if target_k == 1 else ("UG" if i != fp else "GU")
            else:
                continue
            sc = ctx.downgrade_score[(i, j)] + 1.5  # half-locked wobble doesn't consume free AU!
            if target_k == 2:
                sid = ctx.stem_id[(i, j)]
                stem = ctx.stems[sid]
                if (i, j) == stem[0] or (i, j) == stem[-1]:
                    sc -= 10.0
            cands.append((sc + rng.uniform(-1.5, 1.5), i, j, pb))
        cands.sort(key=lambda x: -x[0])
        return cands

    beam = [s0]
    feasible_out: list[str] = []
    seen = {s0}
    max_steps = v0 + 6
    step = 0
    while beam and step < max_steps and time.time() < deadline:
        step += 1
        next_pool: list[tuple[tuple[int, float, int], str]] = []
        for cur in beam:
            vc, cc = ctx.quota_viol(cur)
            if vc == 0:
                feasible_out.append(cur)
                continue
            # Determine needed transition
            need_gc_down = cc[0] > ctx.hi[0]
            need_gu_up = cc[2] < ctx.lo[2]
            need_au_up = cc[1] < ctx.lo[1]
            need_gu_down = cc[2] > ctx.hi[2]
            need_au_down = cc[1] > ctx.hi[1]
            cur_l = list(cur)
            proposals: list[str] = []

            def add_prop(i: int, j: int, pb: str):
                nl = list(cur_l)
                _apply_pair(nl, i, j, pb)
                ns = "".join(nl)
                if ns not in seen:
                    seen.add(ns)
                    proposals.append(ns)

            # Generate targeted 1-pair and 2-pair quota-fixing transitions
            if need_gc_down:
                # Choose GU first if GU short, AU first if AU short, else try both!
                if need_gu_up and not need_au_up:
                    kinds = [2, 1]
                elif need_au_up and not need_gu_up:
                    kinds = [1, 2]
                else:
                    kinds = [1, 2]
                for tk in kinds:
                    cands = pair_moves_to_kind(cur_l, tk)
                    gc_cands = [x for x in cands if KIND_OF.get(cur_l[x[1]] + cur_l[x[2]], -1) == 0]
                    for _, i, j, pb in gc_cands[:10]:
                        add_prop(i, j, pb)
                        # Also test opposite orientation for free pairs
                        if (i, j) in ctx.free_set:
                            add_prop(i, j, pb[::-1])
            elif need_gu_up:
                cands = pair_moves_to_kind(cur_l, 2)
                for _, i, j, pb in cands[:12]:
                    add_prop(i, j, pb)
            elif need_au_up:
                cands = pair_moves_to_kind(cur_l, 1)
                for _, i, j, pb in cands[:12]:
                    add_prop(i, j, pb)
                    if (i, j) in ctx.free_set:
                        add_prop(i, j, pb[::-1])
            elif need_gu_down:
                for tk in (1, 0):
                    for _, i, j, pb in [x for x in pair_moves_to_kind(cur_l, tk) if KIND_OF.get(cur_l[x[1]] + cur_l[x[2]], -1) == 2][:8]:
                        add_prop(i, j, pb)
            elif need_au_down:
                for tk in (2, 0):
                    for _, i, j, pb in [x for x in pair_moves_to_kind(cur_l, tk) if KIND_OF.get(cur_l[x[1]] + cur_l[x[2]], -1) == 1][:8]:
                        add_prop(i, j, pb)

            if not proposals:
                continue
            # Also apply fast Vienna2 scoring; if L>280 and proposals>10, rank by surrogate energy delta first
            if ctx.n > 280 and len(proposals) > 12:
                e_scored = []
                for ns in proposals:
                    nv, _ = ctx.quota_viol(ns)
                    ev = eng.v2_energy(ns, ctx.target)
                    e_scored.append((nv, ev, ns))
                e_scored.sort(key=lambda x: (x[0], x[1]))
                proposals = [x[2] for x in e_scored[:10]]
            for ns in proposals:
                if time.time() >= deadline:
                    break
                nv, _ = ctx.quota_viol(ns)
                if nv == 0:
                    feasible_out.append(ns)
                # Batch fast fold check on Vienna2 (much faster than NuPACK)
                pr, ep = eng.v2_fold(ns)
                et = eng.v2_energy(ns, ctx.target)
                bp = bp_dist_pt(ctx.pt, pair_table(pr))
                gap = round(max(0.0, et - ep), 2)
                next_pool.append(((nv, bp, int(gap * 100)), ns))
        if feasible_out and len(feasible_out) >= 4:
            break
        # Keep diverse beam favoring low (bp, gap) and decreasing violation
        next_pool.sort(key=lambda x: (x[0][1], x[0][2], x[0][0]))
        beam = []
        for _, ns in next_pool:
            if len(beam) >= beam_w:
                break
            beam.append(ns)
    # Deduplicate feasible_out sorted by exact NuPACK (bp, gap)
    uniq = list(dict.fromkeys(feasible_out))
    scored = []
    for s in uniq[:12]:
        if time.time() >= deadline:
            break
        pr, ep = eng.np_fold(s)
        et = eng.np_energy(s, ctx.target)
        bp = bp_dist_pt(ctx.pt, pair_table(pr))
        scored.append((bp, round(max(0.0, et - ep), 2), s))
    scored.sort(key=lambda x: (x[0], x[1]))
    return [x[2] for x in scored] + [s for s in uniq if s not in {x[2] for x in scored[:12]}]


def exact_np_polish_and_sa(
    ctx: SpecCtx, init_seqs: list[str], eng: FastEngines, deadline: float, rng: random.Random
) -> dict:
    """Exact NuPACK rival-cached P1/P2 + anti-pair loop flood + quota-preserving SA."""
    rivals: list[tuple[str, list[tuple[int, int]]]] = []
    rival_set: set[str] = set()
    folded_seen: set[str] = set()

    def add_rival(st: str):
        if st == ctx.target or st in rival_set:
            return
        rival_set.add(st)
        pt = pair_table(st)
        ps = [(i, p) for i, p in enumerate(pt) if p > i]
        rivals.append((st, ps))
        if len(rivals) > 64:
            old, _ = rivals.pop(0)
            rival_set.discard(old)

    def screen(seq: str, gap_cut: float) -> tuple[bool, float]:
        et = eng.np_energy(seq, ctx.target)
        if et > 50000.0:
            return False, 1e9
        worst = 0.0
        for st, ps in reversed(rivals):
            ok = True
            for a, b in ps:
                if seq[a] + seq[b] not in CANON:
                    ok = False
                    break
            if not ok:
                continue
            er = eng.np_energy(seq, st)
            d = et - er
            if d > worst:
                worst = d
            if worst > gap_cut + 1e-4:
                return False, worst
        return True, round(worst, 2)

    def eval_np(seq: str) -> tuple[bool, int, float, int, str]:
        viol, _ = ctx.quota_viol(seq)
        pr, ep = eng.np_fold(seq)
        add_rival(pr)
        bp = bp_dist_pt(ctx.pt, pair_table(pr))
        et = eng.np_energy(seq, ctx.target)
        gap = round(max(0.0, et - ep), 2)
        solved = (bp == 0 and viol == 0 and pr == ctx.target)
        return solved, bp, gap, viol, pr

    best = {"solved": False, "bp": 999999, "gap": 999999.0, "viol": 999999, "seq": "", "pred": "", "stage": "np_qr"}

    def consider(seq: str, sol: bool, bp: int, gap: float, viol: int, pred: str, stage: str) -> bool:
        nonlocal best
        key = (viol, bp, gap)
        bkey = (best["viol"], best["bp"], best["gap"])
        if key < bkey:
            best = {"solved": sol, "bp": bp, "gap": gap, "viol": viol, "seq": seq, "pred": pred, "stage": stage}
        return sol

    # Evaluate initial seeds (and immediately run anti-pair loop flood on any extra pairs!)
    seed_states = []
    for sq in init_seqs[:16]:
        if time.time() >= deadline:
            break
        s = ctx.repair_locks_and_em(sq)
        if s in folded_seen:
            continue
        folded_seen.add(s)
        sol, bp, gap, viol, pred = eval_np(s)
        if consider(s, sol, bp, gap, viol, pred, "np_qr_seed"):
            return best
        seed_states.append((viol, bp, gap, s, pred))
        # Anti-pair loop flood right away if bp <= 10!
        if bp <= 10 and viol == 0:
            for fc in anti_pair_loop_flood(ctx, s, pred, eng, rng)[:24]:
                if time.time() >= deadline:
                    break
                if fc in folded_seen:
                    continue
                v_fc, _ = ctx.quota_viol(fc)
                if v_fc > 0:
                    continue
                folded_seen.add(fc)
                sol2, bp2, gap2, v2, pr2 = eval_np(fc)
                if consider(fc, sol2, bp2, gap2, v2, pr2, "np_qr_loop_flood"):
                    return best
                if (v2, bp2, gap2) < (viol, bp, gap):
                    seed_states.append((v2, bp2, gap2, fc, pr2))

    if not seed_states:
        return best

    seed_states.sort(key=lambda x: (x[0], x[1], x[2]))
    unp_alpha = "ACU" if (ctx.hi[0] == 0 and ctx.hi[2] == 0) else "ACUG"

    for s_idx, (sv, sbp, sgap, sseq, spred) in enumerate(seed_states[:4]):
        if time.time() >= deadline:
            break
        if sv > 0:
            continue
        cur_s, cur_bp, cur_gap, cur_pred = sseq, sbp, sgap, spred
        # Phase A: Deterministic P1 defect-focused polish (fast np_energy screen!)
        for _rnd in range(10):
            if time.time() >= deadline:
                break
            # Loop flood if extras
            improved = False
            for fc in anti_pair_loop_flood(ctx, cur_s, cur_pred, eng, rng)[:20]:
                if fc in folded_seen:
                    continue
                if ctx.quota_viol(fc)[0] > 0:
                    continue
                folded_seen.add(fc)
                sol, bp, gap, v, pr = eval_np(fc)
                if consider(fc, sol, bp, gap, v, pr, "np_qr_loop_flood"):
                    return best
                if (v, bp, gap) < (0, cur_bp, cur_gap):
                    cur_s, cur_bp, cur_gap, cur_pred = fc, bp, gap, pr
                    improved = True
                    break
            if improved:
                continue

            # Joint 2-nt/4-nt internal-loop mismatch boosting around defect pairs!
            lm_cands = loop_mismatch_moves(ctx, cur_s, cur_pred, eng, rng)
            if lm_cands:
                lm_sc = []
                for ns in lm_cands[:300]:
                    if ns in folded_seen:
                        continue
                    ok_sc, gp = screen(ns, cur_gap + 1.5)
                    if ok_sc:
                        lm_sc.append((gp, ns))
                lm_sc.sort(key=lambda x: x[0])
                for gp, ns in lm_sc[:24]:
                    if time.time() >= deadline:
                        break
                    folded_seen.add(ns)
                    sol, bp, gap, v, pr = eval_np(ns)
                    if consider(ns, sol, bp, gap, v, pr, "np_qr_loop_mismatch"):
                        return best
                    if (v, bp, gap) < (0, cur_bp, cur_gap):
                        cur_s, cur_bp, cur_gap, cur_pred = ns, bp, gap, pr
                        improved = True
                        break
                if improved:
                    continue

            ppt = pair_table(cur_pred)
            bad = set()
            for i in range(ctx.n):
                if ctx.pt[i] != ppt[i]:
                    bad.add(i)
                    if ctx.pt[i] >= 0:
                        bad.add(ctx.pt[i])
                    if ppt[i] >= 0:
                        bad.add(ppt[i])
            nb_pos = set()
            for p in bad:
                for q in range(max(0, p - 3), min(ctx.n, p + 4)):
                    nb_pos.add(q)

            cnt = ctx.count_kinds(cur_s)
            cands = []
            # 1-nt unpaired flips
            for p in sorted(nb_pos):
                if ctx.pt[p] < 0 and p not in ctx.forced_base:
                    for b in unp_alpha:
                        if b != cur_s[p]:
                            ns = cur_s[:p] + b + cur_s[p + 1:]
                            if ns not in folded_seen and consec_viol(ns, ctx.max_consec) == 0:
                                cands.append(ns)
            # 1-pair orientation & kind flips (including half-locked wobbles!)
            nb_pairs = [(i, j) for i, j in ctx.free_pairs if i in nb_pos or j in nb_pos]
            nb_half = [(i, j, fp, lb) for i, j, fp, lb in ctx.half_pairs if i in nb_pos or j in nb_pos]
            for i, j in nb_pairs:
                ok = KIND_OF[cur_s[i] + cur_s[j]]
                # orient flip
                fl = cur_s[j] + cur_s[i]
                if fl != cur_s[i] + cur_s[j]:
                    s_l = list(cur_s); s_l[i], s_l[j] = fl[0], fl[1]
                    ns = "".join(s_l)
                    if ns not in folded_seen and consec_viol(ns, ctx.max_consec) == 0:
                        cands.append(ns)
                # kind flip if quota permits
                for nk in (0, 1, 2):
                    if nk == ok:
                        continue
                    if nk == 2 and (i, j) in ctx.em:
                        continue
                    if cnt[ok] - 1 < ctx.lo[ok] or cnt[nk] + 1 > ctx.hi[nk]:
                        continue
                    for pb in PAIRS_BY_KIND[nk]:
                        s_l = list(cur_s); s_l[i], s_l[j] = pb[0], pb[1]
                        ns = "".join(s_l)
                        if ns not in folded_seen and consec_viol(ns, ctx.max_consec) == 0:
                            cands.append(ns)
            for i, j, fp, lb in nb_half:
                ok = KIND_OF[cur_s[i] + cur_s[j]]
                if lb == "G":
                    nk = 2 if ok == 0 else 0
                    nb = "U" if nk == 2 else "C"
                else:
                    nk = 2 if ok == 1 else 1
                    nb = "G" if nk == 2 else "A"
                if cnt[ok] - 1 < ctx.lo[ok] or cnt[nk] + 1 > ctx.hi[nk]:
                    continue
                ns = cur_s[:fp] + nb + cur_s[fp + 1:]
                if ns not in folded_seen and consec_viol(ns, ctx.max_consec) == 0:
                    cands.append(ns)
            # 2-pair donor swaps (defect pair <-> distant donor pair!)
            if nb_pairs and ctx.free_pairs:
                donors = [p for p in ctx.free_pairs if p not in nb_pairs]
                if not donors:
                    donors = ctx.free_pairs
                rng.shuffle(donors)
                for i1, j1 in nb_pairs[:12]:
                    k1 = KIND_OF[cur_s[i1] + cur_s[j1]]
                    for i2, j2 in donors[:16]:
                        if (i1, j1) == (i2, j2):
                            continue
                        k2 = KIND_OF[cur_s[i2] + cur_s[j2]]
                        if k1 == k2:
                            continue
                        if (k2 == 2 and (i1, j1) in ctx.em) or (k1 == 2 and (i2, j2) in ctx.em):
                            continue
                        for p1 in PAIRS_BY_KIND[k2]:
                            for p2 in PAIRS_BY_KIND[k1]:
                                s_l = list(cur_s)
                                s_l[i1], s_l[j1] = p1[0], p1[1]
                                s_l[i2], s_l[j2] = p2[0], p2[1]
                                ns = "".join(s_l)
                                if ns not in folded_seen and consec_viol(ns, ctx.max_consec) == 0:
                                    cands.append(ns)

            # Screen all candidates with ultra-fast np_energy against rival cache!
            sc = []
            for ns in cands[:3000]:
                ok_sc, gp = screen(ns, cur_gap + 2.5)
                if ok_sc:
                    sc.append((gp, ns))
            sc.sort(key=lambda x: x[0])
            for gp, ns in sc[:20]:
                if time.time() >= deadline:
                    break
                folded_seen.add(ns)
                sol, bp, gap, v, pr = eval_np(ns)
                if consider(ns, sol, bp, gap, v, pr, "np_qr_p1p2"):
                    return best
                if (v, bp, gap) < (0, cur_bp, cur_gap):
                    cur_s, cur_bp, cur_gap, cur_pred = ns, bp, gap, pr
                    improved = True
                    break
            if not improved:
                break

        # Phase B: Multi-restart quota-preserving SA (with energy screening) until deadline
        sa_restarts = 0
        while time.time() < deadline and sa_restarts < 12:
            sa_restarts += 1
            if sa_restarts > 1:
                cur_s, cur_bp, cur_gap, cur_pred = best["seq"], best["bp"], best["gap"], best["pred"]
                # Kick 1-3 free bases / pairs near defects
                s_k = list(cur_s)
                for _ in range(rng.randint(1, 3)):
                    if rng.random() < 0.5 and ctx.unpaired:
                        fu = [u for u in ctx.unpaired if u not in ctx.forced_base]
                        if fu:
                            p = rng.choice(fu)
                            s_k[p] = rng.choice(unp_alpha)
                    elif ctx.free_pairs:
                        i, j = rng.choice(ctx.free_pairs)
                        s_k[i], s_k[j] = s_k[j], s_k[i]
                ks = "".join(s_k)
                if consec_viol(ks, ctx.max_consec) == 0 and ctx.quota_viol(ks)[0] == 0:
                    sol_k, bp_k, gap_k, v_k, pr_k = eval_np(ks)
                    if consider(ks, sol_k, bp_k, gap_k, v_k, pr_k, "np_qr_sa_kick"):
                        return best
                    cur_s, cur_bp, cur_gap, cur_pred = ks, bp_k, gap_k, pr_k
            temp = 0.9
            stale = 0
            steps_cap = 220 if ctx.n <= 260 else 90
            for it in range(steps_cap):
                if time.time() >= deadline or stale >= 65:
                    break
                s_l = list(cur_s)
                cnt = ctx.count_kinds(cur_s)
                u = rng.random()
                if u < 0.35 and ctx.unpaired:
                    ppt = pair_table(cur_pred)
                    bad_u = [p for p in ctx.unpaired if p not in ctx.forced_base and (ppt[p] >= 0 or any(abs(p - q) <= 2 and ctx.pt[q] != ppt[q] for q in range(max(0, p - 2), min(ctx.n, p + 3))))]
                    pool = bad_u if bad_u and rng.random() < 0.78 else [p for p in ctx.unpaired if p not in ctx.forced_base]
                    if not pool:
                        continue
                    for _ in range(rng.choice((1, 1, 2))):
                        p = rng.choice(pool)
                        s_l[p] = rng.choice(unp_alpha)
                elif u < 0.58 and ctx.free_pairs:
                    i, j = rng.choice(ctx.free_pairs)
                    s_l[i], s_l[j] = s_l[j], s_l[i]
                elif u < 0.80 and len(ctx.free_pairs) >= 2:
                    (i1, j1), (i2, j2) = rng.sample(ctx.free_pairs, 2)
                    k1, k2 = KIND_OF[s_l[i1] + s_l[j1]], KIND_OF[s_l[i2] + s_l[j2]]
                    if (k2 == 2 and (i1, j1) in ctx.em) or (k1 == 2 and (i2, j2) in ctx.em):
                        continue
                    p1 = rng.choice(PAIRS_BY_KIND[k2])
                    p2 = rng.choice(PAIRS_BY_KIND[k1])
                    s_l[i1], s_l[j1] = p1[0], p1[1]
                    s_l[i2], s_l[j2] = p2[0], p2[1]
                elif ctx.half_pairs:
                    i, j, fp, lb = rng.choice(ctx.half_pairs)
                    ok = KIND_OF[s_l[i] + s_l[j]]
                    nk = (2 if ok == 0 else 0) if lb == "G" else (2 if ok == 1 else 1)
                    if cnt[ok] - 1 < ctx.lo[ok] or cnt[nk] + 1 > ctx.hi[nk]:
                        continue
                    s_l[fp] = ("U" if nk == 2 else "C") if lb == "G" else ("G" if nk == 2 else "A")
                elif ctx.free_pairs:
                    i, j = rng.choice(ctx.free_pairs)
                    ok = KIND_OF[s_l[i] + s_l[j]]
                    nk = rng.choice([k for k in (0, 1, 2) if k != ok])
                    if (nk == 2 and (i, j) in ctx.em) or cnt[ok] - 1 < ctx.lo[ok] or cnt[nk] + 1 > ctx.hi[nk]:
                        continue
                    p1 = rng.choice(PAIRS_BY_KIND[nk])
                    s_l[i], s_l[j] = p1[0], p1[1]
                ns = "".join(s_l)
                if ns == cur_s or ns in folded_seen:
                    continue
                if consec_viol(ns, ctx.max_consec) > 0:
                    continue
                ok_sc, _ = screen(ns, cur_gap + 2.5)
                if not ok_sc and rng.random() > 0.25:
                    continue
                folded_seen.add(ns)
                sol, bp, gap, v, pr = eval_np(ns)
                if consider(ns, sol, bp, gap, v, pr, "np_qr_sa"):
                    return best
                if (v, bp, gap) < (0, cur_bp, cur_gap):
                    cur_s, cur_bp, cur_gap, cur_pred = ns, bp, gap, pr
                    stale = 0
                elif v == 0:
                    d_obj = (bp - cur_bp) * 1.5 + (gap - cur_gap)
                    if d_obj <= 0 or rng.random() < math.exp(-d_obj / max(0.1, temp)):
                        cur_s, cur_bp, cur_gap, cur_pred = ns, bp, gap, pr
                    stale += 1
                else:
                    stale += 1
                temp *= 0.992
    return best


def solve_puzzle(
    row: dict, cfg: dict[str, str], init_seqs: list[str], seconds: float, seed: int, use_inv_np: bool = True
) -> dict:
    try:
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    except Exception:
        pass
    t0 = time.time()
    deadline = t0 + seconds
    rng = random.Random(seed)
    ctx = SpecCtx(row)
    eng = FastEngines(cfg)
    pid = ctx.pid

    best = {"puzzle_id": pid, "solved": False, "bp": 999999, "gap": 999999.0, "viol": 999999,
            "stage": "none", "sequence": "", "elapsed_s": 0.0}

    def commit(cand_seq: str, bp: int, gap: float, viol: int, stage: str, claim_solved: bool) -> bool:
        nonlocal best
        if (viol, bp, gap) < (best["viol"], best["bp"], best["gap"]):
            best = {"puzzle_id": pid, "solved": False, "bp": bp, "gap": gap, "viol": viol,
                    "stage": stage, "sequence": cand_seq, "elapsed_s": round(time.time() - t0, 3)}
        if claim_solved and cand_seq:
            ok, vbp, vgap, vrs = judge_verify(cfg, row, cand_seq)
            if ok:
                best = {"puzzle_id": pid, "solved": True, "bp": 0, "gap": 0.0, "viol": 0,
                        "stage": stage, "sequence": cand_seq, "elapsed_s": round(time.time() - t0, 3)}
                return True
        return False

    # Collect & diversify candidate feasible seeds via gradual downgrade from bp=0 over-GC seeds!
    feas_seeds: list[str] = []
    raw_inits = [s.strip().upper().replace("T", "U") for s in init_seqs if s and len(s.strip()) == ctx.n]
    raw_inits = list(dict.fromkeys(raw_inits))

    # Stage 1: Downgrade any infeasible bp=0 / near seeds into quota-feasible seeds (beam search w/ V2 surrogate)
    dg_deadline = min(deadline, t0 + max(8.0, seconds * 0.30))
    for sq in raw_inits:
        if time.time() >= dg_deadline:
            break
        v, _ = ctx.quota_viol(sq)
        if v == 0:
            feas_seeds.append(sq)
        else:
            dgs = gradual_downgrade_to_feasible(ctx, sq, eng, dg_deadline, rng, beam_w=4)
            feas_seeds.extend(dgs)
    # Also try a randomized downgrade restart from any over-GC seed if few feas_seeds
    if len(feas_seeds) < 3:
        for sq in raw_inits:
            if time.time() >= dg_deadline:
                break
            if ctx.quota_viol(sq)[0] > 0:
                feas_seeds.extend(gradual_downgrade_to_feasible(ctx, sq, eng, dg_deadline, random.Random(seed + 77), beam_w=6))

    feas_seeds = list(dict.fromkeys(feas_seeds))
    # Stage 2: Exact NuPACK anti-pair loop flood + P1/P2 donor swaps + quota-preserving SA
    sa_deadline = min(deadline, time.time() + max(10.0, (deadline - time.time()) * (0.45 if use_inv_np else 0.72)))
    if feas_seeds:
        res_sa = exact_np_polish_and_sa(ctx, feas_seeds, eng, sa_deadline, rng)
        if commit(res_sa["seq"], res_sa["bp"], res_sa["gap"], res_sa["viol"], res_sa["stage"], res_sa["solved"]):
            return best

    # Stage 3: Extended `run_inv_nupack_p4.py` (now enabled up to L <= 450, warm-started from best feasible seed!)
    if use_inv_np and ctx.n <= 450 and os.path.exists(cfg["INV_NP_RUNNER"]) and os.path.exists(cfg["INV_RNA_WORK"]):
        for idx, sol in enumerate(("solver_c", "solver_a", "solver_d")):
            rem = deadline - time.time()
            if rem < 10.0:
                break
            use_s = min(35.0, rem * 0.45)
            spec = {
                "target": ctx.target, "solver": sol, "seconds": float(use_s),
                "seed": int(seed + idx * 17), "cores": 1, "rules": build_v2_inv_rules(ctx),
                "start": best["sequence"] if best["viol"] == 0 else (feas_seeds[0] if feas_seeds else None),
            }
            env = dict(os.environ)
            env.update(cfg)
            try:
                p = subprocess.run([cfg["INV_RNA_PY"], cfg["INV_NP_RUNNER"], cfg["INV_RNA_WORK"], json.dumps(spec)],
                                   env=env, cwd=cfg["INV_RNA_WORK"], capture_output=True, text=True,
                                   timeout=int(use_s) + 45)
                v = {}
                for ln in reversed(p.stdout.splitlines()):
                    if ln.startswith("@@RESULT@@"):
                        v = json.loads(ln[len("@@RESULT@@"):])
                        break
            except Exception:
                v = {}
            vseq = (v.get("seq") or "").strip().upper().replace("T", "U")
            if not vseq or len(vseq) != ctx.n:
                continue
            ok, vbp, vgap, vrs = judge_verify(cfg, row, vseq)
            if ok:
                return {"puzzle_id": pid, "solved": True, "bp": 0, "gap": 0.0, "viol": 0,
                        "stage": f"inv_np_p4:{sol}", "sequence": vseq, "elapsed_s": round(time.time() - t0, 3)}
            vv, _ = ctx.quota_viol(vseq)
            commit(vseq, vbp, vgap, vv, f"inv_np_p4:{sol}", False)
            if vv == 0 and vbp <= 10 and deadline - time.time() >= 6.0:
                res2 = exact_np_polish_and_sa(ctx, [vseq], eng, min(deadline, time.time() + 10.0), rng)
                if commit(res2["seq"], res2["bp"], res2["gap"], res2["viol"], f"inv_np_p4:{sol}->{res2['stage']}", res2["solved"]):
                    return best
            elif vv > 0 and vbp <= 2 and deadline - time.time() >= 8.0:
                dgs = gradual_downgrade_to_feasible(ctx, vseq, eng, min(deadline, time.time() + 6.0), rng, beam_w=4)
                if dgs:
                    res2 = exact_np_polish_and_sa(ctx, dgs, eng, min(deadline, time.time() + 10.0), rng)
                    if commit(res2["seq"], res2["bp"], res2["gap"], res2["viol"], f"inv_np_p4:{sol}_dg->{res2['stage']}", res2["solved"]):
                        return best

    # Stage 4: Final C++ rnanvil --init-seq --polish-only --threads 1 handoff!
    rem = deadline - time.time()
    if rem >= 4.0 and os.path.exists(cfg["RNANVIL_BIN"]):
        with tempfile.TemporaryDirectory(prefix=f"npqr_{pid}_") as td:
            pcsv = Path(td) / "p.csv"
            with pcsv.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
                w.writeheader()
                w.writerow({k: row.get(k, "") for k in CSV_FIELDS})
            init_for_rn = best["sequence"] if best["sequence"] else (feas_seeds[0] if feas_seeds else "")
            d = make_rnanvil_polish(cfg, pcsv, pid, init_for_rn, rem, seed + 101, polish_only=bool(init_for_rn))
            rseq = (d.get("sequence") or "").strip().upper()
            if rseq:
                rv, _ = ctx.quota_viol(rseq)
                commit(rseq, int(d.get("bp") or 999999), float(d.get("gap") or 999999.0), rv,
                       f"np_qr_rn:{d.get('stage','')}", bool(d.get("solved")))

    best["elapsed_s"] = round(time.time() - t0, 3)
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--init-seq", default="", help="Single or comma-separated warm-start sequences")
    ap.add_argument("--init-seqs-file", default="", help="Optional newline-separated warm-start sequences file")
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-inv-np", action="store_true")
    ap.add_argument("--rnanvil-bin", default="")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    cfg = detect_cfg(args.rnanvil_bin)
    row = None
    with open(args.csv) as fh:
        for r in csv.DictReader(fh):
            if str(r["puzzle_id"]) == str(args.puzzle_id):
                row = r
                break
    if row is None:
        raise SystemExit(f"Puzzle {args.puzzle_id} not found in {args.csv}")

    inits = [s.strip() for s in args.init_seq.split(",") if s.strip()]
    if args.init_seqs_file and os.path.exists(args.init_seqs_file):
        with open(args.init_seqs_file) as fh:
            for ln in fh:
                if ln.strip():
                    inits.append(ln.strip())

    res = solve_puzzle(row, cfg, inits, args.seconds, args.seed, use_inv_np=not args.no_inv_np)
    if args.json:
        print(json.dumps(res), flush=True)
    else:
        print(f"{res['puzzle_id']} solved={res['solved']} bp={res['bp']} gap={res['gap']} viol={res['viol']} stage={res['stage']} t={res['elapsed_s']}s")
    return 0 if res["solved"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
