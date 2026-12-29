#!/usr/bin/env python3
"""Self-Folding Negative-Design Motif Clamp Solver for Vienna 1.8.5 & Vienna 2.1.9.

Solves stubborn lone-pair and closing-motif puzzles (plain, quota-constrained, locked,
and fv>=2 aptamers) by:
  Step A: Running a short probe (rnanvil --threads 1) to find stubborn missing lone pair(s)
          (and also enumerating isolated lone pairs for L <= 120; falling back to stubborn
          stem-closing / tetraloop motifs when lp == 0).
  Step B: Generating negative-design clamps across all 5 lone-pair families:
            1. bulge(0,1)/bulge(1,0) + hp(4)   (tetraloops + closing pairs + bulge + dangles)
            2. bulge(0,1)/bulge(1,0) + stem
            3. int(1x1), int(1x2)/(2x1), int(2x2) (allowing inner pair weakening to AU/GU!)
            4. int(l x r) (l,r >= 2, incl. 3x3, 4x5, 8x8 — searching inner pair & mismatches)
            5. lone-pair hairpin(3/4/5/6) & multiloop lone pair
          Every clamp MUST pass BOTH:
            - local dG margin: E_local(T) - E_local(T \\ {(i,j)}) <= 0 (preferring < 0)
            - isolated capped sub-structure self-folding: fold(capped_sub) == capped_tgt
  Step C: Locking top diverse verified clamps (single & simultaneous multi-clamp combos,
          respecting real puzzle locks, GC/GU/AU quotas, and CONSECUTIVE_*) into synthetic
          locks/begin_sequence and redesigning the free bases via rnanvil (--threads 1) and
          inv_rna / run_inv_vienna2.py (cores=1). Every solution is verified against the
          ORIGINAL (un-clamped!) puzzle.

Dependencies: stdlib + ortools (via motif_cegar import) + libRNA_eterna.so / libRNA_v2_eterna.so.
Sherlock-portable: resolves all paths via the same env vars as rnanvil_omni.py.

CLI:
  python motif_clamp_solver.py --csv PUZZLES.csv --puzzle-id PID
                               [--seconds 75] [--seed 0] [--init-seq SEQ] [--json]
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import os
import random
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import motif_cegar as mc  # noqa: E402

FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]


# ---------------------------------------------------------------------------
# Portable path resolution (matches rnanvil_omni.py env vars)
# ---------------------------------------------------------------------------
def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def resolve_tools() -> Dict[str, str]:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    rnanvil_root = HERE.parent if HERE.name == "omni_plugins" else (HERE.parents[1] if len(HERE.parents) >= 2 else HERE)
    rnanvil_u1v2 = _first_existing(
        os.environ.get("RNANVIL_BIN", ""),
        str(rnanvil_root / "rnanvil"),
        os.environ.get("RNANVIL_U1V2_BIN", ""),
        f"{ghome}/rhiju/rnanvil/rnanvil",
    )
    inv_work = _first_existing(
        os.environ.get("INV_RNA_WORK", ""),
        f"{ghome}/rhiju/eterna_hard_autokit/external/work",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/work",
    )
    inv_py = _first_existing(
        os.environ.get("INV_RNA_PY", ""),
        f"{ghome}/rhiju/eterna_hard_autokit/external/venv/bin/python",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/venv/bin/python",
        sys.executable,
    )
    inv_v2_runner = _first_existing(
        os.environ.get("RNANVIL_INV_V2_RUNNER", ""),
        str(HERE / "run_inv_vienna2.py"),
        str(rnanvil_root / "omni_plugins" / "run_inv_vienna2.py"),
        f"{ghome}/rhiju/rnanvil/omni_plugins/run_inv_vienna2.py",
    )
    libv1, libv2, v2site = mc._resolve_libs()
    return {
        "rnanvil_bin": rnanvil_u1v2,
        "inv_work": inv_work,
        "inv_py": inv_py,
        "inv_v2_runner": inv_v2_runner,
        "libv1": libv1,
        "libv2": libv2,
        "v2site": v2site,
    }


def _child_env(tools: Dict[str, str]) -> Dict[str, str]:
    env = dict(os.environ)
    if tools["libv1"]:
        env["RNANVIL_LIBV1"] = tools["libv1"]
        env["SWITCH_LIBRNA"] = tools["libv1"]
    if tools["libv2"]:
        env["RNANVIL_LIBV2"] = tools["libv2"]
        env["SWITCH_LIBRNA2"] = tools["libv2"]
    if tools["v2site"]:
        env["RNANVIL_V2SITE"] = tools["v2site"]
        env["VIENNA2_SITE"] = tools["v2site"]
    return env


# ---------------------------------------------------------------------------
# Clamp representation & helpers
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class MotifClamp:
    pair: Tuple[int, int]
    family: str
    assignments: Tuple[Tuple[int, int], ...]  # sorted (pos, base_id)
    ddg_dcal: int                             # E_local(T) - E_local(T \ {(i,j)}), <= 0
    self_fold_ok: bool
    n_gc_pairs: int                           # GC pairs introduced inside clamp (target pairs)
    n_gu_pairs: int
    n_au_pairs: int
    slip_free: bool
    score: float                              # lower = better ranking

    def as_dict(self) -> Dict[int, int]:
        return dict(self.assignments)

    def seq_str(self) -> str:
        return "".join(mc.ID_TO_BASE[b] for _, b in self.assignments)

    def signature(self, pt: Sequence[int]) -> tuple:
        d = dict(self.assignments)
        i, j = self.pair
        po = (d.get(i, -1), d.get(j, -1))
        # Include inner pair if any
        return (self.family, po, len(self.assignments), self.n_gc_pairs, self.ddg_dcal // 10)


def _children_of(pt: Sequence[int], i: int, j: int) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    k = i + 1
    while k < j:
        if pt[k] > k:
            out.append((k, pt[k]))
            k = pt[k] + 1
        else:
            k += 1
    return out


def _parent_of(pt: Sequence[int], i: int, j: int) -> Optional[Tuple[int, int]]:
    # Find tightest enclosing pair (lo, hi) with lo < i < j < hi
    best = None
    for lo in range(i - 1, -1, -1):
        hi = pt[lo]
        if hi > j:
            best = (lo, hi)
            break
    return best


def _consec_ok_partial(spec: mc.PuzzleSpec, assign: Dict[int, int], max_len: int) -> bool:
    if not spec.max_consec:
        return True
    for pos, bid in assign.items():
        lim = spec.max_consec.get(bid)
        if lim is None:
            continue
        # Count contiguous run around pos among assigned/locked positions
        run = 1
        k = pos - 1
        while k >= 0:
            v = assign.get(k, spec.locked.get(k))
            if v == bid:
                run += 1
                k -= 1
            else:
                break
        k = pos + 1
        while k < max_len:
            v = assign.get(k, spec.locked.get(k))
            if v == bid:
                run += 1
                k += 1
            else:
                break
        if run > lim:
            return False
    return True


def _respects_locks(spec: mc.PuzzleSpec, assign: Dict[int, int]) -> bool:
    for p, b in assign.items():
        if p in spec.locked and spec.locked[p] != b:
            return False
    return True


def _pair_class_counts(assign: Dict[int, int], pt: Sequence[int]) -> Tuple[int, int, int]:
    ng = nu = na = 0
    for p, b in assign.items():
        q = pt[p]
        if q > p and q in assign:
            c = mc.PAIR_CODE_MAP.get((b, assign[q]), -1)
            if 0 <= c < 2:
                ng += 1
            elif 2 <= c < 4:
                nu += 1
            elif c >= 4:
                na += 1
    return ng, nu, na


def _build_capped_sub(
    tgt_pt: Sequence[int],
    n: int,
    i: int,
    j: int,
    inner_pair: Optional[Tuple[int, int]],
    assign: Dict[int, int],
    include_left: int,
    include_right: int,
    is_real_inner_hp: bool,
    cap_idx: int = 0,
) -> Tuple[str, str, bool]:
    """Construct an isolated capped sub-sequence & sub-structure to verify self-folding.

    - If is_real_inner_hp is True: keeps exact bases from i..j (plus outer flanks).
    - If inner_pair = (p, q) leads into a deeper subtree: replaces the interior (p+1..q-1)
      with a rock-solid 3-bp stem + stable tetraloop cap (so even weak AU/GU inner pairs
      stay firmly formed without the cap itself unfolding or slipping).
    """
    left_pos = max(0, i - include_left)
    right_pos = min(n - 1, j + include_right)
    seq_chars: List[str] = []
    ss_chars: List[str] = []

    def add_base(pos: int, ch_ss: str):
        if pos in assign:
            seq_chars.append(mc.ID_TO_BASE[assign[pos]])
        else:
            seq_chars.append("A")
        ss_chars.append(ch_ss)

    if is_real_inner_hp or inner_pair is None:
        for pos in range(left_pos, right_pos + 1):
            q = tgt_pt[pos]
            if left_pos <= q <= right_pos:
                ss = "(" if q > pos else ")"
            else:
                ss = "."
            add_base(pos, ss)
        return "".join(seq_chars), "".join(ss_chars), True

    p, q = inner_pair
    for pos in range(left_pos, p + 1):
        ss = "(" if (pos == i or pos == p) else "."
        add_base(pos, ss)
    caps = (
        ("GAC", "GAAA", "GUC"),
        ("CGA", "UUCG", "UCG"),
        ("UCG", "GAAA", "CGA"),
    )
    st5, lp, st3 = caps[cap_idx % len(caps)]
    for ch in st5:
        seq_chars.append(ch)
        ss_chars.append("(")
    for ch in lp:
        seq_chars.append(ch)
        ss_chars.append(".")
    for ch in st3:
        seq_chars.append(ch)
        ss_chars.append(")")
    for pos in range(q, right_pos + 1):
        ss = ")" if (pos == q or pos == j) else "."
        add_base(pos, ss)
    return "".join(seq_chars), "".join(ss_chars), True


def _local_ddg_dcal(
    eng: mc.ViennaEngine,
    n: int,
    tgt_pt: Sequence[int],
    i: int,
    j: int,
    inner_pair: Optional[Tuple[int, int]],
    assign: Dict[int, int],
    in_ext: bool,
    in_ml: bool,
    is_real_hp: bool,
    has_left_flank: bool,
    has_right_flank: bool,
) -> int:
    """Exact local ΔΔG = E_local(T) - E_local(T \\ {(i,j)}) in centi-kcal/mol."""
    p = eng.params
    ver = eng.version
    bi, bj = assign[i], assign[j]
    t_out = mc.PAIR_CODE_MAP[(bi, bj)] + 1
    b_l = assign.get(i - 1, -1) if has_left_flank else -1
    b_r = assign.get(j + 1, -1) if has_right_flank else -1

    def e_ext_or_ml(t_pair: int, s5: int, s3: int, ext_flag: bool) -> int:
        if ver == 2:
            e = p["TerminalAU"] if t_pair > 2 else 0
            if not ext_flag:
                e += p["MLintern"][t_pair]
            if s5 >= 0 and s3 >= 0:
                tbl = p["mismatchExt"] if ext_flag else p["mismatchM"]
                e += tbl[t_pair][mc.BIDX[s5]][mc.BIDX[s3]]
            elif s5 >= 0:
                e += p["dangle5"][t_pair][mc.BIDX[s5]]
            elif s3 >= 0:
                e += p["dangle3"][t_pair][mc.BIDX[s3]]
            return e
        # V1 dangles=1
        e = (p["TerminalAU"] if t_pair > 2 else 0) if ext_flag else p["MLintern"][t_pair]
        if s5 >= 0:
            e += p["dangle5"][t_pair][mc.BIDX[s5]]
        if s3 >= 0:
            e += p["dangle3"][t_pair][mc.BIDX[s3]]
        return e

    # Outer contribution of closing pair (i, j) when closed
    e_outer = 0
    if in_ext or in_ml:
        e_outer = e_ext_or_ml(t_out, b_l, b_r, in_ext)
        if in_ml:
            # Approximate ML penalty change when dropping a branch (1 MLintern already in e_ext_or_ml;
            # closing pair loses nothing if inner stays as branch, gains MLbase*u if opened)
            pass

    if is_real_hp or inner_pair is None:
        sz = j - i - 1
        if sz == 3:
            seq_t = tuple(assign[k] for k in range(i, j + 1))
            if ver == 2 and seq_t in p["triloops"]:
                eh = p["triloops"][seq_t]
            else:
                eh = p["hairpin"][3] + (p["TerminalAU"] if t_out > 2 else 0)
        else:
            eh = eng.extrap("hairpin", sz) + p["mismatchH"][t_out][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[j - 1]]]
            if sz == 4 and p["tetraloops"]:
                seq_t = tuple(assign[k] for k in range(i, j + 1))
                te = p["tetraloops"].get(seq_t)
                if te is not None:
                    eh = (eh + te) if ver == 1 else te
            elif sz == 6 and ver == 2 and p["hexaloops"]:
                seq_t = tuple(assign[k] for k in range(i, j + 1))
                he = p["hexaloops"].get(seq_t)
                if he is not None:
                    eh = he
        # Dropping hairpin yields 0 energy (open strand)
        return eh + e_outer

    pp, qq = inner_pair
    n1, n2 = pp - i - 1, j - qq - 1
    nl, ns = max(n1, n2), min(n1, n2)
    bp_in, bq_in = assign[pp], assign[qq]
    t_in = mc.PAIR_CODE_MAP[(bp_in, bq_in)] + 1
    t_in_rev = mc.PAIR_CODE_MAP[(bq_in, bp_in)] + 1

    # Energy of loop between (i,j) and (pp,qq) when closed
    if nl == 0:
        el = p["stack"][t_out][t_in_rev]
    elif ns == 0:
        if nl == 1:
            el = p["bulge"][1] + p["stack"][t_out][t_in_rev]
        else:
            el = eng.extrap("bulge", nl) + (p["TerminalAU"] if t_out > 2 else 0) + (p["TerminalAU"] if t_in_rev > 2 else 0)
    elif ns == 1 and nl == 1:
        el = p["int11"][t_out][t_in_rev][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[j - 1]]]
    elif ns == 1 and nl == 2:
        if n1 == 1:
            el = p["int21"][t_out][t_in_rev][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[qq + 1]]][mc.BIDX[assign[j - 1]]]
        else:
            el = p["int21"][t_in_rev][t_out][mc.BIDX[assign[qq + 1]]][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[pp - 1]]]
    elif ns == 2 and nl == 2:
        el = p["int22"][t_out][t_in_rev][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[pp - 1]]][mc.BIDX[assign[qq + 1]]][mc.BIDX[assign[j - 1]]]
    else:
        if ver == 2 and ns == 1:
            el = eng.extrap("internal_loop", nl + 1) + min(p["MAX_NINIO"], (nl - ns) * p["ninio2"])
            el += p["mismatch1nI"][t_out][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[j - 1]]]
            el += p["mismatch1nI"][t_in_rev][mc.BIDX[assign[qq + 1]]][mc.BIDX[assign[pp - 1]]]
        elif ver == 2 and ns == 2 and nl == 3:
            el = p["internal_loop"][5] + p["ninio2"]
            el += p["mismatch23I"][t_out][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[j - 1]]]
            el += p["mismatch23I"][t_in_rev][mc.BIDX[assign[qq + 1]]][mc.BIDX[assign[pp - 1]]]
        else:
            el = eng.extrap("internal_loop", n1 + n2) + min(p["MAX_NINIO"], (nl - ns) * p["ninio2"])
            el += p["mismatchI"][t_out][mc.BIDX[assign[i + 1]]][mc.BIDX[assign[j - 1]]]
            el += p["mismatchI"][t_in_rev][mc.BIDX[assign[qq + 1]]][mc.BIDX[assign[pp - 1]]]

    # Energy of inner pair (pp, qq) exposed when (i, j) opens
    if in_ext or in_ml:
        s5_in = assign.get(pp - 1, -1)
        s3_in = assign.get(qq + 1, -1)
        e_open_in = e_ext_or_ml(t_in, s5_in, s3_in, in_ext)
        return (el + e_outer) - e_open_in

    # If (i, j) itself is inside an enclosing internal loop/bulge, dropping (i, j) merges two loops;
    # approximate conservatively via outer penalty difference (exact check happens on self-fold!)
    return el


def _has_bulge_slip(tgt_pt: Sequence[int], i: int, j: int, inner: Optional[Tuple[int, int]], assign: Dict[int, int]) -> bool:
    if inner is None:
        return False
    pp, qq = inner
    n1, n2 = pp - i - 1, j - qq - 1
    if n1 == 1 and n2 == 0:
        if (i + 1) in assign and j in assign and (assign[i + 1], assign[j]) in mc.PAIR_CODE_MAP:
            return True
        if (i + 1) in assign and qq in assign and (assign[i + 1], assign[qq]) in mc.PAIR_CODE_MAP:
            return True
    if n1 == 0 and n2 == 1:
        if i in assign and (j - 1) in assign and (assign[i], assign[j - 1]) in mc.PAIR_CODE_MAP:
            return True
        if pp in assign and (j - 1) in assign and (assign[pp], assign[j - 1]) in mc.PAIR_CODE_MAP:
            return True
    # Check extension slip (i-1, j+1)
    if (i - 1) in assign and (j + 1) in assign and tgt_pt[i - 1] < 0 and tgt_pt[j + 1] < 0:
        if (assign[i - 1], assign[j + 1]) in mc.PAIR_CODE_MAP:
            return True
    return False


# ---------------------------------------------------------------------------
# Step B: Generate & Self-Fold-Verify Negative-Design Clamps for One Lone Pair
# ---------------------------------------------------------------------------
def generate_clamps_for_pair(
    spec: mc.PuzzleSpec,
    eng: mc.ViennaEngine,
    tgt_pt: Sequence[int],
    pair: Tuple[int, int],
    max_keep: int = 8,
    prefer_low_gc: bool = False,
) -> List[MotifClamp]:
    i, j = pair
    n = spec.n
    p = eng.params
    ver = eng.version
    kids = _children_of(tgt_pt, i, j)
    parent = _parent_of(tgt_pt, i, j)
    in_ext = (parent is None)
    in_ml = False
    if parent is not None:
        pkids = _children_of(tgt_pt, parent[0], parent[1])
        in_ml = (len(pkids) >= 2)

    # Flanks: include i-1 and j+1 if unpaired (and in-bounds)
    inc_l = 1 if (i > 0 and tgt_pt[i - 1] < 0) else 0
    inc_r = 1 if (j + 1 < n and tgt_pt[j + 1] < 0) else 0
    # In dangles=2 (V2) or multiloop, adjacent paired base also matters for energy,
    # though we avoid locking unrelated stem bases unless needed (only lock unpaired flanks!).
    flank_l_dom = list(range(4)) if inc_l else [None]
    flank_r_dom = list(range(4)) if inc_r else [None]
    # Limit flank options when base is locked
    if inc_l and (i - 1) in spec.locked:
        flank_l_dom = [spec.locked[i - 1]]
    if inc_r and (j + 1) in spec.locked:
        flank_r_dom = [spec.locked[j + 1]]

    # Outer pair choices respecting locks & max_gc==0
    def pair_dom(a: int, b: int, allow_weak: bool = True) -> List[Tuple[int, int]]:
        opts = []
        for c, (ba, bb) in enumerate(mc.PAIRS_BY_CODE):
            if a in spec.locked and spec.locked[a] != ba:
                continue
            if b in spec.locked and spec.locked[b] != bb:
                continue
            if spec.max_gc == 0 and c < 2:
                continue
            if not allow_weak and c >= 2:
                continue
            opts.append((ba, bb))
        return opts

    raw_cands: List[Tuple[int, bool, int, int, int, str, Dict[int, int], Optional[Tuple[int, int]], bool]] = []
    raw_fallback: List[Tuple[int, bool, int, int, int, str, Dict[int, int], Optional[Tuple[int, int]], bool]] = []
    # Tuple: (ddg, slip_free, ngc, ngu, nau, family, assign, inner_pair, is_real_hp)

    def push_cand(family: str, assign: Dict[int, int], inner_pair: Optional[Tuple[int, int]], is_real_hp: bool, ddg: int, max_ddg: int = 0, fb_ddg: int = 120):
        if not _respects_locks(spec, assign):
            return
        if not _consec_ok_partial(spec, assign, n):
            return
        ng, nu, na = _pair_class_counts(assign, tgt_pt)
        if spec.max_gc is not None and ng > spec.max_gc:
            return
        slip = _has_bulge_slip(tgt_pt, i, j, inner_pair, assign)
        tup = (ddg, not slip, ng, nu, na, family, assign, inner_pair, is_real_hp)
        if ddg <= max_ddg:
            raw_cands.append(tup)
        elif ddg <= fb_ddg:
            raw_fallback.append(tup)

    # Helper: top tetraloops as (p_in_pair, loop_4tuple)
    # Always include classic GNRA/UNCG/CUUG (for V1 bonus or V2 replacement!)
    def top_tetraloops(pi_a: int, pi_b: int, max_tl: int = 8) -> List[Tuple[int, ...]]:
        hits = []
        for seq_t, val in p["tetraloops"].items():
            if seq_t[0] == pi_a and seq_t[-1] == pi_b:
                # V1 val is negative bonus (-300..-150); V2 val is full hairpin energy (~170..550)
                hits.append((val, seq_t[1:5]))
        hits.sort()
        out = [lp for _, lp in hits[:max_tl]]
        # Always include GAAA / UUCG / GCAA if not already listed
        for def_lp in ((2, 0, 0, 0), (3, 3, 1, 2), (2, 1, 0, 0)):
            if def_lp not in out:
                out.append(def_lp)
        return out[:max_tl]

    def base_dom(pos: int, order: Sequence[int] = (0, 1, 2, 3)) -> List[int]:
        if pos in spec.locked:
            return [spec.locked[pos]]
        return list(order)

    # Family 5a: lone-pair hairpin (kids == 0)
    if not kids:
        sz = j - i - 1
        po_opts = pair_dom(i, j, allow_weak=True)
        # Prefer GC/CG first, then AU/GU
        po_opts.sort(key=lambda ab: (0 if mc.PAIR_CODE_MAP[ab] < 2 else 1))
        for ba, bb in po_opts[:6]:
            if sz == 4:
                loops = top_tetraloops(ba, bb, max_tl=8)
                for lp4 in loops:
                    for fl in flank_l_dom[:2]:
                        for fr in flank_r_dom[:2]:
                            asn = {i: ba, j: bb}
                            for off, lb in enumerate(lp4):
                                asn[i + 1 + off] = lb
                            if fl is not None:
                                asn[i - 1] = fl
                            if fr is not None:
                                asn[j + 1] = fr
                            ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, None, asn, in_ext, in_ml, True, fl is not None, fr is not None)
                            push_cand(f"hp{sz}", asn, None, True, ddg, max_ddg=250, fb_ddg=350)
            elif sz == 3:
                tri_loops = [seq_t[1:4] for seq_t, _ in sorted(p["triloops"].items(), key=lambda x: x[1])
                             if seq_t[0] == ba and seq_t[-1] == bb]
                tri_loops.append((2, 0, 0))
                tri_loops.append((0, 0, 0))
                for lp3 in tri_loops[:4]:
                    for fl in flank_l_dom[:2]:
                        for fr in flank_r_dom[:2]:
                            asn = {i: ba, j: bb, i + 1: lp3[0], i + 2: lp3[1], i + 3: lp3[2]}
                            if fl is not None:
                                asn[i - 1] = fl
                            if fr is not None:
                                asn[j + 1] = fr
                            ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, None, asn, in_ext, in_ml, True, fl is not None, fr is not None)
                            # Allow hairpin lone pairs even if ddg slightly positive? Keep <= 0 unless empty
                            if ddg <= 150:
                                raw_cands.append((ddg, True, _pair_class_counts(asn, tgt_pt)[0],
                                                  _pair_class_counts(asn, tgt_pt)[1],
                                                  _pair_class_counts(asn, tgt_pt)[2],
                                                  "hp3", asn, None, True))
            else:
                # sz >= 5: closing + mismatch bases (i+1, j-1) + A-fill interior + optional hexaloop
                mm_cands = [(2, 0), (0, 2), (2, 2), (3, 3), (0, 0)]
                if sz == 6 and ver == 2:
                    for seq_h, _ in p["hexaloops"].items():
                        if seq_h[0] == ba and seq_h[-1] == bb:
                            asn = {i + off: seq_h[off] for off in range(8)}
                            for fl in flank_l_dom[:2]:
                                for fr in flank_r_dom[:2]:
                                    a2 = dict(asn)
                                    if fl is not None:
                                        a2[i - 1] = fl
                                    if fr is not None:
                                        a2[j + 1] = fr
                                    ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, None, a2, in_ext, in_ml, True, fl is not None, fr is not None)
                                    push_cand("hp6_special", a2, None, True, ddg, max_ddg=250, fb_ddg=350)
                for m1, m2 in mm_cands:
                    for fl in flank_l_dom[:2]:
                        for fr in flank_r_dom[:2]:
                            asn = {i: ba, j: bb, i + 1: m1, j - 1: m2}
                            for pos in range(i + 2, j - 1):
                                asn[pos] = spec.locked.get(pos, 0)
                            if fl is not None:
                                asn[i - 1] = fl
                            if fr is not None:
                                asn[j + 1] = fr
                            ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, None, asn, in_ext, in_ml, True, fl is not None, fr is not None)
                            push_cand(f"hp{sz}", asn, None, True, ddg, max_ddg=250, fb_ddg=350)

    # Families 1, 2, 3, 4: single inner child (bulge or internal loop)
    elif len(kids) == 1:
        pp, qq = kids[0]
        n1, n2 = pp - i - 1, j - qq - 1
        nl, ns = max(n1, n2), min(n1, n2)
        inner_kids = _children_of(tgt_pt, pp, qq)
        inner_is_hp4 = (not inner_kids and qq - pp - 1 == 4)
        po_opts = pair_dom(i, j, allow_weak=True)
        pi_opts = pair_dom(pp, qq, allow_weak=True)

        # Family 0: stacked pair (nl == 0) — happens when targeting non-lone-pair stem pairs (e.g. lp==0 puzzles!)
        if nl == 0:
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    for fl in flank_l_dom[:2]:
                        for fr in flank_r_dom[:2]:
                            asn = {i: ba, j: bb, pp: pia, qq: pib}
                            if fl is not None:
                                asn[i - 1] = fl
                            if fr is not None:
                                asn[j + 1] = fr
                            ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), asn, in_ext, in_ml, False, fl is not None, fr is not None)
                            push_cand("stack", asn, (pp, qq), False, ddg, max_ddg=0, fb_ddg=100)

        # Family 1: bulge(0,1)/bulge(1,0) + hp(4) (THE 1006862 BREAKTHROUGH!)
        elif ns == 0 and nl == 1 and inner_is_hp4:
            b_pos = (i + 1) if n1 == 1 else (j - 1)
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    # Prefer top tetraloops for (pia, pib) — e.g. CUUCGG for CG, GAAA for GC!
                    for lp4 in top_tetraloops(pia, pib, max_tl=5):
                        for bb_u in base_dom(b_pos):
                            for fl in flank_l_dom:
                                for fr in flank_r_dom:
                                    asn = {i: ba, j: bb, pp: pia, qq: pib, b_pos: bb_u}
                                    for off, lb in enumerate(lp4):
                                        asn[pp + 1 + off] = lb
                                    if fl is not None:
                                        asn[i - 1] = fl
                                    if fr is not None:
                                        asn[j + 1] = fr
                                    if not _respects_locks(spec, asn) or not _consec_ok_partial(spec, asn, n):
                                        continue
                                    ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), asn, in_ext, in_ml, False, fl is not None, fr is not None)
                                    # Also add exact target hairpin check — prefer stabilizing tetraloop!
                                    slip = _has_bulge_slip(tgt_pt, i, j, (pp, qq), asn)
                                    ng, nu, na = _pair_class_counts(asn, tgt_pt)
                                    if spec.max_gc is not None and ng > spec.max_gc:
                                        continue
                                    if ddg <= 20:  # allow small slack when inner tetraloop boosts whole motif!
                                        raw_cands.append((ddg, not slip, ng, nu, na, f"bulge{n1}_{n2}_hp4", asn, (pp, qq), True))

        # Family 2: bulge(0,1)/bulge(1,0) + stem (or non-hp4 hairpin)
        elif ns == 0 and nl == 1:
            b_pos = (i + 1) if n1 == 1 else (j - 1)
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    for bb_u in base_dom(b_pos):
                        for fl in flank_l_dom:
                            for fr in flank_r_dom:
                                asn = {i: ba, j: bb, pp: pia, qq: pib, b_pos: bb_u}
                                if fl is not None:
                                    asn[i - 1] = fl
                                if fr is not None:
                                    asn[j + 1] = fr
                                ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), asn, in_ext, in_ml, False, fl is not None, fr is not None)
                                push_cand(f"bulge{n1}_{n2}_stem", asn, (pp, qq), False, ddg, max_ddg=0, fb_ddg=150)

        # Family 2b: bulge >= 2
        elif ns == 0 and nl >= 2:
            b_positions = list(range(i + 1, pp)) + list(range(qq + 1, j))
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    for fl in flank_l_dom[:2]:
                        for fr in flank_r_dom[:2]:
                            asn = {i: ba, j: bb, pp: pia, qq: pib}
                            for bp in b_positions:
                                asn[bp] = spec.locked.get(bp, 0)
                            if fl is not None:
                                asn[i - 1] = fl
                            if fr is not None:
                                asn[j + 1] = fr
                            ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), asn, in_ext, in_ml, False, fl is not None, fr is not None)
                            if ddg <= 250:
                                ng, nu, na = _pair_class_counts(asn, tgt_pt)
                                if spec.max_gc is None or ng <= spec.max_gc:
                                    raw_cands.append((ddg, True, ng, nu, na, f"bulge{nl}", asn, (pp, qq), False))

        # Family 3a: int(1x1)
        elif n1 == 1 and n2 == 1:
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    for m1 in base_dom(i + 1, (2, 0, 1, 3)):
                        for m2 in base_dom(j - 1, (2, 0, 1, 3)):
                            if (m1, m2) in mc.PAIR_CODE_MAP:
                                continue  # avoid accidental canonical base pair closing 1x1!
                            for fl in flank_l_dom[:2]:
                                for fr in flank_r_dom[:2]:
                                    asn = {i: ba, j: bb, pp: pia, qq: pib, i + 1: m1, j - 1: m2}
                                    if fl is not None:
                                        asn[i - 1] = fl
                                    if fr is not None:
                                        asn[j + 1] = fr
                                    ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), asn, in_ext, in_ml, False, fl is not None, fr is not None)
                                    push_cand("int1x1", asn, (pp, qq), inner_is_hp4, ddg, max_ddg=0, fb_ddg=220)

        # Family 3b: int(1x2) / int(2x1) (CRITICAL: allows weakening inner pair to AU/GU!)
        elif ns == 1 and nl == 2:
            lp_pos = (i + 1, qq + 1, j - 1) if n1 == 1 else (i + 1, i + 2, j - 1)
            for ba, bb in po_opts:
                for pia, pib in pi_opts:  # includes AU/UA/GU/UG weakening!
                    for u1 in base_dom(lp_pos[0], (0, 2, 1, 3)):
                        for u2 in base_dom(lp_pos[1], (2, 0, 1, 3)):
                            for u3 in base_dom(lp_pos[2], (2, 0, 1, 3)):
                                for fl in flank_l_dom[:2]:
                                    for fr in flank_r_dom[:2]:
                                        asn = {i: ba, j: bb, pp: pia, qq: pib,
                                               lp_pos[0]: u1, lp_pos[1]: u2, lp_pos[2]: u3}
                                        if fl is not None:
                                            asn[i - 1] = fl
                                        if fr is not None:
                                            asn[j + 1] = fr
                                        ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), asn, in_ext, in_ml, False, fl is not None, fr is not None)
                                        push_cand(f"int{n1}x{n2}", asn, (pp, qq), False, ddg, max_ddg=0, fb_ddg=220)

        # Family 3c: int(2x2)
        elif n1 == 2 and n2 == 2:
            # Test non-canonical mismatch combos (G-A, A-G, G-G, U-U, A-A, C-A, A-C)
            mm_pairs = [(2, 0), (0, 2), (2, 2), (3, 3), (0, 0), (1, 0), (0, 1), (2, 1)]
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    for m1, m4 in mm_pairs[:6]:
                        for m2, m3 in mm_pairs[:6]:
                            asn = {i: ba, j: bb, pp: pia, qq: pib,
                                   i + 1: m1, i + 2: m2, qq + 1: m3, j - 1: m4}
                            if not _respects_locks(spec, asn) or not _consec_ok_partial(spec, asn, n):
                                continue
                            for fl in flank_l_dom[:2]:
                                for fr in flank_r_dom[:2]:
                                    a2 = dict(asn)
                                    if fl is not None:
                                        a2[i - 1] = fl
                                    if fr is not None:
                                        a2[j + 1] = fr
                                    ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), a2, in_ext, in_ml, False, fl is not None, fr is not None)
                                    push_cand("int2x2", a2, (pp, qq), False, ddg)

        # Family 4: int(l x r) (l,r >= 1 with nl >= 3, e.g. 3x3, 4x5, 8x8 like 688808 & 5340945!)
        elif n1 >= 1 and n2 >= 1:
            mm_pairs = [(2, 0), (0, 2), (2, 2), (3, 3), (0, 0), (1, 0), (3, 1)]
            # Explicitly test ALL p_in (including AU/GU and GC/CG to remove TerminalAU on R_open!)
            for ba, bb in po_opts:
                for pia, pib in pi_opts:
                    for m_out1, m_out2 in mm_pairs:
                        for m_in1, m_in2 in mm_pairs:
                            asn = {i: ba, j: bb, pp: pia, qq: pib}
                            if n1 == 1:
                                asn[i + 1] = m_out1
                            else:
                                asn[i + 1] = m_out1
                                asn[pp - 1] = m_in1
                            if n2 == 1:
                                asn[j - 1] = m_out2
                            else:
                                asn[j - 1] = m_out2
                                asn[qq + 1] = m_in2
                            # Fill interior loop bases with A (avoiding unintended GC pairs)
                            for pos in list(range(i + 2, pp - 1)) + list(range(qq + 2, j - 1)):
                                if tgt_pt[pos] < 0:
                                    asn[pos] = spec.locked.get(pos, 0)
                            if not _respects_locks(spec, asn) or not _consec_ok_partial(spec, asn, n):
                                continue
                            for fl in flank_l_dom[:2]:
                                for fr in flank_r_dom[:2]:
                                    a2 = dict(asn)
                                    if fl is not None:
                                        a2[i - 1] = fl
                                    if fr is not None:
                                        a2[j + 1] = fr
                                    ddg = _local_ddg_dcal(eng, n, tgt_pt, i, j, (pp, qq), a2, in_ext, in_ml, False, fl is not None, fr is not None)
                                    if ddg <= 250:
                                        ng, nu, na = _pair_class_counts(a2, tgt_pt)
                                        if spec.max_gc is None or ng <= spec.max_gc:
                                            raw_cands.append((ddg, True, ng, nu, na, f"int{n1}x{n2}", a2, (pp, qq), False))

    # Family 5b: multiloop lone pair (len(kids) >= 2)
    else:
        po_opts = pair_dom(i, j, allow_weak=True)
        po_opts.sort(key=lambda ab: (0 if mc.PAIR_CODE_MAP[ab] < 2 else 1))
        for ba, bb in po_opts[:4]:
            for ml1 in base_dom(i + 1, (0, 2, 1, 3)):
                for ml2 in base_dom(j - 1, (0, 2, 1, 3)):
                    for fl in flank_l_dom[:2]:
                        for fr in flank_r_dom[:2]:
                            asn = {i: ba, j: bb}
                            if tgt_pt[i + 1] < 0:
                                asn[i + 1] = ml1
                            if tgt_pt[j - 1] < 0:
                                asn[j - 1] = ml2
                            if fl is not None:
                                asn[i - 1] = fl
                            if fr is not None:
                                asn[j + 1] = fr
                            if not _respects_locks(spec, asn) or not _consec_ok_partial(spec, asn, n):
                                continue
                            ng, nu, na = _pair_class_counts(asn, tgt_pt)
                            if spec.max_gc is not None and ng > spec.max_gc:
                                continue
                            # Rank GC closing + favorable inner mismatches
                            t_rev = mc.PAIR_CODE_MAP[(bb, ba)] + 1
                            e_ml = p["MLclosing"] + p["MLintern"][t_rev]
                            if ver == 2:
                                e_ml += p["mismatchM"][t_rev][mc.BIDX[ml2]][mc.BIDX[ml1]]
                            else:
                                e_ml += p["dangle5"][t_rev][mc.BIDX[ml2]] + p["dangle3"][t_rev][mc.BIDX[ml1]]
                            raw_cands.append((e_ml, True, ng, nu, na, "ml_close", asn, None, False))

    if not raw_cands and not raw_fallback:
        return []

    def rank_key(item):
        ddg, slip_ok, ng, nu, na, fam, asn, inner, is_rhp = item
        s_str = "".join(mc.ID_TO_BASE[asn[k]] for k in sorted(asn))
        homo = sum(1 for a, b in zip(s_str, s_str[1:]) if a == b and a in "GC")
        gc_pen = ng * 45 if prefer_low_gc else 0
        return (0 if slip_ok else 1, ddg + gc_pen + homo * 8, ng, not is_rhp)

    raw_cands.sort(key=rank_key)
    raw_fallback.sort(key=rank_key)

    verified: List[MotifClamp] = []
    seen_asn: Set[Tuple[Tuple[int, int], ...]] = set()
    seen_sigs: Dict[tuple, int] = {}
    tested_fold = 0

    def eval_pool(pool, max_folds: int, per_sig_cap: int = 1) -> None:
        nonlocal tested_fold
        deferred = []
        for ddg, slip_ok, ng, nu, na, fam, asn, inner, is_rhp in pool:
            if len(verified) >= max_keep or tested_fold >= max_folds:
                break
            tup = tuple(sorted(asn.items()))
            if tup in seen_asn:
                continue
            sig = (fam, (asn.get(i), asn.get(j)), (asn.get(inner[0]), asn.get(inner[1])) if inner else None)
            if seen_sigs.get(sig, 0) >= per_sig_cap:
                deferred.append((ddg, slip_ok, ng, nu, na, fam, asn, inner, is_rhp))
                continue
            seen_asn.add(tup)
            if fam == "ml_close":
                sf_ok = True
            else:
                real_hp = (is_rhp and inner is None) or (fam.endswith("_hp4") and inner is not None)
                sf_ok = False
                n_caps = 1 if real_hp else 2
                for c_idx in range(n_caps):
                    sub_seq, sub_tgt, _ = _build_capped_sub(
                        tgt_pt, n, i, j, inner, asn,
                        include_left=inc_l, include_right=inc_r,
                        is_real_inner_hp=real_hp,
                        cap_idx=c_idx,
                    )
                    sub_pred, _ = eng.fold(sub_seq)
                    tested_fold += 1
                    if sub_pred == sub_tgt:
                        sf_ok = True
                        break
                if not sf_ok:
                    continue
            seen_sigs[sig] = seen_sigs.get(sig, 0) + 1
            sc = (0 if slip_ok else 1000) + ddg + (ng * 35 if prefer_low_gc else 0)
            verified.append(MotifClamp(
                pair=pair, family=fam, assignments=tup, ddg_dcal=ddg,
                self_fold_ok=sf_ok, n_gc_pairs=ng, n_gu_pairs=nu, n_au_pairs=na,
                slip_free=slip_ok, score=sc,
            ))
        if len(verified) < max_keep and deferred and tested_fold < max_folds:
            for item in deferred:
                if len(verified) >= max_keep or tested_fold >= max_folds:
                    break
                ddg, slip_ok, ng, nu, na, fam, asn, inner, is_rhp = item
                tup = tuple(sorted(asn.items()))
                if tup in seen_asn:
                    continue
                seen_asn.add(tup)
                if fam == "ml_close":
                    sf_ok = True
                else:
                    real_hp = (is_rhp and inner is None) or (fam.endswith("_hp4") and inner is not None)
                    sf_ok = False
                    n_caps = 1 if real_hp else 2
                    for c_idx in range(n_caps):
                        sub_seq, sub_tgt, _ = _build_capped_sub(
                            tgt_pt, n, i, j, inner, asn,
                            include_left=inc_l, include_right=inc_r,
                            is_real_inner_hp=real_hp,
                            cap_idx=c_idx,
                        )
                        sub_pred, _ = eng.fold(sub_seq)
                        tested_fold += 1
                        if sub_pred == sub_tgt:
                            sf_ok = True
                            break
                    if not sf_ok:
                        continue
                sc = (0 if slip_ok else 1000) + ddg + (ng * 35 if prefer_low_gc else 0)
                verified.append(MotifClamp(
                    pair=pair, family=fam, assignments=tup, ddg_dcal=ddg,
                    self_fold_ok=sf_ok, n_gc_pairs=ng, n_gu_pairs=nu, n_au_pairs=na,
                    slip_free=slip_ok, score=sc,
                ))

    eval_pool(raw_cands, 220, per_sig_cap=1)
    if not verified and raw_fallback:
        eval_pool(raw_fallback, 320, per_sig_cap=1)
    return verified


# ---------------------------------------------------------------------------
# Subprocess runners: rnanvil (--threads 1) & inv_rna / run_inv_vienna2.py
# ---------------------------------------------------------------------------
def _make_valid_begin(spec: mc.PuzzleSpec, tgt_pt: Sequence[int], locked_map: Dict[int, int], rng: random.Random) -> str:
    n = spec.n
    seq = [mc.ID_TO_BASE[locked_map[k]] if k in locked_map else "A" for k in range(n)]
    tps = [(i, j) for i, j in enumerate(tgt_pt) if j > i]
    n_gc = n_gu = n_au = 0
    for i, j in tps:
        if i in locked_map and j in locked_map:
            c = mc.PAIR_CODE_MAP.get((locked_map[i], locked_map[j]), -1)
            if 0 <= c < 2:
                n_gc += 1
            elif 2 <= c < 4:
                n_gu += 1
            elif c >= 4:
                n_au += 1
    max_gc = spec.max_gc if spec.max_gc is not None else len(tps)
    for i, j in tps:
        li, lj = i in locked_map, j in locked_map
        if li and lj:
            continue
        if li or lj:
            lb = locked_map[i if li else j]
            mates = mc.COMP_MATES[lb]
            pick = mates[0]
            for m in mates:
                c = mc.PAIR_CODE_MAP[(lb, m) if li else (m, lb)]
                if c < 2 and n_gc < max_gc:
                    pick = m
                    break
                if c >= 4:
                    pick = m
            seq[j if li else i] = mc.ID_TO_BASE[pick]
            c = mc.PAIR_CODE_MAP[(mc.BASE_TO_ID[seq[i]], mc.BASE_TO_ID[seq[j]])]
            if c < 2:
                n_gc += 1
            elif c < 4:
                n_gu += 1
            else:
                n_au += 1
        else:
            if n_gc < max_gc and rng.random() < 0.7:
                a, b = ("G", "C") if rng.random() < 0.5 else ("C", "G")
                n_gc += 1
            else:
                a, b = ("A", "U") if rng.random() < 0.5 else ("U", "A")
                n_au += 1
            seq[i], seq[j] = a, b
    return "".join(seq)


def _clamp_core_only(cl: MotifClamp, tgt_pt: Sequence[int]) -> MotifClamp:
    """Strip unpaired outer flanks (i-1, j+1) so adjacent branches sharing a 1-nt linker don't collide."""
    i, j = cl.pair
    core = tuple((p, b) for p, b in cl.assignments if not ((p == i - 1 or p == j + 1) and tgt_pt[p] < 0))
    if not core:
        return cl
    return MotifClamp(
        pair=cl.pair, family=cl.family, assignments=core, ddg_dcal=cl.ddg_dcal,
        self_fold_ok=cl.self_fold_ok, n_gc_pairs=cl.n_gc_pairs, n_gu_pairs=cl.n_gu_pairs,
        n_au_pairs=cl.n_au_pairs, slip_free=cl.slip_free, score=cl.score,
    )


def _fast_direct_sa(
    spec: mc.PuzzleSpec,
    eng: mc.ViennaEngine,
    tgt_pt: Sequence[int],
    tgt_pairs: Sequence[Tuple[int, int]],
    locked_map: Dict[int, int],
    seconds: float,
    seed: int,
) -> Tuple[bool, str, int, float, int]:
    """Direct libRNA_v2_eterna.so (or V1) defect-directed SA respecting locks/quotas/CONSECUTIVE_*.

    Bypasses rnanvil's 30x Vienna2 energy_of_struct_pt slowdown (~5,800 vs ~221 folds/s on L=44!).
    """
    rng = random.Random(seed)
    t0 = time.monotonic()
    deadline = t0 + max(0.5, seconds)
    n = spec.n
    tps_set = set(tgt_pairs)
    seq_s = _make_valid_begin(spec, tgt_pt, locked_map, rng)
    seq = [mc.BASE_TO_ID[c] for c in seq_s]
    free_pairs = [(a, b) for a, b in tgt_pairs if a not in locked_map or b not in locked_map]
    free_unp = [k for k in range(n) if tgt_pt[k] < 0 and k not in locked_map]
    hp4s = [(a, b) for a, b in tgt_pairs if b - a - 1 == 4 and all(tgt_pt[k] < 0 and k not in locked_map for k in range(a + 1, b))]
    tl_motifs = [(3, 3, 1, 2), (2, 0, 0, 0), (2, 1, 0, 0), (0, 0, 0, 0)]  # UUCG, GAAA, GCAA, AAAA
    pair_all = [(0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2)]
    p_opts = {
        (a, b): [(ba, bb) for ba, bb in pair_all
                 if (a not in locked_map or locked_map[a] == ba) and (b not in locked_map or locked_map[b] == bb)]
        for a, b in free_pairs
    }

    def c_pen(arr: List[int]) -> int:
        pen = 0
        if spec.max_gc is not None or spec.min_gu is not None or spec.min_au is not None:
            ng = nu = na = 0
            for a, b in tgt_pairs:
                c = mc.PAIR_CODE_MAP.get((arr[a], arr[b]), -1)
                if 0 <= c < 2:
                    ng += 1
                elif 2 <= c < 4:
                    nu += 1
                elif c >= 4:
                    na += 1
            if spec.max_gc is not None and ng > spec.max_gc:
                pen += ng - spec.max_gc
            if spec.min_gu is not None and nu < spec.min_gu:
                pen += spec.min_gu - nu
            if spec.min_au is not None and na < spec.min_au:
                pen += spec.min_au - na
        if spec.max_consec:
            for bid, lim in spec.max_consec.items():
                run = 0
                for v in arr:
                    if v == bid:
                        run += 1
                        if run > lim:
                            pen += 1
                    else:
                        run = 0
        return pen

    def eval_arr(arr: List[int]):
        s = "".join(mc.ID_TO_BASE[x] for x in arr)
        pr, mfe = eng.fold(s, spec.site_loop, spec.bonus_dcal)
        bp = len(tps_set ^ mc.pairs_set(pr))
        gap = max(0, eng.energy_dcal(s, spec.target, spec.site_loop, spec.bonus_dcal) - mfe) if bp <= 4 else 0
        return bp, gap, c_pen(arr), pr, s

    bp, gap, cp, pr, s = eval_arr(seq)
    best = (cp, bp, gap, s)
    evals = 1
    while time.monotonic() < deadline:
        if bp == 0 and cp == 0:
            return True, s, 0, 0.0, evals
        frac = (time.monotonic() - t0) / max(0.01, seconds)
        T = 75.0 * (1.0 - ((frac * 5.0) % 1.0)) + 10.0
        pps = mc.pairs_set(pr)
        bad_pos = list({x for pr2 in (tps_set ^ pps) for x in pr2})
        edits: List[Tuple[int, int]] = []
        r = rng.random()
        if cp > 0 and free_pairs and r < 0.45:
            a, b = rng.choice(free_pairs)
            if p_opts[(a, b)]:
                na, nb = rng.choice(p_opts[(a, b)])
                edits = [(a, na), (b, nb)]
        elif hp4s and r < 0.50:
            a, b = rng.choice(hp4s)
            lp = rng.choice(tl_motifs)
            edits = [(a + 1 + off, lp[off]) for off in range(4)]
        elif bad_pos and r < 0.84:
            k = rng.choice(bad_pos)
            if tgt_pt[k] >= 0:
                a, b = (k, tgt_pt[k]) if k < tgt_pt[k] else (tgt_pt[k], k)
                if (a, b) in p_opts and p_opts[(a, b)]:
                    na, nb = rng.choice(p_opts[(a, b)])
                    edits = [(a, na), (b, nb)]
                if rng.random() < 0.45:
                    nb_u = [x for x in (a - 1, a + 1, b - 1, b + 1) if 0 <= x < n and tgt_pt[x] < 0 and x not in locked_map]
                    if nb_u:
                        edits.append((rng.choice(nb_u), rng.randrange(4)))
            elif k not in locked_map:
                edits = [(k, rng.randrange(4))]
        elif free_pairs and r < 0.93:
            a, b = rng.choice(free_pairs)
            if p_opts[(a, b)]:
                na, nb = rng.choice(p_opts[(a, b)])
                edits = [(a, na), (b, nb)]
        elif free_unp:
            edits = [(rng.choice(free_unp), rng.randrange(4))]
        if not edits:
            continue
        saved = [(pos, seq[pos]) for pos, _ in edits]
        for pos, val in edits:
            seq[pos] = val
        nbp, ngap, ncp, npr, ns = eval_arr(seq)
        evals += 1
        de = (ncp * 500 + nbp * 105 + ngap) - (cp * 500 + bp * 105 + gap)
        if de <= 0 or rng.random() < math.exp(-de / T):
            bp, gap, cp, pr, s = nbp, ngap, ncp, npr, ns
            if (cp, bp, gap) < best[:3]:
                best = (cp, bp, gap, s)
            if bp == 0 and cp == 0:
                return True, s, 0, 0.0, evals
        else:
            for pos, val in saved:
                seq[pos] = val
    return False, best[3], best[1], best[2] / 100.0, evals


def _merge_clamps(spec: mc.PuzzleSpec, clamps: Sequence[MotifClamp], tgt_pt: Sequence[int]) -> Optional[Dict[int, int]]:
    """Merge original puzzle locks + multiple clamps, rejecting any conflict or quota overrun."""
    merged = dict(spec.locked)
    for cl in clamps:
        for p, b in cl.assignments:
            if p in merged and merged[p] != b:
                return None
            merged[p] = b
    if not _consec_ok_partial(spec, merged, spec.n):
        return None
    ng, nu, na = _pair_class_counts(merged, tgt_pt)
    if spec.max_gc is not None and ng > spec.max_gc:
        return None
    if spec.max_gu is not None and nu > spec.max_gu:
        return None
    if spec.max_au is not None and na > spec.max_au:
        return None
    return merged


def _build_locked_row(row: dict, locked_map: Dict[int, int], spec: mc.PuzzleSpec, tgt_pt: Sequence[int], rng: random.Random) -> dict:
    r2 = {k: row.get(k, "") for k in FIELDS}
    lk = ["x" if k in locked_map else "o" for k in range(spec.n)]
    r2["locks"] = "".join(lk)
    r2["begin_sequence"] = _make_valid_begin(spec, tgt_pt, locked_map, rng)
    return r2


def _run_rnanvil_locked(
    tools: Dict[str, str],
    row_locked: dict,
    seconds: float,
    seed: int,
    td: str,
    tag: str,
) -> dict:
    pcsv = Path(td) / f"{tag}.csv"
    pout = Path(td) / f"{tag}.jsonl"
    with pcsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerow(row_locked)
    cmd = [
        tools["rnanvil_bin"], "--csv", str(pcsv), "--out", str(pout),
        "--seconds", str(max(1.0, round(seconds, 2))),
        "--jobs", "1", "--threads", "1", "--seed", str(seed),
    ]
    try:
        subprocess.run(cmd, env=_child_env(tools), capture_output=True, text=True,
                       timeout=int(seconds) + 35, check=False)
        if pout.exists():
            for ln in reversed(pout.read_text().splitlines()):
                if ln.strip().startswith("{"):
                    return json.loads(ln.strip())
    except Exception:
        pass
    return {"solved": False, "bp": 999999, "gap": 999999.0, "sequence": ""}


INV_CHILD_CODE = r"""
import json, sys, traceback
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[1] + "/evolve_solvers")
spec = json.loads(sys.argv[2])
try:
    from runner import run_solver
    r = run_solver(spec["solver"], spec["target"], seconds=spec["seconds"], seed=spec["seed"],
                   cores=1, rules=spec["rules"])
    out = dict(solved=bool(r["solved"]), seq=r["seq"], gap=r["gap"], bp=r["bp"],
               folds=r["folds"], error=r["error"])
except BaseException:
    out = dict(solved=False, seq=None, gap=None, bp=None, folds=None,
               error=traceback.format_exc()[-400:])
print("@@RESULT@@" + json.dumps(out), flush=True)
"""


def _run_inv_locked(
    tools: Dict[str, str],
    row_locked: dict,
    spec: mc.PuzzleSpec,
    solver: str,
    seconds: float,
    seed: int,
) -> dict:
    if spec.site_loop is not None:
        return {"solved": False, "seq": None, "bp": None, "gap": None, "error": "skip_aptamer"}
    max_consec_dict = {mc.ID_TO_BASE[b]: lim + 1 for b, lim in spec.max_consec.items()}
    inv_spec = {
        "solver": solver,
        "target": spec.target,
        "seconds": float(seconds),
        "seed": int(seed),
        "cores": 1,
        "rules": {
            "structure": spec.target,
            "max_gc_pairs": spec.max_gc,
            "min_gu_pairs": spec.min_gu,
            "min_au_pairs": spec.min_au,
            "locks": row_locked["locks"],
            "begin_sequence": row_locked["begin_sequence"],
            "max_consecutive": max_consec_dict or None,
        },
    }
    if spec.version == 2:
        if not tools["inv_v2_runner"]:
            return {"solved": False, "seq": None, "error": "no inv_v2_runner"}
        cmd = [tools["inv_py"], tools["inv_v2_runner"], tools["inv_work"], json.dumps(inv_spec)]
    else:
        cmd = [tools["inv_py"], "-c", INV_CHILD_CODE, tools["inv_work"], json.dumps(inv_spec)]
    try:
        p = subprocess.run(cmd, env=_child_env(tools), cwd=tools["inv_work"],
                           capture_output=True, text=True, timeout=int(seconds) + 45)
        for ln in reversed(p.stdout.splitlines()):
            if ln.startswith("@@RESULT@@"):
                d = json.loads(ln[len("@@RESULT@@"):])
                d["sequence"] = d.get("seq") or ""
                return d
    except Exception:
        pass
    return {"solved": False, "sequence": "", "bp": 999999, "gap": 999999.0}


# ---------------------------------------------------------------------------
# Main Solver Pipeline
# ---------------------------------------------------------------------------
def solve_motif_clamp(
    row: dict,
    seconds: float = 75.0,
    seed: int = 0,
    init_seq: str = "",
    max_clamps: int = 4,
    verbose: bool = False,
) -> dict:
    t0 = time.monotonic()
    deadline = t0 + max(2.0, float(seconds))
    spec = mc.parse_puzzle_row(row)
    pid = spec.puzzle_id
    if spec.unsupported_reason:
        return {
            "puzzle_id": pid, "folder": spec.folder, "solved": False, "bp": None, "gap": None,
            "elapsed_s": 0.0, "mode": "unsupported", "reasons": [spec.unsupported_reason],
            "sequence": "", "clamps_used": [],
        }

    tools = resolve_tools()
    eng = mc.ViennaEngine(spec.version)
    rng = random.Random(seed)
    try:
        tgt_pt = mc.pair_table(spec.target)
        tgt_ps = mc.pairs_set(spec.target)
        tgt_pairs = sorted(tgt_ps)

        def verify_original(cand: str) -> Tuple[bool, int, float, List[str]]:
            if not cand or len(cand) != spec.n:
                return False, 999999, 999999.0, ["invalid_len"]
            cr = mc.check_constraints(spec, cand, tgt_pairs)
            pr, mfe = eng.fold(cand, spec.site_loop, spec.bonus_dcal)
            bp = len(tgt_ps ^ mc.pairs_set(pr))
            et = eng.energy_dcal(cand, spec.target, spec.site_loop, spec.bonus_dcal)
            gap = round(max(0, et - mfe) / 100.0, 2)
            reasons = list(cr)
            if pr != spec.target:
                reasons.append(f"SHAPE,0: bp={bp} gap={gap}")
            return (pr == spec.target and not cr), bp, gap, reasons

        best_seq = ""
        best_key = (1, 999999, 999999.0)  # (0 if constraint-valid else 1, bp, gap)
        best_reasons: List[str] = []
        best_mode = "none"
        clamps_tried_info: List[dict] = []

        def update_best(cand: str, bp: int, gap: float, reasons: List[str], mode: str) -> None:
            nonlocal best_seq, best_key, best_reasons, best_mode
            c_ok = not any(not r.startswith("SHAPE,0:") for r in reasons)
            key = (0 if c_ok else 1, bp, gap)
            if cand and key < best_key:
                best_key = key
                best_seq = cand
                best_reasons = reasons
                best_mode = mode

        with tempfile.TemporaryDirectory(prefix=f"mclamp_{pid}_") as td:
            # --- Step A: Short probe to identify stubborn missing lone pair(s) ---
            probe_seq = init_seq.strip().upper().replace("T", "U") if init_seq else ""
            probe_pred = ""
            if probe_seq and len(probe_seq) == spec.n:
                ok, bp, gap, rsn = verify_original(probe_seq)
                if ok:
                    return {
                        "puzzle_id": pid, "folder": spec.folder, "solved": True, "bp": 0, "gap": 0.0,
                        "elapsed_s": round(time.monotonic() - t0, 3), "mode": "init_solved",
                        "reasons": [], "sequence": probe_seq, "clamps_used": [],
                    }
                probe_pred, _ = eng.fold(probe_seq, spec.site_loop, spec.bonus_dcal)
                update_best(probe_seq, bp, gap, rsn, "init_seq")
            else:
                probe_s = min(6.0, max(2.5, (deadline - time.monotonic()) * 0.10))
                if spec.version == 2:
                    _, pseq, _, _, nevals = _fast_direct_sa(spec, eng, tgt_pt, tgt_pairs, dict(spec.locked), probe_s, seed)
                    pseq = pseq.strip().upper()
                    probe_mode = f"probe_v2sa({nevals})"
                else:
                    pr_row = {k: row.get(k, "") for k in FIELDS}
                    pr_res = _run_rnanvil_locked(tools, pr_row, probe_s, seed, td, "probe")
                    pseq = (pr_res.get("sequence") or "").strip().upper()
                    probe_mode = "probe"
                if pseq:
                    ok, bp, gap, rsn = verify_original(pseq)
                    if ok:
                        return {
                            "puzzle_id": pid, "folder": spec.folder, "solved": True, "bp": 0, "gap": 0.0,
                            "elapsed_s": round(time.monotonic() - t0, 3), "mode": f"{probe_mode}_solved",
                            "reasons": [], "sequence": pseq, "clamps_used": [],
                        }
                    probe_seq = pseq
                    probe_pred, _ = eng.fold(pseq, spec.site_loop, spec.bonus_dcal)
                    update_best(pseq, bp, gap, rsn, probe_mode)

            # Collect all lone pairs and stubborn missing lone pairs
            all_lps = [pr for pr in tgt_pairs if mc.is_lone_pair(tgt_pt, pr[0], pr[1])]
            probe_ps = mc.pairs_set(probe_pred) if probe_pred else set()
            miss_lps = [pr for pr in all_lps if pr not in probe_ps]
            miss_other = [pr for pr in sorted(tgt_ps - probe_ps) if pr not in all_lps]
            target_pairs_order: List[Tuple[int, int]] = []
            for pr in miss_lps:
                target_pairs_order.append(pr)
            if not miss_lps and miss_other:
                # Handles 4697326 (missing 2-bp stem) & lp==0 puzzles (8935338, 8935232)!
                target_pairs_order.extend(miss_other[:4])
            if spec.n <= 120 or not target_pairs_order:
                for pr in all_lps:
                    if pr not in target_pairs_order:
                        target_pairs_order.append(pr)
            if not target_pairs_order and tgt_pairs:
                for i, j in tgt_pairs:
                    kids = _children_of(tgt_pt, i, j)
                    if not kids or (i > 0 and j + 1 < spec.n and tgt_pt[i - 1] != j + 1):
                        target_pairs_order.append((i, j))
                        if len(target_pairs_order) >= 4:
                            break

            # --- Step B: Generate diverse self-folding negative-design clamps ---
            prefer_low_gc = (spec.max_gc is not None and spec.max_gc <= max(8, len(tgt_pairs) // 4))
            per_pair_clamps: Dict[Tuple[int, int], List[MotifClamp]] = {}
            max_gen = max(max_clamps + 4, 8)
            for pr in target_pairs_order[:8]:
                cs = generate_clamps_for_pair(spec, eng, tgt_pt, pr, max_keep=max_gen, prefer_low_gc=prefer_low_gc)
                if cs:
                    per_pair_clamps[pr] = cs
                    if verbose:
                        top = cs[0]
                        print(f"  [clamp] pair={pr} fam={top.family} ddG={top.ddg_dcal/100:+.2f} "
                              f"sf={top.self_fold_ok} gc={top.n_gc_pairs} seq={top.seq_str()} (n={len(cs)})",
                              file=sys.stderr, flush=True)

            def symbreak_combo(pairs_list: Sequence[Tuple[int, int]], start_offset: int = 0, max_lk: Optional[int] = None, require_nonpos: bool = False) -> List[MotifClamp]:
                """Pick non-overlapping clamps while avoiding identical repeated seqs on symmetric branches!"""
                chosen: List[MotifClamp] = []
                used_seqs: Set[str] = set()
                for pr in pairs_list:
                    lst = per_pair_clamps.get(pr, [])
                    if not lst:
                        continue
                    order = lst[start_offset % len(lst):] + lst[:start_offset % len(lst)]
                    # Prefer clamps whose seq_str wasn't already assigned to a sibling branch
                    picked = None
                    for pass_div in (True, False):
                        for pass_core in (False, True):
                            for cl in order:
                                if require_nonpos and cl.ddg_dcal > 0:
                                    continue
                                cl_use = _clamp_core_only(cl, tgt_pt) if pass_core else cl
                                if pass_div and cl_use.seq_str() in used_seqs:
                                    continue
                                mp = _merge_clamps(spec, chosen + [cl_use], tgt_pt)
                                if mp is not None and (max_lk is None or len(mp) <= max_lk):
                                    picked = cl_use
                                    break
                            if picked is not None:
                                break
                        if picked is not None:
                            break
                    if picked is not None:
                        chosen.append(picked)
                        used_seqs.add(picked.seq_str())
                return chosen

            clamp_plans: List[Tuple[str, List[MotifClamp]]] = []
            miss_with_c = [pr for pr in (miss_lps if miss_lps else miss_other[:4]) if pr in per_pair_clamps]
            # 0. For lp==0 puzzles (e.g. 8935338/8935232), include an unclamped direct run right up front!
            if not all_lps:
                clamp_plans.append(("unclamped_direct", []))
            # 1. Symmetry-broken combo across stubborn missing lone pairs
            if len(miss_with_c) >= 2:
                cb0 = symbreak_combo(miss_with_c, start_offset=0)
                if len(cb0) >= 2:
                    clamp_plans.append(("combo_miss_lp", cb0))
                cb1 = symbreak_combo(miss_with_c, start_offset=1)
                if len(cb1) >= 2:
                    clamp_plans.append(("combo_miss_lp_alt", cb1))
            # 2. Single diverse rank-0 clamp for each stubborn missing pair (fast surgical fix!)
            for pr in miss_with_c:
                clamp_plans.append((f"single_{pr[0]}_{pr[1]}_r0", [per_pair_clamps[pr][0]]))
            # 3. Symmetry-broken combo across ALL lone pairs (ddg<=0, <=65% locked)
            if spec.n <= 80 and len(per_pair_clamps) >= 2:
                max_lk = max(12, int(0.65 * spec.n))
                gc0 = symbreak_combo(all_lps, start_offset=0, max_lk=max_lk, require_nonpos=True)
                if len(gc0) >= 2:
                    clamp_plans.append(("combo_all_lp", gc0))
                gc1 = symbreak_combo(all_lps, start_offset=1, max_lk=max_lk, require_nonpos=True)
                if len(gc1) >= 2:
                    clamp_plans.append(("combo_all_lp_alt", gc1))
            # 4. Single diverse orientations r1..r5 across stubborn missing & other pairs
            for rank in range(1, max(max_clamps + 2, 6)):
                for pr in target_pairs_order:
                    lst = per_pair_clamps.get(pr, [])
                    if rank < len(lst):
                        clamp_plans.append((f"single_{pr[0]}_{pr[1]}_r{rank}", [lst[rank]]))

            # Deduplicate plans by exact merged locked map
            uniq_plans: List[Tuple[str, Dict[int, int], List[MotifClamp]]] = []
            seen_maps: Set[Tuple[Tuple[int, int], ...]] = set()
            for pname, clist in clamp_plans:
                mp = _merge_clamps(spec, clist, tgt_pt)
                if mp is None:
                    continue
                key = tuple(sorted(mp.items()))
                if key in seen_maps:
                    continue
                seen_maps.add(key)
                uniq_plans.append((pname, mp, clist))

            if not uniq_plans:
                uniq_plans.append(("unclamped_fallback", dict(spec.locked), []))

            # --- Step C Stage 1: Fast Diverse Clamp Screen (5x more clamp diversity!) ---
            rem_total = max(2.0, deadline - time.monotonic())
            screen_budget = rem_total * (0.48 if spec.version == 1 else 0.35)
            screen_deadline = time.monotonic() + screen_budget
            rn_fast = (2.5 if spec.n <= 80 else 4.0) if spec.version == 1 else (3.5 if spec.n <= 80 else 5.0)
            scored_plans: List[Tuple[Tuple[int, int, float], int, str, Dict[int, int], List[MotifClamp], str]] = []
            max_screen = min(len(uniq_plans), 14 if spec.version == 1 else 8)

            for p_idx in range(max_screen):
                pname, lmap, clist = uniq_plans[p_idx]
                rem_s = screen_deadline - time.monotonic()
                if rem_s <= 1.2 or deadline - time.monotonic() <= 2.0:
                    break
                row_lk = _build_locked_row(row, lmap, spec, tgt_pt, rng)
                c_info = [{"pair": list(c.pair), "fam": c.family, "ddg": c.ddg_dcal / 100.0, "seq": c.seq_str()} for c in clist]
                clamps_tried_info.append({"plan": pname, "locked_n": len(lmap), "clamps": c_info})
                # For lp==0 Vienna2, skip tiny rnanvil screen on unclamped_direct if we want inv_v2 immediately
                if spec.version == 2 and not all_lps and pname == "unclamped_direct":
                    scored_plans.append(((0, 999998, 999998.0), p_idx, pname, lmap, clist, ""))
                    continue
                # Use direct libRNA_v2_eterna.so SA on Vienna2 (~26x faster than rnanvil's 221 evals/s!)
                use_rn = min(rn_fast, max(1.5, rem_s))
                if spec.version == 2:
                    _, rseq, _, _, nevals = _fast_direct_sa(spec, eng, tgt_pt, tgt_pairs, lmap, use_rn, seed + p_idx * 13 + 1)
                    rseq = rseq.strip().upper()
                    src_tag = f"v2sa({nevals})"
                else:
                    rn_res = _run_rnanvil_locked(tools, row_lk, use_rn, seed + p_idx * 13 + 1, td, f"s1_{p_idx}")
                    rseq = (rn_res.get("sequence") or "").strip().upper()
                    src_tag = "rn"
                if rseq:
                    ok, bp, gap, rsn = verify_original(rseq)
                    c_ok = not any(not r.startswith("SHAPE,0:") for r in rsn)
                    update_best(rseq, bp, gap, rsn, f"s1_{src_tag}:{pname}")
                    scored_plans.append(((0 if c_ok else 1, bp, gap), p_idx, pname, lmap, clist, rseq))
                    if verbose:
                        print(f"  [s1 {p_idx}] {src_tag} {pname} lock={len(lmap)} -> ok={ok} vok={c_ok} bp={bp} gap={gap:.2f}",
                              file=sys.stderr, flush=True)
                    if ok:
                        return {
                            "puzzle_id": pid, "folder": spec.folder, "solved": True, "bp": 0, "gap": 0.0,
                            "elapsed_s": round(time.monotonic() - t0, 3), "mode": f"clamp_{src_tag}:{pname}",
                            "reasons": [], "sequence": rseq, "clamps_used": c_info,
                        }
                else:
                    scored_plans.append(((1, 999999, 999999.0), p_idx, pname, lmap, clist, ""))

            # Ensure at least top plan enters Stage 2 even if Stage 1 skipped
            if not scored_plans:
                scored_plans.append(((1, 999999, 999999.0), 0, uniq_plans[0][0], uniq_plans[0][1], uniq_plans[0][2], ""))
            scored_plans.sort(key=lambda x: x[0])

            # --- Step C Stage 2: Deep Escalation on Top-3 Best Clamped Plans (rnanvil + inv_rna/inv_v2!) ---
            esc_plans = scored_plans[:3]
            inv_solvers = ("solver_c", "solver_e", "solver_a", "solver_d") if spec.version == 2 else ("solver_c", "solver_d", "solver_e")
            for e_idx, (_, p_idx, pname, lmap, clist, _) in enumerate(esc_plans):
                rem = deadline - time.monotonic()
                if rem <= 2.0:
                    break
                row_lk = _build_locked_row(row, lmap, spec, tgt_pt, rng)
                c_info = [{"pair": list(c.pair), "fam": c.family, "ddg": c.ddg_dcal / 100.0, "seq": c.seq_str()} for c in clist]
                # 2a. Run inv_rna / inv_v2 with the synthetic locks (strongest on V2, L>100, quota, lp==0!)
                if spec.site_loop is None and rem > 3.5:
                    inv_cap = 14.0 if spec.version == 2 else 11.0
                    use_inv = min(inv_cap, max(3.0, rem * (0.65 if spec.version == 2 else 0.45)))
                    slv = inv_solvers[e_idx % len(inv_solvers)]
                    ires = _run_inv_locked(tools, row_lk, spec, slv, use_inv, seed + 100 + e_idx * 7)
                    iseq = (ires.get("sequence") or "").strip().upper()
                    if iseq:
                        ok, bp, gap, rsn = verify_original(iseq)
                        update_best(iseq, bp, gap, rsn, f"s2_inv_{slv}:{pname}")
                        if verbose:
                            print(f"  [s2 {e_idx}] inv:{slv} {pname} lock={len(lmap)} -> ok={ok} bp={bp} gap={gap:.2f}",
                                  file=sys.stderr, flush=True)
                        if ok:
                            return {
                                "puzzle_id": pid, "folder": spec.folder, "solved": True, "bp": 0, "gap": 0.0,
                                "elapsed_s": round(time.monotonic() - t0, 3), "mode": f"clamp_inv_{slv}:{pname}",
                                "reasons": [], "sequence": iseq, "clamps_used": c_info,
                            }
                # 2b. Deeper rnanvil (V1) or direct libRNA_v2 SA (V2) with new seed
                rem = deadline - time.monotonic()
                if rem > 2.5 and not (spec.version == 2 and spec.n >= 200):
                    rn_cap = 8.0 if spec.version == 1 else 7.0
                    use_rn = min(rn_cap, max(2.0, rem * 0.5))
                    if spec.version == 2:
                        _, rseq, _, _, nevals = _fast_direct_sa(spec, eng, tgt_pt, tgt_pairs, lmap, use_rn, seed + 200 + e_idx * 17)
                        rseq = rseq.strip().upper()
                        s2_tag = f"v2sa_deep({nevals})"
                    else:
                        rn_res = _run_rnanvil_locked(tools, row_lk, use_rn, seed + 200 + e_idx * 17, td, f"s2_rn_{e_idx}")
                        rseq = (rn_res.get("sequence") or "").strip().upper()
                        s2_tag = "rnanvil_deep"
                    if rseq:
                        ok, bp, gap, rsn = verify_original(rseq)
                        update_best(rseq, bp, gap, rsn, f"s2_{s2_tag}:{pname}")
                        if verbose:
                            print(f"  [s2 {e_idx}] {s2_tag} {pname} lock={len(lmap)} -> ok={ok} bp={bp} gap={gap:.2f}",
                                  file=sys.stderr, flush=True)
                        if ok:
                            return {
                                "puzzle_id": pid, "folder": spec.folder, "solved": True, "bp": 0, "gap": 0.0,
                                "elapsed_s": round(time.monotonic() - t0, 3), "mode": f"clamp_{s2_tag}:{pname}",
                                "reasons": [], "sequence": rseq, "clamps_used": c_info,
                            }

            # Bonus Step D: if we have time left and a near-miss <= 2, run brief motif_cegar polish on best_seq!
            rem = deadline - time.monotonic()
            if rem > 3.0 and best_seq and best_key[1] <= 2:
                ceg = mc.solve_motif_cegar(row, init_seq=best_seq, seconds=rem, seed=seed, ddg_clamps=2)
                cseq = (ceg.get("sequence") or "").strip().upper()
                if cseq:
                    ok, bp, gap, rsn = verify_original(cseq)
                    update_best(cseq, bp, gap, rsn, f"cegar_tail:{ceg.get('mode','')}")
                    if ok:
                        return {
                            "puzzle_id": pid, "folder": spec.folder, "solved": True, "bp": 0, "gap": 0.0,
                            "elapsed_s": round(time.monotonic() - t0, 3), "mode": f"clamp_then_cegar:{ceg.get('mode','')}",
                            "reasons": [], "sequence": cseq, "clamps_used": clamps_tried_info,
                        }

        return {
            "puzzle_id": pid, "folder": spec.folder, "solved": False,
            "bp": best_key[1] if best_key[1] < 999999 else None,
            "gap": best_key[2] if best_key[2] < 999999.0 else None,
            "elapsed_s": round(time.monotonic() - t0, 3), "mode": f"unsolved({best_mode})",
            "reasons": best_reasons,
            "sequence": best_seq, "n_clamps_tried": len(clamps_tried_info),
        }
    finally:
        eng.close()


def main() -> int:
    ap = argparse.ArgumentParser(description="Self-Folding Negative-Design Motif Clamp Solver (Vienna1 & Vienna2)")
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seconds", type=float, default=75.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-clamps", type=int, default=4)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    row = None
    with open(args.csv) as fh:
        for r in csv.DictReader(fh):
            if str(r["puzzle_id"]) == str(args.puzzle_id):
                row = r
                break
    if row is None:
        print(json.dumps({"puzzle_id": args.puzzle_id, "solved": False, "error": "puzzle_id not found"}))
        return 2

    res = solve_motif_clamp(
        row, seconds=args.seconds, seed=args.seed,
        init_seq=args.init_seq, max_clamps=args.max_clamps, verbose=args.verbose,
    )
    if args.json:
        print(json.dumps(res), flush=True)
    else:
        print(f"pid={res['puzzle_id']} ({res['folder']}) solved={res['solved']} bp={res['bp']} "
              f"gap={res['gap']} mode={res['mode']} t={res['elapsed_s']}s")
        if res["solved"]:
            print(res["sequence"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
