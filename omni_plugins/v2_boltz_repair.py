#!/usr/bin/env python3
"""Sherlock-portable Vienna2 Boltzmann NED + bp=0 quota downgrade solver (`v2_boltz_repair.py`).

Uses `omni_plugins/vienna2_backend.py` (Turner 2004, dangles=2, 37 C) — NEVER calls
`inverse_pf_fold()` (known segfault before `partition()` in V2.1.9).

Two integrated modes:
  1. `downgrade`: Given an over-GC / under-AU / under-GU `bp=0` seed (e.g. from `q2_10988473`),
     runs a fast Vienna2 beam downgrade protecting closing/lone/short/triloop pairs and using
     tandem GU/GU or UG/UG blocks to reach exact quota feasibility at low `(bp, gap)`.
  2. `boltz`: Smoothly optimizes Normalized Ensemble Defect (NED) and `dG = E(T) - G_ens`
     via BPP-targeted 1-pair, 1-nt, 2-pair donor-swap, and 2-hop stem-neighbor moves
     (enforcing locks, quotas, and `CONSECUTIVE_*`), checking true `dangles=2` MFE on every
     candidate and verifying every claimed solve via isolated `Judge` (`FP=0`)!
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}
KIND_OF = {"GC": 0, "CG": 0, "AU": 1, "UA": 1, "GU": 2, "UG": 2}
PAIRS_BY_KIND = (("GC", "CG"), ("AU", "UA"), ("GU", "UG"))
KT = 0.61632  # 37 C in kcal/mol


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return candidates[0] if candidates else ""


def detect_cfg() -> dict[str, str]:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    base_root = str(HERE.parents[1]) if len(HERE.parents) >= 2 and HERE.parents[0].name == "upgrades" else str(HERE.parent)
    rn_root = _first_existing(base_root, f"{ghome}/rhiju/rnanvil", f"{home}/src/eterna_hard_setup/rnanvil")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{rn_root}/engines", f"{ghome}/rhiju/rnanvil/engines", f"{home}/src/eterna_engines",
    ))
    omni_dir = os.environ.get("RNANVIL_OMNI_PLUGINS", _first_existing(
        f"{rn_root}/omni_plugins", f"{ghome}/rhiju/rnanvil/omni_plugins",
    ))
    sw_kit = os.environ.get("SWITCH_KIT_DIR", _first_existing(
        f"{rn_root}/autokit_switch/kit", f"{ghome}/rhiju/rnanvil/autokit_switch/kit", f"{home}/src/autokit_switch/kit",
    ))
    inv_py = os.environ.get("INV_RNA_PY", _first_existing(
        f"{ghome}/rhiju/eterna_hard_autokit/external/venv/bin/python",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/venv/bin/python",
        sys.executable,
    ))
    libv2 = os.environ.get("RNANVIL_LIBV2", os.environ.get("SWITCH_LIBRNA2", _first_existing(
        f"{eng_dir}/libRNA_v2_eterna.so", f"{home}/src/eterna_engines/libRNA_v2_eterna.so",
    )))
    libv1 = os.environ.get("RNANVIL_LIBV1", os.environ.get("SWITCH_LIBRNA", _first_existing(
        f"{eng_dir}/libRNA_eterna.so", f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
    )))
    return {
        "OMNI_DIR": omni_dir,
        "SWITCH_KIT_DIR": sw_kit,
        "INV_RNA_PY": inv_py,
        "SWITCH_LIBRNA": libv1,
        "SWITCH_LIBRNA2": libv2,
        "RNANVIL_LIBV2": libv2,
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


def bp_dist_pt(pt1: list[int], pt2: list[int]) -> int:
    d = 0
    for i in range(len(pt1)):
        if pt1[i] > i and pt2[i] != pt1[i]:
            d += 1
        if pt2[i] > i and pt1[i] != pt2[i]:
            d += 1
    return d


def parse_constraints(raw: str) -> tuple[list[int], list[int], dict[str, int]]:
    lo = [0, 0, 0]
    hi = [10**9, 10**9, 10**9]
    mc: dict[str, int] = {}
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
            mc[k[-1]] = iv
    return lo, hi, mc


def consec_viol(seq: str, mc: dict[str, int]) -> int:
    if not mc:
        return 0
    v = 0
    rc = ""
    rl = 0
    for ch in seq:
        if ch == rc:
            rl += 1
        else:
            rc = ch
            rl = 1
        lim = mc.get(ch)
        if lim is not None and rl >= lim:
            v += 1
    return v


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


def judge_verify(cfg: dict[str, str], row: dict, seq: str) -> tuple[bool, int, float]:
    env = dict(os.environ)
    env["SWITCH_LIBRNA"] = cfg["SWITCH_LIBRNA"]
    env["SWITCH_LIBRNA2"] = cfg["SWITCH_LIBRNA2"]
    p = subprocess.run(
        [cfg["INV_RNA_PY"], "-c", JUDGE_SCRIPT, cfg["SWITCH_KIT_DIR"], json.dumps(row), seq],
        env=env, capture_output=True, text=True, timeout=60,
    )
    for ln in reversed(p.stdout.splitlines()):
        if ln.startswith("@@JUDGE@@"):
            d = json.loads(ln[len("@@JUDGE@@"):])
            return bool(d["solved"]), int(d["bp"]), float(d["gap"])
    return False, 999999, 999999.0


class V2Ctx:
    def __init__(self, row: dict):
        self.row = row
        self.pid = str(row["puzzle_id"])
        self.target = row["structure"]
        self.n = len(self.target)
        self.pt = pair_table(self.target)
        self.pairs = [(i, p) for i, p in enumerate(self.pt) if p > i]
        self.unpaired = [i for i in range(self.n) if self.pt[i] < 0]
        self.locks = row.get("locks") or "o" * self.n
        if len(self.locks) != self.n:
            self.locks = "o" * self.n
        self.begin = (row.get("begin_sequence") or "A" * self.n).upper().replace("T", "U")
        if len(self.begin) != self.n:
            self.begin = "A" * self.n
        self.lo, self.hi, self.mc = parse_constraints(row.get("constraints", ""))
        self.forced: dict[int, str] = {}
        self.free_pairs: list[tuple[int, int]] = []
        self.half_pairs: list[tuple[int, int, int, str]] = []
        for i in range(self.n):
            if self.locks[i] == "x":
                self.forced[i] = self.begin[i]
        for i, j in self.pairs:
            li, lj = (self.locks[i] == "x"), (self.locks[j] == "x")
            if li and lj:
                continue
            elif li != lj:
                lp = i if li else j
                fp = j if li else i
                lb = self.begin[lp]
                if lb == "C":
                    self.forced[fp] = "G"
                elif lb == "A":
                    self.forced[fp] = "U"
                else:
                    self.half_pairs.append((i, j, fp, lb))
            else:
                self.free_pairs.append((i, j))
        self.free_unp = [u for u in self.unpaired if u not in self.forced]

        # Build stems for downgrade leverage
        self.stem_id: dict[tuple[int, int], int] = {}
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
        self.dg_score: dict[tuple[int, int], float] = {}
        for stem in self.stems:
            slen = len(stem)
            for idx, (i, j) in enumerate(stem):
                if slen == 1:
                    sc = -40.0
                elif slen == 2:
                    sc = -18.0
                else:
                    dist_end = min(idx, slen - 1 - idx)
                    is_tri = (idx == slen - 1 and j - i - 1 == 3)
                    sc = slen * 2.0 + dist_end * 5.0 - (12.0 if dist_end == 0 else 0.0) - (30.0 if is_tri else 0.0)
                self.dg_score[(i, j)] = sc

    def count_kinds(self, seq: str) -> list[int]:
        c = [0, 0, 0]
        for i, j in self.pairs:
            k = KIND_OF.get(seq[i] + seq[j], -1)
            if k >= 0:
                c[k] += 1
        return c

    def viol(self, seq: str) -> tuple[int, list[int]]:
        c = self.count_kinds(seq)
        v = 0
        for k in range(3):
            if c[k] < self.lo[k]:
                v += self.lo[k] - c[k]
            if c[k] > self.hi[k]:
                v += c[k] - self.hi[k]
        for i, j in self.pairs:
            if seq[i] + seq[j] not in CANON:
                v += 100
        for p, b in self.forced.items():
            if seq[p] != b:
                v += 100
        v += consec_viol(seq, self.mc)
        return v, c

    def repair_locks(self, seq: str) -> str:
        s = list(seq.upper().replace("T", "U"))
        if len(s) != self.n:
            s = list(self.begin)
        for p, b in self.forced.items():
            s[p] = b
        for i, j in self.pairs:
            if s[i] + s[j] not in CANON:
                if (i, j) in {(x[0], x[1]) for x in self.free_pairs}:
                    s[i], s[j] = "G", "C"
                else:
                    for x, y, fp, lb in self.half_pairs:
                        if x == i and y == j:
                            s[fp] = "C" if lb == "G" else "A"
        return "".join(s)


def build_diverse_init(ctx: V2Ctx, rng: random.Random) -> str:
    """Build an anti-repeat feasible Vienna2 seed (mixes GC/AU/GU when quota permits)."""
    s = list(ctx.begin)
    for p, b in ctx.forced.items():
        s[p] = b
    unp_alpha = "ACU" if (ctx.hi[0] == 0 and ctx.hi[2] == 0) else "AAACCCUG"
    for u in ctx.free_unp:
        s[u] = rng.choice(unp_alpha)
    for i, j, fp, lb in ctx.half_pairs:
        s[fp] = ("C" if rng.random() < 0.7 else "U") if lb == "G" else ("A" if rng.random() < 0.7 else "G")
    # Assign free pairs respecting quota
    fp_shuf = list(ctx.free_pairs)
    rng.shuffle(fp_shuf)
    # Sort high-leverage (lone/short) first for GC
    fp_shuf.sort(key=lambda p: (ctx.dg_score[p], rng.random()))
    c = [0, 0, 0]
    for i, j, _, _ in ctx.half_pairs:
        c[KIND_OF[s[i] + s[j]]] += 1
    for i, j in ctx.pairs:
        if i in ctx.forced and j in ctx.forced and s[i] + s[j] in CANON:
            c[KIND_OF[s[i] + s[j]]] += 1
    rem = len(fp_shuf)
    for idx, (i, j) in enumerate(fp_shuf):
        left = rem - idx - 1
        need_au = max(0, ctx.lo[1] - c[1])
        need_gu = max(0, ctx.lo[2] - c[2])
        need_gc = max(0, ctx.lo[0] - c[0])
        allowed = []
        for k in (0, 1, 2):
            if c[k] + 1 > ctx.hi[k]:
                continue
            r_au = max(0, ctx.lo[1] - (c[1] + (1 if k == 1 else 0)))
            r_gu = max(0, ctx.lo[2] - (c[2] + (1 if k == 2 else 0)))
            r_gc = max(0, ctx.lo[0] - (c[0] + (1 if k == 0 else 0)))
            if r_au + r_gu + r_gc <= left:
                allowed.append(k)
        if not allowed:
            allowed = [0, 1, 2]
        if need_gc > 0 and 0 in allowed and ctx.dg_score[(i, j)] < 0:
            k = 0
        elif need_au > 0 and 1 in allowed and ctx.dg_score[(i, j)] > 0:
            k = 1
        elif need_gu > 0 and 2 in allowed and ctx.dg_score[(i, j)] > 0:
            k = 2
        else:
            # Anti-repeat mix!
            wts = [0.55 if ctx.dg_score[(i, j)] < 0 else 0.40, 0.35, 0.15 if ctx.dg_score[(i, j)] > 0 else 0.05]
            w_al = [wts[k] for k in allowed]
            k = rng.choices(allowed, weights=w_al, k=1)[0]
        pb = rng.choice(PAIRS_BY_KIND[k])
        s[i], s[j] = pb[0], pb[1]
        c[k] += 1
    return "".join(s)


def downgrade_bp0_v2(ctx: V2Ctx, seed_seq: str, v2, deadline: float, rng: random.Random, beam_w: int = 6) -> list[str]:
    s0 = ctx.repair_locks(seed_seq)
    v0, _ = ctx.viol(s0)
    if v0 == 0:
        return [s0]
    beam = [s0]
    seen = {s0}
    feas: list[str] = []
    step = 0
    while beam and step < v0 + 6 and time.time() < deadline:
        step += 1
        nxt_pool = []
        for cur in beam:
            vc, cc = ctx.viol(cur)
            if vc == 0:
                feas.append(cur)
                continue
            cur_l = list(cur)
            cands = []
            need_gc_down = cc[0] > ctx.hi[0]
            need_au_up = cc[1] < ctx.lo[1]
            need_gu_up = cc[2] < ctx.lo[2]
            if need_gc_down:
                tks = [2, 1] if (need_gu_up and not need_au_up) else ([1, 2] if (need_au_up and not need_gu_up) else [1, 2])
                for tk in tks:
                    pool = []
                    for i, j in ctx.free_pairs:
                        if KIND_OF[cur_l[i] + cur_l[j]] != 0:
                            continue
                        sc = ctx.dg_score[(i, j)] + rng.uniform(-1.0, 1.0)
                        if tk == 2:
                            if (i > 0 and ctx.pt[i - 1] == j + 1 and cur_l[i - 1] + cur_l[j + 1] in ("GU", "UG")) or \
                               (i + 1 < j - 1 and ctx.pt[i + 1] == j - 1 and cur_l[i + 1] + cur_l[j - 1] in ("GU", "UG")):
                                sc += 10.0
                        pool.append((sc, i, j))
                    pool.sort(key=lambda x: -x[0])
                    for _, i, j in pool[:8]:
                        for pb in PAIRS_BY_KIND[tk]:
                            sl = list(cur_l)
                            sl[i], sl[j] = pb[0], pb[1]
                            ns = "".join(sl)
                            if ns not in seen:
                                seen.add(ns)
                                cands.append(ns)
            elif need_gu_up or need_au_up:
                tk = 2 if need_gu_up else 1
                pool = [(ctx.dg_score[(i, j)] + rng.uniform(-1.0, 1.0), i, j)
                        for i, j in ctx.free_pairs if KIND_OF[cur_l[i] + cur_l[j]] != tk]
                pool.sort(key=lambda x: -x[0])
                for _, i, j in pool[:10]:
                    for pb in PAIRS_BY_KIND[tk]:
                        sl = list(cur_l)
                        sl[i], sl[j] = pb[0], pb[1]
                        ns = "".join(sl)
                        if ns not in seen:
                            seen.add(ns)
                            cands.append(ns)
            for ns in cands[:24]:
                if time.time() >= deadline:
                    break
                nv, _ = ctx.viol(ns)
                pr, ep = v2.fold(ns)
                et = v2.energy(ns, ctx.target)
                bp = bp_dist_pt(ctx.pt, pair_table(pr))
                gap = round(max(0.0, et - ep), 2)
                if nv == 0:
                    feas.append(ns)
                nxt_pool.append(((bp, gap, nv), ns))
        if len(feas) >= 6:
            break
        nxt_pool.sort(key=lambda x: x[0])
        beam = [x[1] for x in nxt_pool[:beam_w]]
    uniq = list(dict.fromkeys(feas))
    scored = []
    for s in uniq[:12]:
        pr, ep = v2.fold(s)
        et = v2.energy(s, ctx.target)
        scored.append((bp_dist_pt(ctx.pt, pair_table(pr)), round(max(0.0, et - ep), 2), s))
    scored.sort(key=lambda x: (x[0], x[1]))
    return [x[2] for x in scored]


def compute_ned(ctx: V2Ctx, bpp) -> tuple[float, list[float]]:
    """Normalized Ensemble Defect in [0, 1] plus per-position defect array."""
    n = ctx.n
    pos_def = [0.0] * n
    tot_good = 0.0
    for i in range(n):
        j = ctx.pt[i]
        if j >= 0:
            p = float(bpp[i, j])
            pos_def[i] = max(0.0, 1.0 - p)
            tot_good += p
        else:
            p_unp = max(0.0, 1.0 - float(bpp[i].sum()))
            pos_def[i] = 1.0 - p_unp
            tot_good += p_unp
    return 1.0 - tot_good / max(1, n), pos_def


def solve_v2(row: dict, cfg: dict[str, str], init_seqs: list[str], seconds: float, seed: int) -> dict:
    if cfg["OMNI_DIR"] not in sys.path:
        sys.path.insert(0, cfg["OMNI_DIR"])
    os.environ["SWITCH_LIBRNA2"] = cfg["SWITCH_LIBRNA2"]
    import vienna2_backend as v2

    t0 = time.time()
    deadline = t0 + seconds
    rng = random.Random(seed)
    ctx = V2Ctx(row)
    pid = ctx.pid

    best = {"puzzle_id": pid, "solved": False, "bp": 999999, "gap": 999999.0, "ned": 1.0,
            "stage": "v2_boltz", "sequence": "", "elapsed_s": 0.0}

    def eval_mfe(seq: str, stage: str) -> tuple[bool, int, float]:
        nonlocal best
        viol, _ = ctx.viol(seq)
        pr, ep = v2.fold(seq)
        et = v2.energy(seq, ctx.target)
        bp = bp_dist_pt(ctx.pt, pair_table(pr))
        gap = round(max(0.0, et - ep), 2)
        if viol == 0 and (bp, gap) < (best["bp"], best["gap"]):
            best = {"puzzle_id": pid, "solved": False, "bp": bp, "gap": gap, "ned": best["ned"],
                    "stage": stage, "sequence": seq, "elapsed_s": round(time.time() - t0, 3)}
        if viol == 0 and bp == 0 and pr == ctx.target:
            ok, vbp, vgap = judge_verify(cfg, row, seq)
            if ok:
                best = {"puzzle_id": pid, "solved": True, "bp": 0, "gap": 0.0, "ned": 0.0,
                        "stage": stage, "sequence": seq, "elapsed_s": round(time.time() - t0, 3)}
                return True, 0, 0.0
        return False, bp, gap

    # Stage 1: Collect feasible seeds (gradual downgrade for any bp=0 over-GC / under-AU seeds!)
    feas: list[str] = []
    for sq in init_seqs:
        s = sq.strip().upper().replace("T", "U")
        if len(s) != ctx.n:
            continue
        if ctx.viol(s)[0] == 0:
            feas.append(s)
        elif ctx.n <= 450:
            dgs = downgrade_bp0_v2(ctx, s, v2, min(deadline, t0 + max(6.0, seconds * 0.25)), rng, beam_w=6)
            feas.extend(dgs)
    for _ in range(2):
        di = build_diverse_init(ctx, rng)
        if ctx.viol(di)[0] == 0:
            feas.append(di)
    feas = list(dict.fromkeys(feas))
    if not feas:
        best["elapsed_s"] = round(time.time() - t0, 3)
        return best

    # Quick MFE check on all seeds
    seed_rank = []
    for s in feas:
        if time.time() >= deadline:
            break
        sol, bp, gap = eval_mfe(s, "v2_boltz_seed")
        if sol:
            return best
        seed_rank.append((bp, gap, s))
    seed_rank.sort(key=lambda x: (x[0], x[1]))

    unp_alpha = "ACU" if (ctx.hi[0] == 0 and ctx.hi[2] == 0) else "ACUG"
    use_pf = (ctx.n <= 420)
    seen: set[str] = set()

    # Stage 2: Smooth Boltzmann NED + dG Basin-Hopping Optimization!
    restarts = 0
    while time.time() < deadline:
        restarts += 1
        if restarts <= min(3, len(seed_rank)):
            cur = seed_rank[restarts - 1][2]
        elif restarts % 3 == 0:
            cur = build_diverse_init(ctx, rng)
            if ctx.viol(cur)[0] > 0:
                cur = best["sequence"] or seed_rank[0][2]
        else:
            # Kick 2-4 bases/pairs from best sequence
            base = best["sequence"] or seed_rank[0][2]
            sl = list(base)
            for _ in range(rng.randint(2, 4)):
                if rng.random() < 0.5 and ctx.free_unp:
                    sl[rng.choice(ctx.free_unp)] = rng.choice(unp_alpha)
                elif ctx.free_pairs:
                    i, j = rng.choice(ctx.free_pairs)
                    if rng.random() < 0.6:
                        sl[i], sl[j] = sl[j], sl[i]
                    else:
                        cnt = ctx.count_kinds("".join(sl))
                        ok = KIND_OF[sl[i] + sl[j]]
                        nk = rng.choice([k for k in (0, 1, 2) if k != ok])
                        if cnt[ok] - 1 >= ctx.lo[ok] and cnt[nk] + 1 <= ctx.hi[nk]:
                            pb = rng.choice(PAIRS_BY_KIND[nk])
                            sl[i], sl[j] = pb[0], pb[1]
            cur = "".join(sl)
            if ctx.viol(cur)[0] > 0:
                cur = base

        if use_pf:
            ens = v2.partition(cur)
            cur_ned, pos_def = compute_ned(ctx, ens.bpp)
            cur_dg = v2.energy(cur, ctx.target) - ens.energy
            cur_bpp = ens.bpp
        else:
            cur_ned, pos_def, cur_dg, cur_bpp = 1.0, [1.0] * ctx.n, 999.0, None
        cur_sol, cur_bp, cur_gap = eval_mfe(cur, "v2_boltz_init")
        if cur_sol:
            return best

        temp = 0.04 if use_pf else 0.9
        stale = 0
        max_steps = 120 if ctx.n <= 150 else (50 if ctx.n <= 300 else 25)
        for _step in range(max_steps):
            if time.time() >= deadline or stale >= 35:
                break
            # Build BPP-defect-weighted mutation!
            wts = [d + 0.02 for d in pos_def]
            # Pick target position weighted by ensemble defect
            pos = rng.choices(range(ctx.n), weights=wts, k=1)[0]
            sl = list(cur)
            cnt = ctx.count_kinds(cur)
            u = rng.random()

            if ctx.pt[pos] < 0 and pos not in ctx.forced and u < 0.45:
                sl[pos] = rng.choice([b for b in unp_alpha if b != sl[pos]])
                # 30% chance also mutate its highest-probability WRONG partner (directly smashing rival!)
                if cur_bpp is not None and rng.random() < 0.35:
                    row_p = cur_bpp[pos]
                    best_q = int(row_p.argmax())
                    if row_p[best_q] > 0.05 and ctx.pt[best_q] < 0 and best_q not in ctx.forced:
                        sl[best_q] = rng.choice(unp_alpha)
            elif ctx.free_pairs and u < 0.85:
                # Choose pair touching pos if pos is paired, else defect-weighted pair
                if ctx.pt[pos] >= 0 and (min(pos, ctx.pt[pos]), max(pos, ctx.pt[pos])) in set(ctx.free_pairs):
                    i, j = min(pos, ctx.pt[pos]), max(pos, ctx.pt[pos])
                else:
                    pw = [pos_def[a] + pos_def[b] + 0.04 for a, b in ctx.free_pairs]
                    i, j = rng.choices(ctx.free_pairs, weights=pw, k=1)[0]
                if u < 0.60:
                    # Flip orientation (or coupled 2-hop stem-neighbor flip!)
                    sl[i], sl[j] = sl[j], sl[i]
                    if rng.random() < 0.35:
                        for ni, nj in ((i - 1, j + 1), (i + 1, j - 1)):
                            if 0 <= ni < nj < ctx.n and ctx.pt[ni] == nj and (ni, nj) in set(ctx.free_pairs):
                                sl[ni], sl[nj] = sl[nj], sl[ni]
                                break
                else:
                    # Change kind directly (or donor-swap if quota-locked!)
                    ok = KIND_OF[sl[i] + sl[j]]
                    nk = rng.choice([k for k in (0, 1, 2) if k != ok])
                    if cnt[ok] - 1 >= ctx.lo[ok] and cnt[nk] + 1 <= ctx.hi[nk]:
                        pb = rng.choice(PAIRS_BY_KIND[nk])
                        sl[i], sl[j] = pb[0], pb[1]
                    elif len(ctx.free_pairs) >= 2:
                        i2, j2 = rng.choice(ctx.free_pairs)
                        if (i2, j2) != (i, j):
                            k2 = KIND_OF[sl[i2] + sl[j2]]
                            if k2 != ok:
                                p1 = rng.choice(PAIRS_BY_KIND[k2])
                                p2 = rng.choice(PAIRS_BY_KIND[ok])
                                sl[i], sl[j] = p1[0], p1[1]
                                sl[i2], sl[j2] = p2[0], p2[1]
            elif ctx.half_pairs:
                i, j, fp, lb = rng.choice(ctx.half_pairs)
                ok = KIND_OF[sl[i] + sl[j]]
                nk = (2 if ok == 0 else 0) if lb == "G" else (2 if ok == 1 else 1)
                if cnt[ok] - 1 >= ctx.lo[ok] and cnt[nk] + 1 <= ctx.hi[nk]:
                    sl[fp] = ("U" if nk == 2 else "C") if lb == "G" else ("G" if nk == 2 else "A")
            elif ctx.free_unp:
                p = rng.choice(ctx.free_unp)
                sl[p] = rng.choice(unp_alpha)

            ns = "".join(sl)
            if ns == cur or ns in seen or ctx.viol(ns)[0] > 0:
                continue
            seen.add(ns)

            sol, bp, gap = eval_mfe(ns, "v2_boltz")
            if sol:
                return best
            if use_pf:
                ens2 = v2.partition(ns)
                ned2, pd2 = compute_ned(ctx, ens2.bpp)
                dg2 = v2.energy(ns, ctx.target) - ens2.energy
                # Smooth hybrid objective: NED + 0.01 * dG
                old_obj = cur_ned + 0.008 * cur_dg
                new_obj = ned2 + 0.008 * dg2
                if ned2 < best["ned"]:
                    best["ned"] = round(ned2, 4)
                if new_obj < old_obj or (bp, gap) < (cur_bp, cur_gap):
                    cur, cur_ned, pos_def, cur_dg, cur_bpp, cur_bp, cur_gap = ns, ned2, pd2, dg2, ens2.bpp, bp, gap
                    stale = 0
                elif rng.random() < math.exp(-(new_obj - old_obj) / max(0.002, temp)):
                    cur, cur_ned, pos_def, cur_dg, cur_bpp, cur_bp, cur_gap = ns, ned2, pd2, dg2, ens2.bpp, bp, gap
                    stale += 1
                else:
                    stale += 1
                temp *= 0.985
            else:
                if (bp, gap) < (cur_bp, cur_gap):
                    cur, cur_bp, cur_gap = ns, bp, gap
                    stale = 0
                elif (bp - cur_bp) * 1.5 + (gap - cur_gap) <= 0 or rng.random() < math.exp(-((bp - cur_bp) * 1.5 + (gap - cur_gap)) / max(0.1, temp)):
                    cur, cur_bp, cur_gap = ns, bp, gap
                    stale += 1
                else:
                    stale += 1
                temp *= 0.99

    best["elapsed_s"] = round(time.time() - t0, 3)
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seconds", type=float, default=45.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    cfg = detect_cfg()
    row = None
    with open(args.csv) as fh:
        for r in csv.DictReader(fh):
            if str(r["puzzle_id"]) == str(args.puzzle_id):
                row = r
                break
    if row is None:
        raise SystemExit(f"Puzzle {args.puzzle_id} not found")
    inits = [s.strip() for s in args.init_seq.split(",") if s.strip()]
    res = solve_v2(row, cfg, inits, args.seconds, args.seed)
    print(json.dumps(res) if args.json else res, flush=True)
    return 0 if res["solved"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
