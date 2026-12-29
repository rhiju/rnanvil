#!/usr/bin/env python3
"""General, Sherlock-portable Pass-4 Warm-Start Relay Driver.

Automates the winning pipeline that rescued `1498408` (num_cleared=51) in 2.52s:
  seed -> exact missing-pair donor_swap / mismatch probe
       -> rnanvil --init-seq <best> --polish-only --threads 1
       -> solver_d_warm / solver_c_warm / p99_quota / p97_quota / p1_*
       -> repeat relay whenever (viol, bp, gap) improves!

Honors INV_RNA_WORK, INV_RNA_PY, RNANVIL_BIN, RNANVIL_OMNI_PLUGINS, SWITCH_KIT_DIR,
SWITCH_LIB_DIR, and keeps CPU usage strictly single-threaded per worker (--cores 1, --threads 1).
Never mixes `autokit_switch/kit` and `inv_rna/external/work` on sys.path.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import quota_utils as qu

_RN_ROOT = HERE.parent if HERE.name == "omni_plugins" else HERE
_HOME = os.environ.get("HOME", "/home/rhiju")
_GHOME = os.environ.get("GROUP_HOME", "/home/groups/rhiju")

def _first_exist(*cands: str) -> str:
    for c in cands:
        if c and os.path.exists(c):
            return c
    return cands[0] if cands else ""

DEV_CSV = HERE / "dev40_p4_vienna_repro.csv"
META_JSON = HERE / "dev40_p4_vienna_repro_meta.json"
SEEDS_JSON = _RN_ROOT / "work" / "pass3_seeds.json"
INV_PY = os.environ.get("INV_RNA_PY", _first_exist(
    f"{_GHOME}/rhiju/eterna_hard_autokit/external/venv/bin/python",
    f"{_HOME}/src/autokit/evolved_kits/inv_rna/external/venv/bin/python",
    sys.executable,
))
INV_WORK = os.environ.get("INV_RNA_WORK", _first_exist(
    f"{_GHOME}/rhiju/eterna_hard_autokit/external/work",
    f"{_HOME}/src/autokit/evolved_kits/inv_rna/external/work",
))
SW_KIT = Path(os.environ.get("SWITCH_KIT_DIR", _first_exist(
    str(_RN_ROOT / "autokit_switch" / "kit"),
    f"{_GHOME}/rhiju/rnanvil/autokit_switch/kit",
    f"{_HOME}/src/autokit_switch/kit",
)))
SW_LIB = Path(os.environ.get("SWITCH_LIB_DIR", _first_exist(
    str(_RN_ROOT / "autokit_switch" / "library"),
    f"{_GHOME}/rhiju/rnanvil/autokit_switch/library",
    f"{_HOME}/src/autokit_switch/library",
)))
RNANVIL_BIN = os.environ.get("RNANVIL_BIN", _first_exist(
    str(_RN_ROOT / "rnanvil"),
    f"{_GHOME}/rhiju/rnanvil/rnanvil",
))
OMNI_PLUGINS_DIR = os.environ.get("RNANVIL_OMNI_PLUGINS", _first_exist(
    str(HERE) if HERE.name == "omni_plugins" else "",
    str(_RN_ROOT / "omni_plugins"),
))
REPRO_RUNNER = str(HERE / "run_repro_solver.py")

# Standalone donor-swap + mismatch probe running inside INV_PY (uses core._vienna, NOT autokit_switch)
DONOR_PROBE_CODE = r"""
import json, sys, os
sys.path.insert(0, sys.argv[1])  # HERE (quota_utils + run_repro_solver)
import run_repro_solver as rrs
import quota_utils as qu

inv_work = rrs._resolve_inv_work(sys.argv[2])
row = json.loads(sys.argv[3])
seed = sys.argv[4]
max_evals = int(sys.argv[5])
spec = {"puzzle_id": row["puzzle_id"], "row": row, "folder": row.get("folder","Vienna"), "target": row["structure"]}
ria, loop, bonus, fv = rrs._install_backend(inv_work, spec)
try:
    import core._vienna as V
    from core.structure import pair_diff
    tgt = row["structure"]
    n = len(tgt)
    rules_d = rrs.parse_extended_rules(row)
    rules_obj = rrs.make_extended_validity(rules_d, tgt)
    rinfo = qu.extract_rules(type("M", (), {"rules": rules_obj, "locked": (rules_obj.locked if rules_obj else {})})(), tgt)
    pairs = rinfo["pairs"]
    allowed = rinfo["allowed_pairs"]
    pt = rinfo["pt"]
    locked = rinfo["locked"]

    def score_seq(sq):
        st, em = V.fold(sq)
        et = V.energy(sq, tgt)
        m, e = pair_diff(st, tgt)
        bp = len(m) + len(e)
        gap = round(et - em, 4)
        _, _, _, v = qu.counts_and_shortfall(sq, rinfo)
        return (v == 0 and bp == 0, v, bp, gap, st, m, e)

    def better(a, b):
        # solved > lower viol > lower bp > lower gap
        ka = (0 if a[0] else 1, a[1], a[2], a[3])
        kb = (0 if b[0] else 1, b[1], b[2], b[3])
        return ka < kb

    cur = seed.upper().replace("T", "U")
    if len(cur) != n:
        print(json.dumps({"solved": False, "seq": None}))
        raise SystemExit(0)
    # Apply locks
    cl = list(cur)
    for p, b in locked.items():
        cl[p] = b
    cur = "".join(cl)
    sc = score_seq(cur)
    evals = 1
    cands = []  # (key, seq, bp, gap, viol)
    seen = {cur}
    best_sc = sc
    best_seq = cur

    def try_seq(sq):
        global evals, best_sc, best_seq
        if sq in seen or evals >= max_evals:
            return False
        seen.add(sq)
        evals += 1
        s2 = score_seq(sq)
        key = (0 if s2[0] else 1, s2[1], s2[2], s2[3])
        cands.append((key, sq, s2[2], s2[3], s2[1]))
        if better(s2, best_sc):
            best_sc, best_seq = s2, sq
        return s2[0]

    if best_sc[0]:
        print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
        raise SystemExit(0)

    # Phase A: If quota-infeasible, repair quota first
    import random
    rng = random.Random(int(sys.argv[6]))
    if best_sc[1] > 0:
        rep = qu.repair_seq_quota(cur, rinfo, rng, energy_fn=lambda x: V.energy(x, tgt))
        if try_seq(rep):
            print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
            raise SystemExit(0)
        cur = best_seq
        sc = best_sc

    # Phase B: Exact missing-pair GC/AU/GU donor swap + orientation flips + neighbor 1-nt mismatch
    # Do up to 3 greedy relay rounds
    for _rnd in range(3):
        if evals >= max_evals or best_sc[2] > 10:
            break
        base_s = list(best_seq)
        _, viol, bp, gap, st, miss, extra = best_sc
        miss_pairs = sorted((min(a,b), max(a,b)) for a,b in miss if (min(a,b), max(a,b)) in rinfo["pair_set"])
        extra_pairs = sorted((min(a,b), max(a,b)) for a,b in extra)
        gc_donors = [p for p in pairs if base_s[p[0]] + base_s[p[1]] in ("GC", "CG") and p not in miss_pairs]
        gc_donors.sort(key=lambda p: (1 if p in rinfo["is_closing"] else 0, -rinfo["stem_len"].get(p, 1)))
        au_donors = [p for p in pairs if base_s[p[0]] + base_s[p[1]] in ("AU", "UA") and p not in miss_pairs]
        au_donors.sort(key=lambda p: (1 if p in rinfo["is_closing"] else 0, -rinfo["stem_len"].get(p, 1)))
        gu_donors = [p for p in pairs if base_s[p[0]] + base_s[p[1]] in ("GU", "UG") and p not in miss_pairs]
        gu_donors.sort(key=lambda p: (1 if p in rinfo["is_closing"] else 0, -rinfo["stem_len"].get(p, 1)))

        improved_in_rnd = False
        prev_best_key = (0 if best_sc[0] else 1, best_sc[1], best_sc[2], best_sc[3])

        # B1: Break extra pairs (mutate either base to non-pairing bases)
        for a, b in extra_pairs[:4]:
            for pos in (a, b):
                if pt[pos] >= 0 or pos in locked:
                    continue
                for nb in "ACGU":
                    if nb == base_s[pos]:
                        continue
                    t = base_s[:]; t[pos] = nb
                    if try_seq("".join(t)):
                        print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
                        raise SystemExit(0)

        # B2: Exact GC donor swap into every missing pair (even long-range donors!)
        for mp in miss_pairs[:6]:
            if evals >= max_evals:
                break
            cur_k = qu.KIND_MAP.get(base_s[mp[0]] + base_s[mp[1]])
            if cur_k != "GC":
                m_opts = [ab for ab in allowed[mp] if ab in ("GC", "CG")]
                if m_opts:
                    # Try direct upgrade first (if quota allows)
                    for mab in m_opts:
                        t = base_s[:]; t[mp[0]], t[mp[1]] = mab
                        if try_seq("".join(t)):
                            print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
                            raise SystemExit(0)
                    # Try exact donor swap from ALL GC donors (into AU/UA/GU/UG)
                    d_alt = ("UA", "AU", "GU", "UG") if cur_k == "AU" else ("GU", "UG", "UA", "AU")
                    for dp in gc_donors:
                        if evals >= max_evals:
                            break
                        d_opts = [ab for ab in d_alt if ab in allowed[dp]]
                        if not d_opts:
                            continue
                        for mab in m_opts:
                            for dab in d_opts[:2]:
                                t = base_s[:]
                                t[dp[0]], t[dp[1]] = dab
                                t[mp[0]], t[mp[1]] = mab
                                if try_seq("".join(t)):
                                    print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
                                    raise SystemExit(0)
            # Also try orientation flip on missing pair & its neighbors
            for pp in [mp, (mp[0]-1, mp[1]+1), (mp[0]+1, mp[1]-1)]:
                if pp in rinfo["pair_set"]:
                    cab = base_s[pp[0]] + base_s[pp[1]]
                    fab = cab[1] + cab[0]
                    if fab != cab and fab in allowed[pp]:
                        t = base_s[:]; t[pp[0]], t[pp[1]] = fab
                        if try_seq("".join(t)):
                            print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
                            raise SystemExit(0)

        # B3: Unpaired neighbor / mismatch / dangle scan around missing+extra pairs
        hot_u = set()
        for a, b in (miss_pairs[:4] + extra_pairs[:4]):
            for x in range(max(0, a-2), min(n, a+3)):
                if pt[x] < 0 and x not in locked:
                    hot_u.add(x)
            for x in range(max(0, b-2), min(n, b+3)):
                if pt[x] < 0 and x not in locked:
                    hot_u.add(x)
        for p in sorted(hot_u):
            if evals >= max_evals:
                break
            for nb in "ACGU":
                if nb == base_s[p]:
                    continue
                t = base_s[:]; t[p] = nb
                if try_seq("".join(t)):
                    print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
                    raise SystemExit(0)

        # B4: 2-nt unpaired combo for top 6 hot positions if still bp<=3
        if best_sc[2] <= 3 and len(hot_u) >= 2 and evals + 60 < max_evals:
            hl = sorted(hot_u)[:6]
            for idx1 in range(len(hl)):
                for idx2 in range(idx1+1, len(hl)):
                    p1, p2 = hl[idx1], hl[idx2]
                    for b1 in "ACGU":
                        if b1 == base_s[p1]: continue
                        for b2 in "ACGU":
                            if b2 == base_s[p2]: continue
                            t = base_s[:]; t[p1]=b1; t[p2]=b2
                            if try_seq("".join(t)):
                                print(json.dumps({"solved": True, "seq": best_seq, "bp": 0, "gap": 0.0, "viol": 0, "evals": evals, "top": []}))
                                raise SystemExit(0)

        new_key = (0 if best_sc[0] else 1, best_sc[1], best_sc[2], best_sc[3])
        if new_key < prev_best_key:
            improved_in_rnd = True
        if not improved_in_rnd:
            break

    cands.sort(key=lambda x: x[0])
    top = []
    used_s = set()
    for _, sq, bp, gp, vl in cands:
        if sq not in used_s and vl == 0:
            used_s.add(sq)
            top.append({"seq": sq, "bp": bp, "gap": gp, "viol": vl})
            if len(top) >= 6:
                break
    print(json.dumps({
        "solved": bool(best_sc[0]),
        "seq": best_seq,
        "bp": best_sc[2],
        "gap": best_sc[3],
        "viol": best_sc[1],
        "evals": evals,
        "top": top,
    }))
finally:
    ria._cleanup_workers()
"""

JUDGE_SNIP = r"""
import json, sys
sys.path.insert(0, sys.argv[1])
from core.judge import Judge
row = json.loads(sys.argv[2]); seq = sys.argv[3].strip().upper()
r = Judge(row).evaluate(seq)
print(json.dumps({"solved": bool(r["solved"]), "bp": r["bp"], "gap": r["gap"], "reasons": r["reasons"]}))
"""

P1_SNIP = r"""
import json, os, sys
sys.path.insert(0, sys.argv[1])
os.environ["SWITCH_PUZZLES"] = sys.argv[2]
import runner
r = runner.run_solver(sys.argv[3], sys.argv[4], seconds=float(sys.argv[5]), seed=int(sys.argv[6]))
print("@@RESULT@@" + json.dumps({
    "solved": bool(r.get("solved")), "seq": r.get("seq"),
    "bp": r.get("bp"), "gap": r.get("gap"),
    "seconds": r.get("seconds"), "error": r.get("error"),
}))
"""


def judge_verify(row: Dict[str, Any], seq: Optional[str]) -> Dict[str, Any]:
    if not seq:
        return {"solved": False, "bp": None, "gap": None, "reasons": ["no_seq"]}
    res = subprocess.run([sys.executable, "-c", JUDGE_SNIP, str(SW_KIT), json.dumps(row), seq], capture_output=True, text=True, timeout=60)
    if res.returncode != 0 or not res.stdout.strip():
        return {"solved": False, "bp": None, "gap": None, "reasons": [res.stderr[-200:] or "jfail"]}
    return json.loads(res.stdout.strip().splitlines()[-1])


def run_donor_probe(row: Dict[str, Any], seed: str, max_evals: int = 450, rng_seed: int = 0) -> Dict[str, Any]:
    env = dict(os.environ)
    env["INV_RNA_WORK"] = INV_WORK
    env["RNANVIL_OMNI_PLUGINS"] = OMNI_PLUGINS_DIR
    env["OMP_NUM_THREADS"] = "1"
    try:
        res = subprocess.run(
            [INV_PY, "-c", DONOR_PROBE_CODE, str(HERE), INV_WORK, json.dumps(row), seed, str(max_evals), str(rng_seed)],
            env=env, capture_output=True, text=True, timeout=45,
        )
        lines = [ln for ln in res.stdout.splitlines() if ln.strip().startswith("{")]
        if not lines:
            return {"solved": False, "seq": None, "error": res.stderr[-200:]}
        return json.loads(lines[-1])
    except Exception as e:
        return {"solved": False, "seq": None, "error": str(e)[:200]}


def run_repro(csv_path: Path, row: Dict[str, Any], solver: str, seconds: float, seed: int, init_seq: Optional[str], extras: List[str]) -> Dict[str, Any]:
    cmd = [INV_PY, REPRO_RUNNER, "--csv", str(csv_path), "--puzzle-id", str(row["puzzle_id"]),
           "--solver", solver, "--seconds", str(seconds), "--seed", str(seed), "--cores", "1",
           "--capture-top", "--capture-k", "6", "--json"]
    if init_seq:
        cmd += ["--init-seq", init_seq]
    if extras:
        cmd += ["--extra-seqs-json", json.dumps(extras[:6])]
    env = dict(os.environ)
    env["INV_RNA_WORK"] = INV_WORK
    env["RNANVIL_OMNI_PLUGINS"] = OMNI_PLUGINS_DIR
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    t0 = time.monotonic()
    try:
        res = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=seconds + 30)
        lines = [ln for ln in res.stdout.splitlines() if ln.strip().startswith("{")]
        if not lines:
            return {"solved": False, "seq": None, "seconds": round(time.monotonic() - t0, 2), "error": res.stderr[-200:]}
        d = json.loads(lines[-1])
        d["seq"] = d.get("seq") or d.get("sequence")
        d["wall"] = round(time.monotonic() - t0, 2)
        return d
    except Exception as e:
        return {"solved": False, "seq": None, "seconds": round(time.monotonic() - t0, 2), "error": str(e)[:200]}


def run_rnanvil_polish(row: Dict[str, Any], seq: str, seconds: float = 15.0, seed: int = 0) -> Dict[str, Any]:
    fields = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]
    t0 = time.monotonic()
    with tempfile.TemporaryDirectory() as td:
        pcsv = Path(td) / "p.csv"
        outj = Path(td) / "out.jsonl"
        with pcsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields); w.writeheader()
            w.writerow({k: row.get(k, "") for k in fields})
        cmd = [RNANVIL_BIN, "--csv", str(pcsv), "--out", str(outj), "--seconds", str(seconds),
               "--jobs", "1", "--threads", "1", "--seed", str(seed), "--init-seq", seq, "--polish-only"]
        try:
            subprocess.run(cmd, capture_output=True, text=True, timeout=seconds + 25)
            if outj.exists():
                for ln in outj.read_text().splitlines():
                    if ln.strip().startswith("{"):
                        d = json.loads(ln)
                        return {"solved": bool(d.get("solved")), "seq": d.get("seq") or d.get("sequence"),
                                "bp": d.get("bp"), "gap": d.get("gap"), "wall": round(time.monotonic() - t0, 2)}
        except Exception as e:
            return {"solved": False, "seq": None, "wall": round(time.monotonic() - t0, 2), "error": str(e)[:200]}
    return {"solved": False, "seq": None, "wall": round(time.monotonic() - t0, 2)}


def run_p1(csv_path: Path, row: Dict[str, Any], solver_name: str, seconds: float, seed: int) -> Dict[str, Any]:
    sp = str(SW_LIB / solver_name)
    env = dict(os.environ); env["OMP_NUM_THREADS"] = "1"; env["OPENBLAS_NUM_THREADS"] = "1"
    t0 = time.monotonic()
    try:
        res = subprocess.run([sys.executable, "-c", P1_SNIP, str(SW_KIT), str(csv_path), sp, str(row["puzzle_id"]), str(seconds), str(seed)],
                             env=env, capture_output=True, text=True, timeout=seconds + 30)
        for ln in reversed(res.stdout.splitlines()):
            if ln.startswith("@@RESULT@@"):
                d = json.loads(ln[len("@@RESULT@@"):])
                d["wall"] = round(time.monotonic() - t0, 2)
                return d
    except Exception as e:
        return {"solved": False, "seq": None, "wall": round(time.monotonic() - t0, 2), "error": str(e)[:200]}
    return {"solved": False, "seq": None, "wall": round(time.monotonic() - t0, 2)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=str(DEV_CSV))
    ap.add_argument("--puzzle-id", default="", help="single-puzzle CLI mode for rnanvil_omni.py")
    ap.add_argument("--init-seq", default=None)
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--mode", choices=["relay", "p1_handoff", "single"], default="relay")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ids", default="")
    ap.add_argument("--out", default=str(HERE / "dev40_solved.jsonl"))
    ap.add_argument("--log", default=str(HERE / "dev40_relay.jsonl"))
    args = ap.parse_args()

    csv_path = Path(args.csv)
    rows = {str(r["puzzle_id"]): r for r in csv.DictReader(csv_path.open())}
    meta = {}
    if META_JSON.exists() and DEV_CSV.exists() and csv_path.resolve() == DEV_CSV.resolve():
        meta = {p["puzzle_id"]: p for p in json.loads(META_JSON.read_text())["puzzles"]}
    seeds_db = json.loads(SEEDS_JSON.read_text()) if (not args.puzzle_id and SEEDS_JSON.exists()) else {}

    out_path = Path(args.out) if not (args.puzzle_id and args.json) else None
    log_path = Path(args.log) if not (args.puzzle_id and args.json) else None
    already = set()
    if out_path is not None and not args.puzzle_id and out_path.exists():
        for ln in out_path.read_text().splitlines():
            if ln.strip().startswith("{"):
                d = json.loads(ln)
                if d.get("solved") and d.get("sequence"):
                    already.add(str(d["puzzle_id"]))

    def relay_one(row: Dict[str, Any], budget_s: float, seed_override: Optional[str] = None) -> Dict[str, Any]:
        pid = str(row["puzzle_id"])
        stratum = meta.get(pid, {}).get("stratum", "")
        t0 = time.monotonic()
        deadline = t0 + budget_s
        srec = seeds_db.get(pid, {})
        seed_pool: List[str] = []
        if seed_override:
            seed_pool.append(seed_override)
        for k in ("best_feas_seq", "best_near_seq"):
            if srec.get(k) and srec[k] not in seed_pool:
                seed_pool.append(srec[k])

        best_res: Dict[str, Any] = {"puzzle_id": pid, "folder": row["folder"], "solved": False, "sequence": None, "bp": None, "gap": None, "solver": "none"}
        tried_polish = set()
        tried_donor = set()

        def try_record(sq: Optional[str], solver_tag: str, rep_bp: Any = None, rep_gap: Any = None, rep_solved: bool = False) -> bool:
            nonlocal best_res
            if not sq:
                return False
            jv = judge_verify(row, sq) if rep_solved else None
            if rep_solved and jv and jv["solved"]:
                best_res = {"puzzle_id": pid, "folder": row["folder"], "stratum": stratum, "solved": True,
                            "sequence": sq, "bp": 0, "gap": 0.0, "solver": solver_tag,
                            "seconds": round(time.monotonic() - t0, 2), "stage": args.mode}
                return True
            if sq not in seed_pool:
                seed_pool.insert(0, sq)
            if rep_bp is not None:
                gp = float(rep_gap) if rep_gap is not None else 999.0
                cur_k = (int(best_res["bp"]), float(best_res["gap"])) if best_res["bp"] is not None else (999, 999.0)
                if (int(rep_bp), gp) < cur_k:
                    best_res.update({"sequence": sq, "bp": int(rep_bp), "gap": gp, "solver": solver_tag})
            return False

        if args.mode == "p1_handoff":
            p1_list = [
                ("p1_16648752_agent_g02.py", 40, args.seed + 1),
                ("p1_16648752_agent_g02.py", 40, args.seed + 2),
                ("p1_16531553_agent_g01.py", 35, args.seed + 1),
                ("p1_13532337_agent_g01.py", 35, args.seed + 1),
                ("p1_1597352_agent_g01.py", 35, args.seed + 1),
                ("p1_16538889_agent_g01.py", 35, args.seed + 1),
                ("p1_16646614_agent_g01.py", 35, args.seed + 1),
            ]
            for sn, dur, sd in p1_list:
                rem = deadline - time.monotonic()
                if rem < 8.0:
                    break
                d = run_p1(csv_path, row, sn, min(dur, rem), sd)
                sq = d.get("seq")
                if try_record(sq, f"{sn}:s{sd}", d.get("bp"), d.get("gap"), bool(d.get("solved"))):
                    return best_res
                if sq and d.get("bp") is not None and int(d["bp"]) <= 10 and sq not in tried_polish:
                    tried_polish.add(sq)
                    rp = run_rnanvil_polish(row, sq, seconds=min(15.0, max(5.0, deadline - time.monotonic())), seed=sd)
                    if try_record(rp.get("seq"), f"{sn}:s{sd}+rnanvil", rp.get("bp"), rp.get("gap"), bool(rp.get("solved"))):
                        return best_res
                    if rp.get("seq") and rp.get("bp") is not None and int(rp["bp"]) <= 6 and rp["seq"] not in tried_donor:
                        tried_donor.add(rp["seq"])
                        dp = run_donor_probe(row, rp["seq"], max_evals=300, rng_seed=sd)
                        if try_record(dp.get("seq"), f"{sn}:s{sd}+rnanvil+donor", dp.get("bp"), dp.get("gap"), bool(dp.get("solved"))):
                            return best_res
            return best_res

        # Default "relay" / "single" mode
        # Step 1: Donor swap + rnanvil polish on seed_pool[0]
        if seed_pool and deadline - time.monotonic() > 6.0:
            s0 = seed_pool[0]
            dp = run_donor_probe(row, s0, max_evals=450, rng_seed=args.seed)
            tried_donor.add(s0)
            if try_record(dp.get("seq"), "donor_swap", dp.get("bp"), dp.get("gap"), bool(dp.get("solved"))):
                return best_res
            for cand in [dp.get("seq")] + [x["seq"] for x in (dp.get("top") or [])[:2]]:
                if not cand or cand in tried_polish or deadline - time.monotonic() < 5.0:
                    continue
                if stratum == "aptamer_1s":
                    break
                tried_polish.add(cand)
                rp = run_rnanvil_polish(row, cand, seconds=min(15.0, deadline - time.monotonic()), seed=args.seed)
                if try_record(rp.get("seq"), "donor_swap+rnanvil", rp.get("bp"), rp.get("gap"), bool(rp.get("solved"))):
                    return best_res

        # Step 2: Alternating warm solvers -> donor_swap -> rnanvil polish
        plan = [
            ("solver_d_warm", 45, args.seed + 1),
            ("solver_c_warm", 45, args.seed + 1),
            ("p99_quota", 40, args.seed + 1),
            ("p97_quota", 35, args.seed + 1),
            ("solver_d_warm", 50, args.seed + 2),
        ]
        for slv, dur, sd in plan:
            rem = deadline - time.monotonic()
            if rem < 10.0:
                break
            iseq = seed_pool[0] if seed_pool else None
            ex = seed_pool[1:6]
            d = run_repro(csv_path, row, slv, min(dur, rem), sd, iseq, ex)
            sq = d.get("seq")
            if try_record(sq, f"{slv}:s{sd}", d.get("bp"), d.get("gap"), bool(d.get("solved"))):
                return best_res
            # Feed improved seed through donor_swap -> rnanvil_polish -> quick solver_d_warm!
            cands_next = []
            if sq and sq not in tried_donor and d.get("bp") is not None and int(d["bp"]) <= 10:
                tried_donor.add(sq)
                dp = run_donor_probe(row, sq, max_evals=450, rng_seed=sd)
                if try_record(dp.get("seq"), f"{slv}:s{sd}+donor", dp.get("bp"), dp.get("gap"), bool(dp.get("solved"))):
                    return best_res
                if dp.get("seq"):
                    cands_next.append(dp["seq"])
                for x in (dp.get("top") or [])[:1]:
                    if x.get("seq") and x["seq"] not in cands_next:
                        cands_next.append(x["seq"])
            if sq and sq not in cands_next:
                cands_next.append(sq)
            for cs in cands_next[:2]:
                if cs in tried_polish or stratum == "aptamer_1s" or deadline - time.monotonic() < 6.0:
                    continue
                tried_polish.add(cs)
                rp = run_rnanvil_polish(row, cs, seconds=min(16.0, deadline - time.monotonic()), seed=sd)
                if try_record(rp.get("seq"), f"{slv}:s{sd}+rnanvil", rp.get("bp"), rp.get("gap"), bool(rp.get("solved"))):
                    return best_res
                if rp.get("seq") and rp.get("seq") not in tried_donor and rp.get("bp") is not None and int(rp["bp"]) <= 3:
                    tried_donor.add(rp["seq"])
                    dp2 = run_donor_probe(row, rp["seq"], max_evals=300, rng_seed=sd + 10)
                    if try_record(dp2.get("seq"), f"{slv}:s{sd}+rnanvil+donor", dp2.get("bp"), dp2.get("gap"), bool(dp2.get("solved"))):
                        return best_res
        best_res["seconds"] = round(time.monotonic() - t0, 2)
        return best_res

    if args.puzzle_id:
        row = rows[str(args.puzzle_id)]
        res = relay_one(row, args.seconds, args.init_seq)
        print(json.dumps(res) if args.json else "@@RESULT@@" + json.dumps(res), flush=True)
        return 0

    want = set(args.ids.split(",")) if args.ids else None
    todo = [r for pid, r in rows.items() if (not want or pid in want) and pid not in already]
    # Prioritize nc50_v1 and bp<=7
    todo.sort(key=lambda r: (
        0 if meta.get(r["puzzle_id"], {}).get("stratum") == "nc50_v1" else 1,
        meta.get(r["puzzle_id"], {}).get("bp", 99),
        meta.get(r["puzzle_id"], {}).get("gap", 99),
        len(r["structure"]),
    ))
    workers = max(1, min(2, args.workers))
    print(f"=== Relay mode={args.mode} | {len(todo)} unsolved | {len(already)} already solved | workers={workers} | budget={args.seconds}s/puzzle ===", flush=True)
    lock = threading.Lock()
    wins = 0

    def run_item(row: Dict[str, Any]) -> None:
        nonlocal wins
        res = relay_one(row, args.seconds)
        with lock:
            with log_path.open("a") as fh:
                fh.write(json.dumps(res) + "\n")
            if res.get("solved"):
                wins += 1
                with out_path.open("a") as fh:
                    fh.write(json.dumps(res) + "\n")
            tag = "SOLVED!" if res.get("solved") else "miss"
            print(f"[{args.mode}] {res['puzzle_id']:>8} {res.get('stratum',''):20s} {res.get('solver','?'):30s} {tag:8s} bp={str(res.get('bp')):>4} gap={str(res.get('gap')):>6} t={res.get('seconds')}s", flush=True)

    t0 = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(run_item, todo))
    print(f"=== Relay {args.mode} done in {time.monotonic()-t0:.1f}s | +{wins} new | total={len(already)+wins}/40 ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
