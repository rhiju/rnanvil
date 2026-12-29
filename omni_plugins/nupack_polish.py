#!/usr/bin/env python3
"""Sherlock-portable NuPACK 3.0.6 nested polisher & Vienna2-surrogate driver (`nupack_polish.py`).

Uses Amit Kohli's `inv_rna` solvers natively on ViennaRNA 2.1.9 (`run_inv_vienna2.py`,
8x-31x faster than NuPACK) with exact NUPACK exterior/multiloop half-locked G/U->C/A
locking, then feeds every feasible / near-miss seed into C++ `rnanvil --init-seq --polish-only`
for exact NUPACK 3.0.6 repair (ext/ML no-GU, half-locked wobbles, quotas, CONSECUTIVE_*)
and `np_energy`-screened P1-P5 motif polishing.

CLI (matching rnanvil_omni.py plugin conventions):
  nupack_polish.py --csv FILE --puzzle-id PID [--init-seq SEQ] [--seconds 60]
                   [--seed 0] [--rnanvil-bin PATH] [--json]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CSV_FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return candidates[0] if candidates else ""


def detect_cfg(rnanvil_bin_override: str = "") -> dict[str, str]:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    base_root = str(HERE.parent) if HERE.name == "omni_plugins" else str(HERE.parents[1])
    rn_root = _first_existing(base_root, f"{ghome}/rhiju/rnanvil", str(HERE))
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{rn_root}/engines", f"{ghome}/rhiju/rnanvil/engines", f"{home}/src/eterna_engines",
    ))
    rn_bin = rnanvil_bin_override or _first_existing(
        os.environ.get("RNANVIL_BIN", ""),
        f"{rn_root}/rnanvil",
        str(HERE / "rnanvil"),
    )
    inv_v2_py = os.environ.get("RNANVIL_INV_V2_RUNNER", _first_existing(
        str(HERE / "run_inv_vienna2.py"),
        f"{rn_root}/omni_plugins/run_inv_vienna2.py",
        f"{ghome}/rhiju/rnanvil/omni_plugins/run_inv_vienna2.py",
    ))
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
        "INV_V2_RUNNER": inv_v2_py,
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


def _pair_table(st: str) -> list[int]:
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


def compute_ext_ml_mask(st: str) -> list[bool]:
    """Exact NUPACK 3.0.6 (#define MATCH_PF) exterior/multiloop no-GU pair mask."""
    n = len(st)
    mask = [False] * n
    if any(c not in ".()" for c in st):
        return mask
    pt = _pair_table(st)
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
    for i in range(n):
        j = pt[i]
        if j > i:
            p = parent[i]
            if p < 0 or n_child[i] >= 2 or (p >= 0 and n_child[p] >= 2):
                mask[i] = True
                mask[j] = True
    return mask


def build_v2_inv_rules(row: dict) -> dict:
    st = row["structure"]
    n = len(st)
    raw = (row.get("constraints") or "").strip()
    max_gc = min_gu = min_au = None
    max_consec = {}
    if raw:
        toks = [t.strip() for t in raw.split(",") if t.strip()]
        for i in range(0, len(toks) - 1, 2):
            k, v = toks[i], toks[i + 1]
            try:
                iv = int(v)
            except Exception:
                continue
            if k == "GC":
                max_gc = iv
            elif k == "GU":
                min_gu = iv
            elif k == "AU":
                min_au = iv
            elif k.startswith("CONSECUTIVE_") and len(k) == 13:
                max_consec[k[-1]] = iv

    locks_s = row.get("locks") or ""
    begin_s = (row.get("begin_sequence") or "").upper().replace("T", "U")
    locks = list(locks_s) if len(locks_s) == n else ["o"] * n
    begin = list(begin_s) if len(begin_s) == n else ["A"] * n
    # Exact NUPACK rule: lock free partner of half-locked ext/ML G->C and U->A!
    ext_ml = compute_ext_ml_mask(st)
    if any(ext_ml):
        pt = _pair_table(st)
        for i in range(n):
            j = pt[i]
            if j > i and (ext_ml[i] or ext_ml[j]) and (locks[i] == "x") != (locks[j] == "x"):
                li = i if locks[i] == "x" else j
                fp = j if locks[i] == "x" else i
                if begin[li] == "G":
                    locks[fp] = "x"
                    begin[fp] = "C"
                elif begin[li] == "U":
                    locks[fp] = "x"
                    begin[fp] = "A"
    has_locks = "x" in locks
    return {
        "structure": st,
        "max_gc_pairs": max_gc,
        "min_gu_pairs": min_gu,
        "min_au_pairs": min_au,
        "locks": "".join(locks) if has_locks else None,
        "begin_sequence": "".join(begin) if has_locks else None,
        "max_consecutive": max_consec or None,
    }


def _env(cfg: dict[str, str]) -> dict[str, str]:
    env = dict(os.environ)
    env.update(cfg)
    return env


def run_inv_v2_once(cfg: dict[str, str], row: dict, solver: str, seconds: float, seed: int) -> dict:
    spec = {
        "target": row["structure"],
        "solver": solver,
        "seconds": float(max(2.0, seconds)),
        "seed": int(seed),
        "cores": 1,
        "rules": build_v2_inv_rules(row),
    }
    cmd = [cfg["INV_RNA_PY"], cfg["INV_V2_RUNNER"], cfg["INV_RNA_WORK"], json.dumps(spec)]
    try:
        p = subprocess.run(cmd, env=_env(cfg), cwd=cfg["INV_RNA_WORK"],
                           capture_output=True, text=True, timeout=int(seconds) + 45)
        for ln in reversed(p.stdout.splitlines()):
            if ln.startswith("@@RESULT@@"):
                return json.loads(ln[len("@@RESULT@@"):])
        return {"solved": False, "seq": None, "error": (p.stderr or p.stdout)[-200:]}
    except Exception as e:
        return {"solved": False, "seq": None, "error": str(e)}


def run_rnanvil_polish(cfg: dict[str, str], pcsv: Path, pid: str, seq: str,
                       seconds: float, seed: int, polish_only: bool = True) -> dict:
    cmd = [
        cfg["RNANVIL_BIN"], "--csv", str(pcsv), "--ids", pid,
        "--seconds", str(max(2.0, seconds)), "--threads", "1", "--seed", str(seed),
    ]
    if seq:
        cmd += ["--init-seq", seq]
    if polish_only:
        cmd += ["--polish-only"]
    try:
        p = subprocess.run(cmd, env=_env(cfg), capture_output=True, text=True, timeout=int(seconds) + 60)
        for ln in reversed(p.stdout.splitlines()):
            if ln.strip().startswith("{"):
                return json.loads(ln.strip())
        return {"solved": False, "bp": 999999, "gap": 999999.0, "reasons": [(p.stderr or p.stdout)[-200:]], "sequence": ""}
    except Exception as e:
        return {"solved": False, "bp": 999999, "gap": 999999.0, "reasons": [str(e)], "sequence": ""}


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
    p = subprocess.run(
        [cfg["INV_RNA_PY"], "-c", JUDGE_SCRIPT, cfg["SWITCH_KIT_DIR"], json.dumps(row), seq],
        env=_env(cfg), capture_output=True, text=True, timeout=90,
    )
    for ln in reversed(p.stdout.splitlines()):
        if ln.startswith("@@JUDGE@@"):
            d = json.loads(ln[len("@@JUDGE@@"):])
            return bool(d["solved"]), int(d["bp"]), float(d["gap"]), list(d["reasons"])
    return False, 999999, 999999.0, ["no judge output"]


def solve_puzzle(row: dict, cfg: dict[str, str], seconds: float, seed: int, init_seq: str = "") -> dict:
    pid = str(row["puzzle_id"])
    t0 = time.time()
    deadline = t0 + seconds
    L = len(row["structure"])
    best = {"puzzle_id": pid, "solved": False, "bp": 999999, "gap": 999999.0,
            "stage": "", "reasons": [], "sequence": "", "elapsed_s": 0.0}

    def consider(d: dict, stage_tag: str) -> bool:
        nonlocal best
        seq = (d.get("sequence") or "").strip().upper()
        bp = d.get("bp")
        gap = d.get("gap")
        if bp is not None and (int(bp), float(gap or 0.0)) < (int(best["bp"]), float(best["gap"])):
            best = {
                "puzzle_id": pid, "solved": False, "bp": int(bp), "gap": float(gap or 0.0),
                "stage": stage_tag, "reasons": list(d.get("reasons") or []), "sequence": seq,
                "elapsed_s": round(time.time() - t0, 3),
            }
        if d.get("solved") and seq:
            ok, vbp, vgap, vrs = judge_verify(cfg, row, seq)
            if ok:
                best = {
                    "puzzle_id": pid, "solved": True, "bp": 0, "gap": 0.0,
                    "stage": stage_tag, "reasons": [], "sequence": seq,
                    "elapsed_s": round(time.time() - t0, 3),
                }
                return True
        return False

    with tempfile.TemporaryDirectory(prefix=f"nppol_{pid}_") as td:
        pcsv = Path(td) / "p.csv"
        with pcsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
            w.writeheader()
            w.writerow({k: row.get(k, "") for k in CSV_FIELDS})

        seen_seeds: set[str] = set()
        if init_seq:
            init_seq = init_seq.strip().upper().replace("T", "U")
            seen_seeds.add(init_seq)
            pol_s = max(5.0, min(deadline - time.time(), seconds * 0.6))
            d = run_rnanvil_polish(cfg, pcsv, pid, init_seq, pol_s, seed, polish_only=True)
            if consider(d, f"np_init:{d.get('stage','')}"):
                return best

        # Primary for L < 320: run Amit Kohli's `inv_rna` solver_c / solver_a NATIVELY on NuPACK 3.0.6
        # (exact ext/ML +200,000 GU rule; solved 9586977 in 17.3s and 13374850 in 19.7s!)
        inv_np_py = _first_existing(str(HERE / "run_inv_nupack.py"), os.environ.get("RNANVIL_INV_NP_RUNNER", ""))
        if inv_np_py and os.path.exists(inv_np_py) and os.path.exists(cfg["INV_RNA_WORK"]) and L < 320 and deadline - time.time() >= 10.0:
            for idx, sol in enumerate(("solver_c", "solver_a")):
                rem = deadline - time.time()
                if rem < 8.0:
                    break
                use_s = min(35.0, rem * 0.55)
                spec = {
                    "target": row["structure"], "solver": sol, "seconds": float(use_s),
                    "seed": int(seed + idx), "cores": 1, "rules": build_v2_inv_rules(row),
                }
                try:
                    p = subprocess.run([cfg["INV_RNA_PY"], inv_np_py, cfg["INV_RNA_WORK"], json.dumps(spec)],
                                       env=_env(cfg), cwd=cfg["INV_RNA_WORK"], capture_output=True, text=True,
                                       timeout=int(use_s) + 45)
                    v = {}
                    for ln in reversed(p.stdout.splitlines()):
                        if ln.startswith("@@RESULT@@"):
                            v = json.loads(ln[len("@@RESULT@@"):]); break
                except Exception:
                    v = {}
                vseq = (v.get("seq") or "").strip().upper().replace("T", "U")
                if not vseq or vseq in seen_seeds:
                    continue
                seen_seeds.add(vseq)
                ok, vbp, vgap, vrs = judge_verify(cfg, row, vseq)
                if ok:
                    return {
                        "puzzle_id": pid, "solved": True, "bp": 0, "gap": 0.0,
                        "stage": f"inv_np:{sol}", "reasons": [], "sequence": vseq,
                        "elapsed_s": round(time.time() - t0, 3),
                    }
                if (vbp, vgap) < (int(best["bp"]), float(best["gap"])):
                    best = {
                        "puzzle_id": pid, "solved": False, "bp": vbp, "gap": vgap,
                        "stage": f"inv_np:{sol}", "reasons": vrs, "sequence": vseq,
                        "elapsed_s": round(time.time() - t0, 3),
                    }
                if vbp <= 10 and deadline - time.time() >= 4.0:
                    d = run_rnanvil_polish(cfg, pcsv, pid, vseq, min(deadline - time.time(), 20.0), seed + idx, polish_only=True)
                    if consider(d, f"inv_np:{sol}->{d.get('stage','')}"):
                        return best

        # Remaining budget: full C++ NuPACK run (warm-started from best seen sequence!)
        rem = deadline - time.time()
        if rem >= 3.0:
            d = run_rnanvil_polish(cfg, pcsv, pid, best["sequence"], rem, seed + 100, polish_only=False)
            consider(d, f"np_full:{d.get('stage','')}")

    best["elapsed_s"] = round(time.time() - t0, 3)
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=0)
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

    res = solve_puzzle(row, cfg, args.seconds, args.seed, args.init_seq)
    if args.json:
        print(json.dumps(res), flush=True)
    else:
        print(f"{res['puzzle_id']} solved={res['solved']} bp={res['bp']} gap={res['gap']} stage={res['stage']} t={res['elapsed_s']}s")
    return 0 if res["solved"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
