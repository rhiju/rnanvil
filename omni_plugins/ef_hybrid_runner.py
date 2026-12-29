#!/usr/bin/env python3
"""ef_hybrid_runner.py: Sherlock-portable EternaFold hybrid solver & near-miss handoff.

1. Runs autokit_switch EternaFold specialists (ef_locked / ef_short / ef_long900) if
   installed, collecting ALL near-miss sequences (even bp > 0 or off-by-1 quotas!).
2. Hands all unique near-misses directly into our upgraded C++ rnanvil (`ENG_EF`)
   with `--init-seq s1,s2,... --polish-only` (triloop GC-closing lock, half-locked
   wobbles, extra-pair smasher, 3-cycle donor swaps, P1-P5 sweeps, verified by BOTH
   float64 viterbi_fold_exact AND external contrafold!).
3. If still unsolved and budget remains, escalates to full C++ rnanvil SA+u1 seeded
   with the best near-misses.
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
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
CSV_FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]


def _first_existing(*cands: str) -> str:
    for c in cands:
        if c and os.path.exists(c):
            return c
    return cands[0] if cands else ""


def detect_env() -> Dict[str, str]:
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    rn_root = str(HERE.parent) if HERE.name == "omni_plugins" else str(HERE)
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{rn_root}/engines",
        f"{ghome}/rhiju/rnanvil/engines" if ghome else "",
        f"{home}/src/eterna_engines" if home else "",
    ))
    sw_kit = os.environ.get("SWITCH_KIT_DIR", _first_existing(
        f"{rn_root}/autokit_switch/kit",
        f"{ghome}/rhiju/rnanvil/autokit_switch/kit" if ghome else "",
        f"{home}/src/autokit_switch/kit" if home else "",
    ))
    sw_lib = os.environ.get("SWITCH_LIB_DIR", _first_existing(
        f"{rn_root}/autokit_switch/library",
        f"{ghome}/rhiju/rnanvil/autokit_switch/library" if ghome else "",
        f"{home}/src/autokit_switch/library" if home else "",
    ))
    inv_py = os.environ.get("INV_RNA_PY", _first_existing(
        f"{ghome}/rhiju/eterna_hard_autokit/external/venv/bin/python" if ghome else "",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/venv/bin/python" if home else "",
        sys.executable,
    ))
    cfbin = os.environ.get("RNANVIL_CFBIN", _first_existing(
        f"{eng_dir}/contrafold" if eng_dir else "",
        f"{home}/src/eterna_engines/EternaFold/src/contrafold" if home else "",
    ))
    efpar = os.environ.get("RNANVIL_EFPARAMS", _first_existing(
        f"{eng_dir}/EternaFoldParams.v1" if eng_dir else "",
        f"{home}/src/eterna_engines/EternaFold/parameters/EternaFoldParams.v1" if home else "",
    ))
    libv1 = os.environ.get("RNANVIL_LIBV1", _first_existing(
        f"{eng_dir}/libRNA_eterna.so" if eng_dir else "",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so" if home else "",
    ))
    rn_bin = _first_existing(os.environ.get("RNANVIL_BIN", ""), f"{rn_root}/rnanvil", os.environ.get("RNANVIL_BIN_P3", ""), f"{ghome}/rhiju/rnanvil/rnanvil" if ghome else "")
    return {
        "RNANVIL_BIN": rn_bin,
        "SWITCH_KIT_DIR": sw_kit,
        "SWITCH_LIB_DIR": sw_lib,
        "INV_RNA_PY": inv_py,
        "ETERNAFOLD": cfbin,
        "ETERNAFOLD_PARAMS": efpar,
        "RNANVIL_CFBIN": cfbin,
        "RNANVIL_EFPARAMS": efpar,
        "SWITCH_LIBRNA": libv1,
        "RNANVIL_LIBV1": libv1,
    }


def _collect_ef_kit_seeds(row: dict, cfg: Dict[str, str], budget_s: float, seed: int) -> Tuple[List[str], Optional[dict]]:
    kit_dir = cfg["SWITCH_KIT_DIR"]
    lib_dir = cfg["SWITCH_LIB_DIR"]
    runner = os.path.join(kit_dir, "runner.py")
    if budget_s <= 2.0 or not os.path.isfile(runner):
        return [], None
    L = len(row["structure"])
    has_locks = "x" in (row.get("locks") or "")
    if L > 800:
        names = ["ef_long900_16664185_g01.py", "ef_short_16649417_g01.py"]
    elif has_locks:
        names = ["ef_long900_16664185_g01.py", "ef_locked_16664488_g01.py", "ef_short_16649417_g01.py"]
    elif L <= 350:
        names = ["ef_short_16649417_g01.py", "ef_long900_16664185_g01.py"]
    else:
        names = ["ef_long900_16664185_g01.py", "ef_short_16649417_g01.py"]
    if L >= 500 and len(names) > 2:
        names = names[:2]  # don't starve ef_long900 across 3 specialists on long RNAs!
    solvers = [os.path.join(lib_dir, s) for s in names if os.path.isfile(os.path.join(lib_dir, s))]
    if not solvers:
        return [], None

    t0 = time.perf_counter()
    deadline = t0 + budget_s
    seeds: List[Tuple[int, float, str, str]] = []  # (bp, gap, name, seq)
    seen_s = set()
    py = cfg["INV_RNA_PY"]
    with tempfile.TemporaryDirectory(prefix="ef_hyb_") as td:
        pcsv = os.path.join(td, "p.csv")
        with open(pcsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
            w.writeheader()
            w.writerow({k: row.get(k, "") for k in CSV_FIELDS})
        env = dict(os.environ)
        env.update(cfg)
        env["SWITCH_PUZZLES"] = pcsv
        for idx, sp in enumerate(solvers):
            rem = deadline - time.perf_counter()
            if rem <= 2.0:
                break
            frac = 0.65 if (len(solvers) > 1 and idx == 0) else (0.65 if idx < len(solvers) - 1 else 1.0)
            use_s = max(2, int(min(rem, max(4.0, rem * frac))))
            try:
                p = subprocess.run(
                    [py, runner, sp, str(row["puzzle_id"]), str(use_s), str(seed)],
                    env=env, cwd=kit_dir, capture_output=True, text=True, timeout=use_s + 45,
                )
                for ln in reversed(p.stdout.splitlines()):
                    if ln.strip().startswith("{"):
                        d = json.loads(ln.strip())
                        sq = (d.get("seq") or "").strip().upper()
                        bp = int(d["bp"]) if d.get("bp") is not None else 10**8
                        gap = float(d["gap"]) if d.get("gap") is not None else 1e8
                        if sq and len(sq) == L and not (set(sq) - set("ACGU")):
                            if sq not in seen_s:
                                seen_s.add(sq)
                                seeds.append((bp, gap, os.path.basename(sp), sq))
                            if d.get("solved"):
                                return [sq], {"solver": os.path.basename(sp), "seq": sq, "bp": 0, "gap": 0.0, "claimed": True}
                        break
            except Exception:
                continue
    seeds.sort(key=lambda x: (x[0], x[1]))
    return [x[3] for x in seeds], None


def solve_ef_hybrid(row: dict, cfg: Dict[str, str], seconds: float = 90.0, ef_kit_s: float = 30.0, seed: int = 0, init_seeds: Optional[List[str]] = None, inv_ef_s: float = 55.0) -> dict:
    t0 = time.perf_counter()
    pid = str(row["puzzle_id"])
    L = len(row["structure"])
    seeds: List[str] = []
    for s in (init_seeds or []):
        su = (s or "").strip().upper()
        if su and len(su) == L and not (set(su) - set("ACGU")) and su not in seeds:
            seeds.append(su)

    env = dict(os.environ)
    env.update(cfg)
    rn_bin = cfg["RNANVIL_BIN"]
    py = cfg["INV_RNA_PY"]
    run_inv_ef = str(HERE / "run_inv_efold.py")
    best: Optional[dict] = None

    # Stage 1 (NEW in Pass-4): Native EternaFold inv_rna + p100b/p99 via libefold_fast.so!
    # Certified strictly by external contrafold inside run_inv_efold.py (FP=0!).
    has_libef = False
    try:
        if str(HERE) not in sys.path:
            sys.path.insert(0, str(HERE))
        import ef_backend as _efb
        has_libef = bool(_efb.resolve_libefold())
    except Exception:
        has_libef = (HERE / "libefold_fast.so").is_file() or os.path.isfile(os.environ.get("RNANVIL_LIBEF", ""))
    if inv_ef_s > 0.0 and os.path.isfile(run_inv_ef) and has_libef:
        inv_budget = min(inv_ef_s, seconds * (0.70 if seeds else 0.55))
        if inv_budget >= 6.0:
            solvers = "p100b,solver_c,solver_e,solver_d,solver_a,p99" if L <= 650 else "solver_e,solver_c,p100b,solver_d"
            per_s = 12.0 if L <= 450 else 18.0
            with tempfile.TemporaryDirectory(prefix=f"ef_inv_{pid}_") as td:
                pcsv = os.path.join(td, "p.csv")
                out_inv = os.path.join(td, "inv.jsonl")
                with open(pcsv, "w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
                    w.writeheader()
                    w.writerow({k: row.get(k, "") for k in CSV_FIELDS})
                cmd = [py, run_inv_ef, "--csv", pcsv, "--puzzle-id", pid,
                       "--solvers", solvers, "--per-solver-s", f"{per_s:.1f}",
                       "--seconds", f"{inv_budget:.1f}", "--jobs", "1",
                       "--seed", str(seed), "--out", out_inv]
                if seeds:
                    sjson = os.path.join(td, "seeds.json")
                    Path(sjson).write_text(json.dumps({pid: {"best_feas_seq": seeds[0], "best_near_seq": seeds[-1]}}))
                    cmd += ["--seeds-json", sjson]
                try:
                    subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=int(inv_budget) + 60)
                    if os.path.isfile(out_inv):
                        for ln in Path(out_inv).read_text().splitlines():
                            if ln.strip().startswith("{"):
                                d = json.loads(ln)
                                d["elapsed_s"] = round(time.perf_counter() - t0, 3)
                                d["n_seeds"] = len(seeds)
                                if d.get("solved"):
                                    return d
                                sq_b = (d.get("sequence") or "").strip().upper()
                                if sq_b and len(sq_b) == L and sq_b not in seeds:
                                    seeds.insert(0, sq_b)
                                for tf in d.get("top_feasible") or []:
                                    tfs = (tf.get("seq") or "").strip().upper()
                                    if tfs and len(tfs) == L and tfs not in seeds:
                                        seeds.append(tfs)
                                best = d
                except Exception:
                    pass

    # Stage 2: Optional autokit_switch EternaFold specialists (collect extra near-misses if time remains)
    rem_now = seconds - (time.perf_counter() - t0)
    use_kit = min(ef_kit_s, rem_now * 0.45) if (ef_kit_s > 0 and rem_now > 12.0 and (not best or best.get("bp", 99) > 3)) else 0.0
    kit_seeds, direct = _collect_ef_kit_seeds(row, cfg, use_kit, seed) if use_kit > 2.0 else ([], None)
    for ks in kit_seeds:
        if ks not in seeds:
            seeds.append(ks)

    with tempfile.TemporaryDirectory(prefix=f"ef_rn_{pid}_") as td:
        pcsv = os.path.join(td, "p.csv")
        with open(pcsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
            w.writeheader()
            w.writerow({k: row.get(k, "") for k in CSV_FIELDS})

        # Verify direct ef_kit solve strictly via rnanvil --eval-only (external contrafold!)
        if direct is not None and rn_bin and os.path.isfile(rn_bin):
            p = subprocess.run(
                [rn_bin, "--csv", pcsv, "--ids", pid, "--eval-only", "--seq", direct["seq"]],
                env=env, capture_output=True, text=True, timeout=120,
            )
            for ln in reversed(p.stdout.splitlines()):
                if ln.strip().startswith("{"):
                    ev = json.loads(ln.strip())
                    if ev.get("solved"):
                        return {
                            "puzzle_id": pid, "title": row.get("title", pid), "folder": "EternaFold",
                            "length": L, "solved": True, "sequence": direct["seq"], "bp": 0, "gap": 0.0,
                            "reasons": [], "elapsed_s": round(time.perf_counter() - t0, 3),
                            "solver": f"ef_kit:{direct['solver']}", "stage": f"ef_kit:{direct['solver']}", "n_seeds": len(seeds),
                        }
                    break

        # Hand off near-misses directly to C++ rnanvil ENG_EF --init-seq --polish-only!
        if seeds and rn_bin and os.path.isfile(rn_bin):
            rem = max(5.0, seconds - (time.perf_counter() - t0))
            pol_s = max(5.0, min(rem, rem * 0.55 if rem > 25.0 else rem))
            out_pol = os.path.join(td, "pol.jsonl")
            subprocess.run(
                [rn_bin, "--csv", pcsv, "--ids", pid,
                 "--init-seq", ",".join(seeds[:4]), "--polish-only",
                 "--seconds", f"{pol_s:.1f}", "--jobs", "1", "--threads", "1",
                 "--seed", str(seed), "--out", out_pol],
                env=env, capture_output=True, text=True, timeout=int(pol_s) + 90,
            )
            if os.path.isfile(out_pol):
                for ln in Path(out_pol).read_text().splitlines():
                    if ln.strip().startswith("{"):
                        d = json.loads(ln.strip())
                        d["n_seeds"] = len(seeds)
                        d["elapsed_s"] = round(time.perf_counter() - t0, 3)
                        if d.get("solved"):
                            d["stage"] = f"ef_handoff_{d.get('stage', '')}"
                            d["solver"] = d.get("solver") or d["stage"]
                            return d
                        if best is None or (d.get("bp", 10**9), d.get("gap", 1e9)) < (best.get("bp", 10**9), best.get("gap", 1e9)):
                            best = d

        # If time remains, run full C++ rnanvil SA+u1 seeded with the best near-miss!
        rem = seconds - (time.perf_counter() - t0)
        if rem > 4.0 and rn_bin and os.path.isfile(rn_bin):
            out_sa = os.path.join(td, "sa.jsonl")
            cmd = [rn_bin, "--csv", pcsv, "--ids", pid,
                   "--seconds", f"{rem:.1f}", "--jobs", "1", "--threads", "1",
                   "--seed", str(seed), "--out", out_sa]
            if best and best.get("sequence"):
                cmd += ["--init-seq", best["sequence"]]
            elif seeds:
                cmd += ["--init-seq", ",".join(seeds[:3])]
            subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=int(rem) + 90)
            if os.path.isfile(out_sa):
                for ln in Path(out_sa).read_text().splitlines():
                    if ln.strip().startswith("{"):
                        d = json.loads(ln.strip())
                        d["n_seeds"] = len(seeds)
                        d["elapsed_s"] = round(time.perf_counter() - t0, 3)
                        if d.get("solved"):
                            return d
                        if best is None or (d.get("bp", 10**9), d.get("gap", 1e9)) < (best.get("bp", 10**9), best.get("gap", 1e9)):
                            best = d

        if best is not None:
            return best
        return {
            "puzzle_id": pid, "title": row.get("title", pid), "folder": "EternaFold",
            "length": L, "solved": False, "sequence": "", "bp": 999999, "gap": 999999.0,
            "reasons": ["no_output"], "elapsed_s": round(time.perf_counter() - t0, 3),
            "solver": "none", "stage": "none", "n_seeds": len(seeds),
        }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", default="")
    ap.add_argument("--ids", default="")
    ap.add_argument("--seconds", type=float, default=90.0)
    ap.add_argument("--ef-kit-s", type=float, default=30.0)
    ap.add_argument("--inv-ef-s", type=float, default=55.0)
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    cfg = detect_env()
    if not cfg.get("RNANVIL_BIN") or not os.path.isfile(cfg["RNANVIL_BIN"]):
        for alt in (str(HERE.parent / "rnanvil"), str(HERE.parents[1] / "rnanvil") if len(HERE.parents) >= 2 else ""):
            if alt and os.path.isfile(alt):
                cfg["RNANVIL_BIN"] = alt
                break
    seeds_map = json.load(open(args.seeds_json)) if args.seeds_json and os.path.isfile(args.seeds_json) else {}
    cli_inits = [s.strip().upper() for s in args.init_seq.split(",") if s.strip()]
    rows = list(csv.DictReader(open(args.csv)))
    if args.puzzle_id:
        rows = [r for r in rows if str(r["puzzle_id"]) == str(args.puzzle_id)]
    elif args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if str(r["puzzle_id"]) in want]
    if not rows:
        print("No matching puzzles", file=sys.stderr)
        return 1

    out_fh = open(args.out, "w") if args.out else None
    solved = 0
    for idx, r in enumerate(rows, 1):
        se = seeds_map.get(str(r["puzzle_id"])) or {}
        init_list = list(cli_inits) + [se[k] for k in ("best_feas_seq", "best_near_seq") if se.get(k) and se[k] not in cli_inits]
        rec = solve_ef_hybrid(r, cfg, seconds=args.seconds, ef_kit_s=args.ef_kit_s, seed=args.seed, init_seeds=init_list, inv_ef_s=args.inv_ef_s)
        if rec.get("solved"):
            solved += 1
        if out_fh:
            out_fh.write(json.dumps(rec) + "\n")
            out_fh.flush()
        if args.json:
            print(json.dumps(rec), flush=True)
        else:
            st = "SOLVED" if rec.get("solved") else "MISS  "
            print(f"[{idx:2d}/{len(rows)}] [{st}] {rec['puzzle_id']:>8s} L={rec['length']:4d} bp={rec['bp']:3d} gap={rec['gap']:6.3f} seeds={rec.get('n_seeds',0)} {rec['elapsed_s']:5.1f}s {rec.get('stage','')} {rec.get('reasons',[])[:1]}", flush=True)
    if out_fh:
        out_fh.close()
    if not args.json:
        print(f"DONE: {solved}/{len(rows)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
