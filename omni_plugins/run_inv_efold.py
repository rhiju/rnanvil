#!/usr/bin/env python3
"""Drop-in child-process & batch runner running `inv_rna` solvers (`solver_a`..`solver_e`)
plus `autokit_repro`'s `p99`/`p100b` natively on EternaFold via `libefold_fast.so`.

Runtime-monkeypatches `core._vienna` (handling `.__wrapped__`, `fold`, `energy`,
`loop_energies`, `inverse_fold`, `partition_full`, `raw_params`, `min_energy_sequences`,
and `core.oracle.term_positions`) ONLY inside this isolated process.
NEVER modifies `inv_rna/` or `autokit_repro/` on disk!
Every `bp==0` claim is certified by the external `contrafold` binary (`FP=0`).

Invocation modes:
  1. Single spec (mirroring run_inv_vienna2.py / run_inv_nupack.py):
       python run_inv_efold.py <inv_work> <spec_json>
       python run_inv_efold.py -c <ignored> <inv_work> <spec_json>
  2. Batch CSV mode:
       python run_inv_efold.py --csv dev40.csv --ids ... --solvers solver_d,solver_c,solver_a --seconds 30 --out out.jsonl
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import subprocess
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
DEFAULT_INV_WORK = os.path.expanduser("~/src/autokit/evolved_kits/inv_rna/external/work")
DEFAULT_P99 = os.path.expanduser("~/src/autokit_repro/runs/p99/best.py")
DEFAULT_P100B = os.path.expanduser("~/src/autokit_repro/runs/p100b/best.py")


def parse_constraints_to_inv_rules(row: dict) -> Optional[dict]:
    """Convert Eterna CSV row constraints+locks into `inv_rna` Validity dict (or None)."""
    target = row["structure"].strip()
    n = len(target)
    locks = (row.get("locks") or "").strip()
    begin = (row.get("begin_sequence") or "").strip().upper().replace("T", "U")
    has_locks = ("x" in locks) and len(locks) == n and len(begin) == n
    max_gc = min_gu = min_au = None
    max_consec: Dict[str, int] = {}
    raw = (row.get("constraints") or "").strip()
    if raw:
        toks = [t.strip() for t in raw.split(",") if t.strip()]
        for k, v in zip(toks[0::2], toks[1::2]):
            if k == "GC":
                max_gc = int(v) if max_gc is None else min(max_gc, int(v))
            elif k == "GU":
                min_gu = int(v) if min_gu is None else max(min_gu, int(v))
            elif k == "AU":
                min_au = int(v) if min_au is None else max(min_au, int(v))
            elif k.startswith("CONSECUTIVE_") and len(k) == 13:
                b = k[-1]
                iv = int(v)
                max_consec[b] = min(max_consec[b], iv) if b in max_consec else iv
    if not has_locks and max_gc is None and min_gu is None and min_au is None and not max_consec:
        return None
    return dict(
        structure=target,
        max_gc_pairs=max_gc,
        min_gu_pairs=min_gu,
        min_au_pairs=min_au,
        locks=locks if has_locks else ("o" * n),
        begin_sequence=begin if has_locks else ("A" * n),
        max_consecutive=max_consec or None,
    )


def install_efold_backend(
    inv_work: str,
    target_for_cert: Optional[str] = None,
    use_f32_search: bool = False,
    inject_start_seq: Optional[str] = None,
):
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    if inv_work not in sys.path:
        sys.path.insert(0, inv_work)
    solvers_dir = str(Path(inv_work) / "evolve_solvers")
    if solvers_dir not in sys.path:
        sys.path.insert(0, solvers_dir)

    import ef_backend
    vmod = ef_backend.make_efold_module(
        target_for_cert=target_for_cert,
        use_f32_search=use_f32_search,
    )

    # CRITICAL: register BEFORE importing `core` so core.evaluator binds vmod immediately!
    sys.modules["core._vienna"] = vmod

    import core
    core._vienna = vmod
    import core.evaluator as evaluator
    import core.api as api
    import core.oracle as oracle
    import core._mindp as mindp

    for mod_name, mod in list(sys.modules.items()):
        if mod is not None and (mod_name == "core" or mod_name.startswith("core.")):
            if hasattr(mod, "_vienna"):
                setattr(mod, "_vienna", vmod)

    oracle.term_positions = ef_backend.term_positions_ef

    orig_dp = vmod.min_energy_sequences
    used_inj = [False]

    def _dp_with_warmstart(target: str, fixed=None, k: int = 1, free_base: str = "A"):
        if inject_start_seq and not used_inj[0] and len(inject_start_seq) == len(target):
            used_inj[0] = True
            e0 = vmod.energy(inject_start_seq, target)
            if k <= 1:
                return [(inject_start_seq, e0)]
            rest = orig_dp(target, fixed=fixed, k=k - 1, free_base=free_base)
            return [(inject_start_seq, e0)] + [x for x in rest if x[0] != inject_start_seq]
        return orig_dp(target, fixed=fixed, k=k, free_base=free_base)

    mindp.min_energy_sequences = _dp_with_warmstart

    assert sys.modules["core._vienna"] is vmod
    assert core._vienna is vmod
    assert evaluator._vienna is vmod
    assert api._vienna is vmod
    assert oracle._vienna is vmod
    assert mindp._vienna is vmod
    return vmod


def _install_seed_capture(cap_feas: list, cap_infeas: list, max_keep: int = 8):
    import core.oracle as oracle_mod
    orig_record = oracle_mod.Oracle._record
    seen_f, seen_i = set(), set()

    def wrapped_record(self, r):
        if r.valid and r.seq:
            raw_bp = len(r.missing) + len(r.extra)
            if r.violations == 0 and raw_bp <= 10 and r.seq not in seen_f:
                seen_f.add(r.seq)
                cap_feas.append((raw_bp, float(r.gap), r.seq))
                cap_feas.sort(key=lambda x: (x[0], x[1]))
                if len(cap_feas) > max_keep * 2:
                    del cap_feas[max_keep * 2:]
            elif r.violations > 0 and raw_bp <= 3 and r.seq not in seen_i:
                seen_i.add(r.seq)
                cap_infeas.append((raw_bp, int(r.violations), float(r.gap), r.seq))
                cap_infeas.sort(key=lambda x: (x[0], x[1], x[2]))
                if len(cap_infeas) > max_keep * 2:
                    del cap_infeas[max_keep * 2:]
        return orig_record(self, r)

    oracle_mod.Oracle._record = wrapped_record


def _register_extra_solver(solver_name: str, runner_mod) -> Optional[str]:
    """Allow running autokit_repro's p99 / p100b / p97 / p100a / p94 via runtime loader (no disk edits!)."""
    repro_dir = os.environ.get("REPRO_RUNS_DIR", "")
    cands = [
        os.environ.get(f"AUTOKIT_{solver_name.upper()}", ""),
        os.path.join(repro_dir, solver_name, "best.py") if repro_dir else "",
        str(HERE / "repro_raw" / solver_name / "best.py"),
        os.path.expanduser(f"~/src/autokit_repro/runs/{solver_name}/best.py"),
    ]
    path = next((c for c in cands if c and os.path.isfile(c)), None)
    if not path:
        return None
    orig_load = runner_mod._load

    def custom_load(name):
        if name == solver_name:
            spec = importlib.util.spec_from_file_location(f"_extra_{name}", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
        return orig_load(name)

    runner_mod._load = custom_load
    return path


def _run_one_spec(inv_work: str, spec: dict) -> dict:
    try:
        target = spec["target"]
        start = spec.get("start")
        inject_dp = bool(spec.get("inject_start", True)) and bool(start)
        vmod = install_efold_backend(
            inv_work,
            target_for_cert=target,
            use_f32_search=bool(spec.get("use_f32_search", len(target) >= 500)),
            inject_start_seq=start if inject_dp else None,
        )
        cap_feas: list = []
        cap_infeas: list = []
        if spec.get("capture_top"):
            _install_seed_capture(cap_feas, cap_infeas, max_keep=int(spec.get("capture_k", 6)))

        import runner as runner_mod
        sname = spec["solver"]
        if sname in ("p99", "p100b", "p97", "p100a", "p94"):
            p = _register_extra_solver(sname, runner_mod)
            if not p:
                return dict(solved=False, seq=None, gap=None, bp=None, folds=0, error=f"missing {sname}")

        r = runner_mod.run_solver(
            sname,
            target,
            seconds=float(spec["seconds"]),
            seed=int(spec.get("seed", 0)),
            cores=1,
            rules=spec.get("rules"),
            start=start,
        )
        solved = bool(r["solved"])
        seq = r["seq"]
        # Final mandatory external contrafold certification -> FP=0!
        if solved and seq:
            cf_st = vmod._ef.contrafold_viterbi(seq)
            if cf_st != target:
                solved = False
        out = dict(
            solved=solved,
            seq=seq,
            gap=r["gap"],
            bp=r["bp"],
            folds=r["folds"],
            error=r["error"],
            solver=sname,
        )
        if spec.get("capture_top"):
            out["top_feasible"] = [{"bp": bp, "gap": gp, "seq": s} for bp, gp, s in cap_feas[:6]]
            out["top_infeasible"] = [{"bp": bp, "viol": v, "gap": gp, "seq": s} for bp, v, gp, s in cap_infeas[:6]]
        return out
    except BaseException:
        return dict(
            solved=False, seq=None, gap=None, bp=None, folds=None,
            error=traceback.format_exc()[-600:],
        )


def _run_child(inv_work: str, spec: dict, timeout_pad: float = 35.0) -> dict:
    cmd = [sys.executable, str(Path(__file__).resolve()), inv_work, json.dumps(spec)]
    try:
        p = subprocess.run(
            cmd, capture_output=True, text=True,
            timeout=float(spec["seconds"]) + timeout_pad,
        )
        for ln in reversed(p.stdout.splitlines()):
            if ln.startswith("@@RESULT@@"):
                return json.loads(ln[10:])
        return dict(solved=False, seq=None, gap=None, bp=None, folds=0, error=(p.stderr or p.stdout)[-400:])
    except subprocess.TimeoutExpired:
        return dict(solved=False, seq=None, gap=None, bp=None, folds=0, error="timeout")
    except Exception as e:
        return dict(solved=False, seq=None, gap=None, bp=None, folds=0, error=repr(e))


def _solve_row_portfolio(
    row: dict,
    inv_work: str,
    solvers: List[str],
    per_solver_s: float,
    total_s: float,
    seed: int,
    warm_seeds: List[str],
) -> dict:
    t0 = time.perf_counter()
    pid = str(row["puzzle_id"])
    target = row["structure"].strip()
    L = len(target)
    rules = parse_constraints_to_inv_rules(row)
    best: Optional[dict] = None
    cur_start = warm_seeds[0] if warm_seeds else None
    seen_starts = {cur_start} if cur_start else set()

    for idx, sname in enumerate(solvers):
        elapsed = time.perf_counter() - t0
        rem = total_s - elapsed
        if rem <= 2.5:
            break
        use_s = min(per_solver_s, rem)
        spec = dict(
            solver=sname,
            target=target,
            seconds=round(use_s, 1),
            seed=seed + idx * 17,
            cores=1,
            rules=rules,
            start=cur_start,
            inject_start=True,
            capture_top=True,
            use_f32_search=(L >= 500),
        )
        res = _run_child(inv_work, spec)
        bp = int(res["bp"]) if res.get("bp") is not None else 999999
        gap = float(res["gap"]) if res.get("gap") is not None else 999999.0
        if res.get("solved") and res.get("seq"):
            return dict(
                puzzle_id=pid, title=row.get("title", pid), folder="EternaFold",
                length=L, solved=True, sequence=res["seq"], bp=0, gap=0.0,
                reasons=[], elapsed_s=round(time.perf_counter() - t0, 3),
                solver=f"inv_efold:{sname}", stage=f"inv_efold:{sname}",
                folds=res.get("folds") or 0, error=res.get("error"),
            )
        if best is None or (bp, gap) < (best["bp"], best["gap"]):
            best = dict(
                puzzle_id=pid, title=row.get("title", pid), folder="EternaFold",
                length=L, solved=False, sequence=res.get("seq") or cur_start or "",
                bp=bp, gap=gap, reasons=["SHAPE,0: pred != target"] if bp > 0 else ["constraint"],
                elapsed_s=round(time.perf_counter() - t0, 3),
                solver=f"inv_efold:{sname}", stage=f"inv_efold:{sname}",
                folds=res.get("folds") or 0, error=res.get("error"),
                top_feasible=res.get("top_feasible") or [],
            )
        # Chain improved feasible seed ONLY if bp strictly improves (never replace bp=1 with bp=81!)
        tf = res.get("top_feasible") or []
        best_bp_so_far = best["bp"] if best else 999999
        if tf and tf[0].get("seq") and tf[0]["seq"] not in seen_starts and int(tf[0].get("bp", 999999)) <= best_bp_so_far:
            cur_start = tf[0]["seq"]
            seen_starts.add(cur_start)
        elif idx + 1 < len(warm_seeds) and warm_seeds[idx + 1] not in seen_starts:
            cur_start = warm_seeds[idx + 1]
            seen_starts.add(cur_start)

    if best is None:
        return dict(
            puzzle_id=pid, title=row.get("title", pid), folder="EternaFold",
            length=L, solved=False, sequence=cur_start or "", bp=999999, gap=999999.0,
            reasons=["no_run"], elapsed_s=round(time.perf_counter() - t0, 3),
            solver="inv_efold:none", stage="none", folds=0, error=None,
        )
    best["elapsed_s"] = round(time.perf_counter() - t0, 3)
    return best


def main(argv: Optional[List[str]] = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    # Single-spec child-process mode (compatible with run_inv_vienna2.py / INV_RNA_PY -c ...)
    if argv and argv[0] != "--csv" and not argv[0].startswith("-"):
        inv_work, spec = argv[0], json.loads(argv[1])
        out = _run_one_spec(inv_work, spec)
        print("@@RESULT@@" + json.dumps(out), flush=True)
        return 0
    if len(argv) >= 4 and argv[0] == "-c":
        inv_work, spec = argv[2], json.loads(argv[3])
        out = _run_one_spec(inv_work, spec)
        print("@@RESULT@@" + json.dumps(out), flush=True)
        return 0

    ap = argparse.ArgumentParser(description="Native EternaFold inv_rna + p99/p100b runner")
    ap.add_argument("--csv", required=True)
    ap.add_argument("--ids", default="")
    ap.add_argument("--puzzle-id", default="")
    ap.add_argument("--inv-work", default=os.environ.get("INV_RNA_WORK", DEFAULT_INV_WORK))
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--solvers", default="solver_d,solver_c,solver_a,solver_e,solver_b")
    ap.add_argument("--per-solver-s", type=float, default=20.0)
    ap.add_argument("--seconds", type=float, default=100.0)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="")
    args = ap.parse_args(argv)

    rows = [r for r in csv.DictReader(open(args.csv)) if r.get("folder") == "EternaFold"]
    if args.puzzle_id:
        rows = [r for r in rows if str(r["puzzle_id"]) == str(args.puzzle_id)]
    elif args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if str(r["puzzle_id"]) in want]
    seeds_map = json.load(open(args.seeds_json)) if args.seeds_json and os.path.isfile(args.seeds_json) else {}
    solvers = [x.strip() for x in args.solvers.split(",") if x.strip()]

    def get_seeds(pid: str) -> List[str]:
        s = seeds_map.get(pid) or {}
        out = []
        for k in ("best_feas_seq", "best_near_seq"):
            v = (s.get(k) or "").strip().upper()
            if v and v not in out:
                out.append(v)
        return out

    out_fh = open(args.out, "w") if args.out else None
    solved = 0
    t_all = time.perf_counter()

    def handle(idx: int, rec: dict):
        nonlocal solved
        if rec.get("solved"):
            solved += 1
        if out_fh:
            out_fh.write(json.dumps(rec) + "\n")
            out_fh.flush()
        st = "SOLVED" if rec.get("solved") else "MISS  "
        err = f" err={rec['error'][:80]!r}" if rec.get("error") and not rec.get("solved") else ""
        print(f"[{idx:2d}/{len(rows)}] [{st}] {rec['puzzle_id']:>8s} L={rec['length']:4d} bp={rec['bp']:3d} gap={rec['gap']:7.3f} folds={rec.get('folds',0):5d} {rec['elapsed_s']:5.1f}s {rec.get('solver','')}{err}", flush=True)

    if args.jobs <= 1 or len(rows) <= 1:
        for idx, r in enumerate(rows, 1):
            rec = _solve_row_portfolio(r, args.inv_work, solvers, args.per_solver_s, args.seconds, args.seed, get_seeds(str(r["puzzle_id"])))
            handle(idx, rec)
    else:
        with ProcessPoolExecutor(max_workers=min(args.jobs, 2)) as ex:
            futs = [
                ex.submit(_solve_row_portfolio, r, args.inv_work, solvers, args.per_solver_s, args.seconds, args.seed, get_seeds(str(r["puzzle_id"])))
                for r in rows
            ]
            for idx, fut in enumerate(as_completed(futs), 1):
                handle(idx, fut.result())

    if out_fh:
        out_fh.close()
    print(f"DONE inv_efold: {solved}/{len(rows)} in {time.perf_counter() - t_all:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
