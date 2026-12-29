#!/usr/bin/env python3
"""Sherlock-portable runner for Pass-4 upgraded autokit_repro & warm-started inv_rna solvers.

Runtime-monkeypatches `inv_rna/external/work` ONLY inside this isolated child process
(ZERO on-disk edits to `inv_rna/` or `autokit_repro/`).

Honors environment variables:
  INV_RNA_WORK, INV_RNA_PY, RNANVIL_ENGINES_DIR, RNANVIL_OMNI_PLUGINS,
  RNANVIL_LIBV1 / SWITCH_LIBRNA, RNANVIL_LIBV2 / SWITCH_LIBRNA2,
  RNANVIL_V2SITE / VIENNA2_SITE, RNANVIL_INV_V2_RUNNER.

Supports:
  - Vienna 1.8.5 plain AND fold_version >= 2 aptamers (via run_inv_aptamer.py logic)
  - Vienna2 2.1.9 plain AND fold_version >= 2 aptamers (via run_inv_vienna2.py + vienna2_site)
  - Full Eterna constraints: GC/GCMIN/GU/GUMAX/AU/AUMAX, CONSECUTIVE_*, locks
  - Warm-start sequences (`start=` / `--init-seq`, plus `extra_starts=` / `--extra-seqs-json`)
  - Near-miss capture (`top_feasible` / `top_infeasible`) for downstream rnanvil --polish-only

Invocation forms:
  1. CLI:   python run_repro_solver.py --csv <csv> --puzzle-id <pid> --solver <name_or_path>
                                       --seconds 30 --seed 0 [--init-seq SEQ] [--json]
  2. Child: python run_repro_solver.py <inv_work> <spec_json>   (emits @@RESULT@@{...})
  3. Compat: python run_repro_solver.py -c <ignored> <inv_work> <spec_json>
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import random
import re
import signal
import sys
import time
import traceback
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
GRACE = 2.0
NOMINAL_FOLDS_PER_SECOND = 2000


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_inv_work(override: str = "") -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    return _first_existing(
        override,
        os.environ.get("INV_RNA_WORK", ""),
        f"{ghome}/rhiju/eterna_hard_autokit/external/work",
        f"{home}/src/autokit/evolved_kits/inv_rna/external/work",
    )


def _resolve_omni_plugins() -> str:
    candidates = [
        os.environ.get("RNANVIL_OMNI_PLUGINS", ""),
        str(HERE) if HERE.name == "omni_plugins" else "",
        str(HERE / "omni_plugins"),
        str(HERE),
        str(HERE.parents[1] / "omni_plugins") if len(HERE.parents) >= 2 else "",
    ]
    for c in candidates:
        if c and os.path.exists(os.path.join(c, "run_inv_aptamer.py")):
            return c
    return _first_existing(*candidates)


def parse_extended_rules(row: Dict[str, Any]) -> Dict[str, Any]:
    raw = (row.get("constraints") or "").strip()
    max_gc = min_gc = min_gu = max_gu = min_au = max_au = None
    max_consec: Dict[str, int] = {}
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
            elif k == "GCMIN":
                min_gc = iv
            elif k == "GU":
                min_gu = iv
            elif k == "GUMAX":
                max_gu = iv
            elif k == "AU":
                min_au = iv
            elif k == "AUMAX":
                max_au = iv
            elif k.startswith("CONSECUTIVE_") and len(k) == 13 and k[-1] in "ACGU":
                max_consec[k[-1]] = iv
    st = (row.get("structure") or "").strip()
    locks = row.get("locks") or ""
    begin = row.get("begin_sequence") or ""
    has_locks = ("x" in locks and len(locks) == len(begin) == len(st))
    return {
        "structure": st,
        "max_gc_pairs": max_gc,
        "min_gc_pairs": min_gc,
        "min_gu_pairs": min_gu,
        "max_gu_pairs": max_gu,
        "min_au_pairs": min_au,
        "max_au_pairs": max_au,
        "locks": locks if has_locks else None,
        "begin_sequence": begin if has_locks else None,
        "max_consecutive": max_consec or None,
    }


def make_extended_validity(rules_dict: Optional[Dict[str, Any]], target: str):
    """Build an instance of ExtendedValidity inheriting from `core.validity.Validity`."""
    from core.validity import Validity, PAIR_KINDS

    if not rules_dict:
        return None

    class ExtendedValidity(Validity):
        def __init__(self, d: Dict[str, Any]):
            super().__init__(
                d["structure"],
                max_gc_pairs=d.get("max_gc_pairs"),
                min_gu_pairs=d.get("min_gu_pairs"),
                min_au_pairs=d.get("min_au_pairs"),
                locks=d.get("locks"),
                begin_sequence=d.get("begin_sequence"),
                max_consecutive=d.get("max_consecutive"),
            )
            self.min_gc_pairs = d.get("min_gc_pairs")
            self.max_gu_pairs = d.get("max_gu_pairs")
            self.max_au_pairs = d.get("max_au_pairs")

        @property
        def constrained(self):
            return bool(self.locked) or bool(self.max_consecutive) or any(
                x is not None for x in (
                    self.max_gc_pairs, self.min_gc_pairs,
                    self.min_gu_pairs, self.max_gu_pairs,
                    self.min_au_pairs, self.max_au_pairs,
                )
            )

        def to_dict(self):
            out = super().to_dict()
            out["min_gc_pairs"] = self.min_gc_pairs
            out["max_gu_pairs"] = self.max_gu_pairs
            out["max_au_pairs"] = self.max_au_pairs
            return out

        def shortfall(self, seq):
            c = self.counts(seq)
            over = 0
            if self.max_consecutive:
                for b, v in self.max_consecutive.items():
                    mx = max((len(m) for m in re.findall(f"{b}+", seq)), default=0)
                    if mx >= v:
                        over += mx - (v - 1)
            return (
                over
                + (max(0, c["GC"] - self.max_gc_pairs) if self.max_gc_pairs is not None else 0)
                + (max(0, self.min_gc_pairs - c["GC"]) if self.min_gc_pairs is not None else 0)
                + (max(0, self.min_gu_pairs - c["GU"]) if self.min_gu_pairs is not None else 0)
                + (max(0, c["GU"] - self.max_gu_pairs) if self.max_gu_pairs is not None else 0)
                + (max(0, self.min_au_pairs - c["AU"]) if self.min_au_pairs is not None else 0)
                + (max(0, c["AU"] - self.max_au_pairs) if self.max_au_pairs is not None else 0)
            )

    ev = ExtendedValidity(rules_dict)
    if ev.target != target:
        raise ValueError("rules target mismatch")
    return ev if ev.constrained else None


def _resolve_solver_path(name_or_path: str, inv_work: str) -> Path:
    p = Path(name_or_path)
    if p.exists():
        return p.resolve()
    cand_names = [name_or_path] if name_or_path.endswith(".py") else [name_or_path + ".py"]
    search_dirs = [
        HERE,
        Path(inv_work) / "evolve_solvers",
    ]
    plugins_dir = _resolve_omni_plugins()
    if plugins_dir:
        search_dirs.append(Path(plugins_dir))
    for d in search_dirs:
        for cn in cand_names:
            c = d / cn
            if c.exists():
                return c.resolve()
    raise FileNotFoundError(f"Solver {name_or_path!r} not found in {[str(d) for d in search_dirs]}")


def _load_solver(path: Path):
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    spec = importlib.util.spec_from_file_location("_repro_" + path.stem, str(path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "design"):
        raise NameError(f"{path} defines no design(target, model, run, rng)")
    return mod


def _sanitize_seq(seq: Optional[str], n: int) -> Optional[str]:
    if not seq or not isinstance(seq, str):
        return None
    s = seq.strip().upper().replace("T", "U")
    if len(s) != n or any(c not in "ACGU" for c in s):
        return None
    return s


def _install_backend(inv_work: str, spec: Dict[str, Any]):
    """Install isolated Vienna1 / Vienna2 / fv>=2-aptamer backend using omni_plugins/run_inv_aptamer.py."""
    plugins_dir = _resolve_omni_plugins()
    if plugins_dir and plugins_dir not in sys.path:
        sys.path.insert(0, plugins_dir)
    import run_inv_aptamer as ria

    folder = (spec.get("folder") or (spec.get("row") or {}).get("folder") or "Vienna").strip()
    if folder == "Vienna1":
        folder = "Vienna"
    loop, bonus, fv = ria.parse_aptamer_spec(spec)
    ria.install_aptamer_backend(inv_work, folder, loop, bonus, fold_version=fv)
    return ria, loop, bonus, fv


class _TimeUp(Exception):
    pass


def run_spec(inv_work: str, spec: Dict[str, Any]) -> Dict[str, Any]:
    ria = None
    oracle = None
    old_handler = None
    try:
        ria, loop, bonus, fv = _install_backend(inv_work, spec)
        from core.oracle import BudgetExhausted, Model, Oracle
        from runner import _Run, _nominal, _improvements, _result

        target = spec["target"]
        n = len(target)
        seconds = float(spec["seconds"])
        seed = int(spec.get("seed", 0))
        cores = max(1, min(2, int(spec.get("cores", 1))))
        fold_budget = spec.get("fold_budget")

        rules_raw = spec.get("rules")
        if rules_raw is None and spec.get("row"):
            rules_raw = parse_extended_rules(spec["row"])
        rules_obj = make_extended_validity(rules_raw, target) if rules_raw is not False else None

        start = _sanitize_seq(spec.get("start"), n)
        extras: List[str] = []
        for s in (spec.get("extra_starts") or []):
            ss = _sanitize_seq(s, n)
            if ss and ss != start and ss not in extras:
                extras.append(ss)

        # Capture top feasible & bp<=5 infeasible near-misses for downstream rnanvil --polish-only
        cap_feas: List[Tuple[int, float, str]] = []
        cap_infeas: List[Tuple[int, int, float, str]] = []
        if spec.get("capture_top"):
            import core.oracle as oracle_mod
            orig_record = oracle_mod.Oracle._record
            seen_f: set = set()
            seen_i: set = set()
            max_keep = int(spec.get("capture_k", 12))

            def wrapped_record(self, r):
                if r.valid and r.seq:
                    raw_bp = len(r.missing) + len(r.extra)
                    if r.violations == 0 and raw_bp <= 10 and r.seq not in seen_f:
                        seen_f.add(r.seq)
                        cap_feas.append((raw_bp, float(r.gap), r.seq))
                        cap_feas.sort(key=lambda x: (x[0], x[1]))
                        if len(cap_feas) > max_keep * 2:
                            del cap_feas[max_keep * 2:]
                    elif r.violations > 0 and raw_bp <= 5 and r.seq not in seen_i:
                        seen_i.add(r.seq)
                        cap_infeas.append((raw_bp, int(r.violations), float(r.gap), r.seq))
                        cap_infeas.sort(key=lambda x: (x[0], x[1], x[2]))
                        if len(cap_infeas) > max_keep * 2:
                            del cap_infeas[max_keep * 2:]
                return orig_record(self, r)

            oracle_mod.Oracle._record = wrapped_record

        solver_path = _resolve_solver_path(spec["solver"], inv_work)
        mod = _load_solver(solver_path)

        t0 = time.monotonic()
        oracle = Oracle(
            target,
            budget=seconds,
            fold_budget=fold_budget,
            workers=cores,
            rules=rules_obj,
            start=start,
        )
        # Attach extra warm-start sequences cleanly on both oracle and model
        proj_extras = [oracle._project(s) for s in extras]
        oracle.extra_starts = proj_extras

        err = None
        def _alarm(_sig, _frm):
            raise _TimeUp(f"{solver_path.stem} passed {seconds:g}s limit")

        old_handler = signal.signal(signal.SIGALRM, _alarm)
        signal.setitimer(signal.ITIMER_REAL, seconds + GRACE)
        run = _Run(oracle, t0 + seconds, cores=cores, nominal_folds=_nominal(seconds, fold_budget))
        model = Model(oracle)
        model.extra_starts = list(proj_extras)
        model.aptamer_loop = loop
        model.aptamer_bonus = bonus
        try:
            # Evaluate primary start + extras immediately before solver begins
            init_evals = []
            if oracle.start:
                init_evals.append(oracle.start)
            for s in proj_extras[:6]:
                if s not in init_evals:
                    init_evals.append(s)
            if init_evals:
                oracle.evaluate_many(init_evals)
            if not (oracle.best and oracle.best.solved):
                mod.design(target, model, run, random.Random(seed))
        except (BudgetExhausted, _TimeUp):
            pass
        except Exception as e:
            err = f"{type(e).__name__}: {e}\n{traceback.format_exc()[-400:]}"

        r = _result(solver_path.stem, seed, oracle, time.monotonic() - t0, fold_budget, err)
        # Double-check exact shortfall under ExtendedValidity for safety
        seq = r.get("seq")
        solved = bool(r.get("solved"))
        if solved and rules_obj is not None and seq and rules_obj.shortfall(seq) > 0:
            solved = False
        out: Dict[str, Any] = dict(
            puzzle_id=str(spec.get("puzzle_id") or (spec.get("row") or {}).get("puzzle_id") or ""),
            solver=solver_path.stem,
            solved=solved,
            sequence=seq,
            seq=seq,
            gap=r.get("gap"),
            bp=r.get("bp"),
            folds=r.get("folds"),
            seconds=round(time.monotonic() - t0, 3),
            error=r.get("error"),
            aptamer_loop=list(loop) if loop else None,
            aptamer_bonus=bonus,
        )
        if spec.get("capture_top"):
            k = int(spec.get("capture_k", 12))
            out["top_feasible"] = [{"bp": bp, "gap": gp, "seq": s} for bp, gp, s in cap_feas[:k]]
            out["top_infeasible"] = [{"bp": bp, "viol": v, "gap": gp, "seq": s} for bp, v, gp, s in cap_infeas[:k]]
        return out
    except BaseException:
        return dict(
            puzzle_id=str(spec.get("puzzle_id") or ""),
            solver=str(spec.get("solver") or ""),
            solved=False,
            sequence=None,
            seq=None,
            gap=None,
            bp=None,
            folds=None,
            error=traceback.format_exc()[-800:],
        )
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        if old_handler is not None:
            try:
                signal.signal(signal.SIGALRM, old_handler)
            except Exception:
                pass
        if oracle is not None:
            try:
                oracle.close()
            except Exception:
                pass
        if ria is not None:
            try:
                ria._cleanup_workers()
            except Exception:
                pass


def main(argv: Optional[List[str]] = None) -> int:
    argv = list(sys.argv if argv is None else argv)
    # Child/compat mode matching run_inv_aptamer.py
    if len(argv) >= 4 and argv[1] == "-c":
        inv_work = _resolve_inv_work(argv[3])
        spec = json.loads(argv[4]) if len(argv) >= 5 else json.loads(argv[2])
        out = run_spec(inv_work, spec)
        print("@@RESULT@@" + json.dumps(out), flush=True)
        return 0
    if len(argv) == 3 and not argv[1].startswith("--"):
        inv_work = _resolve_inv_work(argv[1])
        spec = json.loads(argv[2])
        out = run_spec(inv_work, spec)
        print("@@RESULT@@" + json.dumps(out), flush=True)
        return 0

    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--solver", required=True)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--cores", type=int, default=1)
    ap.add_argument("--init-seq", default=None)
    ap.add_argument("--extra-seqs-json", default=None, help="JSON list string or path to JSON list")
    ap.add_argument("--inv-work", default="")
    ap.add_argument("--capture-top", action="store_true")
    ap.add_argument("--capture-k", type=int, default=12)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv[1:])

    inv_work = _resolve_inv_work(args.inv_work)
    row = None
    with open(args.csv, newline="") as fh:
        for r in csv.DictReader(fh):
            if str(r["puzzle_id"]) == str(args.puzzle_id):
                row = r
                break
    if row is None:
        raise SystemExit(f"puzzle_id {args.puzzle_id} not found in {args.csv}")

    extras: List[str] = []
    if args.extra_seqs_json:
        if os.path.exists(args.extra_seqs_json):
            extras = json.loads(Path(args.extra_seqs_json).read_text())
        else:
            extras = json.loads(args.extra_seqs_json)

    spec = {
        "puzzle_id": str(row["puzzle_id"]),
        "row": row,
        "folder": row.get("folder") or "Vienna",
        "target": row["structure"],
        "solver": args.solver,
        "seconds": args.seconds,
        "seed": args.seed,
        "cores": args.cores,
        "start": args.init_seq,
        "extra_starts": extras,
        "capture_top": args.capture_top,
        "capture_k": args.capture_k,
    }
    out = run_spec(inv_work, spec)
    if args.json:
        print(json.dumps(out), flush=True)
    else:
        print("@@RESULT@@" + json.dumps(out), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
