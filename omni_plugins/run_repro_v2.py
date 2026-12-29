#!/usr/bin/env python3
"""Drop-in child-process runner running `autokit_repro` solvers (`p99`, `p100b`, `p97`, `p100a`, `p94`)
natively on ViennaRNA 2.1.9 (Turner 2004, dangles=2, 37 C) via runtime monkeypatching ONLY.

ZERO on-disk edits to `inv_rna/` or `autokit_repro/`!
Usage:
  run_repro_v2.py <inv_work> <spec_json>
  (spec keys: solver [p99|p100b|p97|p100a|p94], target, seconds, seed, cores, rules, start, repro_runs_dir)
Emits:
  @@RESULT@@{"solved": ..., "seq": ..., "gap": ..., "bp": ..., "folds": ..., "error": ...}
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return candidates[0] if candidates else ""


def _resolve_omni_plugins() -> str:
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    home = os.environ.get("HOME", "/home/rhiju")
    for c in (
        os.environ.get("RNANVIL_OMNI_PLUGINS", ""),
        str(HERE) if HERE.name == "omni_plugins" else "",
        str(HERE.parents[1] / "omni_plugins") if len(HERE.parents) >= 2 else "",
        str(HERE),
        f"{ghome}/rhiju/rnanvil/omni_plugins",
        f"{home}/src/eterna_hard_setup/rnanvil/omni_plugins",
    ):
        if c and os.path.exists(os.path.join(c, "vienna2_backend.py")):
            return c
    return str(HERE)


def _resolve_repro_runs(override: str = "") -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    return _first_existing(
        override,
        os.environ.get("REPRO_RUNS_DIR", ""),
        str(HERE / "repro_raw"),
        str(HERE / "repro_runs"),
        f"{ghome}/rhiju/autokit_repro/runs",
        f"{home}/src/autokit_repro/runs",
    )


def _term_positions_v2(kind, closing, inner, pt):
    n = len(pt)
    if kind == "stack":
        return tuple(sorted({*closing, *inner}))
    if kind == "interior":
        (i, j), (p, q) = closing, inner
        out = {i, j, p, q}
        if p - i - 1 > 0 and j - q - 1 > 0:
            out |= {i + 1, j - 1, p - 1, q + 1}
        return tuple(sorted(out))
    if kind == "hairpin":
        i, j = closing
        size = j - i - 1
        if size in (3, 4, 6):
            return tuple(range(i, j + 1))
        return (i, i + 1, j - 1, j)

    def branches(lo, hi):
        res, k = [], lo + 1
        while k < hi:
            if pt[k] > k:
                res.append((k, pt[k]))
                k = pt[k] + 1
            else:
                k += 1
        return res

    lo, hi = closing if kind == "multi" else (-1, n)
    out = set(closing) if kind == "multi" else set()
    if kind == "multi":
        for k in (lo + 1, hi - 1):
            if 0 <= k < n:
                out.add(k)
    for p, q in branches(lo, hi):
        out.add(p)
        out.add(q)
        if 0 <= p - 1 < n and p - 1 > lo:
            out.add(p - 1)
        if 0 <= q + 1 < n and q + 1 < hi:
            out.add(q + 1)
    return tuple(sorted(out))


def install_vienna2_and_repro(inv_work: str, repro_runs_dir: str = "") -> str:
    omni_dir = _resolve_omni_plugins()
    if omni_dir not in sys.path:
        sys.path.insert(0, omni_dir)
    if inv_work not in sys.path:
        sys.path.insert(0, inv_work)
    solvers_dir = str(Path(inv_work) / "evolve_solvers")
    if solvers_dir not in sys.path:
        sys.path.insert(0, solvers_dir)

    import vienna2_backend

    sys.modules["core._vienna"] = vienna2_backend
    import core
    core._vienna = vienna2_backend
    import core.evaluator as evaluator
    import core.api as api
    import core.oracle as oracle
    import core._mindp as mindp

    for mod_name, mod in list(sys.modules.items()):
        if mod is not None and (mod_name == "core" or mod_name.startswith("core.")):
            if hasattr(mod, "_vienna"):
                setattr(mod, "_vienna", vienna2_backend)

    mindp.min_energy_sequences = vienna2_backend.min_energy_sequences
    oracle.term_positions = _term_positions_v2

    assert sys.modules["core._vienna"] is vienna2_backend
    assert core._vienna is vienna2_backend
    assert evaluator._vienna is vienna2_backend
    assert api._vienna is vienna2_backend
    assert oracle._vienna is vienna2_backend
    assert mindp._vienna is vienna2_backend

    runs_dir = _resolve_repro_runs(repro_runs_dir)
    import runner as _runner

    _orig_load = _runner._load

    def _patched_load(name: str):
        stem = name[:-3] if name.endswith(".py") else name
        cand = Path(runs_dir) / stem / "best.py"
        if not cand.exists():
            cand = Path(runs_dir) / (stem + ".py")
        if cand.exists():
            spec = importlib.util.spec_from_file_location("_repro_" + stem, str(cand))
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            if not hasattr(mod, "design"):
                raise NameError(f"{cand} defines no design(target, model, run, rng)")
            return mod
        return _orig_load(name)

    _runner._load = _patched_load
    return runs_dir


def _build_rules_dict(target: str, rules_in) -> dict | bool:
    if rules_in is None or rules_in is False:
        return False
    if isinstance(rules_in, dict):
        d = dict(rules_in)
        d.setdefault("structure", target)
        # Only pass constrained rules supported by core.validity.Validity
        return d
    return False


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv if argv is None else argv
    try:
        if len(argv) >= 4 and argv[1] == "-c":
            inv_work, spec = argv[3], json.loads(argv[4])
        elif len(argv) >= 3:
            inv_work, spec = argv[1], json.loads(argv[2])
        else:
            raise SystemExit(f"usage: {argv[0]} <inv_work> <spec_json>")

        install_vienna2_and_repro(inv_work, spec.get("repro_runs_dir", ""))
        from runner import run_solver

        rules = _build_rules_dict(spec["target"], spec.get("rules"))
        start = (spec.get("start") or "").strip().upper().replace("T", "U") or None
        if start and len(start) != len(spec["target"]):
            start = None
        r = run_solver(
            spec["solver"],
            spec["target"],
            seconds=float(spec.get("seconds", 30.0)),
            seed=int(spec.get("seed", 0)),
            cores=int(spec.get("cores", 1)),
            rules=rules,
            start=start,
        )
        out = dict(
            solved=bool(r["solved"]),
            seq=r["seq"],
            gap=r["gap"],
            bp=r["bp"],
            folds=r["folds"],
            error=r["error"],
            solver=spec["solver"],
        )
    except BaseException:
        out = dict(
            solved=False,
            seq=None,
            gap=None,
            bp=None,
            folds=None,
            error=traceback.format_exc()[-600:],
        )
    print("@@RESULT@@" + json.dumps(out), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
