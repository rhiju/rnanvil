#!/usr/bin/env python3
"""Drop-in child-process runner running Amit Kohli's `inv_rna` solvers natively on ViennaRNA 2.1.9.

Monkeypatches `core._vienna` (and `core._mindp.min_energy_sequences` + `core.oracle.term_positions`)
ONLY inside this isolated child process — ZERO on-disk edits to `inv_rna`.

Supports both invocation forms:
  1. Direct:       python run_inv_vienna2.py <inv_work> <spec_json>
  2. INV_RNA_PY:   run_inv_vienna2.py -c <ignored_script> <inv_work> <spec_json>
  (When called via `INV_RNA_PY` with `-c <other_script>` and `spec` JSON as argv[-1].)

Emits a single line matching `rnanvil_omni.py`'s `INV_CHILD_SCRIPT` contract:
  @@RESULT@@{"solved": ..., "seq": ..., "gap": ..., "bp": ..., "folds": ..., "error": ...}
"""
from __future__ import annotations

import json
import sys
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _term_positions_v2(kind, closing, inner, pt):
    """Exact position dependencies for ViennaRNA 2.1.9 (Turner 2004, dangles=2).

    Differences vs 1.8.5 `core.oracle.term_positions`:
      - Hairpins of size 3 (Triloops), 4 (Tetraloops), and 6 (Hexaloops) depend on all loop bases.
      - Under `dangles=2`, multiloop and external loop terms always read adjacent bases
        (p-1, q+1, lo+1, hi-1) even when those adjacent positions are paired.
    """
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


def install_vienna2_backend(inv_work: str) -> None:
    """Install native ViennaRNA 2.1.9 backend inside this process only.

    CRITICAL: `core/__init__.py` eagerly imports `core.evaluator`, which binds
    `from core import _vienna`. Therefore `sys.modules["core._vienna"]` MUST be
    set to `vienna2_backend` BEFORE `import core` so that ViennaRNA 1.8.5
    (`libRNA.so`) is never imported or bound into any `core.*` module.
    """
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    if inv_work not in sys.path:
        sys.path.insert(0, inv_work)
    solvers_dir = str(Path(inv_work) / "evolve_solvers")
    if solvers_dir not in sys.path:
        sys.path.insert(0, solvers_dir)

    import vienna2_backend

    # Register BEFORE importing `core` so core/__init__.py -> core.evaluator binds vienna2_backend.
    sys.modules["core._vienna"] = vienna2_backend

    import core
    core._vienna = vienna2_backend

    import core.evaluator as evaluator
    import core.api as api
    import core.oracle as oracle
    import core._mindp as mindp

    # Belt-and-suspenders: patch any already-loaded core.* module that holds `_vienna`.
    for mod_name, mod in list(sys.modules.items()):
        if mod is not None and (mod_name == "core" or mod_name.startswith("core.")):
            if hasattr(mod, "_vienna"):
                setattr(mod, "_vienna", vienna2_backend)

    # Patch _mindp to use exact Turner 2004 dangles=2 DP.
    mindp.min_energy_sequences = vienna2_backend.min_energy_sequences

    # Patch oracle.term_positions for V2.1.9 dangles=2 / Triloop / Hexaloop exact dependencies.
    oracle.term_positions = _term_positions_v2

    # Hard invariant assertions: ZERO silent fallback to ViennaRNA 1.8.5!
    assert sys.modules["core._vienna"] is vienna2_backend
    assert core._vienna is vienna2_backend
    assert evaluator._vienna is vienna2_backend
    assert api._vienna is vienna2_backend
    assert oracle._vienna is vienna2_backend
    assert mindp._vienna is vienna2_backend
    assert mindp.min_energy_sequences is vienna2_backend.min_energy_sequences


def _parse_args(argv: list[str]) -> tuple[str, dict]:
    if len(argv) >= 4 and argv[1] == "-c":
        # Compatible with INV_RNA_PY -c <script> <inv_work> <spec_json>
        return argv[3], json.loads(argv[4]) if len(argv) >= 5 else json.loads(argv[2])
    if len(argv) >= 3:
        return argv[1], json.loads(argv[2])
    raise SystemExit(f"usage: {argv[0]} <inv_work> <spec_json>")


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv if argv is None else argv
    try:
        inv_work, spec = _parse_args(argv)
        install_vienna2_backend(inv_work)
        from runner import run_solver
        r = run_solver(
            spec["solver"],
            spec["target"],
            seconds=spec["seconds"],
            seed=spec["seed"],
            cores=spec["cores"],
            rules=spec["rules"],
        )
        out = dict(
            solved=bool(r["solved"]),
            seq=r["seq"],
            gap=r["gap"],
            bp=r["bp"],
            folds=r["folds"],
            error=r["error"],
        )
    except BaseException:
        out = dict(
            solved=False,
            seq=None,
            gap=None,
            bp=None,
            folds=None,
            error=traceback.format_exc()[-500:],
        )
    print("@@RESULT@@" + json.dumps(out), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
