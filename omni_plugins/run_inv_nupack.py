#!/usr/bin/env python3
"""Drop-in child-process runner running Amit Kohli's `inv_rna` solvers natively on NuPACK 3.0.6.

Monkeypatches `core._vienna` ONLY inside this isolated child process (ZERO on-disk edits
to `inv_rna`):
  - `fold(seq)` and `energy(seq, struct)` call exact `libnupack_eterna.so` (RNA, dangles=1,
    37 C, Na=1.0, Mg=0.0, complexity=3, MATCH_PF ext/ML +100k/+200k GU rule).
  - `loop_energies` wraps `vienna2_backend.loop_energies` (as fast additive motif heuristic)
    with exact NUPACK exterior/multiloop GU/UG +200,000 penalty injected into loop scoring.
  - `min_energy_sequences` wraps `vienna2_backend.min_energy_sequences` (fast DP heuristic).
  - Automatically enforces NUPACK's exact rule that half-locked ext/ML G->C and U->A!

Emits a single line matching `rnanvil_omni.py`'s `INV_CHILD_SCRIPT` contract:
  @@RESULT@@{"solved": ..., "seq": ..., "gap": ..., "bp": ..., "folds": ..., "error": ...}
"""
from __future__ import annotations

import ctypes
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
    for c in (
        os.environ.get("RNANVIL_OMNI_PLUGINS", ""),
        str(HERE),
        str(HERE.parent / "omni_plugins") if HERE.name == "omni_plugins" else str(HERE.parents[1] / "omni_plugins"),
        f"{ghome}/rhiju/rnanvil/omni_plugins",
    ):
        if c and os.path.exists(os.path.join(c, "vienna2_backend.py")):
            return c
    return str(HERE) if HERE.name == "omni_plugins" else str(HERE.parents[1] / "omni_plugins")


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


def _ext_ml_pairs(st: str) -> list[tuple[int, int]]:
    if any(c not in ".()" for c in st):
        return []
    n = len(st)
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
    out = []
    for i in range(n):
        j = pt[i]
        if j > i:
            p = parent[i]
            if p < 0 or n_child[i] >= 2 or (p >= 0 and n_child[p] >= 2):
                out.append((i, j))
    return out


def install_nupack_backend(inv_work: str) -> None:
    omni_dir = _resolve_omni_plugins()
    if omni_dir not in sys.path:
        sys.path.insert(0, omni_dir)
    if inv_work not in sys.path:
        sys.path.insert(0, inv_work)
    solvers_dir = str(Path(inv_work) / "evolve_solvers")
    if solvers_dir not in sys.path:
        sys.path.insert(0, solvers_dir)

    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{ghome}/rhiju/rnanvil/engines", f"{home}/src/eterna_engines",
    ))
    lib_np_path = os.environ.get("RNANVIL_LIBNP", os.environ.get("SWITCH_LIBNUPACK", _first_existing(
        f"{eng_dir}/libnupack_eterna.so",
        f"{home}/src/eterna_engines/nupack_eterna/libnupack_eterna.so",
    )))
    np_home = os.environ.get("NUPACKHOME", _first_existing(
        f"{eng_dir}/nupack3.0.6",
        f"{home}/src/eterna_engines/nupack_eterna/nupack3.0.6",
    ))
    os.environ["NUPACKHOME"] = np_home
    np_lib = ctypes.CDLL(lib_np_path)
    np_lib.np_set_home.argtypes = [ctypes.c_char_p]
    np_lib.np_fold.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.c_double,
                               ctypes.c_char_p, ctypes.POINTER(ctypes.c_double)]
    np_lib.np_fold.restype = ctypes.c_int
    np_lib.np_energy.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_double,
                                 ctypes.POINTER(ctypes.c_double)]
    np_lib.np_energy.restype = ctypes.c_int
    np_lib.np_set_home(np_home.encode())

    import types
    import vienna2_backend

    np_mod = types.ModuleType("core._vienna")
    # Inherit helper/heuristic API from vienna2_backend (settings, suboptimal, partition, etc.)
    for name in dir(vienna2_backend):
        setattr(np_mod, name, getattr(vienna2_backend, name))

    _fold_cache: dict[str, tuple[str, float]] = {}

    def np_fold(seq: str):
        s = seq.upper().replace("T", "U")
        hit = _fold_cache.get(s)
        if hit is not None:
            return hit
        buf = ctypes.create_string_buffer(len(s) + 16)
        e = ctypes.c_double(0.0)
        rc = np_lib.np_fold(s.encode(), 0, 37.0, buf, ctypes.byref(e))
        if rc != 0:
            raise RuntimeError(f"np_fold failed rc={rc} len={len(s)}")
        res = (buf.value.decode(), round(float(e.value), 2))
        if len(_fold_cache) > 16384:
            _fold_cache.clear()
        _fold_cache[s] = res
        return res

    def np_energy(seq: str, structure: str) -> float:
        s = seq.upper().replace("T", "U")
        if len(s) != len(structure):
            return 999999.0
        e = ctypes.c_double(0.0)
        rc = np_lib.np_energy(s.encode(), structure.encode(), 37.0, ctypes.byref(e))
        if rc != 0:
            return 999999.0
        return round(float(e.value), 2)

    np_mod.fold = np_fold
    np_mod.energy = np_energy
    np_mod.fold_variant = np_fold
    np_mod.energy_variant = np_energy

    # Clear vienna2_backend's energy/fold caches shouldn't collide; override loop_energies with ext/ML GU guard
    _v2_loop_energies = vienna2_backend.loop_energies
    _ext_ml_cache: dict[str, list[tuple[int, int]]] = {}

    def np_loop_energies(seq: str, structure: str):
        s = seq.upper().replace("T", "U")
        terms = list(_v2_loop_energies(s, structure))
        em = _ext_ml_cache.get(structure)
        if em is None:
            em = _ext_ml_pairs(structure)
            if len(_ext_ml_cache) > 4096:
                _ext_ml_cache.clear()
            _ext_ml_cache[structure] = em
        for i, j in em:
            if s[i] + s[j] in ("GU", "UG"):
                terms.append(("external", (i, j), None, 200000.0))
        return terms

    np_mod.loop_energies = np_loop_energies
    np_mod.loop_energies_variant = np_loop_energies

    sys.modules["core._vienna"] = np_mod

    import core
    core._vienna = np_mod
    import core.evaluator as evaluator
    import core.api as api
    import core.oracle as oracle
    import core._mindp as mindp

    for mod_name, mod in list(sys.modules.items()):
        if mod is not None and (mod_name == "core" or mod_name.startswith("core.")):
            if hasattr(mod, "_vienna"):
                setattr(mod, "_vienna", np_mod)

    # Keep exact term dependencies matching dangles=1 + NuPACK hairpins (triloop/tetraloop)
    mindp.min_energy_sequences = vienna2_backend.min_energy_sequences
    # Patch _parse_args compatible call; ensure fold & energy point to NuPACK!
    assert core._vienna.fold is np_fold
    assert core._vienna.energy is np_energy
    assert evaluator._vienna is np_mod
    assert api._vienna is np_mod
    assert oracle._vienna is np_mod


def _enforce_half_locked_ext_ml(target: str, rules: dict | None) -> dict | None:
    if not rules:
        return rules
    locks_s = rules.get("locks")
    begin_s = rules.get("begin_sequence")
    if not locks_s or not begin_s or len(locks_s) != len(target):
        return rules
    em = set()
    for i, j in _ext_ml_pairs(target):
        em.add(i); em.add(j)
    if not em:
        return rules
    pt = _pair_table(target)
    locks = list(locks_s)
    begin = list(begin_s.upper().replace("T", "U"))
    for i in range(len(target)):
        j = pt[i]
        if j > i and (i in em or j in em) and (locks[i] == "x") != (locks[j] == "x"):
            li = i if locks[i] == "x" else j
            fp = j if locks[i] == "x" else i
            if begin[li] == "G":
                locks[fp] = "x"; begin[fp] = "C"
            elif begin[li] == "U":
                locks[fp] = "x"; begin[fp] = "A"
    nr = dict(rules)
    nr["locks"] = "".join(locks)
    nr["begin_sequence"] = "".join(begin)
    return nr


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv if argv is None else argv
    try:
        if len(argv) >= 4 and argv[1] == "-c":
            inv_work, spec = argv[3], json.loads(argv[4])
        elif len(argv) >= 3:
            inv_work, spec = argv[1], json.loads(argv[2])
        else:
            raise SystemExit(f"usage: {argv[0]} <inv_work> <spec_json>")
        install_nupack_backend(inv_work)
        rules = _enforce_half_locked_ext_ml(spec["target"], spec.get("rules"))
        from runner import run_solver
        r = run_solver(
            spec["solver"],
            spec["target"],
            seconds=spec["seconds"],
            seed=spec["seed"],
            cores=1,
            rules=rules,
            start=spec.get("start"),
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
