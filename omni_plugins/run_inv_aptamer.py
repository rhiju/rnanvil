#!/usr/bin/env python3
"""Drop-in child-process runner executing Amit Kohli's `inv_rna` solvers natively on
1-state fold_version >= 2 Vienna 1.8.5 and Vienna2 2.1.9 APTAMER puzzles.

Monkeypatches `core._vienna` (and `core._mindp.min_energy_sequences`, plus
`core.oracle.term_positions` for Vienna2) ONLY inside this isolated child process —
ZERO on-disk edits to `inv_rna`.

Supports both invocation forms:
  1. Direct:       python run_inv_aptamer.py <inv_work> <spec_json>
  2. INV_RNA_PY:   run_inv_aptamer.py -c <ignored_script> <inv_work> <spec_json>

Spec JSON fields:
  solver:   "solver_a" .. "solver_e"
  target:   dot-bracket string
  seconds:  float wall-clock budget
  seed:     int RNG seed
  cores:    int (use 1 on Vienna/Vienna2 aptamers for safety & <=2-core hygiene)
  rules:    inv_rna Validity dict or None
  folder:   "Vienna" (default) or "Vienna2"
  aptamer:  {"loop": [i, p, j, q] | null, "bonus": 486, "fold_version": 2}
            (or provide "states_json" / "row" and loop+bonus will be parsed identically to Judge)
  start:    optional starting sequence string
  capture_top: optional bool; if true, emits `top_feasible` and `top_infeasible` near-miss seeds

Emits a single line matching `rnanvil_omni.py`'s `INV_CHILD_SCRIPT` contract:
  @@RESULT@@{"solved": ..., "seq": ..., "gap": ..., "bp": ..., "folds": ..., "error": ...}
"""
from __future__ import annotations

import ctypes
import json
import math
import os
import subprocess
import sys
import threading
import traceback
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_libv1() -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rnanvil_dir = str(HERE.parent) if HERE.name == "omni_plugins" else (str(HERE.parents[1]) if len(HERE.parents) >= 2 else "")
    return _first_existing(
        os.environ.get("SWITCH_LIBRNA", ""),
        os.environ.get("RNANVIL_LIBV1", ""),
        f"{eng_dir}/libRNA_eterna.so" if eng_dir else "",
        f"{rnanvil_dir}/engines/libRNA_eterna.so" if rnanvil_dir else "",
        f"{ghome}/rhiju/rnanvil/engines/libRNA_eterna.so",
        f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
        f"{home}/src/eterna_engines/libRNA_eterna.so",
    )


def _resolve_v2site() -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rnanvil_dir = str(HERE.parent) if HERE.name == "omni_plugins" else (str(HERE.parents[1]) if len(HERE.parents) >= 2 else "")
    return _first_existing(
        os.environ.get("VIENNA2_SITE", ""),
        os.environ.get("RNANVIL_V2SITE", ""),
        f"{eng_dir}/vienna2_site" if eng_dir else "",
        f"{rnanvil_dir}/engines/vienna2_site" if rnanvil_dir else "",
        f"{ghome}/rhiju/rnanvil/engines/vienna2_site",
        f"{home}/src/eterna_engines/vienna2_site",
    )


def _resolve_omni_plugins() -> str:
    rnanvil_dir = str(HERE.parent) if HERE.name == "omni_plugins" else (str(HERE.parents[1]) if len(HERE.parents) >= 2 else "")
    candidates = [
        os.environ.get("RNANVIL_OMNI_PLUGINS", ""),
        str(HERE / "omni_plugins"),
        str(HERE),
        f"{rnanvil_dir}/omni_plugins" if rnanvil_dir else "",
    ]
    for c in candidates:
        if c and os.path.exists(os.path.join(c, "run_inv_vienna2.py")):
            return c
    return _first_existing(*candidates)


def pair_table(struct: str) -> List[int]:
    pt = [-1] * len(struct)
    stk: List[int] = []
    for i, c in enumerate(struct):
        if c == "(":
            stk.append(i)
        elif c == ")":
            if not stk:
                return pt
            j = stk.pop()
            pt[i] = j
            pt[j] = i
    return pt


def site_loop(site: List[int]) -> Optional[Tuple[int, int, int, int]]:
    """Exact match to eterna-validator `site_loop` (returns 1-based (i, p, j, q) or None)."""
    if not site:
        return None
    runs = [[int(site[0])]]
    for b in site[1:]:
        bi = int(b)
        if bi - runs[-1][-1] == 1:
            runs[-1].append(bi)
        else:
            runs.append([bi])
    if len(runs) != 2:
        return None
    return runs[0][0] + 1, runs[0][-1] + 1, runs[1][-1] + 1, runs[1][0] + 1


def has_site(struct: str, loop: Optional[Tuple[int, int, int, int]]) -> bool:
    """Exact match to `autokit_switch/kit/core/judge.py:has_site`."""
    if not loop:
        return False
    i, p, j, q = (int(x) - 1 for x in loop)
    if i < 0 or j >= len(struct) or p <= i or q >= j or p >= q:
        return False
    pt = pair_table(struct)
    return (
        pt[i] == j
        and pt[p] == q
        and all(pt[k] < 0 for k in range(i + 1, p))
        and all(pt[k] < 0 for k in range(q + 1, j))
    )


def parse_aptamer_spec(spec: Dict[str, Any]) -> Tuple[Optional[Tuple[int, int, int, int]], int, int]:
    """Return (loop_1based_or_None, bonus_pos_int, fold_version)."""
    if spec.get("aptamer"):
        apt = spec["aptamer"]
        fv = int(apt.get("fold_version", 2))
        bonus = int(apt.get("bonus") or 0)
        if bonus <= 0 and apt.get("concentration") is not None:
            conc = float(apt["concentration"])
            bonus = int(0.6 * math.log(conc / 3.0) * 100.0)
        loop_raw = apt.get("loop")
        if loop_raw is not None:
            lp = tuple(int(x) for x in loop_raw)
            return (lp[0], lp[1], lp[2], lp[3]), bonus, fv
        if apt.get("site") is not None and fv >= 2:
            return site_loop(list(apt["site"])), bonus, fv
        return None, bonus, fv
    states_raw = spec.get("states_json") or (spec.get("row") or {}).get("states") or ""
    if states_raw:
        sts = json.loads(states_raw) if isinstance(states_raw, str) else states_raw
        if isinstance(sts, list) and len(sts) == 1 and sts[0].get("type") == "aptamer":
            s0 = sts[0]
            fv = int(s0.get("fold_version", 1))
            conc = float(s0.get("concentration", 10000.0))
            sb = -0.6 * math.log(conc / 3.0) * 100.0
            bonus = int(-sb)  # truncates toward zero, matching Judge & EternaJS
            loop = site_loop(s0.get("site") or []) if fv >= 2 else None
            return loop, bonus, fv
    return None, 0, 1


class _Vienna2SiteWorker:
    """Persistent pipe client for `vienna2_site` (ViennaRNA 2.4.18 soft-constraint aptamer fold)."""

    def __init__(self, bin_path: str):
        self.bin_path = bin_path
        self.proc: Optional[subprocess.Popen] = None
        self.lock = threading.Lock()

    def _start(self) -> None:
        self.close()
        if not self.bin_path or not os.access(self.bin_path, os.X_OK):
            raise RuntimeError(f"vienna2_site not executable: {self.bin_path!r}")
        cmd = ["stdbuf", "-oL", self.bin_path]
        try:
            self.proc = subprocess.Popen(
                cmd,
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
                text=True,
                bufsize=1,
            )
        except FileNotFoundError:
            self.proc = subprocess.Popen(
                [self.bin_path],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
                text=True,
                bufsize=1,
            )

    def fold_site(self, seq: str, loop: Tuple[int, int, int, int], bonus: int) -> Tuple[str, float]:
        i, p, j, q = loop
        seq_u = seq.upper().replace("T", "U")
        req = f"{seq_u} {i} {p} {j} {q} {int(bonus)}\n"
        with self.lock:
            for _ in range(2):
                if self.proc is None or self.proc.poll() is not None:
                    self._start()
                assert self.proc is not None and self.proc.stdin is not None and self.proc.stdout is not None
                try:
                    self.proc.stdin.write(req)
                    self.proc.stdin.flush()
                    line = self.proc.stdout.readline()
                except Exception:
                    self.close()
                    continue
                if not line:
                    self.close()
                    continue
                parts = line.strip().split()
                if len(parts) >= 2 and len(parts[0]) == len(seq_u):
                    return parts[0], round(float(parts[1]), 2)
                self.close()
        raise RuntimeError("vienna2_site failed to fold sequence")

    def close(self) -> None:
        if self.proc is not None:
            try:
                if self.proc.stdin:
                    self.proc.stdin.close()
            except Exception:
                pass
            try:
                self.proc.terminate()
                self.proc.wait(timeout=2.0)
            except Exception:
                try:
                    self.proc.kill()
                except Exception:
                    pass
            self.proc = None


_SITE_WORKER_REF: List[_Vienna2SiteWorker] = []


def _patch_aptamer_ops(
    vmod: Any,
    mindp_mod: Any,
    fold_site_fn,
    loop: Optional[Tuple[int, int, int, int]],
    bonus: int,
    target_dangles: int,
) -> None:
    """Wrap `fold`, `energy`, `loop_energies`, `*_variant`, and `min_energy_sequences` on `vmod`."""
    if not loop or bonus <= 0:
        return
    i0, p0, j0, q0 = (x - 1 for x in loop)
    bonus_kcal = bonus / 100.0
    closing_0 = (i0, j0)
    inner_0 = (p0, q0)

    orig_fold = vmod.fold
    orig_energy = vmod.energy
    orig_loop_energies = vmod.loop_energies
    orig_fold_variant = getattr(vmod, "fold_variant", None)
    orig_energy_variant = getattr(vmod, "energy_variant", None)
    orig_loop_variant = getattr(vmod, "loop_energies_variant", None)
    orig_min_dp = mindp_mod.min_energy_sequences

    def _is_default_settings(settings) -> bool:
        if not settings:
            return True
        for k, v in settings.items():
            if k == "dangles" and v != target_dangles:
                return False
            if k == "temperature" and abs(float(v) - 37.0) > 1e-6:
                return False
            if k in ("no_lonely_pairs", "no_gu", "no_closing_gu") and int(v) != 0:
                return False
            if k == "tetraloops" and int(v) != 1:
                return False
        return True

    def apt_fold(seq: str):
        st, _e_site = fold_site_fn(seq, loop, bonus)
        # Match Judge's exact energy definition (base energy - bonus if site formed)
        # so e_target - e_pred matches Judge to 0.00 kcal/mol even across rounding boundaries.
        e = orig_energy(seq, st)
        if has_site(st, loop):
            e = round(e - bonus_kcal, 2)
        return st, e

    def apt_energy(seq: str, structure: str):
        e = orig_energy(seq, structure)
        if has_site(structure, loop):
            e = round(e - bonus_kcal, 2)
        return e

    def apt_loop_energies_raw(orig_fn, seq: str, structure: str):
        terms = orig_fn(seq, structure)
        if not has_site(structure, loop):
            return terms
        out = []
        applied = False
        for kind, closing, inner, e in terms:
            if not applied and kind in ("interior", "stack") and closing == closing_0 and inner == inner_0:
                out.append((kind, closing, inner, round(e - bonus_kcal, 2)))
                applied = True
            else:
                out.append((kind, closing, inner, e))
        if not applied:
            # Defensive fallback (should not happen for valid sites): preserve exact sum invariant
            out.append(("interior", closing_0, inner_0, round(-bonus_kcal, 2)))
        return out

    def apt_loop_energies(seq: str, structure: str):
        return apt_loop_energies_raw(orig_loop_energies, seq, structure)

    # Preserve .__wrapped__ because core/_vienna.py calls fold.__wrapped__ (partition_full)
    # and loop_energies.__wrapped__ (_loop_terms_raw)!
    orig_fold_w = getattr(orig_fold, "__wrapped__", orig_fold)
    orig_energy_w = getattr(orig_energy, "__wrapped__", orig_energy)
    orig_loop_w = getattr(orig_loop_energies, "__wrapped__", orig_loop_energies)
    apt_fold.__wrapped__ = lambda seq: (lambda st: (st, round(orig_energy_w(seq, st) - (bonus_kcal if has_site(st, loop) else 0.0), 2)))(fold_site_fn(seq, loop, bonus)[0])
    apt_energy.__wrapped__ = lambda seq, structure: round(orig_energy_w(seq, structure) - (bonus_kcal if has_site(structure, loop) else 0.0), 2)
    apt_loop_energies.__wrapped__ = lambda seq, structure: apt_loop_energies_raw(orig_loop_w, seq, structure)

    def apt_fold_variant(seq: str, settings=None):
        if _is_default_settings(settings):
            return apt_fold(seq)
        return orig_fold_variant(seq, settings=settings)

    def apt_energy_variant(seq: str, structure: str, settings=None):
        if _is_default_settings(settings):
            return apt_energy(seq, structure)
        return orig_energy_variant(seq, structure, settings=settings)

    def apt_loop_variant(seq: str, structure: str, settings=None):
        if _is_default_settings(settings):
            return apt_loop_energies(seq, structure)
        return orig_loop_variant(seq, structure, settings=settings)

    def apt_min_energy_sequences(target: str, fixed=None, k: int = 1, free_base: str = "A"):
        res = orig_min_dp(target, fixed=fixed, k=k, free_base=free_base)
        if has_site(target, loop):
            return [(sq, round(e - bonus_kcal, 2)) for sq, e in res]
        return res

    vmod.fold = apt_fold
    vmod.energy = apt_energy
    vmod.loop_energies = apt_loop_energies
    if orig_fold_variant is not None:
        vmod.fold_variant = apt_fold_variant
    if orig_energy_variant is not None:
        vmod.energy_variant = apt_energy_variant
    if orig_loop_variant is not None:
        vmod.loop_energies_variant = apt_loop_variant
    # Keep raw unpatched helpers accessible for parity tests & diagnostics
    vmod._apt_orig_fold = orig_fold
    vmod._apt_orig_energy = orig_energy
    vmod._apt_loop = loop
    vmod._apt_bonus = bonus
    mindp_mod.min_energy_sequences = apt_min_energy_sequences


def install_aptamer_backend(
    inv_work: str,
    folder: str,
    loop: Optional[Tuple[int, int, int, int]],
    bonus: int,
    fold_version: int = 2,
) -> None:
    """Install isolated aptamer-aware Vienna1 or Vienna2 backend inside this process ONLY.
    When `loop` is None (plain non-aptamer puzzle, or fv>=2 with non-2-run site), leaves
    plain Vienna1/Vienna2 fold untouched while keeping capture_top / start= working."""
    if loop and bonus > 0 and fold_version < 2:
        raise ValueError(f"run_inv_aptamer.py supports fold_version>=2 aptamers only (got {fold_version})")
    folder = "Vienna" if folder == "Vienna1" else folder
    if inv_work not in sys.path:
        sys.path.insert(0, inv_work)
    solvers_dir = str(Path(inv_work) / "evolve_solvers")
    if solvers_dir not in sys.path:
        sys.path.insert(0, solvers_dir)

    if folder == "Vienna2":
        plugins_dir = _resolve_omni_plugins()
        if plugins_dir and plugins_dir not in sys.path:
            sys.path.insert(0, plugins_dir)
        import run_inv_vienna2
        run_inv_vienna2.install_vienna2_backend(inv_work)
        import core._vienna as vmod
        import core._mindp as mindp
        if loop and bonus > 0:
            w = _Vienna2SiteWorker(_resolve_v2site())
            _SITE_WORKER_REF.append(w)
            _patch_aptamer_ops(vmod, mindp, w.fold_site, loop, bonus, target_dangles=2)
    else:
        # Vienna 1.8.5: keep inv_rna's full libRNA.so for pf_fold/inverse_fold/eos_debug/subopt,
        # and delegate fold_site strictly to libRNA_eterna.so's fold_with_binding_site!
        import core
        import core._vienna as vmod
        import core._mindp as mindp
        if loop and bonus > 0:
            libv1_path = _resolve_libv1()
            if not libv1_path or not os.path.exists(libv1_path):
                raise FileNotFoundError(f"libRNA_eterna.so not found (checked {libv1_path!r})")
            lib_et = ctypes.CDLL(libv1_path)
            lib_et.fold_with_binding_site.argtypes = [ctypes.c_char_p, ctypes.c_char_p] + [ctypes.c_int] * 5
            lib_et.fold_with_binding_site.restype = ctypes.c_float
            fc = ctypes.c_int.in_dll(lib_et, "fold_constrained")
            dangles = ctypes.c_int.in_dll(lib_et, "dangles")
            temp = ctypes.c_double.in_dll(lib_et, "temperature")
            et_lock = threading.RLock()

            def _fold_site_v1(seq: str, lp: Tuple[int, int, int, int], bon: int) -> Tuple[str, float]:
                seq_u = seq.upper().replace("T", "U")
                i, p, j, q = lp
                with et_lock:
                    fc.value = 0
                    dangles.value = 1
                    temp.value = 37.0
                    buf = ctypes.create_string_buffer(len(seq_u) + 1)
                    e = lib_et.fold_with_binding_site(seq_u.encode(), buf, i, p, j, q, int(bon))
                    return buf.value.decode(), round(float(e), 2)

            _patch_aptamer_ops(vmod, mindp, _fold_site_v1, loop, bonus, target_dangles=1)

        # Ensure every core.* module references the patched module object
        for mod_name, mod in list(sys.modules.items()):
            if mod is not None and (mod_name == "core" or mod_name.startswith("core.")):
                if hasattr(mod, "_vienna"):
                    setattr(mod, "_vienna", vmod)

        assert core._vienna is vmod


def _cleanup_workers() -> None:
    for w in _SITE_WORKER_REF:
        try:
            w.close()
        except Exception:
            pass
    _SITE_WORKER_REF.clear()


def _install_seed_capture(cap_feas: List[Tuple[int, float, str]], cap_infeas: List[Tuple[int, int, float, str]], max_keep: int = 8):
    """Monkeypatch Oracle._record inside this child process to keep top diverse feasible & bp_raw<=3 infeasible seeds."""
    import core.oracle as oracle_mod

    orig_record = oracle_mod.Oracle._record
    seen_f = set()
    seen_i = set()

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


def _parse_args(argv: List[str]) -> Tuple[str, Dict[str, Any]]:
    if len(argv) >= 4 and argv[1] == "-c":
        return argv[3], json.loads(argv[4]) if len(argv) >= 5 else json.loads(argv[2])
    if len(argv) >= 3:
        return argv[1], json.loads(argv[2])
    raise SystemExit(f"usage: {argv[0]} <inv_work> <spec_json>")


def main(argv: Optional[List[str]] = None) -> int:
    argv = sys.argv if argv is None else argv
    try:
        inv_work, spec = _parse_args(argv)
        folder = (spec.get("folder") or (spec.get("row") or {}).get("folder") or "Vienna").strip()
        if folder == "Vienna1":
            folder = "Vienna"
        loop, bonus, fv = parse_aptamer_spec(spec)
        install_aptamer_backend(inv_work, folder, loop, bonus, fold_version=fv)

        cap_feas: List[Tuple[int, float, str]] = []
        cap_infeas: List[Tuple[int, int, float, str]] = []
        if spec.get("capture_top"):
            _install_seed_capture(cap_feas, cap_infeas, max_keep=int(spec.get("capture_k", 8)))

        from runner import run_solver
        r = run_solver(
            spec["solver"],
            spec["target"],
            seconds=float(spec["seconds"]),
            seed=int(spec.get("seed", 0)),
            cores=int(spec.get("cores", 1)),
            rules=spec.get("rules"),
            start=spec.get("start"),
        )
        out: Dict[str, Any] = dict(
            solved=bool(r["solved"]),
            seq=r["seq"],
            gap=r["gap"],
            bp=r["bp"],
            folds=r["folds"],
            error=r["error"],
            aptamer_loop=list(loop) if loop else None,
            aptamer_bonus=bonus,
        )
        if spec.get("capture_top"):
            out["top_feasible"] = [{"bp": bp, "gap": gp, "seq": s} for bp, gp, s in cap_feas[: int(spec.get("capture_k", 8))]]
            out["top_infeasible"] = [{"bp": bp, "viol": v, "gap": gp, "seq": s} for bp, v, gp, s in cap_infeas[: int(spec.get("capture_k", 8))]]
            out["improvements"] = [
                {"bp": it.get("bp"), "gap": it.get("gap"), "solved": it.get("solved"), "seq": it.get("seq")}
                for it in (r.get("improvements") or [])[-12:]
                if it.get("seq")
            ]
    except BaseException:
        out = dict(
            solved=False,
            seq=None,
            gap=None,
            bp=None,
            folds=None,
            error=traceback.format_exc()[-600:],
        )
    finally:
        _cleanup_workers()
    print("@@RESULT@@" + json.dumps(out), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
