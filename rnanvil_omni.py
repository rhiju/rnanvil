#!/usr/bin/env python3
"""rnanvil-omni: Single unified zero-token CPU solver across all 6 Eterna engines.

Combines in one CLI with exact Judge verification (0 false positives):
  Tier 0: C++17 RNAnvil v2.1 (--threads 1, fork-parallel batch sieve)
  Tier 1: Engine-routed fast portfolio with per-puzzle early exit:
            - Vienna plain 1s:  au_lowgc_v12 (if L>=400, low GC) -> Amit's 5 inv_rna solvers -> top switch-lib single solvers
            - Vienna special:   s1_jieux / s1_mutated / s2_* / p1_* / q2_* -> inv_rna fallback (if no aptamer)
            - Vienna2 1s:       au_lowgc_v12 (if L>=400, low GC) -> p1_* / s1_jieux / s2_* / q2_*
            - Switches (V1/V2): r6_* / r5_* / r2_* / r3_* / r4_* / khopesh / punchline
            - EternaFold:       native-param ef_* DP kit -> o1/o2/o3 specialists
            - EFTK:             pk_* crossing-stem specialists + extra rnanvil seeds
            - LinearFoldE:      ef_* EternaFold-surrogate -> Judge-verified on real LinearFoldE (+ au_lowgc_v12 / o1/o2)
            - NuPACK:           np_gc900 / np_pk / np_sw / au_lowgc_v12 + r6/r2 for nested switches
  Tier 2: Deep escalation (optional, --tier2-s > 0) ONLY on Tier-1 survivors:
            deeper inv_rna (solver_a..e, cores=2, seeds 0..1) + wider autokit_switch specialists + extra rnanvil seeds.

Usage:
  rnanvil-omni --csv PUZZLES.csv --out OUT.jsonl [--ids ID1,ID2] [--shard I/N]
               [--workers W] [--tier0-s 15] [--tier1-s 90] [--tier2-s 0] [--resume]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import signal
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
OMNI_PLUGINS = HERE / "omni_plugins"
INV_V2_RUNNER = str(OMNI_PLUGINS / "run_inv_vienna2.py")
INV_APT_RUNNER = str(OMNI_PLUGINS / "run_inv_aptamer.py")
INV_NP_RUNNER = str(OMNI_PLUGINS / "run_inv_nupack_p4.py")
REPRO_RUNNER = str(OMNI_PLUGINS / "run_repro_solver.py")
RELAY_REPRO_PY = str(OMNI_PLUGINS / "relay_repro.py")
LNS_CPSAT_PY = str(OMNI_PLUGINS / "lns_cpsat_polish.py")
BOLTZ_BPP_PY = str(OMNI_PLUGINS / "boltz_bpp_polish.py")
INV_EF_RUNNER = str(OMNI_PLUGINS / "run_inv_efold.py")
INV_LFE_RUNNER = str(OMNI_PLUGINS / "run_inv_lfe.py")
EF_CEGAR_PY = str(OMNI_PLUGINS / "ef_cegar_sat.py")
EF_SA_BP1_PY = str(OMNI_PLUGINS / "ef_sa_bp1.py")
REPRO_V2_RUNNER = str(OMNI_PLUGINS / "run_repro_v2.py")
NP_QR_PY = str(OMNI_PLUGINS / "nupack_quota_repair.py")
SW_POLISH_P4_PY = str(OMNI_PLUGINS / "switch_polish_p4.py")
V2_BOLTZ_PY = str(OMNI_PLUGINS / "v2_boltz_repair.py")
SOLVER_F_PY = str(OMNI_PLUGINS / "solver_f_quota.py")
MOTIF_CLAMP_PY = str(OMNI_PLUGINS / "motif_clamp_solver.py")
MOTIF_CEGAR_PY = str(OMNI_PLUGINS / "motif_cegar.py")
EF_HYBRID_PY = str(OMNI_PLUGINS / "ef_hybrid_runner.py")
NP_POLISH_PY = str(OMNI_PLUGINS / "nupack_polish.py")
SW_POLISH_PY = str(OMNI_PLUGINS / "switch_polish.py")
LFE_POLISH_PY = str(OMNI_PLUGINS / "lfe_polish.py")
CSV_FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states", "num_cleared"]


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return candidates[0] if candidates else ""


def detect_env() -> Dict[str, str]:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{HERE}/engines",
        f"{ghome}/rhiju/rnanvil/engines",
        f"{home}/src/eterna_engines",
    ))
    rnanvil_bin = os.environ.get("RNANVIL_BIN", _first_existing(
        f"{HERE}/rnanvil",
        f"{ghome}/rhiju/rnanvil/rnanvil",
    ))
    sw_kit = os.environ.get("SWITCH_KIT_DIR", _first_existing(
        f"{HERE}/autokit_switch/kit",
        f"{ghome}/rhiju/rnanvil/autokit_switch/kit",
        f"{home}/src/autokit_switch/kit",
    ))
    sw_lib = os.environ.get("SWITCH_LIB_DIR", _first_existing(
        f"{HERE}/autokit_switch/library",
        f"{ghome}/rhiju/rnanvil/autokit_switch/library",
        f"{home}/src/autokit_switch/library",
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
    rnafold_v2 = os.environ.get("RNAFOLD_V2", _first_existing(
        f"{eng_dir}/RNAfold_v2",
        f"{eng_dir}/ViennaRNA-2.1.9/Progs/RNAfold",
        f"{home}/src/eterna_engines/ViennaRNA-2.1.9/Progs/RNAfold",
    ))
    rnaeval_v2 = os.environ.get("RNAEVAL_V2", _first_existing(
        f"{eng_dir}/RNAeval_v2",
        f"{eng_dir}/ViennaRNA-2.1.9/Progs/RNAeval",
        f"{home}/src/eterna_engines/ViennaRNA-2.1.9/Progs/RNAeval",
    ))
    cfbin = os.environ.get("RNANVIL_CFBIN", _first_existing(
        f"{eng_dir}/contrafold",
        f"{home}/src/eterna_engines/EternaFold/src/contrafold",
    ))
    efpar = os.environ.get("RNANVIL_EFPARAMS", _first_existing(
        f"{eng_dir}/EternaFoldParams.v1",
        f"{home}/src/eterna_engines/EternaFold/parameters/EternaFoldParams.v1",
    ))
    lfebin = os.environ.get("RNANVIL_LFE", _first_existing(
        f"{eng_dir}/linearfold_e",
        f"{home}/src/eterna_engines/LinearFold/linearfold_e",
    ))
    libnp = os.environ.get("RNANVIL_LIBNP", _first_existing(
        f"{eng_dir}/libnupack_eterna.so",
        f"{home}/src/eterna_engines/nupack_eterna/libnupack_eterna.so",
    ))
    nphome = os.environ.get("NUPACKHOME", _first_existing(
        f"{eng_dir}/nupack3.0.6",
        f"{home}/src/eterna_engines/nupack_eterna/nupack3.0.6",
    ))
    libef = os.environ.get("RNANVIL_LIBEF", _first_existing(
        f"{eng_dir}/libefold_fast.so",
        str(OMNI_PLUGINS / "libefold_fast.so"),
    ))
    repro_runs = os.environ.get("REPRO_RUNS_DIR", str(OMNI_PLUGINS / "repro_raw"))
    libv1_subopt = os.environ.get("RNANVIL_LIBV1_SUBOPT", _first_existing(
        f"{inv_work}/third_party/ViennaRNA-1.8.5/build/lib/libRNA.so",
        libv1,
    ))
    return {
        "RNANVIL_BIN": rnanvil_bin,
        "RNANVIL_ENGINES_DIR": eng_dir,
        "SWITCH_KIT_DIR": sw_kit,
        "SWITCH_LIB_DIR": sw_lib,
        "INV_RNA_WORK": inv_work,
        "INV_RNA_PY": inv_py,
        "RNANVIL_LIBV1": libv1,
        "RNANVIL_LIBV1_SUBOPT": libv1_subopt,
        "RNANVIL_LIBV2": libv2,
        "RNANVIL_V2SITE": v2site,
        "RNANVIL_CFBIN": cfbin,
        "RNANVIL_EFPARAMS": efpar,
        "RNANVIL_LIBEF": libef,
        "REPRO_RUNS_DIR": repro_runs,
        "RNANVIL_LFE": lfebin,
        "RNANVIL_LIBNP": libnp,
        "NUPACKHOME": nphome,
        "SWITCH_LIBRNA": libv1,
        "SWITCH_LIBRNA2": libv2,
        "SWITCH_LIBNUPACK": libnp,
        "NUMBA_CACHE_DIR": os.environ.get("NUMBA_CACHE_DIR", f"{os.environ['SCRATCH']}/cache/numba" if os.environ.get("SCRATCH") else "/tmp/rnanvil_numba_cache"),
        "ETERNAFOLD": cfbin,
        "ETERNAFOLD_PARAMS": efpar,
        "LINEARFOLD_E": lfebin,
        "VIENNA2_SITE": v2site,
        "RNAFOLD_V2": rnafold_v2,
        "RNAEVAL_V2": rnaeval_v2,
        "RNANVIL_OMNI_PLUGINS": str(OMNI_PLUGINS),
        "RNANVIL_INV_V2_RUNNER": INV_V2_RUNNER,
        "RNANVIL_INV_NP_RUNNER": INV_NP_RUNNER,
    }


def _child_env(cfg: Dict[str, str], extra: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    env = dict(os.environ)
    env.update(cfg)
    if extra:
        env.update(extra)
    return env


def _parse_puzzle_meta(row: dict) -> dict:
    folder = (row.get("folder") or "Vienna").strip()
    if folder == "Vienna1":
        folder = "Vienna"
    st = (row.get("structure") or "").strip()
    con = (row.get("constraints") or "SHAPE,0").strip()
    toks = [t.strip() for t in con.split(",") if t.strip()]
    keys = set(toks[::2]) - {"SHAPE"}
    max_gc = None
    min_gu = None
    min_au = None
    has_exotic = False
    has_consec = False
    for i in range(0, len(toks) - 1, 2):
        k, v = toks[i], toks[i + 1]
        if k == "GC":
            try:
                max_gc = int(v)
            except Exception:
                pass
        elif k == "GU":
            try:
                min_gu = int(v)
            except Exception:
                pass
        elif k == "AU":
            try:
                min_au = int(v)
            except Exception:
                pass
        elif k in ("AUMAX", "GUMAX", "GCMIN", "PAIRS"):
            has_exotic = True
        elif k.startswith("CONSECUTIVE"):
            has_consec = True
    raw_states = (row.get("states") or "").strip()
    n_states = 1
    has_aptamer = False
    apt_fv = 0
    has_scb = "structure_constrained_bases" in raw_states
    has_pk = any(c in st for c in "[]{}<>abcdefghijklmnopqrstuvwxyz")
    if raw_states:
        try:
            sts = json.loads(raw_states)
            if isinstance(sts, list) and sts:
                n_states = len(sts)
                for s in sts:
                    if s.get("type") == "aptamer":
                        has_aptamer = True
                        try:
                            apt_fv = max(apt_fv, int(s.get("fold_version") or 1))
                        except Exception:
                            apt_fv = max(apt_fv, 1)
                    if s.get("type") == "pseudoknot" or any(c in (s.get("secstruct") or "") for c in "[]{}<>abcdefghijklmnopqrstuvwxyz"):
                        has_pk = True
        except Exception:
            pass
    # Count lone (isolated) base pairs in primary dot-bracket structure
    n_lone = 0
    if st and not has_pk:
        pt = [-1] * len(st)
        stk = []
        for idx_c, ch in enumerate(st):
            if ch == "(":
                stk.append(idx_c)
            elif ch == ")" and stk:
                j_c = stk.pop()
                pt[idx_c] = j_c
                pt[j_c] = idx_c
        for i_c, j_c in enumerate(pt):
            if j_c > i_c:
                in_ok = (i_c + 1 < len(pt) and j_c - 1 >= 0 and pt[i_c + 1] == j_c - 1)
                out_ok = (i_c - 1 >= 0 and j_c + 1 < len(pt) and pt[i_c - 1] == j_c + 1)
                if not in_ok and not out_ok:
                    n_lone += 1
    has_locks = "x" in (row.get("locks") or "")
    has_quota = bool((keys & {"GC", "GU", "AU", "GCMIN", "GUMAX", "AUMAX", "PAIRS"}) or has_consec or has_locks)
    return {
        "folder": folder,
        "L": len(st),
        "n_states": n_states,
        "is_switch": n_states > 1,
        "has_aptamer": has_aptamer,
        "apt_fv": apt_fv,
        "has_pk": has_pk,
        "has_locks": has_locks,
        "has_exotic": has_exotic,
        "has_consec": has_consec,
        "has_quota": has_quota,
        "has_lone": n_lone > 0,
        "n_lone": n_lone,
        "has_scb": has_scb,
        "max_gc": max_gc,
        "min_gu": min_gu,
        "min_au": min_au,
        "keys": keys,
    }


def _inv_rules(row: dict) -> dict:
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
    locks = row.get("locks") or ""
    begin = row.get("begin_sequence") or ""
    has_locks = ("x" in locks and len(locks) == len(begin) == len(row["structure"]))
    return {
        "structure": row["structure"],
        "max_gc_pairs": max_gc,
        "min_gu_pairs": min_gu,
        "min_au_pairs": min_au,
        "locks": locks if has_locks else None,
        "begin_sequence": begin if has_locks else None,
        "max_consecutive": max_consec or None,
    }


# Authoritative Judge verification (in a short-lived subprocess for safety & NuPACK/Vienna global isolation)
JUDGE_VERIFY_SCRIPT = r"""
import csv, json, os, sys
sys.path.insert(0, sys.argv[1])
from core.judge import Judge
row = json.loads(sys.argv[2])
seq = sys.argv[3].strip().upper()
try:
    j = Judge(row)
    r = j.evaluate(seq)
    out = {"solved": bool(r["solved"]), "bp": r["bp"], "gap": r["gap"], "reasons": r["reasons"]}
except BaseException as e:
    out = {"solved": False, "bp": 999999, "gap": 999999.0, "reasons": [f"judge_err: {e}"]}
print("@@JUDGE@@" + json.dumps(out))
"""

INV_CHILD_SCRIPT = r"""
import json, sys, traceback
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[1] + "/evolve_solvers")
spec = json.loads(sys.argv[2])
try:
    from runner import run_solver
    r = run_solver(spec["solver"], spec["target"], seconds=spec["seconds"], seed=spec["seed"],
                   cores=spec["cores"], rules=spec["rules"])
    out = dict(solved=bool(r["solved"]), seq=r["seq"], gap=r["gap"], bp=r["bp"],
               folds=r["folds"], error=r["error"])
except BaseException:
    out = dict(solved=False, seq=None, gap=None, bp=None, folds=None,
               error=traceback.format_exc()[-500:])
print("@@RESULT@@" + json.dumps(out))
"""


def judge_verify(cfg: Dict[str, str], row: dict, seq: str, timeout: int = 120) -> Tuple[bool, int, float, List[str]]:
    if not seq:
        return False, 999999, 999999.0, ["empty seq"]
    env = _child_env(cfg)
    try:
        p = subprocess.run(
            [cfg["INV_RNA_PY"], "-c", JUDGE_VERIFY_SCRIPT, cfg["SWITCH_KIT_DIR"], json.dumps(row), seq],
            env=env, capture_output=True, text=True, timeout=timeout,
        )
        for ln in reversed(p.stdout.splitlines()):
            if ln.startswith("@@JUDGE@@"):
                d = json.loads(ln[len("@@JUDGE@@"):])
                return bool(d["solved"]), int(d.get("bp") or 0), float(d.get("gap") or 0.0), list(d.get("reasons") or [])
        return False, 999999, 999999.0, [f"no judge output rc={p.returncode}: {(p.stderr or p.stdout)[-200:]}"]
    except Exception as e:
        return False, 999999, 999999.0, [f"judge timeout/err: {e}"]


def _run_subprocess_json(cmd: List[str], env: Dict[str, str], cwd: str, timeout: int, prefix: str = "",
                         proc_list: Optional[List[subprocess.Popen]] = None,
                         proc_lock: Optional[threading.Lock] = None,
                         stop_event: Optional[threading.Event] = None) -> Tuple[dict, str]:
    if stop_event is not None and stop_event.is_set():
        return {}, "cancelled"
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         env=env, cwd=cwd, start_new_session=True)
    if proc_list is not None and proc_lock is not None:
        with proc_lock:
            if stop_event is not None and stop_event.is_set():
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except Exception:
                    pass
                p.communicate()
                return {}, "cancelled"
            proc_list.append(p)
    try:
        stdout, stderr = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except Exception:
            pass
        p.communicate()
        return {}, "timeout"
    finally:
        if proc_list is not None and proc_lock is not None:
            with proc_lock:
                if p in proc_list:
                    proc_list.remove(p)
    if stop_event is not None and stop_event.is_set():
        return {}, "cancelled"
    lines = stdout.splitlines()
    for ln in reversed(lines):
        if prefix:
            if ln.startswith(prefix):
                try:
                    return json.loads(ln[len(prefix):]), ""
                except Exception:
                    return {}, "bad_json"
        elif ln.strip().startswith("{"):
            try:
                return json.loads(ln.strip()), ""
            except Exception:
                return {}, "bad_json"
    return {}, (stderr or stdout)[-250:].strip()


def _tier1_plan(meta: dict, lib_dir: Path) -> List[Tuple[str, str, int, int, int]]:
    """Ordered list of (kit, solver, seconds, cores, seed_offset) for Tier 1."""
    lib_exists = lambda n: (lib_dir / n).exists()
    sw = lambda names, sec, sd=0: [("switch", n, sec, 1, sd + i) for i, n in enumerate(names) if lib_exists(n)]
    f = meta["folder"]
    L = meta["L"]
    low_gc_long = (L >= 400 and meta["max_gc"] is not None and meta["max_gc"] <= 25 and not meta["has_locks"] and not meta["has_aptamer"])
    jobs: List[Tuple[str, str, int, int, int]] = []

    if meta["is_switch"]:
        if f == "NuPACK":
            jobs += sw(["np_sw_8729228_g01.py", "r6_7285611_agent_g02.py", "r2_lowlyworm_agent_g08.py"], 40)
        else:
            jobs += sw([
                "r6_7285611_agent_g02.py",
                "r6_7324092_agent_g03.py",
                "r5_compaction_agent_g02.py",
                "r2_lowlyworm_agent_g08.py",
                "r2_hogwash_agent_g13.py",
                "r3_multi8_agent_g06.py",
            ], 25)
        return jobs

    if f == "Vienna":
        if not meta["has_aptamer"] and not meta["has_exotic"]:
            if low_gc_long:
                jobs += sw(["au_lowgc_v12.py"], 90, sd=0)
                jobs += sw(["au_lowgc_v12.py"], 60, sd=1)
            elif L >= 400:
                jobs += [("inv", "solver_c", 45, 1, 0),
                         ("inv", "solver_e", 45, 1, 0),
                         ("inv", "solver_a", 45, 1, 0)]
                if meta["max_gc"] is not None and meta["max_gc"] <= 40 and not meta["has_locks"]:
                    jobs += sw(["au_lowgc_v12.py"], 25, sd=0)
            else:
                # All 5 of Amit Kohli's inv_rna solvers within <=90s + top switch-lib single specialists
                jobs += [("inv", s, 18, 1, 0) for s in ("solver_c", "solver_a", "solver_e", "solver_d", "solver_b")]
                jobs += sw(["s1_jieux_agent_g01.py", "s2_4814191_agent_g02.py"], 18)
                jobs += sw(["p1_10117861_agent_g01.py", "p1_16648752_agent_g02.py"], 15)
        else:
            jobs += sw(["s1_jieux_agent_g01.py", "s2_4814191_agent_g02.py"], 25)
            jobs += sw(["p1_10117861_agent_g01.py", "s1_mutated_agent_g01.py", "s2_3942376_agent_g01.py"], 20)
            jobs += sw(["s2_4796776_agent_g02.py", "s2_4880784_agent_g02.py", "p1_16648752_agent_g02.py"], 15)
    elif f == "Vienna2":
        if low_gc_long:
            jobs += sw(["au_lowgc_v12.py"], 90, sd=0)
            jobs += sw(["au_lowgc_v12.py"], 60, sd=1)
        else:
            jobs += sw([
                "s2_3942376_agent_g01.py",
                "s2_4814191_agent_g02.py",
                "s1_jieux_agent_g01.py",
                "p1_10117861_agent_g01.py",
                "p1_13658822_agent_g01.py",
                "p1_16648752_agent_g02.py",
            ], 25)
    elif f == "EternaFold":
        if meta["has_locks"]:
            jobs += sw(["ef_locked_16664488_g01.py", "ef_short_16649417_g01.py"], 45)
            jobs += sw(["ef_long900_16664185_g01.py"], 35)
            jobs += sw(["o1_16655684_agent_g03.py"], 25)
        else:
            jobs += sw(["ef_short_16649417_g01.py", "ef_long900_16664185_g01.py"], 45)
            jobs += sw(["o1_16655684_agent_g03.py", "o2_16500238_agent_g03.py"], 25)
            jobs += sw(["o1_14310146_agent_g01.py"], 20)
    elif f == "EternaFoldThreshknot":
        jobs += sw([
            "pk_13191723_agent_g05.py",
            "pk_13203013_agent_g04.py",
            "pk_13216398_agent_g03.py",
            "pk_13282893_agent_g03.py",
        ], 30)
        jobs += [("rnanvil", "rnanvil_s1", 30, 1, 1)]
    elif f == "LinearFoldE":
        jobs += [("lfe_polish", "lfe_polish.py", 150, 1, 0)]
    elif f == "NuPACK":
        if meta["has_pk"]:
            jobs += sw(["np_pk_11385461_g01.py"], 45)
        elif low_gc_long:
            jobs += sw(["np_gc900_16664797_g01.py", "au_lowgc_v12.py"], 60)
        else:
            jobs += sw(["au_lowgc_v12.py", "s1_jieux_agent_g01.py", "p1_10117861_agent_g01.py"], 35)
    return jobs


def _tier2_plan(meta: dict, lib_dir: Path, tier2_s: float) -> List[Tuple[str, str, int, int, int]]:
    """Ordered list of (kit, solver, seconds, cores, seed_offset) for Pass-4 Tier-2 concurrent escalation."""
    lib_exists = lambda n: (lib_dir / n).exists()
    sw = lambda names, sec, sd=0: [("switch", n, sec, 1, sd + i) for i, n in enumerate(names) if lib_exists(n)]
    f = meta["folder"]
    L = meta["L"]
    p3_bp = meta.get("p3_bp")
    jobs: List[Tuple[str, str, int, int, int]] = []

    if meta["is_switch"]:
        if f == "NuPACK":
            jobs += [
                ("switch_polish_p4", "switch_polish_p4.py", 180, 1, 0),
                ("switch", "np_sw_8729228_g01.py", 150, 1, 0),
                ("switch", "np_sw_8729228_g01.py", 150, 1, 1),
                ("switch", "np_sw_8729228_g01.py", 150, 1, 2),
                ("switch", "np_sw_8729228_g01.py", 150, 1, 3),
                ("rnanvil", "rnanvil_np_sw0", 180, 1, 0),
                ("rnanvil", "rnanvil_np_sw1", 180, 1, 1),
                ("rnanvil", "rnanvil_np_sw2", 180, 1, 2),
            ]
            jobs += sw([
                "r6_8691831_agent_g01.py",
                "r7_14247408_agent_g02.py",
                "r7_5270739_agent_g03.py",
                "r6_7285611_agent_g02.py",
                "r2_lowlyworm_agent_g08.py",
            ], 120, sd=0)
        elif f == "Vienna2":
            jobs += [
                ("switch", "r6_8691831_agent_g01.py", 120, 1, 0),
                ("switch", "r6_8691831_agent_g01.py", 120, 1, 1),
                ("switch", "r6_8691831_agent_g01.py", 120, 1, 2),
                ("switch_polish_p4", "switch_polish_p4.py", 150, 1, 0),
                ("rnanvil", "rnanvil_s2_0", 150, 1, 0),
            ]
            prio = [
                "v2_8613490_agent_g02.py",
                "v2_8682895_agent_g01.py",
                "v2_8710065_agent_g01.py",
                "r7_14247408_agent_g02.py",
                "r7_5270739_agent_g03.py",
                "r6_7285611_agent_g02.py",
                "r6_7324092_agent_g03.py",
                "q2_5268513_agent_g01.py",
                "q2_13957288_agent_g01.py",
                "r5_compaction_agent_g02.py",
                "r3_multi8_agent_g06.py",
                "r2_lowlyworm_agent_g08.py",
            ]
            jobs += sw(prio, 90, sd=0)
            jobs += [("rnanvil", "rnanvil_s2_1", 150, 1, 1)]
            prio_set = set(prio) | {"r6_8691831_agent_g01.py"}
            rest = sorted(p.name for p in lib_dir.glob("*.py")
                          if p.name not in prio_set and p.name.startswith(("v2_", "r7_", "r6_", "q2_", "r5_", "r4_", "r3_", "r2_", "khopesh", "tripper", "punchline", "trigamy6", "microswitch")))
            jobs += sw(rest, 60, sd=10)
        else:
            jobs += [
                ("switch", "r6_8691831_agent_g01.py", 120, 1, 0),
                ("switch", "r6_8691831_agent_g01.py", 120, 1, 1),
                ("switch", "r6_8691831_agent_g01.py", 120, 1, 2),
                ("switch_polish_p4", "switch_polish_p4.py", 150, 1, 0),
                ("rnanvil", "rnanvil_s2_0", 150, 1, 0),
            ]
            prio = [
                "r7_14247408_agent_g02.py",
                "r7_5270739_agent_g03.py",
                "v2_8613490_agent_g02.py",
                "q2_5268513_agent_g01.py",
                "q2_13957288_agent_g01.py",
                "q2_10988473_agent_g04.py",
                "q2_5298125_agent_g05.py",
                "r6_7285611_agent_g02.py",
                "r6_7324092_agent_g03.py",
                "r5_compaction_agent_g02.py",
                "r5_thirteenth_agent_g01.py",
                "r4_milkyway_agent_g09.py",
                "r3_multi8_agent_g06.py",
                "r3_wow427_agent_g06.py",
                "r2_lowlyworm_agent_g08.py",
                "r2_hogwash_agent_g13.py",
                "r2_dessert_agent_g03.py",
                "khopesh_scratch_g04.py",
                "punchline_kit_g04.py",
                "tripper_kit_g01.py",
                "trigamy6_kit_g02.py",
                "microswitch20_kit_g02.py",
            ]
            jobs += sw(prio, 90, sd=0)
            jobs += [("rnanvil", "rnanvil_s2_1", 150, 1, 1)]
            prio_set = set(prio) | {"r6_8691831_agent_g01.py"}
            rest = sorted(p.name for p in lib_dir.glob("*.py")
                          if p.name not in prio_set and p.name.startswith(("v2_", "r7_", "r2_", "r3_", "r4_", "r5_", "r6_", "q2_", "khopesh", "tripper", "punchline", "trigamy6", "microswitch")))
            jobs += sw(rest, 60, sd=10)
        return jobs

    if f == "Vienna":
        top_p1 = [
            "p1_16531553_agent_g01.py",
            "p1_13532337_agent_g01.py",
            "p1_1597352_agent_g01.py",
            "p1_16538889_agent_g01.py",
            "p1_16646614_agent_g01.py",
            "q2_13957288_agent_g01.py",
            "p1_1540342_agent_g01.py",
            "p1_16652155_agent_g01.py",
            "p1_1512324_agent_g01.py",
            "p1_1614287_agent_g01.py",
            "p1_1534678_agent_g01.py",
            "p1_13658822_agent_g01.py",
            "p1_14344590_agent_g02.py",
            "p1_1893785_agent_g04.py",
            "p1_10117861_agent_g01.py",
        ]
        if p3_bp == 0:
            jobs += [
                ("lns_cpsat", "lns_cpsat_polish.py", 120, 1, 0),
                ("rnanvil", "rnanvil_u1_bp0", 60, 1, 0),
                ("repro", "solver_d_warm", 210, 1, 0),
                ("repro", "p99_quota", 210, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 0),
                ("repro", "p97_quota", 180, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 1),
                ("solver_f", "solver_f_quota.py", 90, 1, 0),
                ("relay_repro", "relay_repro.py", 180, 1, 0),
                ("repro", "p100b_quota", 180, 1, 0),
            ]
        elif meta["has_aptamer"] and meta["apt_fv"] >= 2:
            jobs += [
                ("repro", "solver_d_warm", 240, 1, 0),
                ("repro", "p99_quota", 240, 1, 0),
                ("repro", "p97_quota", 210, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 0),
                ("lns_cpsat", "lns_cpsat_polish.py", 100, 1, 0),
                ("repro", "solver_c_warm", 210, 1, 0),
                ("inv_apt", "solver_c", 210, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 1),
                ("boltz_bpp", "boltz_bpp_polish.py", 75, 1, 0),
                ("relay_repro", "relay_repro.py", 180, 1, 0),
                ("solver_f", "solver_f_quota.py", 90, 1, 0),
            ]
            jobs += sw(top_p1[:8] + ["s1_jieux_agent_g01.py", "s2_4814191_agent_g02.py"], 75, sd=5)
            jobs += [("rnanvil", "rnanvil_warm", 120, 1, 0)]
        elif meta["has_aptamer"]:
            jobs += [("switch", "p1_16648752_agent_g02.py", 240, 1, 0),
                     ("switch", "p1_16648752_agent_g02.py", 240, 1, 1)]
            jobs += sw(top_p1 + ["s1_jieux_agent_g01.py", "s2_4814191_agent_g02.py"], 90, sd=3)
            jobs += [("rnanvil", "rnanvil_s3", 120, 1, 0)]
        elif (not meta["has_quota"]) and meta["has_lone"]:
            jobs += [
                ("lns_cpsat", "lns_cpsat_polish.py", 120, 1, 0),
                ("repro", "solver_d_warm", 240, 1, 0),
                ("motif_clamp", "motif_clamp_solver.py", 120, 1, 0),
                ("repro", "p99_quota", 240, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 0),
                ("repro", "solver_c_warm", 210, 1, 0),
                ("boltz_bpp", "boltz_bpp_polish.py", 75, 1, 0),
                ("relay_repro", "relay_repro.py", 180, 1, 0),
                ("repro", "p97_quota", 180, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 1),
            ]
            jobs += sw(top_p1[:8], 90, sd=5)
            jobs += [("motif_cegar", "motif_cegar.py", 60, 1, 0),
                     ("rnanvil", "rnanvil_warm", 120, 1, 0)]
        else:
            jobs += [
                ("repro", "solver_d_warm", 270, 1, 0),
                ("repro", "p99_quota", 270, 1, 0),
                ("lns_cpsat", "lns_cpsat_polish.py", 120, 1, 0),
                ("repro", "p97_quota", 240, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 0),
                ("repro", "solver_c_warm", 240, 1, 0),
                ("repro", "p100b_quota", 210, 1, 0),
                ("boltz_bpp", "boltz_bpp_polish.py", 75, 1, 0),
                ("relay_repro", "relay_repro.py", 180, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 1),
            ]
            if L <= 180:
                jobs += [("repro", "p100a_quota", 180, 1, 0)]
            jobs += [("solver_f", "solver_f_quota.py", 90, 1, 0)]
            if meta["has_lone"]:
                jobs += [("motif_clamp", "motif_clamp_solver.py", 100, 1, 0)]
            if L >= 400 and meta["max_gc"] is not None and meta["max_gc"] <= 40 and not meta["has_locks"]:
                jobs += sw(["au_lowgc_v12.py"], 120, sd=3)
            jobs += sw(top_p1 + ["s1_jieux_agent_g01.py", "s2_4814191_agent_g02.py"], 90, sd=5)
            jobs += [("repro", "p94_quota", 150, 1, 0),
                     ("rnanvil", "rnanvil_warm", 120, 1, 0)]
    elif f == "Vienna2":
        jobs += [
            ("switch", "p1_16648752_agent_g02.py", 270, 1, 0),
            ("repro_v2", "p100b", 240, 1, 0),
            ("switch", "q2_13957288_agent_g01.py", 240, 1, 0),
            ("inv_apt" if (meta["has_aptamer"] and meta["apt_fv"] >= 2) else "repro",
             "solver_d" if (meta["has_aptamer"] and meta["apt_fv"] >= 2) else "solver_d_warm", 240, 1, 0),
            ("rnanvil", "rnanvil_v2_warm0", 180, 1, 0),
            ("repro_v2", "p99", 240, 1, 0),
            ("repro_v2", "p97", 210, 1, 0),
            ("switch", "p1_16648752_agent_g02.py", 240, 1, 1),
            ("repro", "solver_c_warm", 210, 1, 0),
            ("v2_boltz", "v2_boltz_repair.py", 90, 1, 0),
            ("solver_f", "solver_f_quota.py", 90, 1, 0),
        ]
        prio_v2 = ["p1_16531553_agent_g01.py", "p1_13532337_agent_g01.py", "p1_1597352_agent_g01.py",
                   "p1_16538889_agent_g01.py", "p1_16646614_agent_g01.py",
                   "p1_13658822_agent_g01.py", "p1_10117861_agent_g01.py",
                   "s2_3942376_agent_g01.py", "s2_4814191_agent_g02.py", "s1_jieux_agent_g01.py"]
        jobs += sw(prio_v2, 75, sd=5)
        if L >= 400 and meta["max_gc"] is not None and meta["max_gc"] <= 40 and not meta["has_locks"]:
            jobs += sw(["au_lowgc_v12.py"], 90, sd=3)
        jobs += [("rnanvil", "rnanvil_v2_warm1", 150, 1, 1)]
    elif f == "EternaFold":
        jobs += [
            ("inv_efold", "p100b", 180, 1, 0),
            ("inv_efold", "solver_d", 180, 1, 0),
            ("ef_cegar_sat", "ef_cegar_sat.py", 90, 1, 0),
            ("inv_efold", "solver_c", 180, 1, 0),
            ("ef_hybrid", "ef_hybrid_runner.py", 210, 1, 0),
        ]
        if L >= 150:
            jobs += [("ef_sa_bp1", "ef_sa_bp1.py", 120, 1, 0)]
        jobs += [
            ("inv_efold", "p99", 180, 1, 0),
            ("inv_efold", "solver_a", 180, 1, 0),
            ("rnanvil", "rnanvil_ef_warm0", 210, 1, 0),
            ("inv_efold", "solver_e", 150, 1, 0),
            ("ef_cegar_sat", "ef_cegar_sat.py", 90, 1, 1),
        ]
        jobs += sw(["ef_long900_16664185_g01.py", "ef_short_16649417_g01.py", "ef_locked_16664488_g01.py"], 150, sd=2)
        jobs += [("rnanvil", "rnanvil_ef_warm1", 180, 1, 1)]
    elif f == "EternaFoldThreshknot":
        jobs += [("rnanvil", "rnanvil_tk_s0", 240, 1, 0),
                 ("rnanvil", "rnanvil_tk_s1", 240, 1, 1)]
        all_pk = sorted(p.name for p in lib_dir.glob("*.py") if p.name.startswith("pk_"))
        jobs += sw(all_pk, 120, sd=0)
    elif f == "LinearFoldE":
        jobs += [
            ("lfe_polish", "lfe_polish.py", 300, 2, 0),
            ("inv_lfe", "solver_a", 240, 1, 0),
            ("ef_cegar_sat", "ef_cegar_sat.py", 90, 1, 0),
            ("inv_lfe", "solver_d", 240, 1, 0),
            ("inv_lfe", "solver_c", 240, 1, 0),
            ("lfe_polish_sa", "lfe_polish.py", 240, 2, 1),
            ("inv_lfe", "p100b", 180, 1, 0),
            ("ef_surr", "ef_long900_16664185_g01.py", 120, 1, 0),
            ("ef_surr", "ef_short_16649417_g01.py", 120, 1, 0),
            ("ef_surr", "ef_locked_16664488_g01.py", 120, 1, 0),
            ("lfe_polish", "lfe_polish.py", 240, 2, 2),
        ]
    elif f == "NuPACK":
        if meta["has_pk"]:
            jobs += [
                ("rnanvil", "rnanvil_np_pk0", 240, 1, 0),
                ("rnanvil", "rnanvil_np_pk1", 240, 1, 1),
                ("rnanvil", "rnanvil_np_pk2", 240, 1, 2),
                ("switch", "np_pk_11385461_g01.py", 180, 1, 0),
                ("switch", "np_pk_11385461_g01.py", 180, 1, 1),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 0),
            ]
        else:
            jobs += [
                ("switch", "p1_16648752_agent_g02.py", 270, 1, 0),
                ("switch", "q2_13957288_agent_g01.py", 240, 1, 0),
                ("nupack_qr", "nupack_quota_repair.py", 210, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 270, 1, 1),
                ("inv_np", "solver_c", 240, 1, 0) if L <= 450 else ("rnanvil", "rnanvil_np_lg0", 240, 1, 0),
                ("switch", "p1_16648752_agent_g02.py", 240, 1, 2),
                ("switch", "q2_13957288_agent_g01.py", 210, 1, 1),
            ]
            if L <= 450:
                jobs += [
                    ("inv_np", "solver_a", 210, 1, 0),
                    ("inv_np", "solver_d", 210, 1, 0),
                    ("inv_np", "p100b", 210, 1, 0),
                    ("inv_np", "solver_e", 210, 1, 0),
                ]
            jobs += [
                ("rnanvil", "rnanvil_np_s0", 240, 1, 0),
                ("rnanvil", "rnanvil_np_s1", 240, 1, 1),
            ]
            jobs += sw(["np_gc900_16664797_g01.py"], 180, sd=3)
            jobs += sw(["au_lowgc_v12.py"], 120, sd=4)
            jobs += [("nupack_qr", "nupack_quota_repair.py", 180, 1, 1)]
    return jobs

def _is_constraint_reason(reasons: list) -> bool:
    if not reasons:
        return False
    low = "; ".join(str(r) for r in reasons).lower()
    return any(tok in low for tok in ("gc", "gu", "au", "lock", "consecutive", "quota", "pair", "viol", "forbidden"))


def _pool_push(pool: List[Tuple[int, float, str]], bp: int, gap: float, seq: str, max_len: int = 8) -> None:
    if not seq:
        return
    seq = seq.strip().upper()
    if not seq:
        return
    key = (int(bp), float(gap or 0.0))
    for idx, (eb, eg, es) in enumerate(pool):
        if es == seq:
            if key < (eb, eg):
                pool[idx] = (key[0], key[1], seq)
                pool.sort(key=lambda x: (x[0], x[1]))
            return
    pool.append((key[0], key[1], seq))
    pool.sort(key=lambda x: (x[0], x[1]))
    if len(pool) > max_len:
        del pool[max_len:]


def _clean_rna_seq(seq: str, expected_len: int) -> str:
    if not seq:
        return ""
    s = str(seq).strip().upper().replace("T", "U")
    if len(s) != expected_len or any(c not in "ACGU" for c in s):
        return ""
    return s


def solve_puzzle_tiers(row: dict, cfg: Dict[str, str], tier0_rec: Optional[dict],
                       tier1_s: float, tier2_s: float, seed_base: int = 0, sub_workers: int = 1,
                       seed_rec: Optional[dict] = None) -> dict:
    pid = str(row["puzzle_id"])
    meta = _parse_puzzle_meta(row)
    t_start = time.time()
    best_bp = int(tier0_rec["bp"]) if (tier0_rec and tier0_rec.get("bp") is not None) else 999999
    best_gap = float(tier0_rec["gap"]) if (tier0_rec and tier0_rec.get("gap") is not None) else 999999.0
    best_reasons = list(tier0_rec.get("reasons") or []) if tier0_rec else []
    best_stage = str(tier0_rec.get("stage") or "") if tier0_rec else ""
    tier0_elapsed = float(tier0_rec.get("elapsed_s") or 0.0) if tier0_rec else 0.0
    near_thresh = 14 if meta["L"] >= 600 else 10

    feas_pool: List[Tuple[int, float, str]] = []
    infeas_pool: List[Tuple[int, float, str]] = []
    ef_surr_pool: List[Tuple[int, float, str]] = []
    sw_near_pool: List[Tuple[int, float, str]] = []

    meta["p3_bp"] = None
    if seed_rec:
        p3_bp = seed_rec.get("bp")
        p3_bp_i = int(p3_bp) if isinstance(p3_bp, (int, float)) else 99
        meta["p3_bp"] = int(p3_bp) if isinstance(p3_bp, (int, float)) else None
        p3_gap = float(seed_rec.get("gap") or 0.0)
        p3_reasons = list(seed_rec.get("reasons") or [])
        s_feas = _clean_rna_seq(seed_rec.get("best_feas_seq") or "", meta["L"])
        s_near = _clean_rna_seq(seed_rec.get("best_near_seq") or "", meta["L"])
        if meta["is_switch"]:
            if s_near:
                _pool_push(sw_near_pool, p3_bp_i, p3_gap, s_near, max_len=6)
            if s_feas and s_feas != s_near:
                _pool_push(sw_near_pool, p3_bp_i, p3_gap, s_feas, max_len=6)
        elif meta["folder"] == "LinearFoldE":
            if s_feas:
                _pool_push(ef_surr_pool, p3_bp_i, p3_gap, s_feas, max_len=8)
                if p3_bp_i > 0 and not _is_constraint_reason(p3_reasons):
                    _pool_push(feas_pool, p3_bp_i, p3_gap, s_feas, max_len=8)
                else:
                    _pool_push(infeas_pool, p3_bp_i, p3_gap, s_feas, max_len=8)
            if s_near and s_near != s_feas:
                _pool_push(ef_surr_pool, p3_bp_i, p3_gap, s_near, max_len=8)
                _pool_push(infeas_pool, p3_bp_i, p3_gap, s_near, max_len=8)
        elif not meta["has_pk"]:
            is_bad_q = (p3_bp_i == 0) or _is_constraint_reason(p3_reasons)
            if is_bad_q:
                if s_feas:
                    _pool_push(infeas_pool, p3_bp_i, p3_gap, s_feas, max_len=8)
                if s_near and s_near != s_feas:
                    _pool_push(infeas_pool, p3_bp_i, p3_gap, s_near, max_len=8)
            else:
                if s_feas:
                    _pool_push(feas_pool, p3_bp_i, p3_gap, s_feas, max_len=8)
                if s_near and s_near != s_feas:
                    _pool_push(infeas_pool, p3_bp_i, p3_gap, s_near, max_len=8)

    if tier0_rec and not tier0_rec.get("solved") and tier0_rec.get("sequence"):
        t0_seq = str(tier0_rec["sequence"]).strip().upper()
        if meta["is_switch"]:
            if best_bp <= 18:
                _pool_push(sw_near_pool, best_bp, best_gap, t0_seq, max_len=6)
        elif not meta["has_pk"]:
            if best_bp > 0 and not _is_constraint_reason(best_reasons) and best_bp <= near_thresh:
                _pool_push(feas_pool, best_bp, best_gap, t0_seq, max_len=8)
            elif best_bp <= 5:
                _pool_push(infeas_pool, best_bp, best_gap, t0_seq, max_len=8)

    # Skip invalid_puzzle immediately (e.g., float GU specs)
    if tier0_rec and tier0_rec.get("stage") == "invalid_puzzle":
        return {
            "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
            "states": meta["n_states"], "length": meta["L"], "constraints": row.get("constraints", ""),
            "has_locks": meta["has_locks"], "num_cleared": int(row.get("num_cleared") or 0),
            "solved": False, "tier": -1, "solver": "invalid_puzzle",
            "elapsed_s": round(tier0_elapsed, 3), "bp": None, "gap": None,
            "reasons": best_reasons[:5], "verified": False, "sequence": "",
            "best_feas_seq": "", "best_near_seq": "",
        }

    # If Tier 0 solved it, verify strictly via Judge!
    if tier0_rec and tier0_rec.get("solved") and tier0_rec.get("sequence"):
        ok, bp, gap, reasons = judge_verify(cfg, row, tier0_rec["sequence"])
        if ok:
            return {
                "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
                "states": meta["n_states"], "length": meta["L"], "constraints": row.get("constraints", ""),
                "has_locks": meta["has_locks"], "num_cleared": int(row.get("num_cleared") or 0),
                "solved": True, "tier": 0, "solver": f"rnanvil:{best_stage}",
                "elapsed_s": round(tier0_elapsed, 3), "bp": 0, "gap": 0.0,
                "reasons": [], "verified": True, "sequence": tier0_rec["sequence"],
            }
        # Rare edge case: continue to Tier 1/2 if Judge rejected
        best_reasons = [f"t0_judge_reject: {'; '.join(reasons)}"]

    # Fast precheck for Judge-unsupported NuPACK PSEUDOKNOT,0 / structure_constrained_bases
    if (meta["folder"] == "NuPACK" and "PSEUDOKNOT" in meta["keys"]) or meta["has_scb"]:
        dummy_s = "A" * max(1, meta["L"])
        _, _, _, jrs = judge_verify(cfg, row, dummy_s, timeout=30)
        jtxt = "; ".join(jrs).lower()
        if "not supported" in jtxt or "only supported on" in jtxt:
            return {
                "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
                "states": meta["n_states"], "length": meta["L"], "constraints": row.get("constraints", ""),
                "has_locks": meta["has_locks"], "num_cleared": int(row.get("num_cleared") or 0),
                "solved": False, "tier": -1, "solver": "unsupported_by_judge",
                "elapsed_s": round(tier0_elapsed + (time.time() - t_start), 3),
                "bp": None, "gap": None, "reasons": jrs[:5], "verified": False, "sequence": "",
                "best_feas_seq": "", "best_near_seq": "",
            }

    lib_dir = Path(cfg["SWITCH_LIB_DIR"])
    kit_dir = Path(cfg["SWITCH_KIT_DIR"])
    inv_work = Path(cfg["INV_RNA_WORK"])

    def _make_win(tier_num: int, solver_tag: str, seq: str) -> dict:
        return {
            "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
            "states": meta["n_states"], "length": meta["L"], "constraints": row.get("constraints", ""),
            "has_locks": meta["has_locks"], "num_cleared": int(row.get("num_cleared") or 0),
            "solved": True, "tier": tier_num, "solver": solver_tag,
            "elapsed_s": round(tier0_elapsed + (time.time() - t_start), 3),
            "bp": 0, "gap": 0.0, "reasons": [], "verified": True, "sequence": seq,
        }

    def run_plan(tier_num: int, plan: list, total_budget: float, n_sub: int = 1) -> Optional[dict]:
        nonlocal best_bp, best_gap, best_reasons, best_stage
        t_tier = time.time()
        deadline = t_tier + total_budget
        state_lock = threading.Lock()
        proc_lock = threading.Lock()
        active_procs: List[subprocess.Popen] = []
        stop_event = threading.Event()
        winner_box: List[dict] = []

        def kill_siblings() -> None:
            stop_event.set()
            with proc_lock:
                ps = list(active_procs)
            for pr in ps:
                try:
                    if pr.poll() is None:
                        os.killpg(pr.pid, signal.SIGKILL)
                except Exception:
                    pass

        with tempfile.TemporaryDirectory(prefix=f"omni_{pid}_") as td:
            pcsv = Path(td) / "p.csv"
            with pcsv.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
                w.writeheader()
                w.writerow({k: row.get(k, "") for k in CSV_FIELDS})
            psurr = Path(td) / "surr.csv"
            if meta["folder"] == "LinearFoldE":
                with psurr.open("w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
                    w.writeheader()
                    r2 = {k: row.get(k, "") for k in CSV_FIELDS}
                    r2["folder"] = "EternaFold"
                    w.writerow(r2)

            def _snapshot_seeds(max_n: int = 4, include_infeas: bool = True) -> List[str]:
                out_s: List[str] = []
                with state_lock:
                    if meta["is_switch"]:
                        src = list(sw_near_pool)
                    elif meta["folder"] == "LinearFoldE":
                        src = list(ef_surr_pool) + list(feas_pool) + (list(infeas_pool) if include_infeas else [])
                    else:
                        src = list(feas_pool) + (list(infeas_pool) if include_infeas else [])
                for _, _, sq in src:
                    if sq and sq not in out_s:
                        out_s.append(sq)
                        if len(out_s) >= max_n:
                            break
                return out_s

            def exec_item(idx_item) -> None:
                idx, item = idx_item
                if stop_event.is_set():
                    return
                rem = deadline - time.time()
                if rem <= 1.5:
                    return
                if len(item) == 4:
                    kit, solver, sec, cores = item
                    sd = seed_base
                else:
                    kit, solver, sec, cores, sd = item
                    sd = seed_base + sd  # Fixed: always offset seeds across both Tier 1 and Tier 2!
                use_s = max(2, int(min(sec, rem)))
                hard_to = use_s + (150 if meta["L"] >= 800 else 60)

                if kit == "switch":
                    env = _child_env(cfg, {"SWITCH_PUZZLES": str(pcsv)})
                    cmd = [cfg["INV_RNA_PY"], str(kit_dir / "runner.py"), str(lib_dir / solver), pid, str(use_s), str(sd)]
                    d, err = _run_subprocess_json(cmd, env, str(kit_dir), hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                elif kit == "ef_surr":
                    env = _child_env(cfg, {"SWITCH_PUZZLES": str(psurr)})
                    cmd = [cfg["INV_RNA_PY"], str(kit_dir / "runner.py"), str(lib_dir / solver), pid, str(use_s), str(sd)]
                    d, err = _run_subprocess_json(cmd, env, str(kit_dir), hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                elif kit in ("inv", "inv_surr", "inv_v2", "inv_apt", "inv_np", "inv_efold", "inv_lfe", "repro_v2"):
                    spec = {"target": row["structure"], "solver": solver, "seconds": float(use_s),
                            "seed": sd, "cores": 1 if kit in ("inv_apt", "inv_np", "inv_efold", "inv_lfe", "repro_v2") else cores,
                            "rules": _inv_rules(row)}
                    if kit == "inv_apt":
                        spec["states_json"] = row.get("states", "")
                        spec["folder"] = meta["folder"]
                        spec["capture_top"] = True
                        spec["capture_k"] = 4
                    if kit in ("inv_efold", "inv_lfe", "repro_v2", "inv_np"):
                        s_list = _snapshot_seeds(max_n=2, include_infeas=(kit not in ("inv_np",)))
                        if s_list:
                            spec["start"] = s_list[0]
                        if kit in ("inv_efold", "inv_lfe"):
                            spec["capture_top"] = True
                            spec["capture_k"] = 6
                        if kit in ("repro_v2", "inv_np"):
                            spec["repro_runs_dir"] = cfg.get("REPRO_RUNS_DIR", "")
                    env = _child_env(cfg)
                    if kit == "inv_v2":
                        cmd = [cfg["INV_RNA_PY"], INV_V2_RUNNER, str(inv_work), json.dumps(spec)]
                    elif kit == "inv_apt":
                        cmd = [cfg["INV_RNA_PY"], INV_APT_RUNNER, str(inv_work), json.dumps(spec)]
                    elif kit == "inv_np":
                        cmd = [cfg["INV_RNA_PY"], INV_NP_RUNNER, str(inv_work), json.dumps(spec)]
                    elif kit == "inv_efold":
                        cmd = [cfg["INV_RNA_PY"], INV_EF_RUNNER, str(inv_work), json.dumps(spec)]
                    elif kit == "inv_lfe":
                        cmd = [cfg["INV_RNA_PY"], INV_LFE_RUNNER, str(inv_work), json.dumps(spec)]
                    elif kit == "repro_v2":
                        cmd = [cfg["INV_RNA_PY"], REPRO_V2_RUNNER, str(inv_work), json.dumps(spec)]
                    else:
                        cmd = [cfg["INV_RNA_PY"], "-c", INV_CHILD_SCRIPT, str(inv_work), json.dumps(spec)]
                    d, err = _run_subprocess_json(cmd, env, str(inv_work), hard_to, prefix="@@RESULT@@",
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                elif kit == "repro":
                    s_list = _snapshot_seeds(max_n=6, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], REPRO_RUNNER,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--solver", solver, "--seconds", str(use_s),
                        "--seed", str(sd), "--cores", "1",
                        "--capture-top", "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", s_list[0]]
                        if len(s_list) > 1:
                            cmd += ["--extra-seqs-json", json.dumps(s_list[1:])]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence") and not d.get("seq"):
                        d["seq"] = d["sequence"]
                elif kit == "relay_repro":
                    s_list = _snapshot_seeds(max_n=2, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], RELAY_REPRO_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", s_list[0]]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to + 60,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "lns_cpsat":
                    s_list = _snapshot_seeds(max_n=4, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], LNS_CPSAT_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", ",".join(s_list)]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "boltz_bpp":
                    s_list = _snapshot_seeds(max_n=3, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], BOLTZ_BPP_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", ",".join(s_list)]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "ef_cegar_sat":
                    s_list = _snapshot_seeds(max_n=4, include_infeas=True)
                    if not s_list:
                        return
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], EF_CEGAR_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--init-seq", ",".join(s_list),
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "ef_sa_bp1":
                    s_list = _snapshot_seeds(max_n=2, include_infeas=True)
                    if not s_list:
                        return
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], EF_SA_BP1_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--init-seq", s_list[0],
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "nupack_qr":
                    s_list = _snapshot_seeds(max_n=4, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], NP_QR_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd),
                        "--rnanvil-bin", cfg["RNANVIL_BIN"], "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", ",".join(s_list)]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "switch_polish_p4":
                    s_list = _snapshot_seeds(max_n=4, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], SW_POLISH_P4_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", ",".join(s_list)]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "v2_boltz":
                    s_list = _snapshot_seeds(max_n=2, include_infeas=True)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], V2_BOLTZ_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", s_list[0]]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit in ("lfe_polish", "lfe_polish_sa"):
                    pol_py = os.environ.get("RNANVIL_LFE_POLISH", LFE_POLISH_PY)
                    env = _child_env(cfg)
                    s_list = _snapshot_seeds(max_n=6, include_infeas=True)
                    ef_s = 0 if kit == "lfe_polish_sa" else (
                        min(45, max(0, int(use_s * 0.20))) if s_list else min(90 if tier_num >= 2 else 48, max(0, int(use_s * 0.35)))
                    )
                    cmd = [
                        cfg["INV_RNA_PY"], pol_py,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--workers", str(max(1, cores)),
                        "--ef-surr-s", str(ef_s), "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        sf_lfe = Path(td) / f"lfe_in_{tier_num}_{idx}_{sd}.txt"
                        sf_lfe.write_text("\n".join(s_list) + "\n")
                        cmd += ["--init-seqs-file", str(sf_lfe)]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "solver_f":
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], SOLVER_F_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "motif_clamp":
                    mc_py = os.environ.get("RNANVIL_MOTIF_CLAMP", MOTIF_CLAMP_PY)
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], mc_py,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "motif_cegar":
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], MOTIF_CEGAR_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "ef_hybrid":
                    s_list = _snapshot_seeds(max_n=3, include_infeas=True)
                    env = _child_env(cfg)
                    ef_kit_s = max(25, int(use_s * 0.45))
                    cmd = [
                        cfg["INV_RNA_PY"], EF_HYBRID_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--ef-kit-s", str(ef_kit_s),
                        "--seed", str(sd), "--json",
                    ]
                    if s_list:
                        cmd += ["--init-seq", ",".join(s_list)]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "nupack_polish":
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], NP_POLISH_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd),
                        "--rnanvil-bin", cfg["RNANVIL_BIN"], "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "switch_polish":
                    env = _child_env(cfg)
                    cmd = [
                        cfg["INV_RNA_PY"], SW_POLISH_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif kit == "rnanvil":
                    tmp_out = Path(td) / f"rn_{tier_num}_{idx}_{sd}.jsonl"
                    env = _child_env(cfg)
                    cmd = [cfg["RNANVIL_BIN"], "--csv", str(pcsv), "--ids", pid, "--out", str(tmp_out),
                           "--seconds", str(use_s), "--jobs", "1", "--threads", "1", "--seed", str(sd)]
                    if not meta["is_switch"] and not meta["has_pk"]:
                        if meta["folder"] == "NuPACK":
                            s_list = _snapshot_seeds(max_n=4, include_infeas=False)
                        else:
                            s_list = _snapshot_seeds(max_n=6, include_infeas=True)
                        if s_list and (solver.endswith("_warm") or "warm" in solver or solver == "rnanvil_u1_bp0"):
                            stsv_i = Path(td) / f"rn_in_{tier_num}_{idx}_{sd}.tsv"
                            with stsv_i.open("w") as sf:
                                for sq_i in s_list:
                                    sf.write(f"{pid}\t{sq_i}\n")
                            cmd += ["--init-tsv", str(stsv_i)]
                            if solver == "rnanvil_u1_bp0":
                                cmd += ["--polish-only"]
                        elif s_list and meta["folder"] == "NuPACK":
                            stsv_i = Path(td) / f"rn_in_{tier_num}_{idx}_{sd}.tsv"
                            with stsv_i.open("w") as sf:
                                for sq_i in s_list:
                                    sf.write(f"{pid}\t{sq_i}\n")
                            cmd += ["--init-tsv", str(stsv_i)]
                    _, err = _run_subprocess_json(cmd, env, td, hard_to,
                                                  proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    d = {}
                    if tmp_out.exists():
                        for ln in tmp_out.read_text().splitlines():
                            if ln.strip():
                                d = json.loads(ln)
                                d["seq"] = d.get("sequence")
                else:
                    return

                if stop_event.is_set():
                    return
                nonlocal best_bp, best_gap, best_reasons, best_stage
                seq = (d.get("seq") or "").strip().upper()
                claimed = bool(d.get("solved"))
                bp = d.get("bp")
                gap = d.get("gap")
                rs_raw = d.get("reasons") or []
                rs_list = rs_raw if isinstance(rs_raw, list) else [str(rs_raw)]
                is_surr = kit in ("ef_surr", "inv_surr")
                is_inv_fam = kit in ("inv", "inv_v2", "inv_apt", "inv_np", "inv_efold", "inv_lfe", "repro_v2", "repro")
                is_p4_pol = kit in (
                    "rnanvil", "solver_f", "motif_clamp", "ef_hybrid", "nupack_polish",
                    "relay_repro", "lns_cpsat", "boltz_bpp", "ef_cegar_sat", "ef_sa_bp1",
                    "nupack_qr", "v2_boltz", "switch_polish_p4", "lfe_polish", "lfe_polish_sa",
                )

                if bp is not None and not is_surr:
                    with state_lock:
                        bp_i = int(bp)
                        gap_f = float(gap or 0.0)
                        if (bp_i, gap_f) < (best_bp, best_gap):
                            best_bp = bp_i
                            best_gap = gap_f
                            best_reasons = rs_list
                            best_stage = f"{kit}:{solver}"
                        if seq:
                            if meta["is_switch"]:
                                if bp_i <= 18:
                                    _pool_push(sw_near_pool, bp_i, gap_f, seq, max_len=6)
                            elif meta["folder"] == "LinearFoldE":
                                _pool_push(ef_surr_pool, bp_i, gap_f, seq, max_len=8)
                                if bp_i > 0 and bp_i <= near_thresh and not _is_constraint_reason(rs_list):
                                    _pool_push(feas_pool, bp_i, gap_f, seq, max_len=8)
                                elif bp_i <= 5:
                                    _pool_push(infeas_pool, bp_i, gap_f, seq, max_len=8)
                            elif not meta["has_pk"]:
                                if bp_i == 0 and not claimed:
                                    _pool_push(infeas_pool, bp_i, gap_f, seq, max_len=8)
                                elif (is_inv_fam and bp_i <= 14 and not _is_constraint_reason(rs_list)) or (
                                    is_p4_pol and bp_i <= near_thresh and not _is_constraint_reason(rs_list)
                                ):
                                    _pool_push(feas_pool, bp_i, gap_f, seq, max_len=8)
                                elif bp_i <= 5:
                                    _pool_push(infeas_pool, bp_i, gap_f, seq, max_len=8)
                        # Ingest extra top_feasible / top_infeasible from inv_apt / repro / inv_efold / inv_lfe / solver_f!
                        if not meta["is_switch"] and not meta["has_pk"]:
                            for item_f in (d.get("top_feasible") or []):
                                s_f = (item_f.get("seq") or "").strip().upper()
                                ibp = item_f.get("bp")
                                if s_f and ibp is not None and 0 < int(ibp) <= 14:
                                    _pool_push(feas_pool, int(ibp), float(item_f.get("gap") or 0.0), s_f, max_len=8)
                                elif s_f and ibp == 0:
                                    _pool_push(infeas_pool, 0, float(item_f.get("gap") or 0.0), s_f, max_len=8)
                            for item_i in (d.get("top_infeasible") or []):
                                s_i = (item_i.get("seq") or "").strip().upper()
                                if s_i and item_i.get("bp") is not None and int(item_i["bp"]) <= 5:
                                    _pool_push(infeas_pool, int(item_i["bp"]), float(item_i.get("gap") or 0.0), s_i, max_len=8)

                # For LinearFoldE ef_surr: NEVER overwrite best_bp with unverified surrogate bp==0!
                # Verify via Judge and stash EVERY unique sequence into ef_surr_pool for lfe_polish --init-seqs-file.
                if is_surr and seq and meta["folder"] == "LinearFoldE":
                    ok, vbp, vgap, vreasons = judge_verify(cfg, row, seq)
                    if ok:
                        with state_lock:
                            if not winner_box:
                                winner_box.append(_make_win(tier_num, f"{kit}:{solver}:s{sd}", seq))
                        kill_siblings()
                        return
                    with state_lock:
                        _pool_push(ef_surr_pool, vbp, vgap, seq, max_len=8)
                        if (vbp, vgap) < (best_bp, best_gap):
                            best_bp, best_gap, best_reasons = vbp, vgap, vreasons
                            best_stage = f"{kit}:{solver}"
                    return

                # Strict Judge verification on EVERY candidate claiming solved (or surrogate / bp==0)!
                if seq and (claimed or is_surr or bp == 0):
                    ok, vbp, vgap, vreasons = judge_verify(cfg, row, seq)
                    if ok:
                        with state_lock:
                            if not winner_box:
                                winner_box.append(_make_win(tier_num, f"{kit}:{solver}:s{sd}", seq))
                        kill_siblings()
                        return
                    if is_surr:
                        with state_lock:
                            if (vbp, vgap) < (best_bp, best_gap):
                                best_bp, best_gap, best_reasons = vbp, vgap, vreasons
                                best_stage = f"{kit}:{solver}"

            indexed = list(enumerate(plan))
            if n_sub <= 1:
                for pair in indexed:
                    exec_item(pair)
                    if stop_event.is_set() or (deadline - time.time()) <= 1.5:
                        break
            else:
                with ThreadPoolExecutor(max_workers=n_sub) as sub_ex:
                    futs = [sub_ex.submit(exec_item, pair) for pair in indexed]
                    for fut in as_completed(futs):
                        try:
                            fut.result()
                        except Exception as exc:
                            print(f"[rnanvil-omni] WARN {pid} exec_item exception: {exc!r}", file=sys.stderr, flush=True)
                        if stop_event.is_set():
                            break

            # ---- Post-tier multi-seed finishing chain (Pass 4, runs ONLY if no winner yet!) ----
            if not winner_box:
                env = _child_env(cfg)
                # 1. Vienna / Vienna2 / EternaFold 1-state non-PK: multi-seed rnanvil u1-v3 --init-tsv --polish-only
                if (not meta["is_switch"] and not meta["has_pk"] and
                        meta["folder"] in ("Vienna", "Vienna2", "EternaFold") and
                        (feas_pool or infeas_pool)):
                    seeds: List[str] = []
                    for _, _, sq in feas_pool[:6]:
                        if sq not in seeds:
                            seeds.append(sq)
                    for _, _, sq in infeas_pool[:4]:
                        if sq not in seeds:
                            seeds.append(sq)
                    if seeds:
                        stsv = Path(td) / f"seeds_{tier_num}.tsv"
                        with stsv.open("w") as sf:
                            for sq in seeds:
                                sf.write(f"{pid}\t{sq}\n")
                        tmp_pol = Path(td) / f"rn_u1_pol_{tier_num}.jsonl"
                        cmd = [
                            cfg["RNANVIL_BIN"], "--csv", str(pcsv), "--ids", pid,
                            "--init-tsv", str(stsv), "--polish-only",
                            "--seconds", "55", "--jobs", "1", "--threads", "1", "--seed", str(seed_base),
                            "--out", str(tmp_pol),
                        ]
                        _run_subprocess_json(cmd, env, td, 110)
                        if tmp_pol.exists():
                            dp = {}
                            for ln in tmp_pol.read_text().splitlines():
                                if ln.strip().startswith("{"):
                                    dp = json.loads(ln)
                            pseq = (dp.get("sequence") or "").strip().upper()
                            if pseq:
                                pbp = dp.get("bp")
                                pgap = float(dp.get("gap") or 0.0)
                                prs = dp.get("reasons") or []
                                if pbp is not None and (int(pbp), pgap) < (best_bp, best_gap):
                                    best_bp, best_gap, best_reasons = int(pbp), pgap, list(prs)
                                    best_stage = f"rnanvil_u1_polish:{dp.get('stage','')}"
                                if dp.get("solved") or dp.get("bp") == 0:
                                    ok, _, _, _ = judge_verify(cfg, row, pseq)
                                    if ok:
                                        winner_box.append(_make_win(tier_num, f"rnanvil_u1_polish:{dp.get('stage','')}", pseq))
                                elif not _is_constraint_reason(prs) and pbp is not None and int(pbp) <= near_thresh:
                                    _pool_push(feas_pool, int(pbp), pgap, pseq, max_len=8)
                                elif pbp is not None and int(pbp) <= 5:
                                    _pool_push(infeas_pool, int(pbp), pgap, pseq, max_len=8)
                    # 1b. Vienna 1-state: lns_cpsat finishing polish on top 4 seeds
                    if not winner_box and meta["folder"] == "Vienna":
                        lns_seeds = _snapshot_seeds(max_n=4, include_infeas=True)
                        if lns_seeds:
                            cmd = [
                                cfg["INV_RNA_PY"], LNS_CPSAT_PY,
                                "--csv", str(pcsv), "--puzzle-id", pid,
                                "--init-seq", ",".join(lns_seeds), "--seconds", "50",
                                "--seed", str(seed_base), "--json",
                            ]
                            dlns, _ = _run_subprocess_json(cmd, env, td, 100)
                            lseq = (dlns.get("sequence") or "").strip().upper()
                            if lseq and (dlns.get("solved") or dlns.get("bp") == 0):
                                ok, _, _, _ = judge_verify(cfg, row, lseq)
                                if ok:
                                    winner_box.append(_make_win(tier_num, f"lns_cpsat_finish:{dlns.get('stage','')}", lseq))
                            elif lseq and dlns.get("bp") is not None:
                                lbp = int(dlns["bp"]); lgp = float(dlns.get("gap") or 0.0)
                                lrs = list(dlns.get("reasons") or [])
                                if (lbp, lgp) < (best_bp, best_gap):
                                    best_bp, best_gap, best_reasons = lbp, lgp, lrs
                                    best_stage = f"lns_cpsat_finish:{dlns.get('stage','')}"
                                if lbp > 0 and not _is_constraint_reason(lrs) and lbp <= near_thresh:
                                    _pool_push(feas_pool, lbp, lgp, lseq, max_len=8)
                    # 1c. Vienna2 1-state: repro_v2:p100b finishing polish on top seed
                    if not winner_box and meta["folder"] == "Vienna2":
                        v2_seeds = _snapshot_seeds(max_n=2, include_infeas=True)
                        if v2_seeds:
                            spec_v2 = {
                                "target": row["structure"], "solver": "p100b", "seconds": 90.0,
                                "seed": seed_base + 77, "cores": 1, "rules": _inv_rules(row),
                                "start": v2_seeds[0], "repro_runs_dir": cfg.get("REPRO_RUNS_DIR", ""),
                            }
                            dv2, _ = _run_subprocess_json(
                                [cfg["INV_RNA_PY"], REPRO_V2_RUNNER, str(inv_work), json.dumps(spec_v2)],
                                env, str(inv_work), 140, prefix="@@RESULT@@",
                            )
                            vseq = (dv2.get("seq") or "").strip().upper()
                            if vseq and (dv2.get("solved") or dv2.get("bp") == 0):
                                ok, _, _, _ = judge_verify(cfg, row, vseq)
                                if ok:
                                    winner_box.append(_make_win(tier_num, "repro_v2_finish:p100b", vseq))
                    # 1d. EternaFold 1-state: ef_cegar_sat finishing pass on newly collected seeds
                    if not winner_box and meta["folder"] == "EternaFold":
                        ef_seeds = _snapshot_seeds(max_n=4, include_infeas=True)
                        if ef_seeds:
                            cmd = [
                                cfg["INV_RNA_PY"], EF_CEGAR_PY,
                                "--csv", str(pcsv), "--puzzle-id", pid,
                                "--init-seq", ",".join(ef_seeds), "--seconds", "60",
                                "--seed", str(seed_base + 11), "--json",
                            ]
                            defc, _ = _run_subprocess_json(cmd, env, td, 120)
                            eseq = (defc.get("sequence") or "").strip().upper()
                            if eseq and (defc.get("solved") or defc.get("bp") == 0):
                                ok, _, _, _ = judge_verify(cfg, row, eseq)
                                if ok:
                                    winner_box.append(_make_win(tier_num, f"ef_cegar_finish:{defc.get('stage','')}", eseq))
                    # 2. Vienna / Vienna2 1-state: warm-started solver_f_quota.py on top 2 distinct seeds
                    if not winner_box and meta["folder"] in ("Vienna", "Vienna2"):
                        sf_seeds: List[str] = []
                        if feas_pool:
                            sf_seeds.append(feas_pool[0][2])
                        if infeas_pool and infeas_pool[0][0] <= 2 and infeas_pool[0][2] not in sf_seeds:
                            sf_seeds.append(infeas_pool[0][2])
                        for si, sq in enumerate(sf_seeds[:2]):
                            cmd = [
                                cfg["INV_RNA_PY"], SOLVER_F_PY,
                                "--csv", str(pcsv), "--puzzle-id", pid,
                                "--init-seq", sq, "--seconds", "40",
                                "--seed", str(seed_base + si), "--json",
                            ]
                            dsf, _ = _run_subprocess_json(cmd, env, td, 85)
                            sfseq = (dsf.get("sequence") or "").strip().upper()
                            if sfseq and (dsf.get("solved") or dsf.get("bp") == 0):
                                ok, _, _, _ = judge_verify(cfg, row, sfseq)
                                if ok:
                                    winner_box.append(_make_win(tier_num, f"solver_f_finish:{dsf.get('stage','')}", sfseq))
                                    break
                            elif sfseq and dsf.get("bp") is not None:
                                sbp = int(dsf["bp"]); sgp = float(dsf.get("gap") or 0.0)
                                srs = list(dsf.get("reasons") or [])
                                if (sbp, sgp) < (best_bp, best_gap):
                                    best_bp, best_gap, best_reasons = sbp, sgp, srs
                                    best_stage = f"solver_f_finish:{dsf.get('stage','')}"
                                if sbp > 0 and not _is_constraint_reason(srs) and sbp <= near_thresh:
                                    _pool_push(feas_pool, sbp, sgp, sfseq, max_len=8)

                # 3. LinearFoldE 1-state: hand ALL collected seeds into lfe_polish --init-seqs-file -> ef_cegar_sat
                elif not meta["is_switch"] and meta["folder"] == "LinearFoldE" and (ef_surr_pool or feas_pool or infeas_pool):
                    lfe_seeds = _snapshot_seeds(max_n=6, include_infeas=True)
                    sfile = Path(td) / f"lfe_seeds_{tier_num}.txt"
                    sfile.write_text("\n".join(lfe_seeds) + "\n")
                    pol_py = os.environ.get("RNANVIL_LFE_POLISH", LFE_POLISH_PY)
                    cmd = [
                        cfg["INV_RNA_PY"], pol_py,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--init-seqs-file", str(sfile), "--ef-surr-s", "0",
                        "--seconds", "120", "--workers", "2",
                        "--seed", str(seed_base), "--json",
                    ]
                    dlfe, _ = _run_subprocess_json(cmd, env, td, 210)
                    lseq = (dlfe.get("sequence") or "").strip().upper()
                    if lseq and (dlfe.get("solved") or dlfe.get("bp") == 0):
                        ok, _, _, _ = judge_verify(cfg, row, lseq)
                        if ok:
                            winner_box.append(_make_win(tier_num, f"lfe_handoff_finish:{dlfe.get('stage','')}", lseq))
                    elif lseq and dlfe.get("bp") is not None:
                        lbp = int(dlfe["bp"]); lgp = float(dlfe.get("gap") or 0.0)
                        if (lbp, lgp) < (best_bp, best_gap):
                            best_bp, best_gap, best_reasons = lbp, lgp, list(dlfe.get("reasons") or [])
                            best_stage = f"lfe_handoff_finish:{dlfe.get('stage','')}"
                        _pool_push(ef_surr_pool, lbp, lgp, lseq, max_len=8)
                    if not winner_box:
                        ef_seeds = _snapshot_seeds(max_n=4, include_infeas=True)
                        if ef_seeds:
                            cmd = [
                                cfg["INV_RNA_PY"], EF_CEGAR_PY,
                                "--csv", str(pcsv), "--puzzle-id", pid,
                                "--init-seq", ",".join(ef_seeds), "--seconds", "60",
                                "--seed", str(seed_base + 11), "--json",
                            ]
                            defc, _ = _run_subprocess_json(cmd, env, td, 120)
                            eseq = (defc.get("sequence") or "").strip().upper()
                            if eseq and (defc.get("solved") or defc.get("bp") == 0):
                                ok, _, _, _ = judge_verify(cfg, row, eseq)
                                if ok:
                                    winner_box.append(_make_win(tier_num, f"lfe_cegar_finish:{defc.get('stage','')}", eseq))

                # 4. NuPACK nested 1-state: nupack_quota_repair FIRST on ALL seeds;
                #    ONLY pass strictly feas_pool (viol==0) into rnanvil --polish-only!
                elif (not meta["is_switch"] and meta["folder"] == "NuPACK" and not meta["has_pk"] and
                      (feas_pool or infeas_pool)):
                    np_seeds = _snapshot_seeds(max_n=6, include_infeas=True)
                    if np_seeds:
                        cmd = [
                            cfg["INV_RNA_PY"], NP_QR_PY,
                            "--csv", str(pcsv), "--puzzle-id", pid,
                            "--init-seq", ",".join(np_seeds), "--seconds", "90",
                            "--seed", str(seed_base), "--rnanvil-bin", cfg["RNANVIL_BIN"], "--json",
                        ]
                        dnq, _ = _run_subprocess_json(cmd, env, td, 150)
                        nseq = (dnq.get("sequence") or "").strip().upper()
                        if nseq and (dnq.get("solved") or dnq.get("bp") == 0):
                            ok, _, _, _ = judge_verify(cfg, row, nseq)
                            if ok:
                                winner_box.append(_make_win(tier_num, f"nupack_qr_finish:{dnq.get('stage','')}", nseq))
                        elif nseq and dnq.get("bp") is not None:
                            nbp = int(dnq["bp"]); ngp = float(dnq.get("gap") or 0.0)
                            nrs = list(dnq.get("reasons") or [])
                            if (nbp, ngp) < (best_bp, best_gap):
                                best_bp, best_gap, best_reasons = nbp, ngp, nrs
                                best_stage = f"nupack_qr_finish:{dnq.get('stage','')}"
                            if nbp > 0 and not _is_constraint_reason(nrs) and nbp <= near_thresh:
                                _pool_push(feas_pool, nbp, ngp, nseq, max_len=8)
                    if not winner_box and feas_pool:
                        top_np = feas_pool[0][2]
                        tmp_pol = Path(td) / f"rn_np_pol_{tier_num}.jsonl"
                        cmd = [
                            cfg["RNANVIL_BIN"], "--csv", str(pcsv), "--ids", pid,
                            "--init-seq", top_np, "--polish-only",
                            "--seconds", "45", "--jobs", "1", "--threads", "1",
                            "--seed", str(seed_base), "--out", str(tmp_pol),
                        ]
                        _run_subprocess_json(cmd, env, td, 100)
                        if tmp_pol.exists():
                            dp = {}
                            for ln in tmp_pol.read_text().splitlines():
                                if ln.strip().startswith("{"):
                                    dp = json.loads(ln)
                            pseq = (dp.get("sequence") or "").strip().upper()
                            if pseq and (dp.get("solved") or dp.get("bp") == 0):
                                ok, _, _, _ = judge_verify(cfg, row, pseq)
                                if ok:
                                    winner_box.append(_make_win(tier_num, f"rnanvil_np_polish:{dp.get('stage','')}", pseq))

                # 5. Multi-state switches (ALL folders incl. NuPACK!): warm-start switch_polish_p4 on top seeds
                elif meta["is_switch"] and sw_near_pool:
                    sw_seeds = _snapshot_seeds(max_n=4, include_infeas=True)
                    cmd = [
                        cfg["INV_RNA_PY"], SW_POLISH_P4_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--init-seq", ",".join(sw_seeds), "--seconds", "90",
                        "--seed", str(seed_base), "--json",
                    ]
                    dsw, _ = _run_subprocess_json(cmd, env, td, 150)
                    sseq = (dsw.get("sequence") or "").strip().upper()
                    if sseq and (dsw.get("solved") or dsw.get("bp") == 0):
                        ok, _, _, _ = judge_verify(cfg, row, sseq)
                        if ok:
                            winner_box.append(_make_win(tier_num, f"switch_polish_p4_finish:{dsw.get('stage','')}", sseq))
                    elif sseq and dsw.get("bp") is not None:
                        sbp = int(dsw["bp"]); sgp = float(dsw.get("gap") or 0.0)
                        if (sbp, sgp) < (best_bp, best_gap):
                            best_bp, best_gap, best_reasons = sbp, sgp, list(dsw.get("reasons") or [])
                            best_stage = f"switch_polish_p4_finish:{dsw.get('stage','')}"

        return winner_box[0] if winner_box else None

    if tier1_s > 0:
        win = run_plan(1, _tier1_plan(meta, lib_dir), tier1_s, n_sub=1)
        if win:
            return win

    if tier2_s > 0:
        win = run_plan(2, _tier2_plan(meta, lib_dir, tier2_s), tier2_s, n_sub=max(1, sub_workers))
        if win:
            return win

    best_feas_seq = feas_pool[0][2] if feas_pool else ""
    best_near_seq = (
        feas_pool[0][2] if feas_pool else (
            infeas_pool[0][2] if infeas_pool else (
                ef_surr_pool[0][2] if ef_surr_pool else (
                    sw_near_pool[0][2] if sw_near_pool else ""
                )
            )
        )
    )
    return {
        "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
        "states": meta["n_states"], "length": meta["L"], "constraints": row.get("constraints", ""),
        "has_locks": meta["has_locks"], "num_cleared": int(row.get("num_cleared") or 0),
        "solved": False, "tier": -1, "solver": best_stage,
        "elapsed_s": round(tier0_elapsed + (time.time() - t_start), 3),
        "bp": best_bp if best_bp < 999999 else None,
        "gap": best_gap if best_gap < 999999.0 else None,
        "reasons": best_reasons[:5], "verified": False, "sequence": "",
        "best_feas_seq": best_feas_seq,
        "best_near_seq": best_near_seq,
    }

def main() -> int:
    ap = argparse.ArgumentParser(description="rnanvil-omni: unified zero-token CPU solver across all 6 Eterna engines")
    ap.add_argument("--csv", required=True, help="Input puzzles CSV")
    ap.add_argument("--out", required=True, help="Output JSONL path")
    ap.add_argument("--ids", default="", help="Optional comma-separated puzzle_ids")
    ap.add_argument("--shard", default="", help="Optional I/N modulo shard (0-indexed)")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--tier0-s", type=float, default=15.0)
    ap.add_argument("--tier1-s", type=float, default=150.0)
    ap.add_argument("--tier2-s", type=float, default=0.0)
    ap.add_argument("--sub-workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seeds-json", default="", help="Optional warm-start seeds JSON (e.g. work/pass3_seeds.json)")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    cfg = detect_env()
    seeds_db: Dict[str, dict] = {}
    if args.seeds_json and os.path.isfile(args.seeds_json):
        seeds_db = json.loads(Path(args.seeds_json).read_text())
        print(f"[rnanvil-omni] loaded {len(seeds_db)} warm-start seeds from {args.seeds_json}", flush=True)
    rows = list(csv.DictReader(open(args.csv)))
    if args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if str(r["puzzle_id"]) in want]
    if args.shard:
        i_s, n_s = args.shard.split("/")
        si, sn = int(i_s), int(n_s)
        rows = [r for idx, r in enumerate(rows) if idx % sn == si]

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    done_ids = set()
    if args.resume and out_path.exists():
        for ln in out_path.read_text().splitlines():
            if ln.strip().startswith("{"):
                try:
                    done_ids.add(str(json.loads(ln)["puzzle_id"]))
                except Exception:
                    pass
    todo = [r for r in rows if str(r["puzzle_id"]) not in done_ids]
    print(f"[rnanvil-omni] total={len(rows)} cached={len(done_ids)} todo={len(todo)} "
          f"workers={args.workers} sub_workers={args.sub_workers} tier0={args.tier0_s}s tier1={args.tier1_s}s tier2={args.tier2_s}s", flush=True)
    if not todo:
        return 0

    t0_map: Dict[str, dict] = {}
    if args.tier0_s > 0:
        with tempfile.TemporaryDirectory(prefix="omni_t0_") as td:
            t0_csv = Path(td) / "todo.csv"
            t0_out = Path(td) / "t0.jsonl"
            with t0_csv.open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
                w.writeheader()
                for r in todo:
                    w.writerow({k: r.get(k, "") for k in CSV_FIELDS})
            print(f"[rnanvil-omni] Tier 0 batch: {len(todo)} puzzles x {args.tier0_s}s (--jobs {args.workers} --threads 1)...", flush=True)
            t_b = time.time()
            subprocess.run(
                [cfg["RNANVIL_BIN"], "--csv", str(t0_csv), "--out", str(t0_out),
                 "--seconds", str(args.tier0_s), "--jobs", str(args.workers),
                 "--threads", "1", "--seed", str(args.seed)],
                env=_child_env(cfg), check=True,
            )
            if t0_out.exists():
                for ln in t0_out.read_text().splitlines():
                    if ln.strip().startswith("{"):
                        d = json.loads(ln)
                        t0_map[str(d["puzzle_id"])] = d
            n_t0 = sum(1 for d in t0_map.values() if d.get("solved"))
            print(f"[rnanvil-omni] Tier 0 done in {time.time()-t_b:.1f}s: {n_t0}/{len(todo)} solved", flush=True)

    # Flush Tier-0 solved immediately (after Judge verification!) & escalate survivors concurrently
    lock = threading.Lock()
    solved_cnt = 0
    done_cnt = 0
    t_all = time.time()

    mode = "a" if args.resume else "w"
    with out_path.open(mode) as fout, ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {
            ex.submit(solve_puzzle_tiers, r, cfg, t0_map.get(str(r["puzzle_id"])), args.tier1_s, args.tier2_s, args.seed, args.sub_workers, seeds_db.get(str(r["puzzle_id"]))): str(r["puzzle_id"])
            for r in todo
        }
        for fut in as_completed(futs):
            rec = fut.result()
            with lock:
                fout.write(json.dumps(rec) + "\n")
                fout.flush()
                done_cnt += 1
                if rec["solved"]:
                    solved_cnt += 1
                if done_cnt % 20 == 0 or done_cnt == len(todo):
                    print(f"[rnanvil-omni] progress {done_cnt}/{len(todo)} | solved={solved_cnt} "
                          f"({100*solved_cnt/done_cnt:.1f}%) | {time.time()-t_all:.1f}s", flush=True)

    print(f"[rnanvil-omni] DONE: {solved_cnt}/{len(todo)} solved ({100*solved_cnt/len(todo):.2f}%) in {time.time()-t_all:.1f}s -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
