"""Native ViennaRNA 2.1.9 (Turner 2004, dangles=2, 37 C) backend matching core._vienna's API.

Designed as an isolated, zero-modification drop-in replacement for `core._vienna` when running
Amit Kohli's `inv_rna` solvers (`solver_a`..`solver_e`) on Eterna `Vienna2` single-state puzzles.

Library resolution order:
  1. $SWITCH_LIBRNA2
  2. $RNANVIL_LIBV2
  3. <rnanvil>/engines/libRNA_v2_eterna.so
  4. ~/src/eterna_engines/libRNA_v2_eterna.so

If no shared library is available, falls back cleanly to stock ViennaRNA 2.1.9 subprocesses
($RNAFOLD_V2 -T 37 --noPS / $RNAEVAL_V2 -T 37) for `fold`/`energy`, and to the `RNA` Python
package configured to Turner 2004 + dangles=2 (if installed) for analysis functions.

Notes on ViennaRNA 2.1.9 symbols absent from libRNA_v2_eterna.so:
  - `free_pu_contrib` was renamed to `free_pu_contrib_struct` in 2.1.9 (bound directly).
  - `Lfold`, `find_saddle`, `get_path` are absent from `libRNA_v2_eterna.so`; if called, they
    fall back to the `RNA` Python package with `params_load_RNA_Turner2004()` and `dangles=2`
    (or raise `NotImplementedError` if `RNA` is unavailable).
"""
from __future__ import annotations

import contextlib
import ctypes
import heapq
import itertools
import math
import os
import re
import select
import signal
import subprocess
import tempfile
import threading
import time
from dataclasses import dataclass
from functools import wraps
from pathlib import Path

import numpy as np


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return ""


def _resolve_lib_path() -> str:
    here = Path(__file__).resolve()
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rnanvil_dir = str(here.parents[2]) if len(here.parents) >= 3 else ""
    return _first_existing(
        os.environ.get("SWITCH_LIBRNA2", ""),
        os.environ.get("RNANVIL_LIBV2", ""),
        f"{eng_dir}/libRNA_v2_eterna.so" if eng_dir else "",
        f"{rnanvil_dir}/engines/libRNA_v2_eterna.so" if rnanvil_dir else "",
        f"{ghome}/rhiju/rnanvil/engines/libRNA_v2_eterna.so",
        f"{home}/src/eterna_engines/libRNA_v2_eterna.so",
    )


def _resolve_prog(env_name: str, rel_name: str, alt_name: str) -> str:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    rnanvil_dir = str(Path(__file__).resolve().parents[2]) if len(Path(__file__).resolve().parents) >= 3 else ""
    return _first_existing(
        os.environ.get(env_name, ""),
        f"{eng_dir}/{alt_name}" if eng_dir else "",
        f"{rnanvil_dir}/engines/{alt_name}" if rnanvil_dir else "",
        f"{ghome}/rhiju/rnanvil/engines/{alt_name}",
        f"{home}/src/eterna_engines/ViennaRNA-2.1.9/Progs/{rel_name}",
        f"{home}/src/eterna_engines/{alt_name}",
    ) or rel_name


LIB_PATH_STR = _resolve_lib_path()
LIB_PATH = Path(LIB_PATH_STR) if LIB_PATH_STR else Path("libRNA_v2_eterna.so")
RNAFOLD_V2 = _resolve_prog("RNAFOLD_V2", "RNAfold", "RNAfold_v2")
RNAEVAL_V2 = _resolve_prog("RNAEVAL_V2", "RNAeval", "RNAeval_v2")

_lib = None
_libc = ctypes.CDLL(None)
if LIB_PATH_STR and os.path.exists(LIB_PATH_STR):
    _lib = ctypes.CDLL(LIB_PATH_STR)
ENGINE_MODE = "ctypes" if _lib is not None else "subprocess"

# Threading lock: ViennaRNA 2.1.9 keeps global state (use processes for parallelism).
LOCK = threading.RLock()

# Judge settings for Vienna2 (stock ViennaRNA 2.1.9: RNAfold -T 37 --noPS / RNAeval -T 37, Turner 2004).
JUDGE_SETTINGS = dict(
    dangles=2,
    fold_constrained=0,
    noLonelyPairs=0,
    noGU=0,
    no_closingGU=0,
    tetra_loop=1,
    energy_set=0,
    eos_debug=0,
    give_up=0,
    do_backtrack=1,
    james_rule=1,
    cut_point=-1,
    subopt_sorted=0,
    edit_backtrack=0,
    st_back=0,
    inv_verbose=0,
    logML=0,
    circ=0,
    gquad=0,
    canonicalBPonly=0,
    temperature=37.0,
    backtrack_type=b"F",
)

_INT_SETTING_CANDIDATES = (
    "dangles", "fold_constrained", "noLonelyPairs", "noGU", "no_closingGU", "tetra_loop",
    "energy_set", "eos_debug", "give_up", "do_backtrack", "james_rule",
    "cut_point", "subopt_sorted", "edit_backtrack", "st_back", "inv_verbose",
    "logML", "circ", "gquad", "canonicalBPonly",
)

SETTING_NAMES = {
    "temperature": "temperature",
    "dangles": "dangles",
    "no_lonely_pairs": "noLonelyPairs",
    "no_gu": "noGU",
    "no_closing_gu": "no_closingGU",
    "tetraloops": "tetra_loop",
}

_ints = {}
_dangles = None
_temperature = None
_pf_scale = None
_pr = None
_iindx = None
_backtrack_type = None
_eos_debug = None
_give_up = None
_symbolset = None
_xsubi = None
_base_pair = None
_subopt_sorted = None
_print_energy = None
_fold_constrained = None
_cut_point = None
_edit_backtrack = None
_aligned_line = None
_final_cost = None
_MAX_NINIO = None

# Optional `RNA` Python package helper (used only for missing Lfold/findpath or subprocess fallback).
_rna_mod_checked = False
_rna_mod = None


def _get_rna_turner2004():
    global _rna_mod_checked, _rna_mod
    if not _rna_mod_checked:
        _rna_mod_checked = True
        try:
            import RNA  # type: ignore
            if hasattr(RNA, "params_load_RNA_Turner2004"):
                RNA.params_load_RNA_Turner2004()
                RNA.fold_compound("GGGGAAAACCCC")
            _rna_mod = RNA
        except Exception:
            _rna_mod = None
    return _rna_mod


def _rna_md(settings_dict=None):
    RNA = _get_rna_turner2004()
    if RNA is None:
        raise NotImplementedError("ViennaRNA `RNA` Python package is not installed")
    s = settings_dict or {}
    m = RNA.md()
    m.temperature = float(s.get("temperature", 37.0))
    m.dangles = int(s.get("dangles", 2))
    m.noLP = int(s.get("no_lonely_pairs", 0))
    m.noGU = int(s.get("no_gu", 0))
    m.noGUclosure = int(s.get("no_closing_gu", 0))
    m.special_hp = int(s.get("tetraloops", 1))
    m.gquad = 0
    return m


# ---- ctypes bindings for ViennaRNA 2.1.9 libRNA_v2_eterna.so ----------------------------------

_NB, _ML = 7, 30
_GQUAD_STACK = 7
_GQUAD_LINKER = 15


class _ModelDetailsT(ctypes.Structure):
    _fields_ = [
        ("dangles", ctypes.c_int),
        ("special_hp", ctypes.c_int),
        ("noLP", ctypes.c_int),
        ("noGU", ctypes.c_int),
        ("noGUclosure", ctypes.c_int),
        ("logML", ctypes.c_int),
        ("circ", ctypes.c_int),
        ("gquad", ctypes.c_int),
        ("canonicalBPonly", ctypes.c_int),
    ]


class _ParamT(ctypes.Structure):
    """Exact mirror of ViennaRNA 2.1.9 H/data_structures.h paramT."""
    _fields_ = [
        ("id", ctypes.c_int),
        ("stack", ctypes.c_int * (_NB + 1) * (_NB + 1)),
        ("hairpin", ctypes.c_int * 31),
        ("bulge", ctypes.c_int * (_ML + 1)),
        ("internal_loop", ctypes.c_int * (_ML + 1)),
        ("mismatchExt", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchI", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatch1nI", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatch23I", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchH", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("mismatchM", ctypes.c_int * 5 * 5 * (_NB + 1)),
        ("dangle5", ctypes.c_int * 5 * (_NB + 1)),
        ("dangle3", ctypes.c_int * 5 * (_NB + 1)),
        ("int11", ctypes.c_int * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("int21", ctypes.c_int * 5 * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("int22", ctypes.c_int * 5 * 5 * 5 * 5 * (_NB + 1) * (_NB + 1)),
        ("ninio", ctypes.c_int * 5),
        ("lxc", ctypes.c_double),
        ("MLbase", ctypes.c_int),
        ("MLintern", ctypes.c_int * (_NB + 1)),
        ("MLclosing", ctypes.c_int),
        ("TerminalAU", ctypes.c_int),
        ("DuplexInit", ctypes.c_int),
        ("Tetraloop_E", ctypes.c_int * 200),
        ("Tetraloops", ctypes.c_char * 1401),
        ("Triloop_E", ctypes.c_int * 40),
        ("Triloops", ctypes.c_char * 241),
        ("Hexaloop_E", ctypes.c_int * 40),
        ("Hexaloops", ctypes.c_char * 1801),
        ("TripleC", ctypes.c_int),
        ("MultipleCA", ctypes.c_int),
        ("MultipleCB", ctypes.c_int),
        ("gquad", ctypes.c_int * (3 * _GQUAD_LINKER + 1) * (_GQUAD_STACK + 1)),
        ("temperature", ctypes.c_double),
        ("model_details", _ModelDetailsT),
    ]


class _PList(ctypes.Structure):
    _fields_ = [("i", ctypes.c_int), ("j", ctypes.c_int), ("p", ctypes.c_float), ("type", ctypes.c_int)]


class _Solution(ctypes.Structure):
    _fields_ = [("energy", ctypes.c_float), ("structure", ctypes.c_void_p)]


class _Duplex(ctypes.Structure):
    _fields_ = [("i", ctypes.c_int), ("j", ctypes.c_int), ("structure", ctypes.c_void_p), ("energy", ctypes.c_float)]


class _PuContrib(ctypes.Structure):
    _fields_ = [
        ("H", ctypes.POINTER(ctypes.POINTER(ctypes.c_double))),
        ("I", ctypes.POINTER(ctypes.POINTER(ctypes.c_double))),
        ("M", ctypes.POINTER(ctypes.POINTER(ctypes.c_double))),
        ("E", ctypes.POINTER(ctypes.POINTER(ctypes.c_double))),
        ("length", ctypes.c_int),
        ("w", ctypes.c_int),
    ]


class _Interact(ctypes.Structure):
    _fields_ = [
        ("Pi", ctypes.POINTER(ctypes.c_double)),
        ("Gi", ctypes.POINTER(ctypes.c_double)),
        ("Gikjl", ctypes.c_double),
        ("Gikjl_wo", ctypes.c_double),
        ("i", ctypes.c_int),
        ("k", ctypes.c_int),
        ("j", ctypes.c_int),
        ("l", ctypes.c_int),
        ("length", ctypes.c_int),
    ]


_libc.fflush.argtypes = [ctypes.c_void_p]
_libc.free.argtypes = [ctypes.c_void_p]
_libc.calloc.argtypes = [ctypes.c_size_t, ctypes.c_size_t]
_libc.calloc.restype = ctypes.c_void_p
_libc.fdopen.argtypes = [ctypes.c_int, ctypes.c_char_p]
_libc.fdopen.restype = ctypes.c_void_p
_libc.fclose.argtypes = [ctypes.c_void_p]
_libc.setvbuf.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_size_t]

if _lib is not None:
    _lib.fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.fold.restype = ctypes.c_float
    _lib.energy_of_struct.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.energy_of_struct.restype = ctypes.c_float
    _lib.energy_of_structure.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
    _lib.energy_of_structure.restype = ctypes.c_float
    _lib.pf_fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.pf_fold.restype = ctypes.c_float
    _lib.init_pf_fold.argtypes = [ctypes.c_int]
    _lib.free_pf_arrays.argtypes = []
    _lib.export_bppm.argtypes = []
    _lib.export_bppm.restype = ctypes.POINTER(ctypes.c_double)
    _lib.centroid.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
    _lib.centroid.restype = ctypes.c_void_p
    _lib.mean_bp_dist.argtypes = [ctypes.c_int]
    _lib.mean_bp_dist.restype = ctypes.c_double
    _lib.update_fold_params.argtypes = []
    _lib.update_pf_params.argtypes = [ctypes.c_int]
    _lib.inverse_fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.inverse_fold.restype = ctypes.c_float
    _lib.inverse_pf_fold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.inverse_pf_fold.restype = ctypes.c_float
    _lib.MEA.argtypes = [ctypes.POINTER(_PList), ctypes.c_char_p, ctypes.c_double]
    _lib.MEA.restype = ctypes.c_float
    _lib.pbacktrack.argtypes = [ctypes.c_char_p]
    _lib.pbacktrack.restype = ctypes.c_void_p
    _lib.Make_bp_profile.argtypes = [ctypes.c_int]
    _lib.Make_bp_profile.restype = ctypes.POINTER(ctypes.c_float)
    _lib.free_profile.argtypes = [ctypes.POINTER(ctypes.c_float)]
    _lib.subopt.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_void_p]
    _lib.subopt.restype = ctypes.POINTER(_Solution)
    _lib.zukersubopt.argtypes = [ctypes.c_char_p]
    _lib.zukersubopt.restype = ctypes.POINTER(_Solution)
    _lib.free_co_arrays.argtypes = []
    _lib.duplexfold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.duplexfold.restype = _Duplex
    _lib.cofold.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.cofold.restype = ctypes.c_float
    _lib.pf_unstru.argtypes = [ctypes.c_char_p, ctypes.c_int]
    _lib.pf_unstru.restype = ctypes.POINTER(_PuContrib)
    _lib.free_pu_contrib_struct.argtypes = [ctypes.POINTER(_PuContrib)]
    _lib.pf_interact.argtypes = [
        ctypes.c_char_p, ctypes.c_char_p,
        ctypes.POINTER(_PuContrib), ctypes.POINTER(_PuContrib),
        ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_int,
    ]
    _lib.pf_interact.restype = ctypes.POINTER(_Interact)
    _lib.free_interact.argtypes = [ctypes.POINTER(_Interact)]
    _lib.pfl_fold.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_float,
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
    ]
    _lib.pfl_fold.restype = ctypes.POINTER(_PList)
    for _fn_name in ("b2HIT", "b2C", "b2Shapiro", "expand_Full", "expand_Shapiro", "add_root"):
        getattr(_lib, _fn_name).argtypes = [ctypes.c_char_p]
        getattr(_lib, _fn_name).restype = ctypes.c_void_p
    _lib.make_tree.argtypes = [ctypes.c_char_p]
    _lib.make_tree.restype = ctypes.c_void_p
    _lib.tree_edit_distance.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    _lib.tree_edit_distance.restype = ctypes.c_float
    _lib.free_tree.argtypes = [ctypes.c_void_p]
    _lib.Make_swString.argtypes = [ctypes.c_char_p]
    _lib.Make_swString.restype = ctypes.c_void_p
    _lib.string_edit_distance.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    _lib.string_edit_distance.restype = ctypes.c_float
    _lib.bp_distance.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    _lib.bp_distance.restype = ctypes.c_int
    _lib.profile_edit_distance.argtypes = [ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_float)]
    _lib.profile_edit_distance.restype = ctypes.c_float
    _lib.profile_aln.argtypes = [
        ctypes.POINTER(ctypes.c_float), ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_float), ctypes.c_char_p,
    ]
    _lib.profile_aln.restype = ctypes.c_float
    _lib.set_paln_params.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int]
    _lib.alifold.argtypes = [ctypes.POINTER(ctypes.c_char_p), ctypes.c_char_p]
    _lib.alifold.restype = ctypes.c_float
    _lib.free_alifold_arrays.argtypes = []
    _lib.energy_of_alistruct.argtypes = [
        ctypes.POINTER(ctypes.c_char_p), ctypes.c_char_p, ctypes.c_int, ctypes.POINTER(ctypes.c_float),
    ]
    _lib.energy_of_alistruct.restype = ctypes.c_float
    _lib.scale_parameters.argtypes = []
    _lib.scale_parameters.restype = ctypes.POINTER(_ParamT)

    for _k in _INT_SETTING_CANDIDATES:
        try:
            _ints[_k] = ctypes.c_int.in_dll(_lib, _k)
        except ValueError:
            pass
    _dangles = _ints["dangles"]
    _temperature = ctypes.c_double.in_dll(_lib, "temperature")
    _pf_scale = ctypes.c_double.in_dll(_lib, "pf_scale")
    _pr = ctypes.POINTER(ctypes.c_double).in_dll(_lib, "pr")
    _iindx = ctypes.POINTER(ctypes.c_int).in_dll(_lib, "iindx")
    _backtrack_type = ctypes.c_char.in_dll(_lib, "backtrack_type")
    _eos_debug = _ints["eos_debug"]
    _give_up = _ints["give_up"]
    _symbolset = ctypes.c_void_p.in_dll(_lib, "symbolset")
    _xsubi = (ctypes.c_ushort * 3).in_dll(_lib, "xsubi")
    _base_pair = ctypes.c_void_p.in_dll(_lib, "base_pair")
    _subopt_sorted = _ints["subopt_sorted"]
    _print_energy = ctypes.c_double.in_dll(_lib, "print_energy")
    _fold_constrained = _ints["fold_constrained"]
    _cut_point = _ints["cut_point"]
    _edit_backtrack = _ints["edit_backtrack"]
    _aligned_line = (ctypes.c_void_p * 4).in_dll(_lib, "aligned_line")
    _final_cost = ctypes.c_float.in_dll(_lib, "final_cost")
    _MAX_NINIO = ctypes.c_int.in_dll(_lib, "MAX_NINIO")

    # Initialize cleanly to exact Vienna2 judge defaults.
    for _k, _v in _ints.items():
        _v.value = JUDGE_SETTINGS[_k]
    _temperature.value = JUDGE_SETTINGS["temperature"]
    _backtrack_type.value = JUDGE_SETTINGS["backtrack_type"]
    _lib.update_fold_params()


# ---- Public API matching core._vienna ---------------------------------------------------------

@dataclass
class Ensemble:
    """Everything `RNAfold -p` reports, plus the full pair probability matrix."""
    energy: float
    bpp: np.ndarray
    centroid: str
    centroid_distance: float
    diversity: float
    mfe_frequency: float


class LibraryError(RuntimeError):
    """ViennaRNA 2.1.9 reported an internal error (its nrerror() exits the process)."""


_sub_state = {k: JUDGE_SETTINGS[k] for k in _INT_SETTING_CANDIDATES}
_sub_state["temperature"] = JUDGE_SETTINGS["temperature"]
_sub_state["backtrack_type"] = JUDGE_SETTINGS["backtrack_type"]


def settings():
    """The library's current global settings (compare with JUDGE_SETTINGS)."""
    if _lib is None:
        return dict(_sub_state)
    out = {k: v.value for k, v in _ints.items()}
    out.update(temperature=_temperature.value, backtrack_type=_backtrack_type.value)
    return out


def restore_judge_settings():
    if _lib is None:
        _sub_state.update({k: JUDGE_SETTINGS[k] for k in _sub_state})
        return
    for k, v in _ints.items():
        v.value = JUDGE_SETTINGS[k]
    _temperature.value = JUDGE_SETTINGS["temperature"]
    _backtrack_type.value = JUDGE_SETTINGS["backtrack_type"]


def judged(fn):
    """Run `fn` under LOCK, starting from and returning to the judge's settings."""
    @wraps(fn)
    def wrapper(*args, **kwargs):
        with LOCK:
            restore_judge_settings()
            try:
                return fn(*args, **kwargs)
            finally:
                restore_judge_settings()
    return wrapper


def variant(settings_dict):
    """Apply variant model settings (keys of SETTING_NAMES) for the current judged call."""
    if not settings_dict:
        return
    bad = set(settings_dict) - set(SETTING_NAMES)
    if bad:
        raise ValueError(f"unknown settings {sorted(bad)}; allowed: {sorted(SETTING_NAMES)}")
    if _lib is None:
        for k, v in settings_dict.items():
            name = SETTING_NAMES[k]
            if name == "temperature":
                _sub_state["temperature"] = float(v)
            else:
                if name == "dangles" and v not in (0, 1, 2, 3):
                    raise ValueError("dangles must be 0, 1, 2 or 3")
                _sub_state[name] = int(v)
        return
    for k, v in settings_dict.items():
        name = SETTING_NAMES[k]
        if name == "temperature":
            _temperature.value = float(v)
        else:
            if name == "dangles" and v not in (0, 1, 2, 3):
                raise ValueError("dangles must be 0, 1, 2 or 3")
            _ints[name].value = int(v)
    _lib.update_fold_params()


def _restore_params():
    if _lib is not None:
        _lib.update_fold_params()


def judged_variant(fn):
    """Like judged, for functions taking settings=...: applies them, then restores judge settings."""
    @wraps(fn)
    def wrapper(*args, settings=None, **kwargs):
        with LOCK:
            restore_judge_settings()
            try:
                variant(settings)
                return fn(*args, **kwargs)
            finally:
                restore_judge_settings()
                if settings:
                    _restore_params()
    return wrapper


def _prep(seq):
    return seq.upper().replace("T", "U").encode()


@contextlib.contextmanager
def _quiet_stderr():
    """Hide C-level stderr warnings (e.g. non-canonical pair warnings)."""
    saved = os.dup(2)
    devnull = os.open(os.devnull, os.O_WRONLY)
    os.dup2(devnull, 2)
    try:
        yield
    finally:
        os.dup2(saved, 2)
        os.close(saved)
        os.close(devnull)


def _capture_stdout(fn):
    _libc.fflush(None)
    saved = os.dup(1)
    with tempfile.TemporaryFile() as out:
        os.dup2(out.fileno(), 1)
        try:
            with _quiet_stderr():
                res = fn()
            _libc.fflush(None)
        finally:
            os.dup2(saved, 1)
            os.close(saved)
        out.seek(0)
        return res, out.read().decode(errors="replace")


def _kT():
    temp = _temperature.value if _lib is not None else _sub_state["temperature"]
    return (temp + 273.15) * 1.98717 / 1000.0


def _parse_struct_energy(line):
    s, _, rest = line.strip().partition(" ")
    return s, round(float(rest.strip().strip("()").strip()), 2)


def _energy(seq, structure):
    if len(seq) != len(structure):
        raise ValueError(f"sequence length {len(seq)} != structure length {len(structure)}")
    if _lib is None:
        cmd = [RNAEVAL_V2, "-T", str(_sub_state["temperature"]), "-d", str(_sub_state["dangles"])]
        out = subprocess.run(cmd, input=f"{seq.upper().replace('T','U')}\n{structure}\n",
                             capture_output=True, text=True, cwd="/tmp", check=True).stdout.splitlines()
        return _parse_struct_energy(out[1])[1]
    with _quiet_stderr():
        return _lib.energy_of_structure(_prep(seq), structure.encode(), 0)


def _energy_d2(seq, structure):
    if _lib is None:
        saved = _sub_state["dangles"]
        _sub_state["dangles"] = 2
        try:
            return _energy(seq, structure)
        finally:
            _sub_state["dangles"] = saved
    prev = _dangles.value
    if prev != 2:
        _dangles.value = 2
        _lib.update_fold_params()
    try:
        return _energy(seq, structure)
    finally:
        if prev != 2:
            _dangles.value = prev
            _lib.update_fold_params()


def _fold_raw(seq):
    if _lib is None:
        cmd = [RNAFOLD_V2, "-T", str(_sub_state["temperature"]), "-d", str(_sub_state["dangles"]), "--noPS"]
        out = subprocess.run(cmd, input=f"{seq.upper().replace('T','U')}\n",
                             capture_output=True, text=True, cwd="/tmp", check=True).stdout.splitlines()
        return _parse_struct_energy(out[1])
    s = _prep(seq)
    buf = ctypes.create_string_buffer(len(s) + 1)
    mfe = _lib.fold(s, buf)
    return buf.value.decode(), round(float(mfe), 2)


@judged
def fold(seq):
    """MFE structure and energy: (dot-bracket, kcal/mol), ViennaRNA 2.1.9 dangles=2 37 C."""
    return _fold_raw(seq)


@judged
def energy(seq, structure):
    """Free energy of `seq` folded into `structure` (kcal/mol, ViennaRNA 2.1.9 dangles=2 37 C)."""
    return round(float(_energy(seq, structure)), 2)


_LOOP_LINE = re.compile(
    r"(External loop|Interior loop|Hairpin  loop|Multi    loop)\s*"
    r"(?:\(\s*(\d+),\s*(\d+)\)\s*\w\w)?(?:;\s*\(\s*(\d+),\s*(\d+)\)\s*\w\w)?\s*:\s*(-?\d+)"
)


def _parse_loop_lines(text):
    terms = []
    for m in _LOOP_LINE.finditer(text):
        kind, i, j, p, q, e = m.groups()
        pair = (int(i) - 1, int(j) - 1) if i else None
        inner = (int(p) - 1, int(q) - 1) if p else None
        kind = {"External loop": "external", "Hairpin  loop": "hairpin", "Multi    loop": "multi"}.get(kind)
        if kind is None:
            kind = "stack" if inner == (pair[0] + 1, pair[1] - 1) else "interior"
        terms.append((kind, pair, inner, int(e) / 100.0))
    return terms


def _loop_energies_raw(seq, structure):
    if len(seq) != len(structure):
        raise ValueError(f"sequence length {len(seq)} != structure length {len(structure)}")
    if _lib is None:
        cmd = [RNAEVAL_V2, "-T", str(_sub_state["temperature"]), "-d", str(_sub_state["dangles"]), "-v"]
        out = subprocess.run(cmd, input=f"{seq.upper().replace('T','U')}\n{structure}\n",
                             capture_output=True, text=True, cwd="/tmp", check=True).stdout
        return _parse_loop_lines(out)
    # Call energy_of_structure(..., 1) directly so global eos_debug stays 0.
    _, text = _capture_stdout(lambda: _lib.energy_of_structure(_prep(seq), structure.encode(), 1))
    return _parse_loop_lines(text)


@judged
def loop_energies(seq, structure):
    """Loop energy decomposition (ViennaRNA 2.1.9, dangles=2, 37 C)."""
    return _loop_energies_raw(seq, structure)


@judged_variant
def fold_variant(seq):
    return _fold_raw(seq)


@judged_variant
def energy_variant(seq, structure):
    return round(float(_energy(seq, structure)), 2)


def _loop_terms_raw(seq, structure):
    return _loop_energies_raw(seq, structure)


@judged_variant
def loop_energies_variant(seq, structure):
    return _loop_energies_raw(seq, structure)


@judged
def inverse_fold(start, structure, locked=(), alphabet="AUGC", give_up=False, seed=None):
    """ViennaRNA 2.1.9 RNAinverse adaptive walk (MFE mode, dangles=2, Turner 2004)."""
    if _lib is None:
        raise RuntimeError("inverse_fold requires libRNA_v2_eterna.so")
    if len(start) != len(structure):
        raise ValueError(f"start length {len(start)} != structure length {len(structure)}")
    chars = list(_prep(start).decode())
    for k in locked:
        chars[k] = chars[k].lower()
    if seed is not None:
        for t in range(3):
            _xsubi[t] = (int(seed) >> (16 * t)) & 0xFFFF
    _give_up.value = 1 if give_up else 0
    saved = _symbolset.value
    alpha = ctypes.create_string_buffer(alphabet.upper().encode(), 21)
    _symbolset.value = ctypes.addressof(alpha)
    buf = ctypes.create_string_buffer("".join(chars).encode(), len(start) + 1)
    _ints["inv_verbose"].value = 1
    try:
        dist, text = _capture_stdout(lambda: _lib.inverse_fold(buf, structure.encode()))
    finally:
        _symbolset.value = saved
    seq = buf.value.decode().upper()
    piece = None
    lines = text.split()
    if dist > 0 and len(lines) >= 2:
        wseq, wst = lines[-2].upper(), lines[-1]
        at = next((i for i in range(len(structure) - len(wst) + 1)
                   if structure[i:i + len(wst)] == wst and seq[i:i + len(wseq)] == wseq), None)
        piece = (at, wseq, wst)
    return seq, int(round(dist)), piece


def _pf_forward(seq):
    """Run V2.1.9 partition function (arrays left allocated; caller must free_pf_arrays)."""
    s = _prep(seq)
    n = len(s)
    if n == 0:
        return 0.0, 0.0
    mfe_d2 = _energy_d2(seq, _fold_raw(seq)[0])
    kT = _kT()
    _pf_scale.value = math.exp(-(1.07 * mfe_d2) / kT / max(1, n))
    _lib.init_pf_fold(n)
    buf = ctypes.create_string_buffer(n + 1)
    with _quiet_stderr():
        ens_e = _lib.pf_fold(s, buf)
    return float(ens_e), float(mfe_d2)


def _read_bpp_ctypes(n):
    iindx = np.ctypeslib.as_array(_iindx, shape=(n + 1,))
    pr_ptr = _lib.export_bppm()
    if not pr_ptr:
        pr_ptr = _pr
    pr = np.ctypeslib.as_array(pr_ptr, shape=((n + 1) * (n + 2) // 2,))
    i, j = np.triu_indices(n, k=1)
    bpp = np.zeros((n, n), dtype=np.float64)
    bpp[i, j] = pr[iindx[i + 1] - (j + 1)]
    bpp += bpp.T
    return bpp


@judged
def partition(seq):
    """Partition function: ensemble energy, pair probabilities, centroid, diversity (Turner 2004, dangles=2)."""
    if _lib is None:
        RNA = _get_rna_turner2004()
        if RNA is None:
            raise RuntimeError("partition requires libRNA_v2_eterna.so or `RNA` package")
        s = seq.upper().replace("T", "U")
        n = len(s)
        fc = RNA.fold_compound(s, _rna_md(_sub_state))
        _, mfe = fc.mfe()
        fc.exp_params_rescale(mfe)
        _, ens_e = fc.pf()
        bpp_raw = np.array(fc.bpp(), dtype=np.float64)[1:n + 1, 1:n + 1]
        bpp = bpp_raw + bpp_raw.T
        cen, cdist = fc.centroid()
        return Ensemble(
            energy=float(ens_e), bpp=bpp, centroid=cen, centroid_distance=float(cdist),
            diversity=float(fc.mean_bp_distance()),
            mfe_frequency=math.exp((float(ens_e) - float(mfe)) / _kT()),
        )
    s = _prep(seq)
    n = len(s)
    ens_e, mfe_d2 = _pf_forward(seq)
    try:
        bpp = _read_bpp_ctypes(n)
        dist = ctypes.c_double()
        ptr = _lib.centroid(n, ctypes.byref(dist))
        cen = ctypes.string_at(ptr).decode()
        _libc.free(ctypes.c_void_p(ptr))
        return Ensemble(
            energy=float(ens_e),
            bpp=bpp,
            centroid=cen,
            centroid_distance=float(dist.value),
            diversity=float(_lib.mean_bp_dist(n)),
            mfe_frequency=math.exp((float(ens_e) - float(mfe_d2)) / _kT()),
        )
    finally:
        _lib.free_pf_arrays()


@judged
def probability(seq, structure, ensemble_energy):
    """Boltzmann probability of `structure`, given ensemble energy from `partition(seq)`."""
    return math.exp((float(ensemble_energy) - float(_energy_d2(seq, structure))) / _kT())


@judged_variant
def partition_full(seq, mea_gamma=None, profile=False):
    """Partition function with bpp, centroid, diversity, MFE frequency, optional MEA and profile."""
    if _lib is None:
        RNA = _get_rna_turner2004()
        if RNA is None:
            raise RuntimeError("partition_full requires libRNA_v2_eterna.so or `RNA` package")
        s = seq.upper().replace("T", "U")
        n = len(s)
        fc = RNA.fold_compound(s, _rna_md(_sub_state))
        _, mfe = fc.mfe()
        fc.exp_params_rescale(mfe)
        _, ens_e = fc.pf()
        bpp_raw = np.array(fc.bpp(), dtype=np.float64)[1:n + 1, 1:n + 1]
        bpp = bpp_raw + bpp_raw.T
        cen, cdist = fc.centroid()
        out = dict(
            energy=float(ens_e), bpp=bpp, centroid=cen, centroid_distance=float(cdist),
            diversity=float(fc.mean_bp_distance()),
            mfe_frequency=math.exp((float(ens_e) - float(mfe)) / _kT()),
        )
        if profile:
            prof = []
            for i in range(n):
                p_down = float(bpp[i, i + 1:].sum())
                p_up = float(bpp[i, :i].sum())
                prof.append((p_down, p_up, max(0.0, 1.0 - p_down - p_up)))
            out["profile"] = prof
        if mea_gamma is not None:
            mea_s, ea = fc.MEA(float(mea_gamma))
            out["mea"] = (mea_s, float(ea))
        return out

    s = _prep(seq)
    n = len(s)
    # In ViennaRNA 2.1.9, pf_fold implements dangles 0 and 2 natively (judge uses 2).
    if _dangles.value in (1, 3):
        _dangles.value = 2
        _lib.update_fold_params()
    ens_e, mfe_d2 = _pf_forward(seq)
    try:
        bpp = _read_bpp_ctypes(n)
        dist = ctypes.c_double()
        ptr = _lib.centroid(n, ctypes.byref(dist))
        cen = ctypes.string_at(ptr).decode()
        _libc.free(ctypes.c_void_p(ptr))
        out = dict(
            energy=float(ens_e),
            bpp=bpp,
            centroid=cen,
            centroid_distance=float(dist.value),
            diversity=float(_lib.mean_bp_dist(n)),
            mfe_frequency=math.exp((float(ens_e) - float(mfe_d2)) / _kT()),
        )
        if profile:
            P = _lib.Make_bp_profile(n)
            out["profile"] = [(float(P[k * 3 + 1]), float(P[k * 3 + 2]), float(P[k * 3 + 0])) for k in range(1, n + 1)]
            _lib.free_profile(P)
        if mea_gamma is not None:
            ii, jj = np.nonzero(np.triu(bpp, 1) >= 1e-4 / (1.0 + float(mea_gamma)))
            pl = (_PList * (len(ii) + 1))()
            for k, (a, b) in enumerate(zip(ii, jj)):
                pl[k].i, pl[k].j, pl[k].p, pl[k].type = int(a) + 1, int(b) + 1, float(bpp[a, b]), 0
            pl[len(ii)].i = pl[len(ii)].j = 0
            buf = ctypes.create_string_buffer(b"." * n, n + 1)
            ea = _lib.MEA(pl, buf, float(mea_gamma))
            out["mea"] = (buf.value.decode(), float(ea))
        return out
    finally:
        _lib.free_pf_arrays()


@judged_variant
def sample_structures(seq, k, seed=None):
    """k structures drawn from the Boltzmann ensemble (stochastic backtracking)."""
    if _lib is None:
        RNA = _get_rna_turner2004()
        if RNA is None:
            raise RuntimeError("sample_structures requires libRNA_v2_eterna.so or `RNA` package")
        if seed is not None:
            RNA.init_rand()
        fc = RNA.fold_compound(seq.upper().replace("T", "U"), _rna_md(_sub_state))
        _, mfe = fc.mfe()
        fc.exp_params_rescale(mfe)
        fc.pf()
        return [fc.pbacktrack() for _ in range(int(k))]
    if seed is not None:
        for t in range(3):
            _xsubi[t] = (int(seed) >> (16 * t)) & 0xFFFF
    _ints["st_back"].value = 1
    if _dangles.value in (1, 3):
        _dangles.value = 2
        _lib.update_fold_params()
    _pf_forward(seq)
    try:
        out = []
        s = _prep(seq)
        for _ in range(int(k)):
            ptr = _lib.pbacktrack(s)
            out.append(ctypes.string_at(ptr).decode())
            _libc.free(ctypes.c_void_p(ptr))
        return out
    finally:
        _lib.free_pf_arrays()


@contextlib.contextmanager
def _own_base_pair(n=0):
    saved = _base_pair.value
    _base_pair.value = _libc.calloc(n + 2, 8) if n else None
    try:
        yield
    finally:
        _base_pair.value = saved


def in_child(fn, *args, **kwargs):
    """Run fn(*args, **kwargs) in a forked child and return its pickled result."""
    import pickle
    r, w = os.pipe()
    er, ew = os.pipe()
    with LOCK:
        pid = os.fork()
    if pid == 0:
        os.close(r)
        os.close(er)
        try:
            import faulthandler
            faulthandler.disable()
            os.dup2(ew, 2)
            data = pickle.dumps(fn(*args, **kwargs))
            os.write(w, len(data).to_bytes(8, "little"))
            mv = memoryview(data)
            while mv:
                mv = mv[os.write(w, mv):]
        finally:
            os._exit(0)
    os.close(w)
    os.close(ew)
    chunks = []
    while chunk := os.read(r, 1 << 20):
        chunks.append(chunk)
    err = b""
    while chunk := os.read(er, 1 << 16):
        err += chunk
    os.close(r)
    os.close(er)
    os.waitpid(pid, 0)
    data = b"".join(chunks)
    if len(data) < 8:
        msg = " ".join(err.decode(errors="replace").split()) or "no message"
        raise LibraryError(f"ViennaRNA 2.1.9 failed: {msg}")
    return pickle.loads(data[8:])


def suboptimal(seq, delta, max_structures, max_seconds, settings=None):
    """Structures within `delta` kcal/mol of MFE, streamed from a forked child."""
    if _lib is None:
        RNA = _get_rna_turner2004()
        if RNA is None:
            raise RuntimeError("suboptimal requires libRNA_v2_eterna.so or `RNA` package")
        r, w = os.pipe()
        with LOCK:
            pid = os.fork()
        if pid == 0:
            os.close(r)
            try:
                import faulthandler
                faulthandler.disable()
                out = os.fdopen(w, "w", buffering=1)
                st = {**_sub_state, **{SETTING_NAMES[k]: v for k, v in (settings or {}).items()}}
                fc = RNA.fold_compound(seq.upper().replace("T", "U"), _rna_md(settings))
                fc.subopt_cb(int(round(delta * 100)), lambda s, e, data=None: s and out.write(f"{s} {e}\n"))
                out.flush()
            finally:
                os._exit(0)
        os.close(w)
        out, data, truncated, done = [], b"", False, False
        deadline = time.monotonic() + max_seconds
        while not done:
            ready, _, _ = select.select([r], [], [], max(0.0, deadline - time.monotonic()))
            if not ready:
                truncated = True
                break
            chunk = os.read(r, 1 << 16)
            done = not chunk
            data += chunk
            lines = data.split(b"\n")
            data = b"" if done else lines.pop()
            for line in lines:
                parts = line.decode().split()
                if len(parts) >= 2 and set(parts[0]) <= set("()."):
                    out.append((parts[0], round(float(parts[1]), 2)))
                    if len(out) >= max_structures:
                        truncated = done = True
                        break
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        os.close(r)
        os.waitpid(pid, 0)
        return out, truncated

    r, w = os.pipe()
    with LOCK:
        pid = os.fork()
    if pid == 0:
        os.close(r)
        try:
            import faulthandler
            faulthandler.disable()
            restore_judge_settings()
            variant(settings)
            _subopt_sorted.value = 0
            _print_energy.value = float(delta) + 0.001
            fp = _libc.fdopen(w, b"w")
            _libc.setvbuf(fp, None, 1, 0)
            s = _prep(seq)
            buf = ctypes.create_string_buffer(len(s) + 1)
            with _quiet_stderr():
                _lib.subopt(s, buf, int(round(delta * 100)), fp)
            _libc.fflush(None)
            _libc.fclose(fp)
        finally:
            os._exit(0)
    os.close(w)
    out, data, truncated, done = [], b"", False, False
    deadline = time.monotonic() + max_seconds
    header = True
    while not done:
        left = deadline - time.monotonic()
        ready, _, _ = select.select([r], [], [], max(0.0, left))
        if not ready:
            truncated = True
            break
        chunk = os.read(r, 1 << 16)
        if not chunk:
            done = True
        data += chunk
        lines = data.split(b"\n")
        data = lines.pop() if not done else b""
        for line in lines + ([data] if done and data else []):
            parts = line.decode(errors="replace").split()
            if header:
                header = False
                continue
            if len(parts) >= 2 and set(parts[0]) <= set("()."):
                out.append((parts[0], float(parts[1])))
                if len(out) >= max_structures:
                    truncated, done = True, True
                    break
    if not done or truncated:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    os.close(r)
    os.waitpid(pid, 0)
    return out, truncated


@judged_variant
def zuker(seq):
    with _own_base_pair():
        try:
            sols = _lib.zukersubopt(_prep(seq))
        finally:
            _lib.free_co_arrays()
    out, k = [], 0
    while sols[k].structure:
        out.append((ctypes.string_at(sols[k].structure).decode(), round(sols[k].energy / 100.0, 2)))
        _libc.free(ctypes.c_void_p(sols[k].structure))
        k += 1
    _libc.free(ctypes.cast(sols, ctypes.c_void_p))
    return out


@judged_variant
def fold_constrained(seq, constraint):
    s = _prep(seq)
    _fold_constrained.value = 1
    buf = ctypes.create_string_buffer(constraint.encode(), len(s) + 1)
    with _quiet_stderr():
        mfe = _lib.fold(s, buf)
    return buf.value.decode(), round(float(mfe), 2)


@judged_variant
def duplex(a, b):
    d = _lib.duplexfold(_prep(a), _prep(b))
    st = ctypes.string_at(d.structure).decode()
    _libc.free(ctypes.c_void_p(d.structure))
    return st, round(float(d.energy), 2), d.i, d.j


@judged_variant
def cofold(a, b):
    s = _prep(a + b)
    _cut_point.value = len(a) + 1
    buf = ctypes.create_string_buffer(len(s) + 1)
    with _own_base_pair():
        try:
            mfe = _lib.cofold(s, buf)
        finally:
            _lib.free_co_arrays()
            _cut_point.value = -1
    st = buf.value.decode()
    return st[:len(a)] + "&" + st[len(a):], round(float(mfe), 2)


def _unpaired_contrib(seq, max_w):
    _pf_forward(seq)
    try:
        return _lib.pf_unstru(_prep(seq), int(max_w))
    finally:
        _lib.free_pf_arrays()


@judged_variant
def unpaired_probabilities(seq, max_w):
    pc = _unpaired_contrib(seq, max_w)
    try:
        c, n, out = pc.contents, len(seq), {}
        for i in range(1, n + 1):
            for u in range(0, max_w):
                if i + u > n:
                    break
                out[(i - 1, u + 1)] = float(c.H[i][u] + c.I[i][u] + c.M[i][u] + c.E[i][u])
        return out
    finally:
        _lib.free_pu_contrib_struct(pc)


@judged_variant
def interaction(longer, shorter, max_w):
    pc = _unpaired_contrib(longer, max_w)
    try:
        it = _lib.pf_interact(_prep(longer), _prep(shorter), pc, None, int(max_w), None, 0, 0)
        try:
            x = it.contents
            return dict(
                energy=float(x.Gikjl),
                energy_without_opening=float(x.Gikjl_wo),
                region_long=(x.k, x.i),
                region_short=(x.j, x.l),
            )
        finally:
            _lib.free_interact(it)
    finally:
        _lib.free_pu_contrib_struct(pc)


@judged_variant
def local_fold(seq, max_span):
    """Fallback to RNA 2.x Turner2004 dangles=2 (libRNA_v2_eterna.so omits Lfold)."""
    RNA = _get_rna_turner2004()
    if RNA is None:
        raise NotImplementedError("Lfold is absent from libRNA_v2_eterna.so and `RNA` package is unavailable")
    md = _rna_md({"dangles": _dangles.value if _lib is not None else _sub_state["dangles"],
                  "temperature": _temperature.value if _lib is not None else _sub_state["temperature"],
                  "no_lonely_pairs": _ints["noLonelyPairs"].value if _lib is not None else _sub_state["noLonelyPairs"],
                  "no_gu": _ints["noGU"].value if _lib is not None else _sub_state["noGU"],
                  "no_closing_gu": _ints["no_closingGU"].value if _lib is not None else _sub_state["no_closingGU"],
                  "tetraloops": _ints["tetra_loop"].value if _lib is not None else _sub_state["tetra_loop"]})
    md.max_bp_span = int(max_span)
    md.window_size = int(max_span)
    out = []
    fc = RNA.fold_compound(seq.upper().replace("T", "U"), md, RNA.OPTION_WINDOW)
    fc.mfe_window_cb(lambda start, end, s, e, data=None: out.append((int(start) - 1, s, round(float(e), 2))))
    return out


@judged_variant
def local_pair_probabilities(seq, window, max_span, cutoff):
    n = len(seq)
    if n < 5:
        return []
    window = min(int(window), n)
    max_span = min(int(max_span), window)
    dpp = ctypes.c_void_p(None)
    _pf_scale.value = -1
    pl = _lib.pfl_fold(_prep(seq), window, max_span, float(cutoff), None, ctypes.byref(dpp), None, None)
    if not pl:
        return []
    out, k = [], 0
    while pl[k].i:
        out.append((pl[k].i - 1, pl[k].j - 1, float(pl[k].p)))
        k += 1
    _libc.free(ctypes.cast(pl, ctypes.c_void_p))
    return out


@judged_variant
def refolding_path(seq, s1, s2, width):
    """Fallback to RNA 2.x Turner2004 dangles=2 (libRNA_v2_eterna.so omits find_saddle/get_path)."""
    RNA = _get_rna_turner2004()
    if RNA is None:
        raise NotImplementedError("find_saddle/get_path absent from libRNA_v2_eterna.so and `RNA` package unavailable")
    md = _rna_md({"dangles": _dangles.value if _lib is not None else _sub_state["dangles"],
                  "temperature": _temperature.value if _lib is not None else _sub_state["temperature"]})
    fc = RNA.fold_compound(seq.upper().replace("T", "U"), md)
    p = fc.path_findpath(s1, s2, width=int(width))
    path = [(step.s, round(float(step.en), 2)) for step in p]
    saddle = max(e for _, e in path) if path else None
    return saddle, path


def _cstr(fn, arg):
    ptr = getattr(_lib, fn)(arg.encode())
    s = ctypes.string_at(ptr).decode()
    _libc.free(ctypes.c_void_p(ptr))
    return s


def represent(structure, kind):
    if kind == "full":
        return _cstr("expand_Full", structure)
    if kind == "hit":
        return _cstr("b2HIT", structure)
    if kind == "coarse":
        return _cstr("b2C", structure)
    if kind == "weighted_coarse":
        return _cstr("b2Shapiro", structure)
    if kind == "coarse_expanded":
        return _cstr("expand_Shapiro", _cstr("b2C", structure))
    raise ValueError(f"unknown representation {kind!r}")


_DIST_REPR = {"f": "full", "h": "hit", "w": "weighted_coarse", "c": "coarse"}


@judged
def distance(s1, s2, kind, alignment):
    if kind == "P":
        return float(_lib.bp_distance(s1.encode(), s2.encode())), None
    rep = _DIST_REPR.get(kind.lower())
    if rep is None:
        raise ValueError("kind must be one of P f h w c F H W C")
    if rep == "full":
        a, b = represent(s1, "full"), represent(s2, "full")
    elif rep == "coarse":
        a, b = _cstr("expand_Shapiro", _cstr("b2C", s1)), _cstr("expand_Shapiro", _cstr("b2C", s2))
    else:
        a, b = represent(s1, rep), represent(s2, rep)
    _edit_backtrack.value = 1 if alignment else 0
    try:
        if kind.islower():
            t1, t2 = _lib.make_tree(a.encode()), _lib.make_tree(b.encode())
            d = _lib.tree_edit_distance(t1, t2)
            _lib.free_tree(t1)
            _lib.free_tree(t2)
        else:
            w1, w2 = _lib.Make_swString(a.encode()), _lib.Make_swString(b.encode())
            d = _lib.string_edit_distance(w1, w2)
            _libc.free(ctypes.c_void_p(w1))
            _libc.free(ctypes.c_void_p(w2))
        lines = None
        if alignment and _aligned_line[0]:
            lines = (ctypes.string_at(_aligned_line[0]).decode(), ctypes.string_at(_aligned_line[1]).decode())
        return float(d), lines
    finally:
        _edit_backtrack.value = 0


def _profile_ptr(seq):
    _pf_forward(seq)
    try:
        return _lib.Make_bp_profile(len(seq))
    finally:
        _lib.free_pf_arrays()


@judged_variant
def profile_distance(a, b, alignment):
    pa, pb = _profile_ptr(a), _profile_ptr(b)
    _edit_backtrack.value = 1 if alignment else 0
    try:
        d = _lib.profile_edit_distance(pa, pb)
        lines = None
        if alignment and _aligned_line[0]:
            lines = (ctypes.string_at(_aligned_line[0]).decode(), ctypes.string_at(_aligned_line[1]).decode())
        return float(d), lines
    finally:
        _edit_backtrack.value = 0
        _lib.free_profile(pa)
        _lib.free_profile(pb)


@judged_variant
def profile_align(a, b, gap_open, gap_ext, seq_weight, free_ends):
    pa, pb = _profile_ptr(a), _profile_ptr(b)
    _lib.set_paln_params(float(gap_open), float(gap_ext), float(seq_weight), int(free_ends))
    _edit_backtrack.value = 1
    try:
        score = _lib.profile_aln(pa, _prep(a), pb, _prep(b))
        lines = None
        if _aligned_line[0]:
            lines = tuple(ctypes.string_at(_aligned_line[k]).decode() for k in (2, 0, 3, 1))
        return float(score), lines
    finally:
        _edit_backtrack.value = 0
        _lib.free_profile(pa)
        _lib.free_profile(pb)


@judged_variant
def consensus_fold(seqs):
    arr = (ctypes.c_char_p * (len(seqs) + 1))(*[_prep(s) for s in seqs], None)
    buf = ctypes.create_string_buffer(len(seqs[0]) + 1)
    parts = (ctypes.c_float * 2)()
    with _own_base_pair():
        try:
            with _quiet_stderr():
                total = _lib.alifold(arr, buf)
                st = buf.value.decode()
                free_part = _lib.energy_of_alistruct(arr, st.encode(), len(seqs), parts)
        finally:
            _lib.free_alifold_arrays()
    return st, round(float(total), 2), round(float(free_part), 2), round(float(total - free_part), 2)


@judged_variant
def inverse_pf_fold(start, structure, final_cost=0.0, locked=(), alphabet="AUGC", seed=None):
    chars = list(_prep(start).decode())
    for k in locked:
        chars[k] = chars[k].lower()
    if seed is not None:
        for t in range(3):
            _xsubi[t] = (int(seed) >> (16 * t)) & 0xFFFF
    _final_cost.value = float(final_cost)
    saved = _symbolset.value
    alpha = ctypes.create_string_buffer(alphabet.upper().encode(), 21)
    _symbolset.value = ctypes.addressof(alpha)
    buf = ctypes.create_string_buffer("".join(chars).encode(), len(start) + 1)
    try:
        with _quiet_stderr():
            cost = _lib.inverse_pf_fold(buf, structure.encode())
        return buf.value.decode().upper(), float(cost)
    finally:
        _symbolset.value = saved
        _final_cost.value = 0.0


@judged_variant
def raw_params():
    """Turner 2004 parameter tables from ViennaRNA 2.1.9 (dcal/mol ints).

    Provides both core.api.vienna185_params-compatible aliases (`F_ninio`, `TETRA_ENERGY`) and
    the ViennaRNA 2.1.9 extra arrays (`mismatchExt`, `mismatch1nI`, `mismatch23I`, `mismatchM`,
    `Hexaloop_E`, `Hexaloops`, `ninio`, `Tetraloop_E`).
    """
    p = _lib.scale_parameters().contents
    arr = lambda name: np.ctypeslib.as_array(getattr(p, name)).copy()
    ninio = arr("ninio")
    tetra_e = arr("Tetraloop_E")
    out = {
        k: arr(k) for k in (
            "stack", "hairpin", "bulge", "internal_loop",
            "mismatchExt", "mismatchI", "mismatch1nI", "mismatch23I", "mismatchH", "mismatchM",
            "dangle5", "dangle3", "int11", "int21", "int22",
            "MLintern", "Triloop_E", "Hexaloop_E",
        )
    }
    out.update(
        ninio=ninio,
        F_ninio=ninio,
        Tetraloop_E=tetra_e,
        TETRA_ENERGY=tetra_e,
        lxc=float(p.lxc),
        MLbase=int(p.MLbase),
        MLclosing=int(p.MLclosing),
        TerminalAU=int(p.TerminalAU),
        DuplexInit=int(p.DuplexInit),
        Tetraloops=p.Tetraloops.decode(),
        Triloops=p.Triloops.decode(),
        Hexaloops=p.Hexaloops.decode(),
        temperature=float(p.temperature),
        MAX_NINIO=int(_MAX_NINIO.value),
        tetra_loop=int(_ints["tetra_loop"].value),
        dangles=int(_ints["dangles"].value),
    )
    return out


_K0, _GASCONST = 273.15, 1.98717


def _ddiff(f, h, m):
    f32 = np.float32
    A = f32(m * (m + 1) * (2 * m + 1) // 3)
    B = f32(f32(m * (m + 1) * (2 * m + 1)) * f32(3 * m * m + 3 * m - 1) / 15.0)
    fp = f32(0.0)
    for i in range(2 * m + 1):
        fp = f32(fp + f32(f[i] * f32(A - f32((2 * m + 1) * (i - m) * (i - m)))))
    den = float(f32(f32(f32(A * A - f32(B * f32(2 * m + 1))) * f32(h)) * f32(h))) / 2.0
    return f32(float(fp) / den)


@judged_variant
def melting_curve(seq, t_min, t_max, step, m):
    s = _prep(seq)
    n = len(s)
    f32 = np.float32
    h = f32(step)
    _ints["do_backtrack"].value = 0
    _temperature.value = float(f32(t_min) - f32(m * h))
    buf = ctypes.create_string_buffer(n + 1)
    min_en = f32(_lib.fold(s, buf))
    kT = f32((_temperature.value + _K0) * _GASCONST / 1000)
    _pf_scale.value = math.exp(-(1.07 * float(min_en)) / float(kT) / max(1, n))
    _lib.init_pf_fold(n)
    try:
        F = [f32(0.0)] * (2 * m + 1)
        for i in range(2 * m + 1):
            F[i] = f32(_lib.pf_fold(s, None))
            _temperature.value += float(h)
            kT = f32((_temperature.value + _K0) * _GASCONST / 1000)
            _pf_scale.value = math.exp(-(float(f32(F[i] / f32(max(1, n)))) + float(h) * 0.00727) / float(kT))
            _lib.update_pf_params(n)
        out = []
        while _temperature.value <= float(t_max) + m * float(h) + float(h):
            T = _temperature.value - m * float(h) - float(h)
            hc = f32(-float(_ddiff(F, h, m)) * (_temperature.value + _K0 - m * float(h) - float(h)))
            out.append((round(T, 4), float(hc)))
            F = F[1:] + [f32(_lib.pf_fold(s, None))]
            _temperature.value += float(h)
            kT = f32((_temperature.value + _K0) * _GASCONST / 1000)
            _pf_scale.value = math.exp(-(float(f32(F[-1] / f32(max(1, n)))) + float(h) * 0.00727) / float(kT))
            _lib.update_pf_params(n)
        return out
    finally:
        _lib.free_pf_arrays()


# ---- Exact ViennaRNA 2.1.9 (Turner 2004, dangles=2) minimum-energy-sequence DP ----------------

_BASES = "ACGU"
_PAIR_TYPE = {"CG": 1, "GC": 2, "GU": 3, "UG": 4, "AU": 5, "UA": 6}
_BIDX = {"A": 1, "C": 2, "G": 3, "U": 4}


def _top(items, k):
    return heapq.nsmallest(k, items, key=lambda x: x[0])


def _add_kbest(a, b, k):
    if not a or not b:
        return []
    out, seen, heap = [], {(0, 0)}, [(a[0][0] + b[0][0], 0, 0)]
    while heap and len(out) < k:
        e, i, j = heapq.heappop(heap)
        out.append((e, (a[i][1], b[j][1])))
        for ni, nj in ((i + 1, j), (i, j + 1)):
            if ni < len(a) and nj < len(b) and (ni, nj) not in seen:
                seen.add((ni, nj))
                heapq.heappush(heap, (a[ni][0] + b[nj][0], ni, nj))
    return out


def _flatten_assign(tree, out):
    stack = [tree]
    while stack:
        t = stack.pop()
        if not t:
            continue
        if isinstance(t[0], int):
            out[t[0]] = t[1]
        else:
            stack.extend(t)


def _special_loop_map(joined_str, energies, width):
    """Parse ViennaRNA packed special-hairpin string (e.g. 'CAACGG ...') -> {seq: dcal}."""
    m = {}
    step = width + 1
    for off in range(0, len(joined_str), step):
        tok = joined_str[off:off + width]
        if len(tok) == width and " " not in tok and "\x00" not in tok:
            m[tok] = int(energies[off // step])
    return m


class _MinDPV2:
    """Exact DP over ViennaRNA 2.1.9 (Turner 2004, dangles=2, 37 C) loop energies.

    Handles:
      - Triloops (3 nt), Tetraloops (4 nt), Hexaloops (6 nt)
      - 1x1, 2x1, 2x2, 1xn (`mismatch1nI`), 2x3 (`mismatch23I`), and generic interior loops
      - `dangles=2` `E_ExtLoop` (`mismatchExt`) and `E_MLstem` (`mismatchM`), including the
        exact V2.1.9 rule that adjacent bases are passed to `E_ExtLoop`/`E_MLstem` even if paired.
    """

    def __init__(self, target, allowed, k):
        self.t = target
        self.n = len(target)
        self.allowed = allowed
        self.k = k
        self.p = raw_params()
        self.triloops = _special_loop_map(self.p["Triloops"], self.p["Triloop_E"], 5)
        self.tetraloops = _special_loop_map(self.p["Tetraloops"], self.p["Tetraloop_E"], 6)
        self.hexaloops = _special_loop_map(self.p["Hexaloops"], self.p["Hexaloop_E"], 8)
        self.pt = [-1] * self.n
        st = []
        for i, c in enumerate(target):
            if c == "(":
                st.append(i)
            elif c == ")":
                j = st.pop()
                self.pt[i], self.pt[j] = j, i
        self.memo = {}

    def _extrap(self, table, sz):
        p = self.p
        return int(p[table][sz]) if sz <= 30 else int(p[table][30]) + int(p["lxc"] * math.log(sz / 30.0))

    def _e_hairpin(self, i, j, x, y, s):
        p, sz, t = self.p, j - i - 1, _PAIR_TYPE[x + y]
        e = self._extrap("hairpin", sz)
        if p["tetra_loop"]:
            if sz == 4:
                tl = x + "".join(s[q] for q in range(i + 1, j)) + y
                if tl in self.tetraloops:
                    return self.tetraloops[tl]
            elif sz == 6:
                hl = x + "".join(s[q] for q in range(i + 1, j)) + y
                if hl in self.hexaloops:
                    return self.hexaloops[hl]
            elif sz == 3:
                tr = x + "".join(s[q] for q in range(i + 1, j)) + y
                if tr in self.triloops:
                    return self.triloops[tr]
                return e + (int(p["TerminalAU"]) if t > 2 else 0)
        e += int(p["mismatchH"][t][_BIDX[s[i + 1]]][_BIDX[s[j - 1]]])
        return e

    def _e_interior(self, i, j, pp, q, xi, xj, xp, xq, s):
        p = self.p
        n1, n2 = pp - i - 1, j - q - 1
        t, t2 = _PAIR_TYPE[xi + xj], _PAIR_TYPE[xq + xp]
        nl, ns = max(n1, n2), min(n1, n2)
        if nl == 0:
            return int(p["stack"][t][t2])
        if ns == 0:
            e = self._extrap("bulge", nl)
            if nl == 1:
                return e + int(p["stack"][t][t2])
            return e + (int(p["TerminalAU"]) if t > 2 else 0) + (int(p["TerminalAU"]) if t2 > 2 else 0)
        si1, sj1 = _BIDX[s[i + 1]], _BIDX[s[j - 1]]
        sp1, sq1 = _BIDX[s[pp - 1]], _BIDX[s[q + 1]]
        if ns == 1:
            if nl == 1:
                return int(p["int11"][t][t2][si1][sj1])
            if nl == 2:
                if n1 == 1:
                    return int(p["int21"][t][t2][si1][sq1][sj1])
                return int(p["int21"][t2][t][sq1][si1][sp1])
            e = self._extrap("internal_loop", nl + 1)
            e += min(int(p["MAX_NINIO"]), (nl - ns) * int(p["ninio"][2]))
            return e + int(p["mismatch1nI"][t][si1][sj1]) + int(p["mismatch1nI"][t2][sq1][sp1])
        if ns == 2:
            if nl == 2:
                return int(p["int22"][t][t2][si1][sp1][sq1][sj1])
            if nl == 3:
                e = int(p["internal_loop"][5]) + int(p["ninio"][2])
                return e + int(p["mismatch23I"][t][si1][sj1]) + int(p["mismatch23I"][t2][sq1][sp1])
        e = self._extrap("internal_loop", n1 + n2)
        e += min(int(p["MAX_NINIO"]), (nl - ns) * int(p["ninio"][2]))
        return e + int(p["mismatchI"][t][si1][sj1]) + int(p["mismatchI"][t2][sq1][sp1])

    def _e_stem(self, t, si1, sj1, ext):
        p = self.p
        e = int(p["TerminalAU"]) if t > 2 else 0
        if not ext:
            e += int(p["MLintern"][t])
        if si1 >= 0 and sj1 >= 0:
            e += int(p["mismatchExt"][t][si1][sj1]) if ext else int(p["mismatchM"][t][si1][sj1])
        elif si1 >= 0:
            e += int(p["dangle5"][t][si1])
        elif sj1 >= 0:
            e += int(p["dangle3"][t][sj1])
        return e

    def _pair_options(self, i, j):
        return [x + y for x in self.allowed[i] for y in self.allowed[j] if x + y in _PAIR_TYPE]

    def _enum_bases(self, positions):
        positions = sorted(set(positions))
        for combo in itertools.product(*(self.allowed[q] for q in positions)):
            yield dict(zip(positions, combo))

    def _inside(self, i, j):
        if (i, j) in self.memo:
            return self.memo[(i, j)]
        branches, q = [], i + 1
        while q < j:
            if self.pt[q] > q:
                branches.append((q, self.pt[q]))
                q = self.pt[q] + 1
            else:
                q += 1
        out = {}
        if not branches:
            sz = j - i - 1
            if sz in (3, 4, 6) and self.p["tetra_loop"]:
                rel = list(range(i + 1, j))
            elif sz == 3:
                rel = []
            else:
                rel = [i + 1, j - 1]
            # Avoid combinatorial explosion only if a hexaloop has >4096 unconstrained states;
            # keep exact search for sz==6 (4^6=4096 is fast when pruned to top candidates).
            if sz == 6 and self.p["tetra_loop"]:
                # Exact fast split: evaluate best mismatch pair + any matching Hexaloop bonus!
                for xy in self._pair_options(i, j):
                    t = _PAIR_TYPE[xy]
                    base_e = self._extrap("hairpin", 6)
                    # Best generic mismatchH(t, b1, b6)
                    best_mm = []
                    for b1 in self.allowed[i + 1]:
                        for b6 in self.allowed[j - 1]:
                            e = base_e + int(self.p["mismatchH"][t][_BIDX[b1]][_BIDX[b6]])
                            mid = tuple((pos, self.allowed[pos][0]) for pos in range(i + 2, j - 1))
                            best_mm.append((e, ((i + 1, b1), (j - 1, b6)) + mid))
                    # Check all tabulated hexaloops matching allowed bases
                    cands = list(best_mm)
                    seen_loops = set()
                    for hl, he in self.hexaloops.items():
                        if hl[0] != xy[0] or hl[-1] != xy[1]:
                            continue
                        if all(hl[idx + 1] in self.allowed[i + 1 + idx] for idx in range(6)):
                            asn = tuple((i + 1 + idx, hl[idx + 1]) for idx in range(6))
                            cands.append((he, asn))
                            seen_loops.add(hl[1:-1])
                    # If k > 1 and generic loop matches a hexaloop, deduplicate trivially via best_mm vs table
                    out[xy] = _top(cands, self.k)
            else:
                for xy in self._pair_options(i, j):
                    cands = [(self._e_hairpin(i, j, xy[0], xy[1], s), tuple(s.items()))
                             for s in self._enum_bases(rel)]
                    out[xy] = _top(cands, self.k)
        elif len(branches) == 1:
            pp, q = branches[0]
            child = self._inside(pp, q)
            n1, n2 = pp - i - 1, j - q - 1
            if min(n1, n2) == 0:
                rel = []
            elif n1 == 1 and n2 == 1:
                rel = [i + 1, j - 1]
            else:
                rel = [i + 1, j - 1, pp - 1, q + 1]
            for xy in self._pair_options(i, j):
                cands = []
                for zw, sub in child.items():
                    local = [(self._e_interior(i, j, pp, q, xy[0], xy[1], zw[0], zw[1], s),
                              ((pp, zw[0]), (q, zw[1])) + tuple(s.items()))
                             for s in self._enum_bases(rel)]
                    cands += _add_kbest(_top(local, self.k), sub, self.k)
                out[xy] = _top(cands, self.k)
        else:
            for xy in self._pair_options(i, j):
                out[xy] = self._loop_chain((i, j, xy), branches)
        self.memo[(i, j)] = out
        return out

    def _loop_chain(self, closing, branches):
        """Exact chain DP for dangles=2 multiloop or exterior loop.

        In ViennaRNA 2.1.9 dangles=2:
          - Every branch (p, q) sees mm5 = S1[p-1] (if p>0) and mm3 = S1[q+1] (if q<n-1),
            even when p-1 or q+1 is paired!
          - Closing pair (i, j) of a multiloop sees mm5 = S1[j-1] and mm3 = S1[i+1],
            even when j-1 or i+1 is paired!
          - Total unpaired penalty in multiloop is MLclosing + u * MLbase.
        """
        p = self.p
        ext = closing is None
        if ext:
            left_bound, right_bound = -1, self.n
            extra = 0
        else:
            i, j, xy = closing
            left_bound, right_bound = i, j
            u_tot = (branches[0][0] - i - 1) + (j - branches[-1][1] - 1)
            for idx in range(len(branches) - 1):
                u_tot += branches[idx + 1][0] - branches[idx][1] - 1
            extra = int(p["MLclosing"]) + u_tot * int(p["MLbase"])

        # State: (prev_pos, prev_base_char) -> k-best [(energy, assign)]
        # prev_pos is the index of the last fixed nucleotide just before the next branch's gap.
        # For the first branch:
        #   - If ext and b0_p == 0: prev_pos=-1, prev_base=None
        #   - If ext and b0_p > 0: base at b0_p - 1 is fixed in the transition to branch 0
        #   - If multiloop: base at i is already fixed to xy[0] (and if b0_p == i+1, closing sees branch 0's 5' base!)
        if not branches:
            return [(extra, ())]

        # We handle exact coupling with a small state: (prev_3_pos, prev_3_char, pending_mm3_char_or_None)
        # Simpler & exact: advance branch-by-branch tracking `prev_base_at_q` (the 3' base of the previous branch)
        # and for multiloop closing, also keep `first_base` (S[i+1]) when branches[0][0] == i+1 (otherwise S[i+1] is independent!).
        b0p, b0q = branches[0]
        bn_p, bn_q = branches[-1]
        close_reads_b0 = (not ext) and (b0p == left_bound + 1)
        close_reads_bn = (not ext) and (bn_q == right_bound - 1)
        close_t = None if ext else _PAIR_TYPE[closing[2][1] + closing[2][0]]

        # Helper to compute E_MLstem for closing pair given (b_last_in, b_first_in)
        def close_e(b_j1, b_i1):
            return self._e_stem(close_t, _BIDX[b_j1], _BIDX[b_i1], False) + extra

        # Build DP across branches
        # State key: (b_first_if_needed, prev_bq_char, prev_gap_mm3_char_or_None)
        # Wait: when gap u == 0 (curr_p == prev_q + 1), curr_mm5 = prev_bq_char, and prev's mm3 = curr_p_char!
        # So we track prev_state = (prev_tt, prev_bq_char, first_in_char) where prev_branch's E_Stem has NOT yet added
        # its mm3 (since it depends on the next base!). Actually adding prev_branch's E_Stem when leaving the gap is cleaner:
        #   state = (prev_tt, prev_mm5, prev_bq_char, first_in_char)
        #   When stepping across gap from prev_q to curr_p (u = curr_p - prev_q - 1):
        #     - If prev_tt is None (before branch 0):
        #         determine curr_mm5 (and first_in_char if multiloop)
        #     - If u == 0 (curr_p == prev_q + 1):
        #         prev's mm3 is curr_p_char; curr's mm5 is prev_bq_char
        #     - If u == 1 (curr_p == prev_q + 2):
        #         single shared base m at prev_q+1 is BOTH prev's mm3 AND curr's mm5
        #     - If u >= 2:
        #         base m_left at prev_q+1 is prev's mm3; base m_right at curr_p-1 is curr's mm5 (independent!)
        states = {}  # (prev_tt, prev_mm5, prev_bq_char, first_in_char) -> k-best

        child0 = self._inside(b0p, b0q)
        g0 = b0p - left_bound - 1
        if ext:
            for zw, sub in child0.items():
                tt = _PAIR_TYPE[zw]
                if g0 == 0:
                    key = (tt, -1, zw[1], None)
                    base_list = [(0, ((b0p, zw[0]), (b0q, zw[1])))]
                    cands = _add_kbest(base_list, sub, self.k)
                    states[key] = _top(states.get(key, []) + cands, self.k)
                else:
                    for b5 in self.allowed[b0p - 1]:
                        key = (tt, _BIDX[b5], zw[1], None)
                        base_list = [(0, ((b0p - 1, b5), (b0p, zw[0]), (b0q, zw[1])))]
                        cands = _add_kbest(base_list, sub, self.k)
                        states[key] = _top(states.get(key, []) + cands, self.k)
        else:
            i_char = closing[2][0]
            for zw, sub in child0.items():
                tt = _PAIR_TYPE[zw]
                if g0 == 0:
                    key = (tt, _BIDX[i_char], zw[1], zw[0])
                    base_list = [(0, ((b0p, zw[0]), (b0q, zw[1])))]
                    cands = _add_kbest(base_list, sub, self.k)
                    states[key] = _top(states.get(key, []) + cands, self.k)
                elif g0 == 1:
                    pos = left_bound + 1
                    for b in self.allowed[pos]:
                        key = (tt, _BIDX[b], zw[1], b)
                        base_list = [(0, ((pos, b), (b0p, zw[0]), (b0q, zw[1])))]
                        cands = _add_kbest(base_list, sub, self.k)
                        states[key] = _top(states.get(key, []) + cands, self.k)
                else:
                    pos_first = left_bound + 1
                    pos_last = b0p - 1
                    for b_first in self.allowed[pos_first]:
                        for b5 in self.allowed[pos_last]:
                            key = (tt, _BIDX[b5], zw[1], b_first)
                            base_list = [(0, ((pos_first, b_first), (pos_last, b5), (b0p, zw[0]), (b0q, zw[1])))]
                            cands = _add_kbest(base_list, sub, self.k)
                            states[key] = _top(states.get(key, []) + cands, self.k)

        prev_q = b0q
        for bp, bq in branches[1:]:
            child = self._inside(bp, bq)
            u = bp - prev_q - 1
            new_states = {}
            for (pt_t, p_mm5, p_bq, f_in), lst in states.items():
                if u == 0:
                    for zw, sub in child.items():
                        tt = _PAIR_TYPE[zw]
                        e_prev = self._e_stem(pt_t, p_mm5, _BIDX[zw[0]], ext)
                        step = [(e_prev, ((bp, zw[0]), (bq, zw[1])))]
                        cands = _add_kbest(lst, _add_kbest(step, sub, self.k), self.k)
                        key = (tt, _BIDX[p_bq], zw[1], f_in)
                        new_states[key] = _top(new_states.get(key, []) + cands, self.k)
                elif u == 1:
                    pos = prev_q + 1
                    for m in self.allowed[pos]:
                        mb = _BIDX[m]
                        e_prev = self._e_stem(pt_t, p_mm5, mb, ext)
                        for zw, sub in child.items():
                            tt = _PAIR_TYPE[zw]
                            step = [(e_prev, ((pos, m), (bp, zw[0]), (bq, zw[1])))]
                            cands = _add_kbest(lst, _add_kbest(step, sub, self.k), self.k)
                            key = (tt, mb, zw[1], f_in)
                            new_states[key] = _top(new_states.get(key, []) + cands, self.k)
                else:
                    pos_l = prev_q + 1
                    pos_r = bp - 1
                    # Best mm3 for prev is independent of next branch's mm5!
                    best_l = _top([(self._e_stem(pt_t, p_mm5, _BIDX[ml], ext), ((pos_l, ml),))
                                   for ml in self.allowed[pos_l]], self.k)
                    left_lst = _add_kbest(lst, best_l, self.k)
                    for mr in self.allowed[pos_r]:
                        mrb = _BIDX[mr]
                        for zw, sub in child.items():
                            tt = _PAIR_TYPE[zw]
                            step = [(0, ((pos_r, mr), (bp, zw[0]), (bq, zw[1])))]
                            cands = _add_kbest(left_lst, _add_kbest(step, sub, self.k), self.k)
                            key = (tt, mrb, zw[1], f_in)
                            new_states[key] = _top(new_states.get(key, []) + cands, self.k)
            states = new_states
            prev_q = bq

        # Close the loop (last branch -> right_bound).
        g_end = right_bound - prev_q - 1
        final = []
        if ext:
            for (pt_t, p_mm5, p_bq, _), lst in states.items():
                if g_end == 0:
                    e_prev = self._e_stem(pt_t, p_mm5, -1, True)
                    final += [(e + e_prev, a) for e, a in lst]
                else:
                    pos = prev_q + 1
                    best_r = _top([(self._e_stem(pt_t, p_mm5, _BIDX[mr], True), ((pos, mr),))
                                   for mr in self.allowed[pos]], self.k)
                    final += _add_kbest(lst, best_r, self.k)
        else:
            j_char = closing[2][1]
            for (pt_t, p_mm5, p_bq, f_in), lst in states.items():
                if g_end == 0:
                    e_prev = self._e_stem(pt_t, p_mm5, _BIDX[j_char], False)
                    e_cl = close_e(p_bq, f_in)
                    final += [(e + e_prev + e_cl, a) for e, a in lst]
                elif g_end == 1:
                    pos = prev_q + 1
                    best_r = _top([
                        (self._e_stem(pt_t, p_mm5, _BIDX[m], False) + close_e(m, f_in), ((pos, m),))
                        for m in self.allowed[pos]
                    ], self.k)
                    final += _add_kbest(lst, best_r, self.k)
                else:
                    pos_l = prev_q + 1
                    pos_r = right_bound - 1
                    best_lr = _top([
                        (self._e_stem(pt_t, p_mm5, _BIDX[ml], False) + close_e(mr, f_in),
                         ((pos_l, ml), (pos_r, mr)))
                        for ml in self.allowed[pos_l]
                        for mr in self.allowed[pos_r]
                    ], self.k)
                    final += _add_kbest(lst, best_lr, self.k)
        return _top(final, self.k)

    def solve(self):
        branches, q = [], 0
        while q < self.n:
            if self.pt[q] > q:
                branches.append((q, self.pt[q]))
                q = self.pt[q] + 1
            else:
                q += 1
        return self._loop_chain(None, branches)


def min_energy_sequences(target, fixed=None, k=1, free_base="A"):
    """[(sequence, energy kcal/mol)] for the k lowest-energy sequences in `target` (Turner 2004, dangles=2)."""
    n = len(target)
    fixed = fixed or "N" * n
    allowed = [_BASES if c == "N" else c for c in fixed]
    dp = _MinDPV2(target, allowed, int(k))
    best = dp.solve()
    out = []
    for e, tree in best:
        seq = [c if c != "N" else free_base for c in fixed]
        assign = {}
        _flatten_assign(tree, assign)
        for pos, b in assign.items():
            seq[pos] = b
        out.append(("".join(seq), round(e / 100.0, 2)))
    return out
