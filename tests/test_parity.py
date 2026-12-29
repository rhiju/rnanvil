#!/usr/bin/env python3
"""Optional parity test: rnanvil --eval-only vs eterna-validator check_design.py / autokit_switch Judge.

Set env vars if external validators are located elsewhere:
  CHECK_DESIGN_PY=/path/to/validator/check_design.py
  AUTOKIT_SWITCH_KIT=/path/to/autokit_switch/kit
  RNANVIL_PARITY_CSV=/path/to/puzzles.csv  (defaults to examples/sample_puzzles.csv)
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
BIN = Path(os.environ.get("RNANVIL_BIN", REPO / "rnanvil"))
CSV_PATH = Path(os.environ.get("RNANVIL_PARITY_CSV", REPO / "examples" / "sample_puzzles.csv"))
FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states"]


def _find_check_design() -> Path | None:
    env = os.environ.get("CHECK_DESIGN_PY")
    if env and Path(env).is_file():
        return Path(env)
    for cand in [
        REPO.parent.parent / "validator" / "check_design.py",
        Path.home() / "src" / "eterna_hard_setup" / "validator" / "check_design.py",
        Path.home() / "src" / "eterna-validator" / "check_design.py",
    ]:
        if cand.is_file():
            return cand
    return None


def _find_switch_kit() -> Path | None:
    env = os.environ.get("AUTOKIT_SWITCH_KIT")
    if env and Path(env).is_dir():
        return Path(env)
    for cand in [
        REPO / "autokit_switch" / "kit",
        Path.home() / "src" / "autokit_switch" / "kit",
    ]:
        if cand.is_dir():
            return cand
    return None


def main() -> int:
    if not BIN.is_file():
        print(f"ERROR: binary not found at {BIN}", file=sys.stderr)
        return 2
    cd_py = _find_check_design()
    sw_kit = _find_switch_kit()
    if cd_py is None and sw_kit is None:
        print("SKIP: neither CHECK_DESIGN_PY nor AUTOKIT_SWITCH_KIT found; install one to run external parity.")
        return 0

    judge_cls = None
    if sw_kit is not None:
        sys.path.insert(0, str(sw_kit))
        try:
            from core.judge import Judge  # type: ignore
            judge_cls = Judge
        except Exception as exc:
            print(f"WARN: could not import Judge from {sw_kit}: {exc}")

    rows = list(csv.DictReader(CSV_PATH.open()))
    checked = 0
    mismatches = 0
    for row in rows:
        pid = row["puzzle_id"]
        L = len(row["structure"])
        # First solve with rnanvil (or use deterministic sequence if unsolved)
        sol_pr = subprocess.run(
            [str(BIN), "--csv", str(CSV_PATH), "--ids", pid, "--seconds", "15", "--threads", "1"],
            capture_output=True, text=True, timeout=60,
        )
        lines = [ln for ln in sol_pr.stdout.splitlines() if ln.strip().startswith("{")]
        if not lines:
            continue
        sol = json.loads(lines[-1])
        if sol.get("stage") == "unsupported_engine":
            print(f"  [SKIP] {pid:>8s} ({row['folder']}): engine unavailable")
            continue
        seq = (sol.get("sequence") or ("ACGU" * (L // 4 + 1))[:L]).upper()

        ev_pr = subprocess.run(
            [str(BIN), "--csv", str(CSV_PATH), "--ids", pid, "--eval-only", "--seq", seq],
            capture_output=True, text=True, timeout=60,
        )
        ev_lines = [ln for ln in ev_pr.stdout.splitlines() if ln.strip().startswith("{")]
        if not ev_lines:
            print(f"  [FAIL] {pid:>8s}: --eval-only failed")
            mismatches += 1
            continue
        ev = json.loads(ev_lines[-1])
        ns = len(json.loads(row["states"])) if row.get("states") else 1

        if ns > 1 or row["folder"] == "NuPACK":
            if judge_cls is None:
                print(f"  [SKIP] {pid:>8s} ({row['folder']}, st={ns}): Judge unavailable")
                continue
            jres = judge_cls(row).evaluate(seq)
            ref_ok = bool(jres["solved"])
            ok = (ev["solved"] == ref_ok)
            ref_name = "Judge"
        else:
            if cd_py is None:
                print(f"  [SKIP] {pid:>8s} ({row['folder']}): check_design.py unavailable")
                continue
            with tempfile.TemporaryDirectory() as td:
                pc = Path(td) / "p.csv"
                df = Path(td) / "d.tsv"
                ot = Path(td) / "o.tsv"
                with pc.open("w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=FIELDS)
                    w.writeheader()
                    w.writerow({k: row.get(k, "") for k in FIELDS})
                df.write_text(f"puzzle_id\tsequence\tsource\n{pid}\t{seq}\tparity\n")
                subprocess.run([sys.executable, str(cd_py), str(pc), str(df), "--out", str(ot)],
                               capture_output=True, text=True, check=True)
                vr = next(csv.DictReader(ot.open(), delimiter="\t"))
                ref_ok = (vr["solved"] == "1" and not (vr.get("reasons") or "").strip())
            ok = (ev["solved"] == ref_ok)
            ref_name = "check_design.py"

        checked += 1
        if not ok:
            mismatches += 1
        print(f"  [{'PASS' if ok else 'MISMATCH'}] {pid:>8s} ({row['folder']:20s}) rn={ev['solved']} {ref_name}={ref_ok}")

    print(f"PARITY: {checked - mismatches}/{checked} EXACT MATCH (mismatches={mismatches})")
    return 0 if mismatches == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
