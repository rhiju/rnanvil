#!/usr/bin/env python3
"""Self-contained smoke test for the native RNAnvil binary on examples/sample_puzzles.csv."""
from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
BIN = Path(os.environ.get("RNANVIL_BIN", REPO / "rnanvil"))
CSV_PATH = Path(os.environ.get("RNANVIL_SAMPLE_CSV", REPO / "examples" / "sample_puzzles.csv"))


def run_one(pid: str, budget: str, seed: int) -> tuple[int, dict, str]:
    cmd = [str(BIN), "--csv", str(CSV_PATH), "--ids", pid, "--seconds", budget, "--threads", "1", "--seed", str(seed)]
    pr = subprocess.run(cmd, capture_output=True, text=True, timeout=int(budget) + 30)
    lines = [ln for ln in pr.stdout.splitlines() if ln.strip().startswith("{")]
    if pr.returncode != 0 or not lines:
        return pr.returncode, {}, pr.stderr.strip()[:200]
    return 0, json.loads(lines[-1]), ""


def run_parallel_switch(pid: str, budget: str, seeds: list[int]) -> tuple[dict, float, int]:
    """Mirror the browser's 4-worker parallel mode: isolated --threads 1 processes, stop siblings on first solve."""
    t0 = time.time()
    procs: list[tuple[int, subprocess.Popen]] = []
    for sd in seeds:
        cmd = [str(BIN), "--csv", str(CSV_PATH), "--ids", pid, "--seconds", budget, "--threads", "1", "--seed", str(sd)]
        procs.append((sd, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)))
    best: dict | None = None
    win_seed = -1
    pending = list(procs)
    while pending:
        time.sleep(0.15)
        still = []
        for sd, p in pending:
            if p.poll() is None:
                still.append((sd, p))
                continue
            out, err = p.communicate()
            lines = [ln for ln in out.splitlines() if ln.strip().startswith("{")]
            if p.returncode != 0 or not lines:
                continue
            res = json.loads(lines[-1])
            if res.get("solved") and res.get("bp") == 0:
                for _, other in still:
                    other.terminate()
                for _, other in still:
                    try:
                        other.wait(timeout=3)
                    except subprocess.TimeoutExpired:
                        other.kill()
                return res, time.time() - t0, sd
            if best is None or (res.get("bp", 999999), res.get("gap", 999999.0)) < (best.get("bp", 999999), best.get("gap", 999999.0)):
                best = res
                win_seed = sd
        pending = still
    return best or {}, time.time() - t0, win_seed


def main() -> int:
    if not BIN.is_file():
        print(f"ERROR: rnanvil binary not found at {BIN}. Run `make` first.", file=sys.stderr)
        return 2
    if not CSV_PATH.is_file():
        print(f"ERROR: sample CSV not found at {CSV_PATH}.", file=sys.stderr)
        return 2

    rows = list(csv.DictReader(CSV_PATH.open()))
    print(f"Running RNAnvil smoke test on {len(rows)} puzzles from {CSV_PATH.name}...")
    failures = 0
    for row in rows:
        pid = row["puzzle_id"]
        folder = row["folder"]
        mode_tag = ""
        if pid == "16666893":
            res, wall, wsd = run_parallel_switch(pid, "65", [0, 1, 2, 3])
            if not res:
                print(f"  [FAIL] {pid:>8s} ({folder:20s}) parallel run returned no result")
                failures += 1
                continue
            res.setdefault("elapsed_s", wall)
            mode_tag = f" [4w s={wsd}]"
        else:
            rc, res, err = run_one(pid, "25", 0)
            if rc != 0 or not res:
                print(f"  [FAIL] {pid:>8s} ({folder:20s}) rc={rc} err={err}")
                failures += 1
                continue
        seq = (res.get("sequence") or "").upper()
        L = len(row["structure"])
        if res.get("stage") == "unsupported_engine":
            print(f"  [SKIP] {pid:>8s} ({folder:20s}) engine not installed")
            continue
        ok = bool(res.get("solved")) and res.get("bp") == 0 and len(seq) == L and set(seq) <= {"A", "C", "G", "U"}
        locks = row.get("locks") or ""
        bseq = row.get("begin_sequence") or ""
        if ok and len(locks) == L and len(bseq) == L:
            ok = all(seq[i] == bseq[i] for i in range(L) if locks[i] == "x")
        status = "PASS" if ok else "FAIL"
        if not ok:
            failures += 1
        print(
            f"  [{status}] {pid:>8s} ({folder:20s}) L={L:3d} st={res.get('states', 1)} "
            f"bp={res.get('bp')} t={res.get('elapsed_s', 0.0):.3f}s evals={res.get('evals', 0)}"
            f"{mode_tag} reasons={res.get('reasons')}"
        )
    # Regression guards: fold_version=2 non-2-run aptamer sites (old_site_fold fallback)
    # and sub-case (B) 2-run length-1 sites (fold_site dispatch, no ordering drop).
    reg_rows = [
        {
            "puzzle_id": "16657456",
            "title": "1-run site Vienna",
            "folder": "Vienna",
            "structure": ".((.....))",
            "constraints": "SHAPE,0,SHAPE,1",
            "locks": "oooooooooo",
            "begin_sequence": "AAAAAAAAAA",
            "states": json.dumps([
                {"type": "aptamer", "secstruct": ".((.....))", "site": [2], "concentration": 10000, "fold_version": 2},
                {"type": "aptamer", "secstruct": "((.....)).", "site": [6], "concentration": 10000, "fold_version": 2},
            ]),
        },
        {
            "puzzle_id": "16657444",
            "title": "1-run site Vienna",
            "folder": "Vienna",
            "structure": ".(((.....)))",
            "constraints": "SHAPE,0,SHAPE,1",
            "locks": "oooooooooooo",
            "begin_sequence": "AAAAAAAAAAAA",
            "states": json.dumps([
                {"type": "aptamer", "secstruct": ".(((.....)))", "site": [3], "concentration": 10000, "fold_version": 2},
                {"type": "aptamer", "secstruct": "(((.....))).", "site": [7], "concentration": 10000, "fold_version": 2},
            ]),
        },
        {
            "puzzle_id": "16657456_v2",
            "title": "1-run site Vienna2",
            "folder": "Vienna2",
            "structure": ".((.....))",
            "constraints": "SHAPE,0,SHAPE,1",
            "locks": "oooooooooo",
            "begin_sequence": "AAAAAAAAAA",
            "states": json.dumps([
                {"type": "aptamer", "secstruct": ".((.....))", "site": [2], "concentration": 10000, "fold_version": 2},
                {"type": "aptamer", "secstruct": "((.....)).", "site": [6], "concentration": 10000, "fold_version": 2},
            ]),
        },
        {
            "puzzle_id": "syn_2run_len1_v1",
            "title": "2-run len-1 site Vienna",
            "folder": "Vienna",
            "structure": ".((.....))",
            "constraints": "SHAPE,0",
            "locks": "oooooooooo",
            "begin_sequence": "AAAAAAAAAA",
            "states": json.dumps([
                {"type": "aptamer", "secstruct": ".((.....))", "site": [2, 8], "concentration": 10000, "fold_version": 2},
            ]),
        },
        {
            "puzzle_id": "syn_2run_len1_v2",
            "title": "2-run len-1 site Vienna2",
            "folder": "Vienna2",
            "structure": ".((.....))",
            "constraints": "SHAPE,0",
            "locks": "oooooooooo",
            "begin_sequence": "AAAAAAAAAA",
            "states": json.dumps([
                {"type": "aptamer", "secstruct": ".((.....))", "site": [2, 8], "concentration": 10000, "fold_version": 2},
            ]),
        },
    ]
    print("Running aptamer site-dispatch regression guards...")
    with tempfile.NamedTemporaryFile("w", suffix=".csv", newline="", delete=False) as tf:
        w = csv.DictWriter(tf, fieldnames=["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states"])
        w.writeheader()
        w.writerows(reg_rows)
        reg_csv = Path(tf.name)
    try:
        for rr in reg_rows[:3]:
            pr = subprocess.run(
                [str(BIN), "--csv", str(reg_csv), "--ids", rr["puzzle_id"], "--seconds", "10", "--threads", "1", "--seed", "0"],
                capture_output=True, text=True, timeout=40,
            )
            lines = [ln for ln in pr.stdout.splitlines() if ln.strip().startswith("{")]
            res = json.loads(lines[-1]) if (pr.returncode == 0 and lines) else {}
            ok = bool(res.get("solved")) and res.get("bp") == 0
            if rr["puzzle_id"] == "16657456":
                ep = subprocess.run(
                    [str(BIN), "--csv", str(reg_csv), "--ids", "16657456", "--eval-only", "--seq", "GUGCGCCACG", "--threads", "1"],
                    capture_output=True, text=True, timeout=20,
                )
                elines = [ln for ln in ep.stdout.splitlines() if ln.strip().startswith("{")]
                ev = json.loads(elines[-1]) if (ep.returncode == 0 and elines) else {}
                ok = ok and bool(ev.get("solved")) and ev.get("bp") == 0 and ev.get("gap") == 0.0
            if not ok:
                failures += 1
            print(f"  [{'PASS' if ok else 'FAIL'}] {rr['puzzle_id']:>16s} ({rr['folder']:7s}) bp={res.get('bp')} t={res.get('elapsed_s', 0.0):.3f}s reasons={res.get('reasons')}")
        for rr in reg_rows[3:]:
            ep = subprocess.run(
                [str(BIN), "--csv", str(reg_csv), "--ids", rr["puzzle_id"], "--eval-only", "--seq", "GUGCGCCACG", "--threads", "1"],
                capture_output=True, text=True, timeout=20,
            )
            elines = [ln for ln in ep.stdout.splitlines() if ln.strip().startswith("{")]
            ev = json.loads(elines[-1]) if elines else {}
            # Sub-case (B): fold_site runs cleanly (no crash), and does NOT take old_site_fold bonus!
            ok = bool(ev.get("preds")) and ev["preds"][0] != ".((.....))"
            if not ok:
                failures += 1
            print(f"  [{'PASS' if ok else 'FAIL'}] {rr['puzzle_id']:>16s} ({rr['folder']:7s}) preds={ev.get('preds')}")
    finally:
        reg_csv.unlink(missing_ok=True)

    print(f"SMOKE_TEST: {'OK' if failures == 0 else f'{failures} FAILED'}")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
