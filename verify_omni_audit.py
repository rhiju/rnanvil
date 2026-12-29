#!/usr/bin/env python3
"""Independent stock validator/check_design.py audit for rnanvil-omni JSONL results."""
from __future__ import annotations

import argparse
import csv
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
UH4 = HERE.parent / "ultrahard4"
sys.path.insert(0, str(UH4))
import engines_cfg  # noqa: E402

FIELDS = ["puzzle_id", "title", "folder", "structure", "constraints", "locks", "begin_sequence", "states"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--jsonl", nargs="+", required=True)
    ap.add_argument("--sample", type=int, default=0, help="0 = check all non-NuPACK solved")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    rows = {str(r["puzzle_id"]): r for r in csv.DictReader(open(args.csv))}
    solved = {}
    for jf in args.jsonl:
        p = Path(jf)
        if not p.exists():
            continue
        for ln in p.read_text().splitlines():
            if not ln.strip().startswith("{"):
                continue
            d = json.loads(ln)
            pid = str(d["puzzle_id"])
            if d.get("solved") and d.get("sequence") and d.get("folder") != "NuPACK" and pid in rows:
                solved[pid] = d

    pids = sorted(solved)
    if args.sample > 0 and len(pids) > args.sample:
        rng = random.Random(args.seed)
        pids = sorted(rng.sample(pids, args.sample))

    print(f"Auditing {len(pids)} solved non-NuPACK puzzles (of {len(solved)} total non-NuPACK solved) via stock check_design.py...", flush=True)
    if not pids:
        print("AUDIT_OK: 0 puzzles to check.")
        return 0

    with tempfile.TemporaryDirectory() as td:
        pcsv = Path(td) / "p.csv"
        dtsv = Path(td) / "d.tsv"
        otsv = Path(td) / "out.tsv"
        with pcsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS)
            w.writeheader()
            for pid in pids:
                r = rows[pid]
                w.writerow({k: r.get(k, "") for k in FIELDS})
        with dtsv.open("w") as fh:
            fh.write("puzzle_id\tsequence\tsource\n")
            for pid in pids:
                fh.write(f"{pid}\t{solved[pid]['sequence']}\t{solved[pid].get('solver','')}\n")
        env = dict(os.environ)
        env.update(engines_cfg.engine_env())
        res = subprocess.run(
            [str(engines_cfg.INV_RNA_PY), str(engines_cfg.CHECK_DESIGN_PY), str(pcsv), str(dtsv), "--out", str(otsv)],
            env=env, capture_output=True, text=True,
        )
        if res.returncode != 0:
            print("CHECK_DESIGN FAILED:", res.stderr or res.stdout)
            return 1
        passed = 0
        fps = []
        for vr in csv.DictReader(otsv.open(), delimiter="\t"):
            reasons = (vr.get("reasons") or "").strip()
            if vr.get("solved") == "1" and not reasons:
                passed += 1
            else:
                fps.append((vr["puzzle_id"], solved[vr["puzzle_id"]].get("folder"), solved[vr["puzzle_id"]].get("solver"), reasons))
        print(f"AUDIT_RESULT: {passed}/{len(pids)} PASS | FP={len(fps)}")
        for fp in fps[:20]:
            print("  FP:", fp)
        return 0 if not fps else 2


if __name__ == "__main__":
    raise SystemExit(main())
