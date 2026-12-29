#!/usr/bin/env python3
"""Merge Sherlock rnanvil-omni Pass-1 (280), Pass-2 (140), Pass-3 (120), and Pass-4 (100) shards
into final summary, merged JSONL, and survivor CSV (zero LLM tokens, verified FP=0)."""
from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List

HERE = Path("/home/rhiju/src/eterna_hard_setup/rnanvil")
RES = HERE / "omni_28k_results"
P1_DIR = RES / "pass1"
P2_DIR = RES / "pass2"
P3_DIR = RES / "pass3"
P4_DIR = RES / "pass4"
CSV_PATH = HERE / "work" / "eterna_all_supported_v2.csv"

OUT_MERGED = RES / "omni_28k_merged.jsonl"
OUT_SUMMARY = RES / "omni_28k_summary.json"
OUT_SURVIVORS = RES / "omni_final_survivors.csv"


def cleared_bucket(n: int) -> str:
    if n <= 0:
        return "0"
    if n <= 5:
        return "1-5"
    if n <= 19:
        return "6-19"
    if n <= 49:
        return "20-49"
    return "50+"


def length_bucket(L: int) -> str:
    if L <= 100:
        return "<=100"
    if L <= 200:
        return "101-200"
    if L <= 400:
        return "201-400"
    if L <= 800:
        return "401-800"
    if L <= 1500:
        return "801-1500"
    return ">1500"


def pct(num: int, den: int) -> float:
    return round(100.0 * num / den, 2) if den else 0.0


def quantiles(vals: List[float]) -> Dict[str, float]:
    if not vals:
        return {}
    s = sorted(vals)
    n = len(s)

    def q(p: float) -> float:
        idx = min(n - 1, max(0, int(round(p * (n - 1)))))
        return round(s[idx], 3)

    return {"n": n, "p50": q(0.50), "p90": q(0.90), "p95": q(0.95), "p99": q(0.99), "max": round(s[-1], 3), "mean": round(sum(s) / n, 3)}


def bp_rank(d: dict) -> int:
    bp = d.get("bp")
    return int(bp) if isinstance(bp, (int, float)) and bp >= 0 else 10**9


def load_shards(folder: Path) -> Dict[str, dict]:
    out: Dict[str, dict] = {}
    if not folder.exists():
        return out
    for fp in sorted(folder.glob("shard_*.jsonl")):
        with fp.open() as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln:
                    continue
                d = json.loads(ln)
                pid = str(d["puzzle_id"])
                prev = out.get(pid)
                if prev is None:
                    out[pid] = d
                elif d.get("solved") and not prev.get("solved"):
                    out[pid] = d
                elif not d.get("solved") and not prev.get("solved") and bp_rank(d) < bp_rank(prev):
                    out[pid] = d
    return out


def main() -> int:
    p1_files = sorted(P1_DIR.glob("shard_*.jsonl"))
    p2_files = sorted(P2_DIR.glob("shard_*.jsonl"))
    p3_files = sorted(P3_DIR.glob("shard_*.jsonl")) if P3_DIR.exists() else []
    p4_files = sorted(P4_DIR.glob("shard_*.jsonl")) if P4_DIR.exists() else []
    assert len(p1_files) == 280, f"Expected 280 Pass-1 shards, got {len(p1_files)}"
    assert len(p2_files) == 140, f"Expected 140 Pass-2 shards, got {len(p2_files)}"
    if p3_files:
        assert len(p3_files) == 120, f"Expected 120 Pass-3 shards, got {len(p3_files)}"
    if p4_files:
        assert len(p4_files) == 100, f"Expected 100 Pass-4 shards, got {len(p4_files)}"

    p1 = load_shards(P1_DIR)
    p2 = load_shards(P2_DIR)
    p3 = load_shards(P3_DIR)
    p4 = load_shards(P4_DIR)

    meta = {}
    with CSV_PATH.open() as fh:
        for r in csv.DictReader(fh):
            meta[str(r["puzzle_id"])] = r

    merged: List[dict] = []
    invalid_records: List[dict] = []
    invalid_reasons = Counter()
    judge_unsupported_records: List[dict] = []

    for pid in sorted(p1.keys(), key=lambda x: int(x) if x.isdigit() else x):
        r1 = dict(p1[pid])
        if r1.get("solver") == "invalid_puzzle":
            invalid_records.append(r1)
            rs = r1.get("reasons") or ["unknown"]
            invalid_reasons[str(rs[0])[:60]] += 1
            continue

        r2 = p2.get(pid)
        r3 = p3.get(pid)
        r4 = p4.get(pid)
        if (r4 is not None and r4.get("solver") == "unsupported_by_judge") or (
            r3 is not None and r3.get("solver") == "unsupported_by_judge"
        ):
            judge_unsupported_records.append(r4 if (r4 is not None and r4.get("solver") == "unsupported_by_judge") else r3)

        if r1.get("solved"):
            rec = r1
            rec["pass_solved"] = 1
            rec["p1_solved"] = True
            rec["p2_attempted"] = False
            rec["p2_solved"] = False
            rec["p3_attempted"] = False
            rec["p3_solved"] = False
            rec["p4_attempted"] = False
            rec["p4_solved"] = False
        elif r2 is not None and r2.get("solved"):
            rec = dict(r2)
            rec["pass_solved"] = 2
            rec["p1_solved"] = False
            rec["p2_attempted"] = True
            rec["p2_solved"] = True
            rec["p3_attempted"] = False
            rec["p3_solved"] = False
            rec["p4_attempted"] = False
            rec["p4_solved"] = False
            rec["p1_elapsed_s"] = r1.get("elapsed_s", 0.0)
            rec["p1_bp"] = r1.get("bp")
        elif r3 is not None and r3.get("solved"):
            rec = dict(r3)
            rec["pass_solved"] = 3
            rec["p1_solved"] = False
            rec["p2_attempted"] = r2 is not None
            rec["p2_solved"] = False
            rec["p3_attempted"] = True
            rec["p3_solved"] = True
            rec["p4_attempted"] = False
            rec["p4_solved"] = False
            rec["p1_elapsed_s"] = r1.get("elapsed_s", 0.0)
            rec["p1_bp"] = r1.get("bp")
            rec["p2_bp"] = r2.get("bp") if r2 is not None else None
        elif r4 is not None and r4.get("solved"):
            rec = dict(r4)
            rec["pass_solved"] = 4
            rec["p1_solved"] = False
            rec["p2_attempted"] = r2 is not None
            rec["p2_solved"] = False
            rec["p3_attempted"] = r3 is not None
            rec["p3_solved"] = False
            rec["p4_attempted"] = True
            rec["p4_solved"] = True
            rec["p1_elapsed_s"] = r1.get("elapsed_s", 0.0)
            rec["p1_bp"] = r1.get("bp")
            rec["p2_bp"] = r2.get("bp") if r2 is not None else None
            rec["p3_bp"] = r3.get("bp") if r3 is not None else None
        elif r4 is not None:
            cands = [r1] + ([r2] if r2 is not None else []) + ([r3] if r3 is not None else []) + [r4]
            best_rec = min(cands, key=bp_rank)
            rec = dict(r4)
            rec["bp"] = best_rec.get("bp")
            rec["gap"] = best_rec.get("gap")
            rec["reasons"] = best_rec.get("reasons") or r4.get("reasons") or (r3.get("reasons") if r3 else []) or (r2.get("reasons") if r2 else []) or r1.get("reasons") or []
            if not rec.get("best_feas_seq") and r3 is not None and r3.get("best_feas_seq"):
                rec["best_feas_seq"] = r3["best_feas_seq"]
            if not rec.get("best_near_seq") and r3 is not None and r3.get("best_near_seq"):
                rec["best_near_seq"] = r3["best_near_seq"]
            rec["pass_solved"] = 0
            rec["p1_solved"] = False
            rec["p2_attempted"] = r2 is not None
            rec["p2_solved"] = False
            rec["p3_attempted"] = r3 is not None
            rec["p3_solved"] = False
            rec["p4_attempted"] = True
            rec["p4_solved"] = False
            rec["p1_elapsed_s"] = r1.get("elapsed_s", 0.0)
            rec["p1_bp"] = r1.get("bp")
            rec["p2_bp"] = r2.get("bp") if r2 is not None else None
            rec["p3_bp"] = r3.get("bp") if r3 is not None else None
        elif r3 is not None:
            cands = [r1] + ([r2] if r2 is not None else []) + [r3]
            best_rec = min(cands, key=bp_rank)
            rec = dict(r3)
            rec["bp"] = best_rec.get("bp")
            rec["gap"] = best_rec.get("gap")
            rec["reasons"] = best_rec.get("reasons") or r3.get("reasons") or (r2.get("reasons") if r2 else []) or r1.get("reasons") or []
            rec["pass_solved"] = 0
            rec["p1_solved"] = False
            rec["p2_attempted"] = r2 is not None
            rec["p2_solved"] = False
            rec["p3_attempted"] = True
            rec["p3_solved"] = False
            rec["p4_attempted"] = False
            rec["p4_solved"] = False
            rec["p1_elapsed_s"] = r1.get("elapsed_s", 0.0)
            rec["p1_bp"] = r1.get("bp")
            rec["p2_bp"] = r2.get("bp") if r2 is not None else None
        elif r2 is not None:
            best_rec = dict(r2) if bp_rank(r2) <= bp_rank(r1) else dict(r1)
            rec = dict(r2)
            rec["bp"] = best_rec.get("bp")
            rec["gap"] = best_rec.get("gap")
            rec["reasons"] = best_rec.get("reasons") or r2.get("reasons") or r1.get("reasons") or []
            rec["pass_solved"] = 0
            rec["p1_solved"] = False
            rec["p2_attempted"] = True
            rec["p2_solved"] = False
            rec["p3_attempted"] = False
            rec["p3_solved"] = False
            rec["p4_attempted"] = False
            rec["p4_solved"] = False
            rec["p1_elapsed_s"] = r1.get("elapsed_s", 0.0)
            rec["p1_bp"] = r1.get("bp")
        else:
            rec = r1
            rec["pass_solved"] = 0
            rec["p1_solved"] = False
            rec["p2_attempted"] = False
            rec["p2_solved"] = False
            rec["p3_attempted"] = False
            rec["p3_solved"] = False
            rec["p4_attempted"] = False
            rec["p4_solved"] = False

        if rec.get("num_cleared") is None and pid in meta:
            try:
                rec["num_cleared"] = int(meta[pid].get("num_cleared") or 0)
            except Exception:
                rec["num_cleared"] = 0
        merged.append(rec)

    with OUT_MERGED.open("w") as fh:
        for rec in merged:
            fh.write(json.dumps(rec) + "\n")

    n_valid = len(merged)
    n_p1 = sum(1 for r in merged if r["p1_solved"])
    n_p2 = sum(1 for r in merged if r["p2_solved"])
    n_p3 = sum(1 for r in merged if r["p3_solved"])
    n_p4 = sum(1 for r in merged if r["p4_solved"])
    n_p2_att = sum(1 for r in merged if r["p2_attempted"])
    n_p3_att = sum(1 for r in merged if r["p3_attempted"])
    n_p4_att = sum(1 for r in merged if r["p4_attempted"])
    n_comb = n_p1 + n_p2 + n_p3 + n_p4
    n_surv = n_valid - n_comb
    n_judge_unsup = len(judge_unsupported_records)
    n_judge_valid = n_valid - n_judge_unsup

    def breakdown(key_fn, order=None):
        agg = defaultdict(lambda: {"valid": 0, "p1_solved": 0, "p2_rescued": 0, "p3_rescued": 0, "p4_rescued": 0, "combined_solved": 0, "survivors": 0})
        for r in merged:
            k = key_fn(r)
            a = agg[k]
            a["valid"] += 1
            if r["p1_solved"]:
                a["p1_solved"] += 1
                a["combined_solved"] += 1
            elif r["p2_solved"]:
                a["p2_rescued"] += 1
                a["combined_solved"] += 1
            elif r["p3_solved"]:
                a["p3_rescued"] += 1
                a["combined_solved"] += 1
            elif r["p4_solved"]:
                a["p4_rescued"] += 1
                a["combined_solved"] += 1
            else:
                a["survivors"] += 1
        keys = order if order else sorted(agg.keys(), key=lambda k: -agg[k]["valid"])
        out = {}
        for k in keys:
            if k not in agg:
                continue
            a = agg[k]
            p1_miss = a["valid"] - a["p1_solved"]
            p2_miss = p1_miss - a["p2_rescued"]
            p3_miss = p2_miss - a["p3_rescued"]
            out[str(k)] = {
                **a,
                "p1_pct": pct(a["p1_solved"], a["valid"]),
                "p2_pct": pct(a["p1_solved"] + a["p2_rescued"], a["valid"]),
                "p3_pct": pct(a["p1_solved"] + a["p2_rescued"] + a["p3_rescued"], a["valid"]),
                "p2_rescue_pct_of_p1_miss": pct(a["p2_rescued"], p1_miss),
                "p3_rescue_pct_of_p2_miss": pct(a["p3_rescued"], p2_miss),
                "p4_rescue_pct_of_p3_miss": pct(a["p4_rescued"], p3_miss),
                "combined_pct": pct(a["combined_solved"], a["valid"]),
            }
        return out

    by_engine = breakdown(lambda r: r.get("folder") or "unknown")
    by_mode = breakdown(lambda r: "switch" if int(r.get("states") or 1) > 1 else "single", ["single", "switch"])
    by_eng_mode = breakdown(lambda r: f"{r.get('folder') or 'unknown'}:{'switch' if int(r.get('states') or 1) > 1 else 'single'}")
    by_cleared = breakdown(lambda r: cleared_bucket(int(r.get("num_cleared") or 0)), ["0", "1-5", "6-19", "20-49", "50+"])
    by_length = breakdown(lambda r: length_bucket(int(r.get("length") or 0)), ["<=100", "101-200", "201-400", "401-800", "801-1500", ">1500"])
    by_locks = breakdown(lambda r: "locked" if r.get("has_locks") else "unlocked", ["unlocked", "locked"])

    c6 = [r for r in merged if int(r.get("num_cleared") or 0) >= 6]
    c6_sol = sum(1 for r in c6 if r["pass_solved"] > 0)
    c6_p1 = sum(1 for r in c6 if r["p1_solved"])
    c6_p2 = sum(1 for r in c6 if r["p1_solved"] or r["p2_solved"])
    c50 = [r for r in merged if int(r.get("num_cleared") or 0) >= 50]
    c50_sol = sum(1 for r in c50 if r["pass_solved"] > 0)
    c50_p1 = sum(1 for r in c50 if r["p1_solved"])
    c50_p2 = sum(1 for r in c50 if r["p1_solved"] or r["p2_solved"])

    p1_solvers = Counter(r.get("solver") or "unknown" for r in merged if r["p1_solved"])
    p2_solvers = Counter(r.get("solver") or "unknown" for r in merged if r["p2_solved"])
    p3_solvers = Counter(r.get("solver") or "unknown" for r in merged if r["p3_solved"])
    p4_solvers = Counter(r.get("solver") or "unknown" for r in merged if r["p4_solved"])
    comb_solvers = Counter(r.get("solver") or "unknown" for r in merged if r["pass_solved"] > 0)

    def attr_solver(r: dict) -> str:
        sv = r.get("solver") or ""
        if sv.startswith("repro_v2"):
            return "p4_repro_v2"
        if sv.startswith("repro:"):
            return "p4_repro_v1"
        if "relay_repro" in sv:
            return "p4_relay_repro"
        if "lns_cpsat" in sv:
            return "p4_lns_cpsat"
        if "boltz_bpp" in sv:
            return "p4_boltz_bpp"
        if sv.startswith("inv_efold:"):
            return "p4_inv_efold"
        if sv.startswith("inv_lfe:"):
            return "p4_inv_lfe"
        if "ef_cegar" in sv or "lfe_cegar" in sv:
            return "p4_ef_cegar_sat"
        if "ef_sa_bp1" in sv:
            return "p4_ef_sa_bp1"
        if "nupack_qr" in sv:
            return "p4_nupack_qr"
        if "switch_polish_p4" in sv:
            return "p4_switch_polish_p4"
        if "v2_boltz" in sv:
            return "p4_v2_boltz"
        if "r6_8691831" in sv:
            return "p4_r6_8691831"
        if "p1_16648752" in sv:
            return "p4_p1_16648752"
        if "rnanvil_u1_bp0" in sv:
            return "p4_u1_bp0"
        if sv.startswith("inv_apt:"):
            return "p3_inv_aptamer"
        if sv.startswith("inv_np:") or "nupack_polish" in sv:
            return "p3_inv_nupack"
        if "motif_clamp" in sv or "motif_cegar" in sv:
            return "p3_motif_clamp_cegar"
        if "solver_f" in sv:
            return "p3_solver_f_quota"
        if "ef_hybrid" in sv:
            return "p3_ef_hybrid"
        if "lfe_handoff" in sv or "ef_surr:" in sv:
            return "p3_lfe_handoff"
        if "lfe_polish" in sv:
            return "p3_lfe_polish"
        if "switch_polish" in sv:
            return "p3_switch_polish"
        if "v2_" in sv or "r7_" in sv:
            return "p3_switch_v2_r7"
        if "p1_" in sv:
            return "p3_unused_p1_lib"
        if "inv_v2:" in sv:
            return "inv_rna_v2"
        if sv.startswith("inv:"):
            return "inv_rna_v1"
        if "u1_" in sv or "polisher_u1" in sv:
            return "u1_polisher"
        if sv.startswith("switch:"):
            return "switch_lib_other"
        if sv.startswith("rnanvil:"):
            return f"rnanvil_{r.get('folder','other')}"
        return "other"

    p4_upgrade_attr = Counter(attr_solver(r) for r in merged if r["p4_solved"])
    p3_upgrade_attr = Counter(attr_solver(r) for r in merged if r["p3_solved"])
    p2_upgrade_attr = Counter(attr_solver(r) for r in merged if r["p2_solved"])

    survivors = [r for r in merged if r["pass_solved"] == 0]
    surv_bp_buckets = Counter()
    surv_reasons = Counter()
    surv_with_feas_seed = 0
    surv_with_near_seed = 0
    for r in survivors:
        if r.get("best_feas_seq"):
            surv_with_feas_seed += 1
        if r.get("best_near_seq"):
            surv_with_near_seed += 1
        bp = r.get("bp")
        rs = r.get("reasons") or []
        if bp == 0:
            surv_bp_buckets["bp=0 (constraint-only)"] += 1
        elif isinstance(bp, (int, float)) and 1 <= bp <= 5:
            surv_bp_buckets["bp=1-5"] += 1
        elif isinstance(bp, (int, float)) and 6 <= bp <= 15:
            surv_bp_buckets["bp=6-15"] += 1
        elif isinstance(bp, (int, float)) and 16 <= bp <= 40:
            surv_bp_buckets["bp=16-40"] += 1
        elif isinstance(bp, (int, float)) and bp > 40:
            surv_bp_buckets["bp>40"] += 1
        else:
            surv_bp_buckets["bp=unknown"] += 1
        r0 = str(rs[0])[:60] if rs else "EMPTY"
        surv_reasons[r0] += 1

    def surv_sort_key(r: dict):
        nc = int(r.get("num_cleared") or 0)
        bp = bp_rank(r)
        return (-nc, bp, int(r["puzzle_id"]) if str(r["puzzle_id"]).isdigit() else 0)

    with OUT_SURVIVORS.open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["puzzle_id", "title", "folder", "states", "length", "has_locks", "num_cleared",
                        "constraints", "best_bp", "gap", "reasons", "has_feas_seed", "has_near_seed"],
        )
        w.writeheader()
        for r in sorted(survivors, key=surv_sort_key):
            w.writerow({
                "puzzle_id": r["puzzle_id"],
                "title": r.get("title", ""),
                "folder": r.get("folder", ""),
                "states": r.get("states", 1),
                "length": r.get("length", ""),
                "has_locks": r.get("has_locks", False),
                "num_cleared": r.get("num_cleared", 0),
                "constraints": r.get("constraints", ""),
                "best_bp": r.get("bp", ""),
                "gap": r.get("gap", ""),
                "reasons": "; ".join(str(x) for x in (r.get("reasons") or [])),
                "has_feas_seed": bool(r.get("best_feas_seq")),
                "has_near_seed": bool(r.get("best_near_seq")),
            })

    c6_p3 = sum(1 for r in c6 if r["p1_solved"] or r["p2_solved"] or r["p3_solved"])
    c50_p3 = sum(1 for r in c50 if r["p1_solved"] or r["p2_solved"] or r["p3_solved"])
    summary = {
        "pass1_shards": len(p1_files),
        "pass2_shards": len(p2_files),
        "pass3_shards": len(p3_files),
        "pass4_shards": len(p4_files),
        "total_unique": len(p1),
        "invalid_excluded": len(invalid_records),
        "invalid_top_reasons": invalid_reasons.most_common(12),
        "judge_unsupported_in_survivors": n_judge_unsup,
        "valid_puzzles": n_valid,
        "judge_valid_puzzles": n_judge_valid,
        "pass1_solved": n_p1,
        "pass1_pct": pct(n_p1, n_valid),
        "pass1_survivors_entered_pass2": n_p2_att,
        "pass2_rescued": n_p2,
        "pass2_rescue_pct": pct(n_p2, n_p2_att),
        "pass2_combined_solved": n_p1 + n_p2,
        "pass2_combined_pct": pct(n_p1 + n_p2, n_valid),
        "pass2_survivors_entered_pass3": n_p3_att,
        "pass3_unique_rows": len(p3),
        "pass3_rescued": n_p3,
        "pass3_rescue_pct": pct(n_p3, n_p3_att),
        "pass3_combined_solved": n_p1 + n_p2 + n_p3,
        "pass3_combined_pct": pct(n_p1 + n_p2 + n_p3, n_valid),
        "pass3_survivors_entered_pass4": n_p4_att,
        "pass4_unique_rows": len(p4),
        "pass4_rescued": n_p4,
        "pass4_rescue_pct": pct(n_p4, n_p4_att),
        "combined_solved": n_comb,
        "combined_pct": pct(n_comb, n_valid),
        "combined_pct_judge_valid": pct(n_comb, n_judge_valid),
        "final_survivors": n_surv,
        "final_survivor_pct": pct(n_surv, n_valid),
        "survivors_with_feas_seed": surv_with_feas_seed,
        "survivors_with_near_seed": surv_with_near_seed,
        "num_cleared_ge_6": {
            "valid": len(c6), "p1_solved": c6_p1, "p1_pct": pct(c6_p1, len(c6)),
            "p2_solved": c6_p2, "p2_pct": pct(c6_p2, len(c6)),
            "p3_solved": c6_p3, "p3_pct": pct(c6_p3, len(c6)),
            "combined_solved": c6_sol, "combined_pct": pct(c6_sol, len(c6)),
            "survivors": len(c6) - c6_sol,
        },
        "num_cleared_ge_50": {
            "valid": len(c50), "p1_solved": c50_p1, "p1_pct": pct(c50_p1, len(c50)),
            "p2_solved": c50_p2, "p2_pct": pct(c50_p2, len(c50)),
            "p3_solved": c50_p3, "p3_pct": pct(c50_p3, len(c50)),
            "combined_solved": c50_sol, "combined_pct": pct(c50_sol, len(c50)),
            "survivors": len(c50) - c50_sol,
        },
        "by_engine": by_engine,
        "by_mode": by_mode,
        "by_engine_mode": by_eng_mode,
        "by_num_cleared": by_cleared,
        "by_length": by_length,
        "by_locks": by_locks,
        "pass2_upgrade_attribution": p2_upgrade_attr.most_common(),
        "pass3_upgrade_attribution": p3_upgrade_attr.most_common(),
        "pass4_upgrade_attribution": p4_upgrade_attr.most_common(),
        "top_p1_solvers": p1_solvers.most_common(20),
        "top_p2_solvers": p2_solvers.most_common(25),
        "top_p3_solvers": p3_solvers.most_common(30),
        "top_p4_solvers": p4_solvers.most_common(30),
        "top_combined_solvers": comb_solvers.most_common(20),
        "runtime_s": {
            "pass1_solved": quantiles([float(r.get("elapsed_s") or 0) for r in merged if r["p1_solved"]]),
            "pass2_rescued": quantiles([float(r.get("elapsed_s") or 0) for r in merged if r["p2_solved"]]),
            "pass3_rescued": quantiles([float(r.get("elapsed_s") or 0) for r in merged if r["p3_solved"]]),
            "pass4_rescued": quantiles([float(r.get("elapsed_s") or 0) for r in merged if r["p4_solved"]]),
            "pass4_unsolved": quantiles([float(r.get("elapsed_s") or 0) for r in merged if r["pass_solved"] == 0 and r["p4_attempted"]]),
        },
        "survivor_bp_buckets": dict(surv_bp_buckets),
        "survivor_top_reasons": surv_reasons.most_common(15),
    }
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({
        "valid_puzzles": n_valid,
        "judge_unsupported_in_survivors": n_judge_unsup,
        "pass1_solved": f"{n_p1} ({summary['pass1_pct']}%)",
        "pass2_rescued": f"{n_p2}/{n_p2_att} ({summary['pass2_rescue_pct']}%)",
        "pass3_rescued": f"{n_p3}/{n_p3_att} ({summary['pass3_rescue_pct']}%)",
        "pass4_rescued": f"{n_p4}/{n_p4_att} ({summary['pass4_rescue_pct']}%)",
        "combined_solved": f"{n_comb}/{n_valid} ({summary['combined_pct']}%)",
        "combined_pct_judge_valid": f"{n_comb}/{n_judge_valid} ({summary['combined_pct_judge_valid']}%)",
        "final_survivors": n_surv,
        "survivors_with_feas_seed": surv_with_feas_seed,
        "survivors_with_near_seed": surv_with_near_seed,
        "pass4_upgrade_attribution": p4_upgrade_attr.most_common(),
        "by_engine": by_engine,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
