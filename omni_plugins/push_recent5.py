#!/usr/bin/env python3
"""Deep 16-CPU multi-round push for the 5 unsolved recent Dec 25-26 Eterna puzzles.

Features:
  - Reuses rnanvil_omni helpers & strict Judge verification (FP=0).
  - Atomic cross-job sentinel: $SHARED_DIR/SOLVED_<pid>.json.
    * 5 s watchdog thread stops & SIGKILLs all children if peer job (1h <-> 24h) solved it.
    * Immediately writes SOLVED_<pid>.json + SIGKILLs siblings when self solves it.
  - Shared best-seed pool ($SHARED_DIR/pool_<pid>.json, no bp<=18 cap) synced every wave.
  - Live progress file ($SHARED_DIR/progress_<tag>_<pid>.json).
  - ALWAYS passes --threads 1 to rnanvil.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import signal
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
RN_ROOT = HERE.parent if HERE.name == "omni_plugins" else HERE
if str(RN_ROOT) not in sys.path:
    sys.path.insert(0, str(RN_ROOT))

import rnanvil_omni as omni  # noqa: E402

CSV_FIELDS = omni.CSV_FIELDS

PRIO_SWITCH_KITS = [
    "r6_8691831_agent_g01.py",
    "r7_14247408_agent_g02.py",
    "r7_5270739_agent_g03.py",
    "v2_8613490_agent_g02.py",
    "v2_8682895_agent_g01.py",
    "v2_8710065_agent_g01.py",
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

GIANT_SWITCH_KITS = [
    "r6_8691831_agent_g01.py",
    "r7_14247408_agent_g02.py",
    "r7_5270739_agent_g03.py",
    "v2_8613490_agent_g02.py",
    "q2_5268513_agent_g01.py",
    "q2_13957288_agent_g01.py",
    "r6_7285611_agent_g02.py",
    "r6_7324092_agent_g03.py",
    "r5_compaction_agent_g02.py",
    "r2_lowlyworm_agent_g08.py",
    "r2_hogwash_agent_g13.py",
    "r3_multi8_agent_g06.py",
]


def _atomic_write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.tmp.{os.getpid()}.{threading.get_ident()}"
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    os.replace(str(tmp), str(path))


def _clean_seq(seq: Optional[str], expected_len: int) -> str:
    if not seq:
        return ""
    s = str(seq).strip().upper().replace("T", "U")
    if len(s) != expected_len or any(c not in "ACGU" for c in s):
        return ""
    return s


def _pool_merge(pool: List[Tuple[int, float, str]], bp: int, gap: float, seq: str, expected_len: int, max_len: int = 8) -> bool:
    sq = _clean_seq(seq, expected_len)
    if not sq:
        return False
    bp_i = int(bp) if isinstance(bp, (int, float)) else 999999
    gap_f = float(gap) if isinstance(gap, (int, float)) else 999999.0
    key = (bp_i, gap_f)
    changed = False
    for idx, (eb, eg, es) in enumerate(pool):
        if es == sq:
            if key < (eb, eg):
                pool[idx] = (bp_i, gap_f, sq)
                changed = True
            break
    else:
        pool.append((bp_i, gap_f, sq))
        changed = True
    if changed:
        pool.sort(key=lambda x: (x[0], x[1]))
        if len(pool) > max_len:
            del pool[max_len:]
    return changed


def _all_switch_kits(lib_dir: Path, giant: bool) -> List[str]:
    base = GIANT_SWITCH_KITS if giant else PRIO_SWITCH_KITS
    out = [n for n in base if (lib_dir / n).exists()]
    if not giant:
        seen = set(out)
        extra = sorted(
            p.name for p in lib_dir.glob("*.py")
            if p.name not in seen and p.name.startswith((
                "v2_", "r7_", "r6_", "q2_", "r5_", "r4_", "r3_", "r2_",
                "khopesh", "tripper", "punchline", "trigamy6", "microswitch",
            ))
        )
        out.extend(extra)
    return out


def _build_wave_plan(meta: dict, lib_dir: Path, wave: int, wave_s: int, cpus: int, seed_base: int) -> List[Tuple[str, str, int, int, int]]:
    L = meta["L"]
    f = meta["folder"]
    sd_w = seed_base + wave * 37
    jobs: List[Tuple[str, str, int, int, int]] = []

    if meta["is_switch"]:
        is_giant = (L >= 1000)
        kits = _all_switch_kits(lib_dir, giant=is_giant)
        n_pol = 2 if is_giant else 3
        n_rn = 2
        n_kits = max(1, (10 if is_giant else 12) - n_pol - n_rn)
        if cpus < 6:
            n_pol, n_rn, n_kits = 1, 1, max(1, cpus - 2)
        else:
            n_kits = min(len(kits), (8 if is_giant else 9))
        for i in range(n_pol):
            jobs.append(("switch_polish_p4", "switch_polish_p4.py", wave_s, 1, sd_w + i))
        for i in range(n_rn):
            jobs.append(("rnanvil", f"rnanvil_sw_w{wave}_{i}", wave_s, 1, sd_w + 10 + i))
        if kits:
            rot = (wave * n_kits) % len(kits)
            for i in range(n_kits):
                kn = kits[(rot + i) % len(kits)]
                jobs.append(("switch", kn, wave_s, 1, sd_w + 20 + i))
        return jobs

    if f == "LinearFoldE":
        if cpus >= 14:
            jobs.append(("lfe_polish_seeded", "lfe_polish.py", wave_s, 6, sd_w + 0))
            jobs.append(("lfe_polish_seeded", "lfe_polish.py", wave_s, 6, sd_w + 1))
            jobs.append(("lfe_polish_fresh" if wave % 2 == 0 else "lfe_polish_seeded", "lfe_polish.py", wave_s, 2, sd_w + 2))
            lfe_solvers = ["solver_d", "solver_a", "solver_c"]
            jobs.append(("inv_lfe", lfe_solvers[wave % len(lfe_solvers)], wave_s, 1, sd_w + 3))
            jobs.append(("ef_cegar_or_rn", "auto", wave_s, 1, sd_w + 4))
        else:
            jobs.append(("lfe_polish_seeded", "lfe_polish.py", wave_s, max(1, cpus - 1), sd_w))
            jobs.append(("inv_lfe", "solver_d", wave_s, 1, sd_w + 1))
        return jobs

    # Generic fallback (unused for recent5)
    jobs.append(("rnanvil", f"rnanvil_w{wave}", wave_s, 1, sd_w))
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--index", type=int, default=-1)
    ap.add_argument("--puzzle-id", default="")
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--shared-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--budget-s", type=float, default=3600.0)
    ap.add_argument("--cpus", type=int, default=16)
    ap.add_argument("--seed", type=int, default=100)
    ap.add_argument("--tag", default="push")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.csv, newline="")))
    if args.puzzle_id:
        row = next(r for r in rows if str(r["puzzle_id"]) == str(args.puzzle_id))
    elif 0 <= args.index < len(rows):
        row = rows[args.index]
    else:
        raise SystemExit("Must specify valid --index or --puzzle-id")

    pid = str(row["puzzle_id"])
    meta = omni._parse_puzzle_meta(row)
    cfg = omni.detect_env()
    lib_dir = Path(cfg["SWITCH_LIB_DIR"])
    kit_dir = Path(cfg["SWITCH_KIT_DIR"])
    inv_work = Path(cfg["INV_RNA_WORK"])
    shared_dir = Path(args.shared_dir)
    shared_dir.mkdir(parents=True, exist_ok=True)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    solved_file = shared_dir / f"SOLVED_{pid}.json"
    pool_file = shared_dir / f"pool_{pid}.json"
    prog_file = shared_dir / f"progress_{args.tag}_{pid}.json"

    t_start = time.time()
    deadline = t_start + args.budget_s

    def write_out(rec: dict) -> None:
        out_path.write_text(json.dumps(rec) + "\n")

    # Check if peer already solved before we even begin
    if solved_file.exists():
        peer = json.loads(solved_file.read_text())
        print(f"[push_recent5:{args.tag}] {pid} already solved by peer ({peer.get('tag')}, {peer.get('solver')}) — exiting.", flush=True)
        write_out({
            "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
            "states": meta["n_states"], "length": meta["L"], "solved": False,
            "stopped_by_peer": True, "peer_solver": peer.get("solver"), "peer_tag": peer.get("tag"),
            "elapsed_s": 0.0, "tag": args.tag,
        })
        return 0

    state_lock = threading.Lock()
    proc_lock = threading.Lock()
    active_procs: List[subprocess.Popen] = []
    stop_event = threading.Event()
    winner_box: List[dict] = []
    stopped_by_peer = [False]

    best_bp = 999999
    best_gap = 999999.0
    best_solver = ""
    best_reasons: List[str] = []
    pool: List[Tuple[int, float, str]] = []

    # Load initial seeds from --seeds-json
    if args.seeds_json and os.path.isfile(args.seeds_json):
        sdb = json.loads(Path(args.seeds_json).read_text())
        srec = sdb.get(pid) or {}
        sbp = srec.get("bp")
        sgap = srec.get("gap")
        if isinstance(sbp, (int, float)):
            best_bp = int(sbp)
            best_gap = float(sgap or 0.0)
        for sq in list(srec.get("seqs") or []) + [srec.get("best_feas_seq") or "", srec.get("best_near_seq") or ""]:
            _pool_merge(pool, best_bp, best_gap, sq, meta["L"], max_len=8)

    def sync_pool_from_disk() -> None:
        nonlocal best_bp, best_gap, best_solver
        if not pool_file.exists():
            return
        try:
            data = json.loads(pool_file.read_text())
        except Exception:
            return
        with state_lock:
            for item in data.get("pool") or []:
                b = int(item.get("bp", 999999))
                g = float(item.get("gap", 999999.0))
                s = item.get("seq") or ""
                _pool_merge(pool, b, g, s, meta["L"], max_len=8)
            if pool and (pool[0][0], pool[0][1]) < (best_bp, best_gap):
                best_bp, best_gap = pool[0][0], pool[0][1]
                best_solver = str(data.get("best_solver") or best_solver)

    def flush_pool_and_progress(wave: int, status: str = "running") -> None:
        with state_lock:
            snap_pool = [{"bp": b, "gap": round(g, 4), "seq": s} for b, g, s in pool[:8]]
            bp_v = best_bp if best_bp < 999999 else None
            gap_v = round(best_gap, 4) if best_gap < 999999.0 else None
            slv_v = best_solver
            rs_v = best_reasons[:5]
        try:
            if snap_pool:
                _atomic_write_json(pool_file, {
                    "puzzle_id": pid, "best_bp": bp_v, "best_gap": gap_v,
                    "best_solver": slv_v, "pool": snap_pool, "updated_by": args.tag,
                })
            _atomic_write_json(prog_file, {
                "puzzle_id": pid, "tag": args.tag, "folder": meta["folder"],
                "states": meta["n_states"], "length": meta["L"],
                "status": status, "wave": wave,
                "elapsed_s": round(time.time() - t_start, 2),
                "budget_s": args.budget_s,
                "best_bp": bp_v, "best_gap": gap_v, "best_solver": slv_v,
                "reasons": rs_v, "pool_size": len(snap_pool),
                "updated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
        except Exception as e:
            print(f"[push_recent5:{args.tag}] WARN write progress: {e}", flush=True)

    def kill_all_children() -> None:
        stop_event.set()
        with proc_lock:
            ps = list(active_procs)
        for pr in ps:
            try:
                if pr.poll() is None:
                    os.killpg(pr.pid, signal.SIGKILL)
            except Exception:
                pass

    def watchdog() -> None:
        while not stop_event.is_set():
            if solved_file.exists() and not winner_box:
                stopped_by_peer[0] = True
                print(f"[push_recent5:{args.tag}] {pid} detected peer SOLVED sentinel — killing children!", flush=True)
                kill_all_children()
                return
            stop_event.wait(5.0)

    wd = threading.Thread(target=watchdog, daemon=True)
    wd.start()

    if meta["is_switch"]:
        if meta["L"] >= 1000:
            wave_len = 1750 if args.budget_s <= 4000 else 5400
        else:
            wave_len = 900 if args.budget_s <= 4000 else 1800
    else:
        wave_len = 1150 if args.budget_s <= 4000 else 3600

    print(f"[push_recent5:{args.tag}] START {pid} folder={meta['folder']} st={meta['n_states']} L={meta['L']} "
          f"budget={args.budget_s:.0f}s wave_len={wave_len}s cpus={args.cpus} init_bp={best_bp} init_pool={len(pool)}", flush=True)
    flush_pool_and_progress(0, "running")

    wave = 0
    with tempfile.TemporaryDirectory(prefix=f"r5_{pid}_{args.tag}_") as td:
        pcsv = Path(td) / "p.csv"
        with pcsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
            w.writeheader()
            w.writerow({k: row.get(k, "") for k in CSV_FIELDS})

        while not stop_event.is_set() and (deadline - time.time()) > 15.0:
            if solved_file.exists() and not winner_box:
                stopped_by_peer[0] = True
                break
            sync_pool_from_disk()
            rem_total = deadline - time.time()
            use_wave_s = int(min(wave_len, rem_total))
            wave_deadline = time.time() + use_wave_s
            plan = _build_wave_plan(meta, lib_dir, wave, use_wave_s, args.cpus, args.seed)
            print(f"[push_recent5:{args.tag}] {pid} wave={wave} budget={use_wave_s}s jobs={len(plan)} best_bp={best_bp} pool={len(pool)}", flush=True)

            def exec_job(idx_item) -> None:
                nonlocal best_bp, best_gap, best_solver, best_reasons
                idx, (kit, solver, sec, cores, sd) = idx_item
                if stop_event.is_set():
                    return
                if solved_file.exists() and not winner_box:
                    stopped_by_peer[0] = True
                    kill_all_children()
                    return
                rem = wave_deadline - time.time()
                if rem <= 5.0:
                    return
                use_s = max(5, int(min(sec, rem)))
                hard_to = use_s + 240
                env = omni._child_env(cfg)

                with state_lock:
                    cur_seeds = [s for _, _, s in pool[:6]]
                    cur_bp = best_bp

                actual_kit = kit
                actual_solver = solver
                if kit == "ef_cegar_or_rn":
                    if cur_seeds and cur_bp <= 25:
                        actual_kit = "ef_cegar_sat"
                        actual_solver = "ef_cegar_sat.py"
                    else:
                        actual_kit = "rnanvil"
                        actual_solver = f"rnanvil_lfe_w{wave}"

                if actual_kit == "switch":
                    env = omni._child_env(cfg, {"SWITCH_PUZZLES": str(pcsv)})
                    cmd = [cfg["INV_RNA_PY"], str(kit_dir / "runner.py"), str(lib_dir / actual_solver), pid, str(use_s), str(sd)]
                    d, err = omni._run_subprocess_json(cmd, env, str(kit_dir), hard_to,
                                                       proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                elif actual_kit == "switch_polish_p4":
                    cmd = [
                        cfg["INV_RNA_PY"], omni.SW_POLISH_P4_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    if cur_seeds:
                        cmd += ["--init-seq", ",".join(cur_seeds[:4])]
                    d, err = omni._run_subprocess_json(cmd, env, td, hard_to,
                                                       proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif actual_kit in ("lfe_polish_seeded", "lfe_polish_fresh"):
                    cmd = [
                        cfg["INV_RNA_PY"], omni.LFE_POLISH_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--seconds", str(use_s), "--workers", str(max(1, cores)),
                        "--ef-surr-s", "0", "--seed", str(sd), "--json",
                    ]
                    if actual_kit == "lfe_polish_seeded" and cur_seeds:
                        sf = Path(td) / f"lfe_w{wave}_{idx}.txt"
                        sf.write_text("\n".join(cur_seeds[:6]) + "\n")
                        cmd += ["--init-seqs-file", str(sf)]
                    d, err = omni._run_subprocess_json(cmd, env, td, hard_to,
                                                       proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif actual_kit == "inv_lfe":
                    spec = {
                        "target": row["structure"], "solver": actual_solver, "seconds": float(use_s),
                        "seed": sd, "cores": 1, "rules": omni._inv_rules(row),
                        "capture_top": True, "capture_k": 6,
                    }
                    if cur_seeds:
                        spec["start"] = cur_seeds[0]
                    cmd = [cfg["INV_RNA_PY"], omni.INV_LFE_RUNNER, str(inv_work), json.dumps(spec)]
                    d, err = omni._run_subprocess_json(cmd, env, str(inv_work), hard_to, prefix="@@RESULT@@",
                                                       proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                elif actual_kit == "ef_cegar_sat":
                    cmd = [
                        cfg["INV_RNA_PY"], omni.EF_CEGAR_PY,
                        "--csv", str(pcsv), "--puzzle-id", pid,
                        "--init-seq", ",".join(cur_seeds[:4]),
                        "--seconds", str(use_s), "--seed", str(sd), "--json",
                    ]
                    d, err = omni._run_subprocess_json(cmd, env, td, hard_to,
                                                       proc_list=active_procs, proc_lock=proc_lock, stop_event=stop_event)
                    if d.get("sequence"):
                        d["seq"] = d["sequence"]
                elif actual_kit == "rnanvil":
                    tmp_out = Path(td) / f"rn_w{wave}_{idx}_{sd}.jsonl"
                    cmd = [
                        cfg["RNANVIL_BIN"], "--csv", str(pcsv), "--ids", pid, "--out", str(tmp_out),
                        "--seconds", str(use_s), "--jobs", "1", "--threads", "1", "--seed", str(sd),
                    ]
                    if (not meta["is_switch"]) and cur_seeds:
                        stsv = Path(td) / f"rn_in_w{wave}_{idx}.tsv"
                        with stsv.open("w") as sf:
                            for sq_i in cur_seeds[:4]:
                                sf.write(f"{pid}\t{sq_i}\n")
                        cmd += ["--init-tsv", str(stsv)]
                    _, err = omni._run_subprocess_json(cmd, env, td, hard_to,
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

                seq = _clean_seq(d.get("seq") or "", meta["L"])
                claimed = bool(d.get("solved"))
                bp = d.get("bp")
                gap = d.get("gap")
                rs_raw = d.get("reasons") or []
                rs_list = rs_raw if isinstance(rs_raw, list) else [str(rs_raw)]

                improved = False
                if bp is not None:
                    bp_i = int(bp)
                    gap_f = float(gap or 0.0)
                    with state_lock:
                        if seq:
                            _pool_merge(pool, bp_i, gap_f, seq, meta["L"], max_len=8)
                        for item_f in (d.get("top_feasible") or []):
                            sf_i = item_f.get("seq") or ""
                            if sf_i and item_f.get("bp") is not None:
                                _pool_merge(pool, int(item_f["bp"]), float(item_f.get("gap") or 0.0), sf_i, meta["L"], max_len=8)
                        if (bp_i, gap_f) < (best_bp, best_gap):
                            best_bp = bp_i
                            best_gap = gap_f
                            best_solver = f"{actual_kit}:{actual_solver}:w{wave}:s{sd}"
                            best_reasons = rs_list
                            improved = True
                if improved:
                    print(f"[push_recent5:{args.tag}] {pid} IMPROVED bp={best_bp} gap={best_gap:.3f} via {best_solver} at {time.time()-t_start:.1f}s", flush=True)
                    flush_pool_and_progress(wave, "running")

                # Strict Judge verification on EVERY candidate claiming solved or bp==0!
                if seq and (claimed or bp == 0):
                    ok, vbp, vgap, vreasons = omni.judge_verify(cfg, row, seq, timeout=180)
                    if ok:
                        win = {
                            "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
                            "states": meta["n_states"], "length": meta["L"],
                            "constraints": row.get("constraints", ""), "has_locks": meta["has_locks"],
                            "num_cleared": int(row.get("num_cleared") or 0),
                            "solved": True, "verified": True, "bp": 0, "gap": 0.0, "reasons": [],
                            "solver": f"{actual_kit}:{actual_solver}:w{wave}:s{sd}",
                            "tag": args.tag, "wave": wave,
                            "elapsed_s": round(time.time() - t_start, 3),
                            "sequence": seq,
                        }
                        with state_lock:
                            if not winner_box:
                                winner_box.append(win)
                                best_bp, best_gap = 0, 0.0
                                best_solver = win["solver"]
                                best_reasons = []
                                try:
                                    if not solved_file.exists():
                                        _atomic_write_json(solved_file, win)
                                except Exception as e:
                                    print(f"[push_recent5:{args.tag}] WARN write SOLVED sentinel: {e}", flush=True)
                        print(f"[push_recent5:{args.tag}] *** SOLVED {pid} *** via {win['solver']} in {win['elapsed_s']:.1f}s!", flush=True)
                        kill_all_children()
                    else:
                        print(f"[push_recent5:{args.tag}] {pid} judge_reject claimed={claimed} bp={bp} -> vbp={vbp} {vreasons[:2]}", flush=True)

            with ThreadPoolExecutor(max_workers=len(plan)) as ex:
                futs = [ex.submit(exec_job, pair) for pair in enumerate(plan)]
                for fut in as_completed(futs):
                    try:
                        fut.result()
                    except Exception as exc:
                        print(f"[push_recent5:{args.tag}] WARN {pid} job exception: {exc!r}", flush=True)
                    if stop_event.is_set():
                        break

            flush_pool_and_progress(wave, "solved" if winner_box else ("stopped_by_peer" if stopped_by_peer[0] else "running"))
            wave += 1

    stop_event.set()
    if winner_box:
        rec = winner_box[0]
        flush_pool_and_progress(wave, "solved")
    elif stopped_by_peer[0] or solved_file.exists():
        peer = {}
        try:
            peer = json.loads(solved_file.read_text())
        except Exception:
            pass
        rec = {
            "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
            "states": meta["n_states"], "length": meta["L"], "solved": False,
            "stopped_by_peer": True, "peer_solver": peer.get("solver"), "peer_tag": peer.get("tag"),
            "bp": best_bp if best_bp < 999999 else None,
            "gap": round(best_gap, 4) if best_gap < 999999.0 else None,
            "solver": best_solver, "tag": args.tag,
            "elapsed_s": round(time.time() - t_start, 3),
        }
        flush_pool_and_progress(wave, "stopped_by_peer")
    else:
        rec = {
            "puzzle_id": pid, "title": row.get("title", pid), "folder": meta["folder"],
            "states": meta["n_states"], "length": meta["L"], "constraints": row.get("constraints", ""),
            "has_locks": meta["has_locks"], "num_cleared": int(row.get("num_cleared") or 0),
            "solved": False, "verified": False,
            "bp": best_bp if best_bp < 999999 else None,
            "gap": round(best_gap, 4) if best_gap < 999999.0 else None,
            "reasons": best_reasons[:5], "solver": best_solver, "tag": args.tag,
            "waves": wave, "elapsed_s": round(time.time() - t_start, 3),
            "sequence": "", "best_near_seq": pool[0][2] if pool else "",
        }
        flush_pool_and_progress(wave, "budget_done")

    write_out(rec)
    print(f"[push_recent5:{args.tag}] DONE {pid} solved={rec.get('solved')} peer={rec.get('stopped_by_peer', False)} bp={rec.get('bp')} elapsed={rec.get('elapsed_s')}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
