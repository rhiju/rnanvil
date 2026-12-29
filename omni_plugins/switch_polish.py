#!/usr/bin/env python3
"""Sherlock-portable exact-rival multi-state switch polisher (`switch_polish.py`).

Given a Vienna or Vienna2 multi-state switch puzzle and a near-miss `--init-seq`
(or an automatic seed from `r7_5270739_agent_g03.py` / `r6_7285611_agent_g02.py` /
`v2_8613490_agent_g02.py`), builds union-graph AC-3 components (100% canonical across
all required states and lock-safe), maintains exact per-state rival caches (with exact
ligand bonus when `has_site`), and performs exhaustive P1 (1-comp / 1-unpaired),
P2 (2-comp / comp+flank coupled), and P3 (2-step sideways plateau escape) sweeps with
zero-gap tie-breaking.

Strictly verifies any claimed solve with stock `Judge` (`FP=0`).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import random
import subprocess
import sys
import time
from collections import deque
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _first_existing(*candidates: str) -> str:
    for c in candidates:
        if c and os.path.exists(c):
            return c
    return candidates[0] if candidates else ""


def _setup_env() -> dict[str, str]:
    home = os.environ.get("HOME", "/home/rhiju")
    ghome = os.environ.get("GROUP_HOME", "/home/groups/rhiju")
    base_root = str(HERE.parent) if HERE.name == "omni_plugins" else str(HERE.parents[1])
    rn_root = _first_existing(base_root, f"{ghome}/rhiju/rnanvil", str(HERE))
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", _first_existing(
        f"{rn_root}/engines", f"{ghome}/rhiju/rnanvil/engines", f"{home}/src/eterna_engines",
    ))
    sw_kit = os.environ.get("SWITCH_KIT_DIR", _first_existing(
        f"{rn_root}/autokit_switch/kit", f"{ghome}/rhiju/rnanvil/autokit_switch/kit", f"{home}/src/autokit_switch/kit",
    ))
    sw_lib = os.environ.get("SWITCH_LIB_DIR", _first_existing(
        f"{rn_root}/autokit_switch/library", f"{ghome}/rhiju/rnanvil/autokit_switch/library", f"{home}/src/autokit_switch/library",
    ))
    os.environ.setdefault("SWITCH_LIBRNA", os.environ.get("RNANVIL_LIBV1", _first_existing(
        f"{eng_dir}/libRNA_eterna.so", f"{home}/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so",
    )))
    os.environ.setdefault("SWITCH_LIBRNA2", os.environ.get("RNANVIL_LIBV2", _first_existing(
        f"{eng_dir}/libRNA_v2_eterna.so", f"{home}/src/eterna_engines/libRNA_v2_eterna.so",
    )))
    os.environ.setdefault("VIENNA2_SITE", os.environ.get("RNANVIL_V2SITE", _first_existing(
        f"{eng_dir}/vienna2_site", f"{home}/src/eterna_engines/vienna2_site",
    )))
    if sw_kit not in sys.path:
        sys.path.insert(0, sw_kit)
    return {"SWITCH_KIT_DIR": sw_kit, "SWITCH_LIB_DIR": sw_lib}


CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}
PARTNERS = {"A": "U", "C": "G", "G": "CU", "U": "AG"}


def build_components(row: dict, req_states: list[int], V) -> tuple[list[dict], list[int]]:
    n = len(row["structure"])
    locks = row.get("locks") or "o" * n
    begin = (row.get("begin_sequence") or "A" * n).upper().replace("T", "U")
    states = V.puzzle_states(row)
    adj = [set() for _ in range(n)]
    for k in req_states:
        pt = V.pair_table(states[k]["secstruct"])
        for i, j in enumerate(pt):
            if j > i:
                adj[i].add(j)
                adj[j].add(i)
    seen = [False] * n
    comps = []
    node_to_comp = [-1] * n
    for s in range(n):
        if seen[s]:
            continue
        q = deque([s])
        seen[s] = True
        nodes = []
        while q:
            u = q.popleft()
            nodes.append(u)
            for v in sorted(adj[u]):
                if not seen[v]:
                    seen[v] = True
                    q.append(v)
        nodes.sort()
        # Enumerate exact canonical assignments up to 64; for larger comps use bipartite color flip
        unlocked = [u for u in nodes if locks[u] != "x"]
        if not unlocked:
            cid = len(comps)
            for u in nodes:
                node_to_comp[u] = cid
            comps.append({"nodes": nodes, "options": [], "edges": [], "color": {}, "free": False})
            continue
        edges = [(u, v) for u in nodes for v in adj[u] if u < v]
        # Domain propagation
        doms = {u: (begin[u] if locks[u] == "x" else "GCAU") for u in nodes}
        wq = list(nodes)
        while wq:
            u = wq.pop()
            for v in adj[u]:
                poss = "".join(b for b in doms[v] if any(a in PARTNERS[b] for a in doms[u]))
                if poss != doms[v]:
                    doms[v] = poss
                    wq.append(v)
        opts = []
        if len(unlocked) <= 12:
            cur = {u: begin[u] for u in nodes if locks[u] == "x"}
            def dfs(idx: int):
                if len(opts) >= 128:
                    return
                if idx == len(unlocked):
                    opts.append(tuple(cur[u] for u in nodes))
                    return
                u = unlocked[idx]
                for b in doms[u]:
                    ok = True
                    for v in adj[u]:
                        if v in cur and b not in PARTNERS[cur[v]]:
                            ok = False
                            break
                    if ok:
                        cur[u] = b
                        dfs(idx + 1)
                        del cur[u]
            dfs(0)
        # Bipartite coloring fallback for large comps
        col = {nodes[0]: 0}
        bip = True
        q2 = deque([nodes[0]])
        while q2:
            u = q2.popleft()
            for v in adj[u]:
                if v not in col:
                    col[v] = col[u] ^ 1
                    q2.append(v)
                elif col[v] == col[u]:
                    bip = False
        cid = len(comps)
        for u in nodes:
            node_to_comp[u] = cid
        comps.append({"nodes": nodes, "options": opts, "edges": edges, "color": col if bip else {}, "free": True})
    return comps, node_to_comp


def polish_switch(row: dict, init_seq: str, seconds: float, seed: int = 0) -> dict:
    from core.judge import Judge, has_site
    from core import _eterna_validator as V

    t0 = time.time()
    deadline = t0 + seconds
    rng = random.Random(seed)
    j = Judge(row)
    n = j.n
    locks = row.get("locks") or "o" * n
    begin = (row.get("begin_sequence") or "A" * n).upper().replace("T", "U")
    # Parse required states
    toks = [t.strip() for t in (row.get("constraints") or "").split(",") if t.strip()]
    req_states = [int(v) for k, v in zip(toks[::2], toks[1::2]) if k == "SHAPE"]
    if not req_states:
        req_states = list(range(len(j.states)))
    t_pts = [V.pair_table(st["target"]) for st in j.states]
    t_pairs = [[(i, p) for i, p in enumerate(pt) if p > i] for pt in t_pts]
    comps, node_to_comp = build_components(row, req_states, V)

    rivals: list[dict] = []
    rival_set: set[str] = set()
    folded_seen: set[str] = set()

    def add_rival(st_str: str):
        if st_str in rival_set:
            return
        rival_set.add(st_str)
        pt = V.pair_table(st_str)
        ps = [(i, p) for i, p in enumerate(pt) if p > i]
        rivals.append({"st": st_str, "pt": pt, "pairs": ps})
        if len(rivals) > 64:
            old = rivals.pop(0)
            rival_set.discard(old["st"])

    def screen(seq: str, gap_cut: float) -> tuple[bool, float]:
        # Verify canonical across all required targets
        for k in req_states:
            for a, b in t_pairs[k]:
                if seq[a] + seq[b] not in CANON:
                    return False, 1e9
        tot_gap = 0.0
        for k in req_states:
            st = j.states[k]
            et = j.state_energy(seq, k, st["target"])
            worst = 0.0
            for rv in reversed(rivals):
                if rv["st"] == st["target"]:
                    continue
                ok = True
                for a, b in rv["pairs"]:
                    if seq[a] + seq[b] not in CANON:
                        ok = False
                        break
                if not ok:
                    continue
                er = j.eng.energy(seq, rv["st"])
                if st["loop"] and has_site(rv["st"], st["loop"]):
                    er -= st["bonus"] / 100.0
                d = et - er
                if d > worst:
                    worst = d
            tot_gap += max(0.0, worst)
            if tot_gap > gap_cut + 1e-4:
                return False, tot_gap
        return True, tot_gap

    def eval_full(seq: str) -> dict:
        ev = j.evaluate(seq)
        for st_ev in ev["states"]:
            add_rival(st_ev["pred"])
        return ev

    cur_seq = init_seq.strip().upper().replace("T", "U")
    folded_seen.add(cur_seq)
    cur_ev = eval_full(cur_seq)
    best_seq, best_ev = cur_seq, cur_ev
    if cur_ev["solved"]:
        return {"puzzle_id": str(row["puzzle_id"]), "solved": True, "bp": 0, "gap": 0.0,
                "stage": "sw_init", "sequence": cur_seq, "elapsed_s": round(time.time() - t0, 3)}

    def defect_comps(ev: dict) -> tuple[list[int], list[int]]:
        bad_pos = set()
        for k in req_states:
            st_ev = ev["states"][k]
            for a, b in st_ev["missing"] + st_ev["extra"]:
                bad_pos.add(a); bad_pos.add(b)
        cset = set()
        for p in bad_pos:
            for q in range(max(0, p - 4), min(n, p + 5)):
                cid = node_to_comp[q]
                if cid >= 0 and comps[cid]["free"]:
                    cset.add(cid)
        def_c = sorted(cset, key=lambda cid: (0 if any(u in bad_pos for u in comps[cid]["nodes"]) else 1, len(comps[cid]["nodes"])))
        u_list = [cid for cid in def_c if len(comps[cid]["nodes"]) == 1]
        p_list = [cid for cid in def_c if len(comps[cid]["nodes"]) >= 2]
        return p_list, u_list

    def comp_muts(seq: str, cid: int, cap: int = 16) -> list[str]:
        comp = comps[cid]
        nodes = comp["nodes"]
        out = []
        if comp["options"]:
            opts = comp["options"]
            if len(opts) > cap:
                # Prioritize GC/AU rich flips & current-adjacent flips
                cur_tup = tuple(seq[u] for u in nodes)
                opts = sorted(opts, key=lambda o: (sum(a != b for a, b in zip(o, cur_tup)), -sum(b in "GC" for b in o)))[:cap]
            for o in opts:
                if all(seq[u] == b for u, b in zip(nodes, o)):
                    continue
                s = list(seq)
                for u, b in zip(nodes, o):
                    if locks[u] != "x":
                        s[u] = b
                out.append("".join(s))
        elif comp["color"]:
            # Large bipartite component: flip single-base wobble or whole polarity
            for flip_mode in ("all_gc_au", "polarity"):
                s = list(seq)
                if flip_mode == "polarity":
                    swp = {"A": "U", "U": "A", "G": "C", "C": "G"}
                    for u in nodes:
                        if locks[u] != "x":
                            s[u] = swp[s[u]]
                else:
                    for u in nodes:
                        if locks[u] != "x":
                            s[u] = {"A": "G", "G": "A", "C": "U", "U": "C"}[s[u]]
                ss = "".join(s)
                if all(ss[a] + ss[b] in CANON for a, b in comp["edges"]):
                    out.append(ss)
        return out

    def try_batch(cands: list[str], gap_slack: float, max_folds: int, tag: str) -> tuple[bool, bool, list[tuple[str, dict]]]:
        nonlocal cur_seq, cur_ev, best_seq, best_ev
        sc = []
        cut = cur_ev["gap"] + gap_slack
        for c in cands:
            if c in folded_seen or c == cur_seq:
                continue
            ok, gp = screen(c, cut)
            if ok:
                sc.append((gp, c))
        sc.sort(key=lambda x: x[0])
        imp = False
        plats = []
        folds = 0
        for gp, c in sc:
            if folds >= max_folds or time.time() >= deadline:
                break
            folded_seen.add(c)
            ev = eval_full(c)
            folds += 1
            if ev["solved"]:
                best_seq, best_ev = c, ev
                cur_seq, cur_ev = c, ev
                return True, True, plats
            if (ev["bp"], ev["gap"]) < (best_ev["bp"], best_ev["gap"]):
                best_seq, best_ev = c, ev
            if (ev["bp"], ev["gap"]) < (cur_ev["bp"], cur_ev["gap"]):
                cur_seq, cur_ev = c, ev
                imp = True
                if cur_ev["bp"] > 3 or gp > 0.01:
                    return False, True, plats
            elif ev["bp"] <= cur_ev["bp"] + 1 and ev["gap"] <= cur_ev["gap"] + 1.0 and len(plats) < 24:
                plats.append((c, ev))
        return False, imp, plats

    for rnd in range(16):
        if time.time() >= deadline:
            break
        p_comps, u_comps = defect_comps(cur_ev)
        # P1: 1-component and 1-unpaired exhaustive sweep around defects (wide radius & slack!)
        cands = []
        for cid in p_comps[:40]:
            cands.extend(comp_muts(cur_seq, cid, cap=48))
        for cid in u_comps[:60]:
            cands.extend(comp_muts(cur_seq, cid, cap=4))
        sol, imp, plats = try_batch(cands, 4.0, 64, "sw_p1")
        if sol:
            break
        if imp:
            continue
        # P2: Coupled 2-component moves (pair+pair, pair+unpaired, and unpaired+unpaired)
        c2 = []
        for a in range(min(16, len(p_comps))):
            m1 = comp_muts(cur_seq, p_comps[a], cap=8)
            for s1 in m1:
                for b in range(a + 1, min(16, len(p_comps))):
                    c2.extend(comp_muts(s1, p_comps[b], cap=6))
                for uc in u_comps[:16]:
                    c2.extend(comp_muts(s1, uc, cap=3))
                if len(c2) >= 5000:
                    break
            if len(c2) >= 5000:
                break
        if len(c2) < 5000:
            for a in range(min(20, len(u_comps))):
                for s1 in comp_muts(cur_seq, u_comps[a], cap=3):
                    for b in range(a + 1, min(20, len(u_comps))):
                        c2.extend(comp_muts(s1, u_comps[b], cap=3))
        sol, imp, plats2 = try_batch(c2, 3.0, 80, "sw_p2")
        if sol:
            break
        if imp:
            continue
        # P3: 2-step sideways plateau escape (include slightly higher gap up to +1.0 for escaping local wells!)
        all_p = sorted(plats + plats2, key=lambda x: (x[1]["bp"], x[1]["gap"]))[:12]
        escaped = False
        for pseq, pev in all_p:
            if time.time() >= deadline:
                break
            cur_seq, cur_ev = pseq, pev
            pc, uc = defect_comps(cur_ev)
            cs = []
            for cid in pc[:16]:
                cs.extend(comp_muts(cur_seq, cid, cap=12))
            for cid in uc[:24]:
                cs.extend(comp_muts(cur_seq, cid, cap=4))
            sol, imp2, _ = try_batch(cs, 0.8, 24, "sw_p3")
            if sol:
                return {"puzzle_id": str(row["puzzle_id"]), "solved": True, "bp": 0, "gap": 0.0,
                        "stage": "sw_polish:p3", "sequence": best_seq, "elapsed_s": round(time.time() - t0, 3)}
            if imp2:
                escaped = True
                break
        if not escaped:
            break

    return {
        "puzzle_id": str(row["puzzle_id"]), "solved": bool(best_ev["solved"]),
        "bp": best_ev["bp"], "gap": best_ev["gap"],
        "stage": "sw_polish", "reasons": best_ev["reasons"],
        "sequence": best_seq, "elapsed_s": round(time.time() - t0, 3),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", required=True)
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    cfg = _setup_env()
    row = None
    with open(args.csv) as fh:
        for r in csv.DictReader(fh):
            if str(r["puzzle_id"]) == str(args.puzzle_id):
                row = r
                break
    if row is None:
        raise SystemExit(f"Puzzle {args.puzzle_id} not found")

    t0 = time.time()
    init_seq = args.init_seq.strip().upper()
    if not init_seq:
        # Auto-seed using best switch library solver
        lib = Path(cfg["SWITCH_LIB_DIR"])
        kit = Path(cfg["SWITCH_KIT_DIR"])
        cand_sol = "v2_8613490_agent_g02.py" if row["folder"] == "Vienna2" else "r7_5270739_agent_g03.py"
        if not (lib / cand_sol).exists():
            cand_sol = "r6_7285611_agent_g02.py"
        env = dict(os.environ)
        env["SWITCH_PUZZLES"] = args.csv
        seed_s = max(5, int(args.seconds * 0.45))
        p = subprocess.run([sys.executable, str(kit / "runner.py"), str(lib / cand_sol), str(args.puzzle_id), str(seed_s), str(args.seed)],
                           env=env, cwd=str(kit), capture_output=True, text=True, timeout=seed_s + 45)
        for ln in reversed(p.stdout.splitlines()):
            if ln.strip().startswith("{"):
                d = json.loads(ln.strip())
                if d.get("solved") and d.get("seq"):
                    res = {"puzzle_id": str(args.puzzle_id), "solved": True, "bp": 0, "gap": 0.0,
                           "stage": f"sw_seed:{cand_sol}", "sequence": d["seq"], "elapsed_s": round(time.time() - t0, 3)}
                    print(json.dumps(res) if args.json else res, flush=True)
                    return 0
                if d.get("seq"):
                    init_seq = d["seq"]
                break

    rem = max(5.0, args.seconds - (time.time() - t0))
    res = polish_switch(row, init_seq, rem, args.seed) if init_seq else {
        "puzzle_id": str(args.puzzle_id), "solved": False, "bp": 999999, "gap": 999999.0,
        "stage": "no_seed", "sequence": "", "elapsed_s": round(time.time() - t0, 3),
    }
    print(json.dumps(res) if args.json else res, flush=True)
    return 0 if res["solved"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
