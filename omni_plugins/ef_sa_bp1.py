#!/usr/bin/env python3
"""Fast defect-focused Simulated Annealing on libefold_fast.so with contrafold certification."""
import argparse
import csv
import json
import math
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ef_backend

BASES = "ACGU"
WC_PAIRS = (("G", "C"), ("C", "G"), ("A", "U"), ("U", "A"))
GU_PAIRS = (("G", "U"), ("U", "G"))
ALL_PAIRS = WC_PAIRS + GU_PAIRS
PAIR_SET = set(ALL_PAIRS)


def parse_pt(s):
    st = []
    pt = [-1] * len(s)
    for i, c in enumerate(s):
        if c == "(":
            st.append(i)
        elif c == ")":
            j = st.pop()
            pt[i] = j
            pt[j] = i
    return pt


def pairs_set(s):
    pt = parse_pt(s)
    return {(i, pt[i]) for i in range(len(s)) if pt[i] > i}


def parse_limits(con_str):
    lim = {"GC": 10**9, "GU": 0, "AU": 0, "GC_MIN": 0, "GU_MIN": 0, "AU_MIN": 0}
    cons = {}
    if not con_str:
        return lim, cons
    toks = [t.strip() for t in con_str.split(",") if t.strip()]
    i = 0
    while i < len(toks):
        k = toks[i].upper()
        if k in ("GC", "GU", "AU") and i + 1 < len(toks):
            lim[k] = int(toks[i + 1])
            i += 2
        elif k.startswith("CONSECUTIVE_") and i + 1 < len(toks):
            cons[k.split("_", 1)[1]] = int(toks[i + 1])
            i += 2
        elif k in ("SHAPE",) and i + 1 < len(toks):
            i += 2
        else:
            i += 1
    return lim, cons


def has_consec_viol(seq, cons):
    for b, mx in cons.items():
        if b * (mx + 1) in seq:
            return True
    return False


def solve_one(row, seed_seq, ef, seconds, rng):
    pid = str(row["puzzle_id"])
    tgt = row["structure"]
    lk = row.get("locks") or ("o" * len(tgt))
    lim, cons = parse_limits(row.get("constraints", ""))
    L = len(tgt)
    pt = parse_pt(tgt)
    tset = pairs_set(tgt)
    tlist = sorted(tset)
    unp_free = [i for i in range(L) if pt[i] == -1 and lk[i] != "x"]
    pair_free = [(i, j) for i, j in tlist if lk[i] != "x" and lk[j] != "x"]

    sq = list(seed_seq)
    t0 = time.time()
    folds = 0

    def counts(s_arr):
        gc = gu = au = 0
        for a, b in tlist:
            x, y = s_arr[a], s_arr[b]
            if (x == "G" and y == "C") or (x == "C" and y == "G"):
                gc += 1
            elif (x == "G" and y == "U") or (x == "U" and y == "G"):
                gu += 1
            else:
                au += 1
        return gc, gu, au

    def ok_counts(gc, gu, au):
        return gc <= lim["GC"] and gu >= lim["GU"] and au >= lim["AU"]

    def eval_seq(s_arr):
        nonlocal folds
        ss = "".join(s_arr)
        mfe = ef.viterbi_fold(ss)
        if isinstance(mfe, tuple):
            mfe = mfe[0]
        folds += 1
        ms = pairs_set(mfe)
        miss = tset - ms
        extra = ms - tset
        bp = len(miss) + len(extra)
        if bp == 0:
            gap = 0.0
        else:
            gap = ef.target_score(ss, mfe) - ef.target_score(ss, tgt)
            if gap < 0.0:
                gap = 0.0
        return bp, gap, mfe, miss, extra

    # Ensure starting sequence is canonical & feasible if possible
    cur = list(sq)
    gc, gu, au = counts(cur)
    cur_bp, cur_gap, cur_mfe, cur_miss, cur_extra = eval_seq(cur)
    cur_cost = cur_gap + 0.08 * cur_bp

    best_bp = (cur_bp, cur_gap, "".join(cur))
    best_gap = (cur_gap, cur_bp, "".join(cur))
    cur_best_seq = "".join(cur)

    # Check if already solved
    if cur_bp == 0 and ok_counts(gc, gu, au) and not has_consec_viol(cur_best_seq, cons):
        cf_mfe, _ = ef.contrafold_viterbi(cur_best_seq)
        if cf_mfe == tgt:
            return True, cur_best_seq, 0, 0.0, folds, time.time() - t0

    # Precompute neighbor index lists
    t_adj = [[] for _ in range(L)]
    for i in range(L):
        t_adj[i] = [k for k in range(max(0, i - 3), min(L, i + 4))]

    def defect_focus(miss, extra, radius=3):
        hot = set()
        for a, b in miss:
            for k in range(max(0, a - radius), min(L, a + radius + 1)):
                hot.add(k)
            for k in range(max(0, b - radius), min(L, b + radius + 1)):
                hot.add(k)
        for a, b in extra:
            for k in range(max(0, a - radius), min(L, a + radius + 1)):
                hot.add(k)
            for k in range(max(0, b - radius), min(L, b + radius + 1)):
                hot.add(k)
        h_unp = [i for i in hot if pt[i] == -1 and lk[i] != "x"]
        h_pair = [(i, pt[i]) for i in hot if pt[i] > i and lk[i] != "x" and lk[pt[i]] != "x"]
        return h_unp, h_pair

    def apply_move(s_arr, miss, extra):
        edits = []  # (idx, old)
        h_unp, h_pair = defect_focus(miss, extra, radius=rng.choice((2, 3, 5)))
        mode = rng.random()

        def set_base(i, nb):
            if lk[i] == "x" or s_arr[i] == nb:
                return
            edits.append((i, s_arr[i]))
            s_arr[i] = nb

        def set_pair(a, b, p):
            if lk[a] == "x" or lk[b] == "x":
                return
            if s_arr[a] != p[0]:
                edits.append((a, s_arr[a]))
                s_arr[a] = p[0]
            if s_arr[b] != p[1]:
                edits.append((b, s_arr[b]))
                s_arr[b] = p[1]

        if mode < 0.30 and h_unp:
            # 1 or 2 unpaired defect-area flips (favor mismatching extra pairs)
            if extra and rng.random() < 0.5:
                ea, eb = rng.choice(list(extra))
                cands = [x for x in (ea, eb) if pt[x] == -1 and lk[x] != "x"]
                if cands:
                    x = rng.choice(cands)
                    set_base(x, rng.choice([b for b in BASES if b != s_arr[x]]))
            if not edits:
                k = 1 if rng.random() < 0.65 else 2
                for _ in range(k):
                    x = rng.choice(h_unp)
                    set_base(x, rng.choice(BASES))
        elif mode < 0.65 and h_pair:
            # 1 or 2 pair flips / upgrades / downgrades in defect neighborhood
            k = 1 if rng.random() < 0.7 else 2
            for _ in range(k):
                a, b = rng.choice(h_pair)
                op = rng.random()
                if op < 0.45:
                    # orientation flip
                    set_pair(a, b, (s_arr[b], s_arr[a]))
                elif op < 0.85:
                    set_pair(a, b, rng.choice(WC_PAIRS))
                else:
                    set_pair(a, b, rng.choice(GU_PAIRS))
        elif mode < 0.82 and h_pair and pair_free:
            # GC-preserving swap: upgrade a defect pair to GC/CG, downgrade a random GC donor
            a, b = rng.choice(h_pair)
            if {s_arr[a], s_arr[b]} != {"G", "C"}:
                gcs = [(x, y) for x, y in pair_free if (x, y) != (a, b) and {s_arr[x], s_arr[y]} == {"G", "C"}]
                if gcs:
                    dx, dy = rng.choice(gcs)
                    set_pair(a, b, rng.choice((("G", "C"), ("C", "G"))))
                    set_pair(dx, dy, rng.choice((("A", "U"), ("U", "A"))))
            else:
                # flip defect GC + neighbor
                set_pair(a, b, (s_arr[b], s_arr[a]))
        elif mode < 0.92 and extra:
            # Targeted break of extra pair (either unpaired or flip paired endpoint)
            ea, eb = rng.choice(list(extra))
            x = rng.choice((ea, eb))
            if pt[x] == -1 and lk[x] != "x":
                set_base(x, rng.choice([b for b in BASES if b != s_arr[x]]))
            elif pt[x] >= 0:
                a, b = (x, pt[x]) if x < pt[x] else (pt[x], x)
                if lk[a] != "x" and lk[b] != "x":
                    set_pair(a, b, (s_arr[b], s_arr[a]))
        else:
            # Global perturbation (escape local basin)
            if pair_free and rng.random() < 0.6:
                a, b = rng.choice(pair_free)
                cur_t = "GC" if {s_arr[a], s_arr[b]} == {"G", "C"} else ("GU" if {s_arr[a], s_arr[b]} == {"G", "U"} else "AU")
                if cur_t == "GC":
                    set_pair(a, b, (s_arr[b], s_arr[a]))
                else:
                    set_pair(a, b, rng.choice(WC_PAIRS if lim["GC"] >= 10**8 else (("A", "U"), ("U", "A"))))
            elif unp_free:
                x = rng.choice(unp_free)
                set_base(x, rng.choice(BASES))

        return edits

    def revert(s_arr, edits):
        for i, old in reversed(edits):
            s_arr[i] = old

    T_start = 0.65
    T_end = 0.04
    restarts = 0
    last_imp = time.time()
    step = 0

    while time.time() - t0 < seconds:
        frac = (time.time() - t0) / max(1e-6, seconds)
        # Periodic restart from best_bp or best_gap when stagnant
        if time.time() - last_imp > max(4.0, seconds * 0.16):
            restarts += 1
            src = best_bp[2] if (restarts % 2 == 1) else best_gap[2]
            cur = list(src)
            cur_bp, cur_gap, cur_mfe, cur_miss, cur_extra = eval_seq(cur)
            cur_cost = cur_gap + 0.08 * cur_bp
            # kick with 2-4 random moves
            for _ in range(rng.randint(2, 4)):
                ed = apply_move(cur, cur_miss, cur_extra)
                if ed:
                    ngc, ngu, nau = counts(cur)
                    if not ok_counts(ngc, ngu, nau) or (cons and has_consec_viol("".join(cur), cons)):
                        revert(cur, ed)
            cur_bp, cur_gap, cur_mfe, cur_miss, cur_extra = eval_seq(cur)
            cur_cost = cur_gap + 0.08 * cur_bp
            last_imp = time.time()

        # Cycled temperature across restarts
        cyc = (time.time() - last_imp) / max(1e-6, max(4.0, seconds * 0.16))
        T = T_start * ((T_end / T_start) ** min(1.0, cyc))

        edits = apply_move(cur, cur_miss, cur_extra)
        if not edits:
            continue
        ngc, ngu, nau = counts(cur)
        if not ok_counts(ngc, ngu, nau):
            revert(cur, edits)
            continue
        if cons and has_consec_viol("".join(cur), cons):
            revert(cur, edits)
            continue

        step += 1
        nbp, ngap, nmfe, nmiss, nextra = eval_seq(cur)
        ncost = ngap + 0.08 * nbp

        if nbp == 0:
            cand = "".join(cur)
            cf_mfe, _ = ef.contrafold_viterbi(cand)
            if cf_mfe == tgt:
                return True, cand, 0, 0.0, folds, time.time() - t0
            revert(cur, edits)
            continue

        if (nbp, ngap) < (best_bp[0], best_bp[1]):
            best_bp = (nbp, ngap, "".join(cur))
            last_imp = time.time()
        if (ngap, nbp) < (best_gap[0], best_gap[1]):
            best_gap = (ngap, nbp, "".join(cur))
            last_imp = time.time()

        dc = ncost - cur_cost
        if dc <= 0.0 or rng.random() < math.exp(-dc / max(1e-6, T)):
            cur_bp, cur_gap, cur_mfe, cur_miss, cur_extra, cur_cost = nbp, ngap, nmfe, nmiss, nextra, ncost
        else:
            revert(cur, edits)

    return False, best_bp[2], best_bp[0], best_bp[1], folds, time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--puzzle-id", default="")
    ap.add_argument("--ids", default="")
    ap.add_argument("--init-seq", default="")
    ap.add_argument("--seeds-json", default="")
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    rows = {str(r["puzzle_id"]): r for r in csv.DictReader(open(args.csv))}
    seeds = json.load(open(args.seeds_json)) if (args.seeds_json and os.path.isfile(args.seeds_json)) else {}
    if args.puzzle_id:
        ids = [str(args.puzzle_id)]
    else:
        ids = [x.strip() for x in args.ids.split(",") if x.strip()]
    ef = ef_backend.EternaFoldLib()
    rng = random.Random(args.seed)
    cli_inits = [s.strip().upper().replace("T", "U") for s in args.init_seq.split(",") if s.strip()]

    solved = 0
    fout = open(args.out, "w") if args.out else None
    try:
        for idx, pid in enumerate(ids, 1):
            row = rows[pid]
            L = len(row["structure"])
            seq0 = next((s for s in cli_inits if len(s) == L and not (set(s) - set("ACGU"))), "")
            if not seq0 and pid in seeds:
                sd = seeds[pid]
                seq0 = (sd.get("best_feas_seq") or sd.get("best_near_seq") or "") if isinstance(sd, dict) else str(sd)
            if not seq0 or len(seq0) != L:
                rec = {
                    "puzzle_id": pid, "title": row.get("title", pid), "folder": row["folder"],
                    "length": L, "solved": False, "sequence": "", "bp": 999999, "gap": 999999.0,
                    "folds": 0, "elapsed_s": 0.0, "solver": "ef_sa_bp1", "cf_match": False,
                    "reasons": ["no_seed"],
                }
            else:
                ok, seq, bp, gap, folds, dt = solve_one(row, seq0, ef, args.seconds, rng)
                if ok:
                    solved += 1
                rec = {
                    "puzzle_id": pid, "title": row.get("title", pid), "folder": row["folder"],
                    "length": L, "solved": ok, "sequence": seq, "bp": bp, "gap": round(gap, 4),
                    "folds": folds, "elapsed_s": round(dt, 2), "solver": "ef_sa_bp1", "cf_match": ok,
                }
            if fout:
                fout.write(json.dumps(rec) + "\n")
                fout.flush()
            if args.json:
                print(json.dumps(rec), flush=True)
            else:
                tag = "SOLVED" if rec["solved"] else "MISS  "
                print(f"[{idx}/{len(ids)}] [{tag}] {pid} L={L:4d} bp={rec['bp']:3d} gap={rec['gap']:6.3f} folds={rec['folds']:6d} {rec['elapsed_s']:5.1f}s", flush=True)
    finally:
        if fout:
            fout.close()
    if not args.json:
        print(f"DONE ef_sa_bp1: {solved}/{len(ids)}", flush=True)


if __name__ == "__main__":
    main()
