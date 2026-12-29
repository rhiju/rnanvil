#!/usr/bin/env python3
"""Shared quota, CONSECUTIVE_*, lock, donor-swap, and CP-SAT constraint helpers
for standalone Sherlock-portable Pass-4 Vienna repro solvers.

Pure stdlib (OR-Tools is passed in as `cp` when available).
Supports: max_gc_pairs, min_gc_pairs, min_gu_pairs, max_gu_pairs,
          min_au_pairs, max_au_pairs, max_consecutive, and locked positions.
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

BASES = "ACGU"
PAIRS = ("GC", "CG", "AU", "UA", "GU", "UG")
PINDEX = {p: i for i, p in enumerate(PAIRS)}
BINDEX = {b: i for i, b in enumerate(BASES)}
KIND_MAP = {
    "GC": "GC", "CG": "GC",
    "GU": "GU", "UG": "GU",
    "AU": "AU", "UA": "AU",
}
KIND_MEMBERS = {
    "GC": ("GC", "CG"),
    "GU": ("GU", "UG"),
    "AU": ("AU", "UA"),
}


def parse_structure_pairs(target: str) -> Tuple[List[int], List[Tuple[int, int]]]:
    pt = [-1] * len(target)
    pairs: List[Tuple[int, int]] = []
    stk: List[int] = []
    for i, c in enumerate(target):
        if c == "(":
            stk.append(i)
        elif c == ")" and stk:
            j = stk.pop()
            pt[i] = j
            pt[j] = i
            pairs.append((j, i))
    pairs.sort()
    return pt, pairs


def pair_kind(ab: str) -> Optional[str]:
    return KIND_MAP.get(ab)


def extract_rules(model: Any, target: str, pairs: Optional[Sequence[Tuple[int, int]]] = None) -> Dict[str, Any]:
    """Normalize rules from `model.rules` (stock Validity or ExtendedValidity) + `model.locked`."""
    rules = getattr(model, "rules", None)
    pt, parsed_pairs = parse_structure_pairs(target)
    if pairs is None:
        pairs_list = parsed_pairs
    else:
        pairs_list = sorted((min(a, b), max(a, b)) for a, b in pairs)
    locked = {
        int(p): str(b).upper().replace("T", "U")
        for p, b in (getattr(model, "locked", None) or {}).items()
        if 0 <= int(p) < len(target)
    }
    if rules is not None and getattr(rules, "locked", None):
        for p, b in rules.locked.items():
            pi = int(p)
            if 0 <= pi < len(target):
                locked[pi] = str(b).upper().replace("T", "U")
    max_gc = getattr(rules, "max_gc_pairs", None) if rules is not None else None
    min_gc = getattr(rules, "min_gc_pairs", None) if rules is not None else None
    min_gu = getattr(rules, "min_gu_pairs", None) if rules is not None else None
    max_gu = getattr(rules, "max_gu_pairs", None) if rules is not None else None
    min_au = getattr(rules, "min_au_pairs", None) if rules is not None else None
    max_au = getattr(rules, "max_au_pairs", None) if rules is not None else None
    max_consec = dict(getattr(rules, "max_consecutive", None) or {}) if rules is not None else {}
    has_pair_quota = any(x is not None for x in (max_gc, min_gc, min_gu, max_gu, min_au, max_au))
    has_consec = bool(max_consec)
    allowed_pairs: Dict[Tuple[int, int], Tuple[str, ...]] = {}
    for i, j in pairs_list:
        allowed_pairs[(i, j)] = tuple(
            p for p in PAIRS
            if (i not in locked or locked[i] == p[0])
            and (j not in locked or locked[j] == p[1])
        )
    # Identify stem length for each pair so donor swaps prefer interior pairs of long stems
    pair_set = set(pairs_list)
    stem_len: Dict[Tuple[int, int], int] = {}
    is_closing: Set[Tuple[int, int]] = set()
    for i, j in pairs_list:
        if (i - 1, j + 1) in pair_set:
            continue
        stem = []
        a, b = i, j
        while (a, b) in pair_set:
            stem.append((a, b))
            a += 1
            b -= 1
        L = len(stem)
        for idx, p in enumerate(stem):
            stem_len[p] = L
            if idx == 0 or idx == L - 1:
                is_closing.add(p)
    return {
        "n": len(target),
        "pt": pt,
        "pairs": pairs_list,
        "pair_set": pair_set,
        "locked": locked,
        "allowed_pairs": allowed_pairs,
        "stem_len": stem_len,
        "is_closing": is_closing,
        "max_gc": max_gc,
        "min_gc": min_gc,
        "min_gu": min_gu,
        "max_gu": max_gu,
        "min_au": min_au,
        "max_au": max_au,
        "max_consecutive": max_consec,
        "has_pair_quota": has_pair_quota,
        "has_consec": has_consec,
        "constrained": has_pair_quota or has_consec,
    }


def pair_counts(seq: str, rinfo: Dict[str, Any]) -> Dict[str, int]:
    c = {"GC": 0, "GU": 0, "AU": 0}
    for i, j in rinfo["pairs"]:
        k = KIND_MAP.get(seq[i] + seq[j])
        if k:
            c[k] += 1
    return c


def counts_and_shortfall(seq: str, rinfo: Dict[str, Any]) -> Tuple[Dict[str, int], int, int, int]:
    c = pair_counts(seq, rinfo)
    ps = 0
    if rinfo["max_gc"] is not None and c["GC"] > rinfo["max_gc"]:
        ps += c["GC"] - rinfo["max_gc"]
    if rinfo["min_gc"] is not None and c["GC"] < rinfo["min_gc"]:
        ps += rinfo["min_gc"] - c["GC"]
    if rinfo["min_gu"] is not None and c["GU"] < rinfo["min_gu"]:
        ps += rinfo["min_gu"] - c["GU"]
    if rinfo["max_gu"] is not None and c["GU"] > rinfo["max_gu"]:
        ps += c["GU"] - rinfo["max_gu"]
    if rinfo["min_au"] is not None and c["AU"] < rinfo["min_au"]:
        ps += rinfo["min_au"] - c["AU"]
    if rinfo["max_au"] is not None and c["AU"] > rinfo["max_au"]:
        ps += c["AU"] - rinfo["max_au"]
    rs = 0
    if rinfo["max_consecutive"]:
        for b, lim in rinfo["max_consecutive"].items():
            # Eterna rule: longest run must be strictly < lim (so max allowed = lim - 1)
            mx = max((len(m) for m in re.findall(f"{b}+", seq)), default=0)
            if mx >= lim:
                rs += mx - (lim - 1)
    return c, ps, rs, ps + rs


def _pair_deficit_surplus(c: Dict[str, int], rinfo: Dict[str, Any]) -> Tuple[Dict[str, int], Dict[str, int]]:
    deficit = {"GC": 0, "GU": 0, "AU": 0}
    surplus = {"GC": 0, "GU": 0, "AU": 0}
    if rinfo["min_gc"] is not None and c["GC"] < rinfo["min_gc"]:
        deficit["GC"] = rinfo["min_gc"] - c["GC"]
    if rinfo["max_gc"] is not None and c["GC"] > rinfo["max_gc"]:
        surplus["GC"] = c["GC"] - rinfo["max_gc"]
    if rinfo["min_gu"] is not None and c["GU"] < rinfo["min_gu"]:
        deficit["GU"] = rinfo["min_gu"] - c["GU"]
    if rinfo["max_gu"] is not None and c["GU"] > rinfo["max_gu"]:
        surplus["GU"] = c["GU"] - rinfo["max_gu"]
    if rinfo["min_au"] is not None and c["AU"] < rinfo["min_au"]:
        deficit["AU"] = rinfo["min_au"] - c["AU"]
    if rinfo["max_au"] is not None and c["AU"] > rinfo["max_au"]:
        surplus["AU"] = c["AU"] - rinfo["max_au"]
    return deficit, surplus


def _can_spare(kind: str, c: Dict[str, int], rinfo: Dict[str, Any]) -> bool:
    if kind == "GC":
        return rinfo["min_gc"] is None or c["GC"] > rinfo["min_gc"]
    if kind == "GU":
        return rinfo["min_gu"] is None or c["GU"] > rinfo["min_gu"]
    if kind == "AU":
        return rinfo["min_au"] is None or c["AU"] > rinfo["min_au"]
    return True


def _can_add(kind: str, c: Dict[str, int], rinfo: Dict[str, Any]) -> bool:
    if kind == "GC":
        return rinfo["max_gc"] is None or c["GC"] < rinfo["max_gc"]
    if kind == "GU":
        return rinfo["max_gu"] is None or c["GU"] < rinfo["max_gu"]
    if kind == "AU":
        return rinfo["max_au"] is None or c["AU"] < rinfo["max_au"]
    return True


def _donor_priority(pair: Tuple[int, int], rinfo: Dict[str, Any], target_kind: str, protected: Set[Tuple[int, int]]) -> Tuple:
    """Rank donor pairs: unprotected first; for GU prefer interior of long stems; for GC prefer closing/short stems."""
    prot = 1 if pair in protected else 0
    L = rinfo["stem_len"].get(pair, 1)
    closing = 1 if pair in rinfo["is_closing"] else 0
    if target_kind == "GU":
        # Prefer putting GU strictly inside long stems
        return (prot, closing, -L)
    if target_kind == "GC":
        # Prefer putting GC at closing pairs / short stems / lone pairs
        return (prot, -closing, L)
    return (prot, closing, -L)


def repair_seq_quota(
    seq: str,
    rinfo: Dict[str, Any],
    rng: Any,
    protected: Optional[Set[Tuple[int, int]]] = None,
    energy_fn: Any = None,
    max_energy_checks: int = 120,
) -> str:
    """Repair a sequence to satisfy pair quotas, CONSECUTIVE_*, and locks.
    Preserves `protected` pairs whenever possible; when `energy_fn` is provided,
    chooses lowest-dE pair mutations among top structural candidates."""
    if not rinfo["constrained"] and not rinfo["locked"]:
        return seq
    chars = list(seq.upper().replace("T", "U"))
    n = rinfo["n"]
    if len(chars) != n:
        return seq
    locked = rinfo["locked"]
    for p, b in locked.items():
        chars[p] = b
    prot = set(protected or ())
    pairs = rinfo["pairs"]
    allowed = rinfo["allowed_pairs"]
    pt = rinfo["pt"]

    # Ensure every pair is canonical
    for i, j in pairs:
        if chars[i] + chars[j] not in KIND_MAP:
            opts = allowed[(i, j)]
            if opts:
                chars[i], chars[j] = opts[0]

    # Step 1: Repair pair quotas
    if rinfo["has_pair_quota"]:
        c = pair_counts("".join(chars), rinfo)
        e_checks = 0
        for _ in range(len(pairs) * 2 + 16):
            deficit, surplus = _pair_deficit_surplus(c, rinfo)
            if not any(deficit.values()) and not any(surplus.values()):
                break
            src_kinds = [k for k in ("GC", "GU", "AU") if surplus[k] > 0]
            if not src_kinds:
                src_kinds = [k for k in ("GC", "AU", "GU") if _can_spare(k, c, rinfo) and c[k] > 0]
            dst_kinds = [k for k in ("GU", "AU", "GC") if deficit[k] > 0]
            if not dst_kinds:
                dst_kinds = [k for k in ("AU", "GU", "GC") if _can_add(k, c, rinfo)]
            if not src_kinds or not dst_kinds:
                break
            # Try exact surplus->deficit moves first, then any spare->deficit, then surplus->add
            move_pairs = []
            for sk in ("GC", "GU", "AU"):
                if surplus[sk] > 0:
                    for dk in ("GU", "AU", "GC"):
                        if deficit[dk] > 0 and sk != dk:
                            move_pairs.append((sk, dk))
            if not move_pairs:
                for sk in src_kinds:
                    for dk in dst_kinds:
                        if sk != dk:
                            move_pairs.append((sk, dk))
            moved = False
            for sk, dk in move_pairs:
                cands = []
                for p in pairs:
                    i, j = p
                    cur_ab = chars[i] + chars[j]
                    if KIND_MAP.get(cur_ab) != sk:
                        continue
                    opts = [ab for ab in allowed[p] if KIND_MAP.get(ab) == dk]
                    if not opts:
                        continue
                    prio = _donor_priority(p, rinfo, dk, prot)
                    cands.append((prio, rng.random(), p, opts))
                if not cands:
                    continue
                cands.sort(key=lambda x: (x[0], x[1]))
                chosen_p, chosen_ab = cands[0][2], rng.choice(cands[0][3])
                if energy_fn is not None and e_checks < max_energy_checks and len(cands) >= 2:
                    base_s = "".join(chars)
                    try:
                        base_e = float(energy_fn(base_s))
                        best_de = float("inf")
                        sample_n = min(10, len(cands))
                        for _, _, p, opts in cands[:sample_n]:
                            i, j = p
                            oi, oj = chars[i], chars[j]
                            for ab in opts:
                                chars[i], chars[j] = ab[0], ab[1]
                                e = float(energy_fn("".join(chars)))
                                e_checks += 1
                                de = e - base_e
                                if de < best_de:
                                    best_de = de
                                    chosen_p, chosen_ab = p, ab
                            chars[i], chars[j] = oi, oj
                    except Exception:
                        pass
                i, j = chosen_p
                chars[i], chars[j] = chosen_ab[0], chosen_ab[1]
                c[sk] -= 1
                c[dk] += 1
                moved = True
                break
            if not moved:
                break

    # Step 2: Repair CONSECUTIVE_* runs without breaking pair counts
    if rinfo["has_consec"]:
        for _ in range(n + 32):
            cur_s = "".join(chars)
            bad = None
            for b, lim in rinfo["max_consecutive"].items():
                m = re.search(f"{b}{{{lim},}}", cur_s)
                if m:
                    bad = (b, lim, m.start(), m.end())
                    break
            if bad is None:
                break
            b, lim, st, en = bad
            # Collect positions inside [st, en) that can be changed without breaking pair quotas
            options = []
            for p in range(st, en):
                if p in locked:
                    continue
                if pt[p] < 0:
                    alts = [x for x in BASES if x != b]
                    options.append((0, rng.random(), "u", p, alts))
                else:
                    i, j = (p, pt[p]) if p < pt[p] else (pt[p], p)
                    cur_ab = chars[i] + chars[j]
                    k = KIND_MAP.get(cur_ab)
                    # Same-kind flip first (0 quota change!)
                    same_opts = [
                        ab for ab in allowed[(i, j)]
                        if KIND_MAP.get(ab) == k and ab[0 if p == i else 1] != b
                    ]
                    if same_opts:
                        options.append((1, rng.random(), "p", (i, j), same_opts))
            if not options:
                # Fallback: allow changing pair kind if necessary
                for p in range(st, en):
                    if p in locked or pt[p] < 0:
                        continue
                    i, j = (p, pt[p]) if p < pt[p] else (pt[p], p)
                    c = pair_counts(cur_s, rinfo)
                    cur_k = KIND_MAP.get(chars[i] + chars[j])
                    alts = []
                    for ab in allowed[(i, j)]:
                        nk = KIND_MAP.get(ab)
                        if ab[0 if p == i else 1] != b and (
                            nk == cur_k or (_can_spare(cur_k, c, rinfo) and _can_add(nk, c, rinfo))
                        ):
                            alts.append(ab)
                    if alts:
                        options.append((2, rng.random(), "p", (i, j), alts))
            if not options:
                break
            options.sort(key=lambda x: (x[0], x[1]))
            # Prefer a position near middle of the run that avoids creating a new run
            _, _, kind, loc, alts = options[0]
            if kind == "u":
                # Pick base different from neighbors
                left = chars[loc - 1] if loc > 0 else ""
                right = chars[loc + 1] if loc + 1 < n else ""
                pref = [x for x in alts if x != left and x != right]
                chars[loc] = rng.choice(pref or alts)
            else:
                i, j = loc
                ab = rng.choice(alts)
                chars[i], chars[j] = ab[0], ab[1]

    return "".join(chars)


def quota_preserving_swaps(
    seq: str,
    rinfo: Dict[str, Any],
    hot_pairs: Sequence[Tuple[int, int]],
    rng: Any,
    max_out: int = 36,
    include_3cycle: bool = True,
) -> List[str]:
    """Generate orientation flips, 2-pair exact quota-preserving donor swaps,
    and 3-cycle donor swaps targeting `hot_pairs` (preserving exact GC/GU/AU counts
    and respecting locks and CONSECUTIVE_* limits)."""
    pairs = rinfo["pairs"]
    allowed = rinfo["allowed_pairs"]
    by_kind: Dict[str, List[Tuple[int, int]]] = {"GC": [], "GU": [], "AU": []}
    for p in pairs:
        k = KIND_MAP.get(seq[p[0]] + seq[p[1]])
        if k:
            by_kind[k].append(p)
    hot_set = set(hot_pairs)
    # Sort donors to favor interior pairs of long stems away from hot pairs
    for k in by_kind:
        by_kind[k].sort(key=lambda p: (
            1 if p in hot_set else 0,
            1 if p in rinfo["is_closing"] else 0,
            -rinfo["stem_len"].get(p, 1),
            rng.random(),
        ))

    def _consec_ok(s: str) -> bool:
        if not rinfo["has_consec"]:
            return True
        for b, lim in rinfo["max_consecutive"].items():
            if b * lim in s:
                return False
        return True

    out: List[str] = []
    seen: Set[str] = {seq}
    base_chars = list(seq)
    c = pair_counts(seq, rinfo) if rinfo["has_pair_quota"] else {"GC": 0, "GU": 0, "AU": 0}

    hot_list = [p for p in dict.fromkeys(hot_pairs) if p in rinfo["pair_set"]]
    rng.shuffle(hot_list)

    # 1. Orientation flips on hot pairs (0 quota change)
    for p in hot_list[:10]:
        i, j = p
        cur_ab = seq[i] + seq[j]
        flipped = cur_ab[1] + cur_ab[0]
        if flipped != cur_ab and flipped in allowed[p]:
            ch = base_chars[:]
            ch[i], ch[j] = flipped[0], flipped[1]
            s = "".join(ch)
            if s not in seen and _consec_ok(s):
                seen.add(s)
                out.append(s)
                if len(out) >= max_out:
                    return out

    # 2. Direct slack moves if quota has room (e.g., GU->GC when GC < max_gc)
    if rinfo["has_pair_quota"]:
        for p in hot_list[:10]:
            i, j = p
            cur_ab = seq[i] + seq[j]
            k1 = KIND_MAP.get(cur_ab)
            if not k1 or not _can_spare(k1, c, rinfo):
                continue
            for ab in allowed[p]:
                k2 = KIND_MAP.get(ab)
                if k2 == k1 or not _can_add(k2, c, rinfo):
                    continue
                ch = base_chars[:]
                ch[i], ch[j] = ab[0], ab[1]
                s = "".join(ch)
                if s not in seen and _consec_ok(s):
                    seen.add(s)
                    out.append(s)
                    if len(out) >= max_out:
                        return out

    # 3. 2-pair exact quota-preserving donor swaps: p (k1->k2) + d (k2->k1)
    for p in hot_list[:12]:
        i, j = p
        cur_ab = seq[i] + seq[j]
        k1 = KIND_MAP.get(cur_ab)
        if not k1:
            continue
        target_ks = [k for k in ("GC", "AU", "GU") if k != k1]
        for k2 in target_ks:
            p_opts = [ab for ab in allowed[p] if KIND_MAP.get(ab) == k2]
            if not p_opts:
                continue
            donors = [d for d in by_kind[k2] if d != p and any(KIND_MAP.get(ab) == k1 for ab in allowed[d])]
            if not donors:
                continue
            # Sample top 2 donors (long interior stems) + 1 random donor
            pick_donors = donors[:2]
            if len(donors) > 2:
                pick_donors.append(rng.choice(donors[2:]))
            for d in pick_donors:
                d_opts = [ab for ab in allowed[d] if KIND_MAP.get(ab) == k1]
                ab1 = rng.choice(p_opts)
                ab2 = rng.choice(d_opts)
                ch = base_chars[:]
                ch[i], ch[j] = ab1[0], ab1[1]
                ch[d[0]], ch[d[1]] = ab2[0], ab2[1]
                s = "".join(ch)
                if s not in seen and _consec_ok(s):
                    seen.add(s)
                    out.append(s)
                    if len(out) >= max_out:
                        return out

    # 4. 3-cycle donor swaps: p (k1->k2), d1 (k2->k3), d2 (k3->k1)
    if include_3cycle and len(out) < max_out:
        cycles = [("GU", "GC", "AU"), ("AU", "GC", "GU"), ("GC", "AU", "GU"), ("GC", "GU", "AU")]
        for p in hot_list[:6]:
            i, j = p
            k1 = KIND_MAP.get(seq[i] + seq[j])
            for c1, c2, c3 in cycles:
                if c1 != k1:
                    continue
                p_opts = [ab for ab in allowed[p] if KIND_MAP.get(ab) == c2]
                d1s = [d for d in by_kind[c2] if d != p and any(KIND_MAP.get(ab) == c3 for ab in allowed[d])]
                d2s = [d for d in by_kind[c3] if d != p and any(KIND_MAP.get(ab) == c1 for ab in allowed[d])]
                if not p_opts or not d1s or not d2s:
                    continue
                d1 = d1s[0]
                d2 = d2s[0]
                if d1 == d2:
                    continue
                ab1 = rng.choice(p_opts)
                ab2 = rng.choice([ab for ab in allowed[d1] if KIND_MAP.get(ab) == c3])
                ab3 = rng.choice([ab for ab in allowed[d2] if KIND_MAP.get(ab) == c1])
                ch = base_chars[:]
                ch[i], ch[j] = ab1[0], ab1[1]
                ch[d1[0]], ch[d1[1]] = ab2[0], ab2[1]
                ch[d2[0]], ch[d2[1]] = ab3[0], ab3[1]
                s = "".join(ch)
                if s not in seen and _consec_ok(s):
                    seen.add(s)
                    out.append(s)
                    if len(out) >= max_out:
                        return out
    return out


def add_cpsat_quota_constraints(
    cp_mod: Any,
    problem: Any,
    rinfo: Dict[str, Any],
    cur_seq: str,
    active_pair_exprs: Dict[Tuple[int, int], Tuple[Any, List[str]]],
    base_pos_vars: Dict[int, Any],
    penalty_weight: int = 50000,
) -> List[Any]:
    """Add exact pair-count (GC/GU/AU min/max) and CONSECUTIVE_* constraints to an OR-Tools CpModel.

    Parameters
    ----------
    active_pair_exprs: maps target pair `(i, j)` -> `(pair_var, domain_strs)` where `pair_var`
        takes integer index `0..len(domain_strs)-1` matching `domain_strs`.
    base_pos_vars: maps position `p` -> `IntVar` over `0..3` (A=0, C=1, G=2, U=3).
    Returns a list of weighted linear penalty terms to add to a MINIMIZE objective
    (negate for MAXIMIZE!). When a bound is provably achievable in the active subset,
    a hard constraint is added instead of slack so every solution is feasible.
    """
    penalties: List[Any] = []
    if not rinfo["constrained"]:
        return penalties

    # Pair-count quotas
    if rinfo["has_pair_quota"]:
        fixed = {"GC": 0, "GU": 0, "AU": 0}
        max_add = {"GC": 0, "GU": 0, "AU": 0}
        min_add = {"GC": 0, "GU": 0, "AU": 0}
        kind_vars: Dict[str, List[Any]] = {"GC": [], "GU": [], "AU": []}
        for idx, pair in enumerate(rinfo["pairs"]):
            if pair in active_pair_exprs:
                pvar, dom = active_pair_exprs[pair]
                for k in ("GC", "GU", "AU"):
                    flags = [1 if KIND_MAP.get(ab) == k else 0 for ab in dom]
                    if all(f == 1 for f in flags):
                        fixed[k] += 1
                    elif any(f == 1 for f in flags):
                        bv = problem.NewBoolVar(f"q_{k}_{idx}")
                        problem.AddElement(pvar, flags, bv)
                        kind_vars[k].append(bv)
                        max_add[k] += 1
                        # min_add stays 0
            else:
                k = KIND_MAP.get(cur_seq[pair[0]] + cur_seq[pair[1]])
                if k:
                    fixed[k] += 1

        def _add_upper(k: str, cap: int) -> None:
            rem = cap - fixed[k]
            vs = kind_vars[k]
            if not vs:
                return
            if rem >= max_add[k]:
                return  # already satisfied for any assignment
            expr = sum(vs)
            if rem >= 0:
                problem.Add(expr <= rem)
            else:
                # Impossible to satisfy completely in this active window; minimize excess strictly
                slack = problem.NewIntVar(0, max_add[k], f"qover_{k}")
                problem.Add(expr <= slack)
                penalties.append(penalty_weight * slack)

        def _add_lower(k: str, req: int) -> None:
            rem = req - fixed[k]
            vs = kind_vars[k]
            if not vs:
                return
            if rem <= 0:
                return
            expr = sum(vs)
            if rem <= max_add[k]:
                problem.Add(expr >= rem)
            else:
                short = problem.NewIntVar(0, max_add[k], f"qshort_{k}")
                problem.Add(expr + short >= max_add[k])
                penalties.append(penalty_weight * short)

        if rinfo["max_gc"] is not None:
            _add_upper("GC", rinfo["max_gc"])
        if rinfo["min_gc"] is not None:
            _add_lower("GC", rinfo["min_gc"])
        if rinfo["min_gu"] is not None:
            _add_lower("GU", rinfo["min_gu"])
        if rinfo["max_gu"] is not None:
            _add_upper("GU", rinfo["max_gu"])
        if rinfo["min_au"] is not None:
            _add_lower("AU", rinfo["min_au"])
        if rinfo["max_au"] is not None:
            _add_upper("AU", rinfo["max_au"])

    # CONSECUTIVE_* sliding window constraints
    if rinfo["has_consec"] and base_pos_vars:
        n = rinfo["n"]
        eq_cache: Dict[Tuple[str, int], Any] = {}
        for base, lim in rinfo["max_consecutive"].items():
            if lim <= 0 or lim > n:
                continue
            bi = BINDEX[base]
            for start in range(n - lim + 1):
                window = range(start, start + lim)
                if not any(p in base_pos_vars for p in window):
                    continue
                fixed_hits = 0
                var_hits: List[Any] = []
                possible = True
                for p in window:
                    if p in base_pos_vars:
                        key = (base, p)
                        if key not in eq_cache:
                            bv = problem.NewBoolVar(f"c_{base}_{p}")
                            problem.Add(base_pos_vars[p] == bi).OnlyEnforceIf(bv)
                            problem.Add(base_pos_vars[p] != bi).OnlyEnforceIf(bv.Not())
                            eq_cache[key] = bv
                        var_hits.append(eq_cache[key])
                    elif cur_seq[p] == base:
                        fixed_hits += 1
                    else:
                        possible = False
                        break
                if not possible or not var_hits:
                    continue
                rem = (lim - 1) - fixed_hits
                if rem >= len(var_hits):
                    continue
                if rem >= 0:
                    problem.Add(sum(var_hits) <= rem)
                else:
                    # Window already forced violated by fixed positions; push vars away from `base`
                    penalties.append(penalty_weight * sum(var_hits))

    return penalties
