import math
import os
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import quota_utils as _qu

import numpy as np

try:
    from numba import njit
    HAVE_NUMBA = True
except Exception:
    HAVE_NUMBA = False

try:
    from ortools.sat.python import cp_model
except Exception:
    cp_model = None


BASES = "ACGU"
PAIRS = ("GC", "CG", "AU", "UA", "GU", "UG")
CANON = set(PAIRS)
BIG = 1000000
TAU, STACK, MH, MI = 0, 16, 272, 528
I11, I21, I22 = 784, 4880, 21264
D5, D3, TETRA, PARAM_SIZE = 86800, 86864, 86928, 91024


def jit(*args, **kwargs):
    if HAVE_NUMBA:
        return njit(*args, **kwargs)

    def wrap(f):
        return f
    return wrap


def tree(s):
    stack, pairs = [], []
    for i, ch in enumerate(s):
        if ch == "(":
            stack.append(i)
        elif ch == ")":
            pairs.append((stack.pop(), i))
    if stack:
        raise ValueError("Unbalanced structure")
    pairs.sort()
    children, parent, stack = {None: []}, {}, []
    for p in pairs:
        while stack and p[0] > stack[-1][1]:
            stack.pop()
        q = stack[-1] if stack else None
        parent[p] = q
        children.setdefault(q, []).append(p)
        children[p] = []
        stack.append(p)
    return pairs, children, parent


def descriptors(s):
    pairs, children, _ = tree(s)
    ans = []
    for closing in [None] + pairs:
        branches = children[closing]
        if closing is not None and len(branches) <= 1:
            ans.append(("loop", closing, branches[0] if branches else None))
            continue
        if closing is not None:
            ans.append(("multi_constant", len(branches) + 1,
                        closing[1] - closing[0] - 1
                        - sum(j - i + 1 for i, j in branches)))
            left = (closing[1], closing[0])
            ans.append(("terminal", left))
            last = closing[0]
        else:
            left, last = None, -1
        for i, j in branches:
            right = (i, j)
            ans.append(("terminal", right))
            if i - last > 1:
                ans.append(("gap", left, right, last + 1, i - 1))
            left, last = right, j
        end = closing[1] if closing is not None else len(s)
        right = (closing[1], closing[0]) if closing is not None else None
        if end - last > 1 and (left is not None or right is not None):
            ans.append(("gap", left, right, last + 1, end - 1))
    return ans


class Units:
    def __init__(self, target, locked=None):
        self.target, self.n = target, len(target)
        self.locked = dict(locked or {})
        self.pairs, self.children, self.parent = tree(target)
        self.positions, self.options = [], []
        self.where = [None] * self.n
        for i, j in self.pairs:
            opts = [p for p in PAIRS
                    if self.locked.get(i, p[0]) == p[0]
                    and self.locked.get(j, p[1]) == p[1]]
            if not opts:
                raise ValueError("Incompatible locks")
            self.add((i, j), opts)
        for i in range(self.n):
            if self.where[i] is None:
                self.add((i,), [self.locked[i]] if i in self.locked else list(BASES))
        self.sizes = np.asarray([len(x) for x in self.options], dtype=np.int64)
        self.pos = np.full((len(self.positions), 2), -1, dtype=np.int64)
        self.codes = np.full((len(self.positions), 6, 2), -1, dtype=np.int64)
        for q, ps in enumerate(self.positions):
            for k, p in enumerate(ps):
                self.pos[q, k] = p
            for v, word in enumerate(self.options[q]):
                for k, b in enumerate(word):
                    self.codes[q, v, k] = BASES.index(b)
        ps = set(self.pairs)
        self.helices, self.hlen = [], {}
        for i, j in self.pairs:
            if (i - 1, j + 1) in ps:
                continue
            h = []
            while (i, j) in ps:
                h.append((i, j))
                i, j = i + 1, j - 1
            self.helices.append(h)
            for p in h:
                self.hlen[p] = len(h)

    def add(self, ps, opts):
        q = len(self.positions)
        self.positions.append(ps)
        self.options.append(opts)
        for k, p in enumerate(ps):
            self.where[p] = (q, k)

    def states(self, seq):
        out = np.zeros(len(self.positions), dtype=np.int64)
        for q, ps in enumerate(self.positions):
            word = "".join(seq[p] for p in ps)
            try:
                out[q] = self.options[q].index(word)
            except Exception:
                out[q] = 0
        return out

    def sequence(self, z):
        seq = ["A"] * self.n
        for q, ps in enumerate(self.positions):
            for p, b in zip(ps, self.options[q][int(z[q])]):
                seq[p] = b
        return "".join(seq)

    def bases(self, z):
        out = np.zeros(self.n, dtype=np.int64)
        for q, ps in enumerate(self.positions):
            for k, p in enumerate(ps):
                out[p] = self.codes[q, int(z[q]), k]
        return out

    def normalize(self, seq):
        return self.sequence(self.states(seq))

    def focus(self, result, radius=2):
        hot = set()
        for i, j in getattr(result, "wrong_pairs", ()) or ():
            for p in (i, j):
                for k in range(max(0, p - radius), min(self.n, p + radius + 1)):
                    hot.add(self.where[k][0])
        return hot


@jit(inline="always")
def factor_energy(f, data, b, par):
    kind, const = data[f, 0], data[f, 9]
    if kind == 0:
        return const
    if kind == 2:
        x, y = 0, 0
        if data[f, 1] >= 0:
            c = 4 * b[data[f, 1]] + b[data[f, 2]]
            x = min(0, par[D3 + 4 * c + b[data[f, 5]]])
        if data[f, 3] >= 0:
            c = 4 * b[data[f, 3]] + b[data[f, 4]]
            y = min(0, par[D5 + 4 * c + b[data[f, 6]]])
        return min(x, y) if data[f, 5] == data[f, 6] else x + y
    c = 4 * b[data[f, 1]] + b[data[f, 2]]
    if kind == 1:
        return par[TAU + c]
    if par[TAU + c] >= BIG:
        return BIG
    if kind == 3:
        return const + par[TAU + c]
    if kind == 4:
        x, y = b[data[f, 3]], b[data[f, 4]]
        e = const + par[MH + (4 * c + x) * 4 + y]
        if data[f, 5] == 4:
            code = 0
            for p in range(data[f, 1], data[f, 2] + 1):
                code = 4 * code + b[p]
            e += par[TETRA + code]
        return e
    r = 4 * b[data[f, 3]] + b[data[f, 4]]
    if par[TAU + r] >= BIG:
        return BIG
    if kind == 5:
        return const + par[STACK + 16 * c + r]
    if kind == 6:
        return const + par[TAU + c] + par[TAU + r]
    x, y = b[data[f, 5]], b[data[f, 6]]
    if kind == 7:
        return par[I11 + ((16 * c + r) * 4 + x) * 4 + y]
    z = b[data[f, 7]]
    if kind == 8:
        return par[I21 + (((16 * c + r) * 4 + x) * 4 + y) * 4 + z]
    w = b[data[f, 8]]
    if kind == 9:
        return par[I22 + ((((16 * c + r) * 4 + x) * 4 + y) * 4 + z) * 4 + w]
    return (const + par[MI + (4 * c + x) * 4 + y]
            + par[MI + (4 * r + z) * 4 + w])


class Energy:
    def __init__(self, model):
        self.p = model.vienna185_params()
        self.par = np.full(PARAM_SIZE, BIG, dtype=np.int64)
        for word in PAIRS:
            self.par[TAU + self.pcode(word)] = (
                0 if word in ("GC", "CG") else self.integer(self.p["terminal_au"]))
        for name, offset, pd, bd in (
            ("stack", STACK, 2, 0),
            ("mismatch_hairpin", MH, 1, 2),
            ("mismatch_interior", MI, 1, 2),
            ("int11", I11, 2, 2),
            ("int21", I21, 2, 3),
            ("int22", I22, 2, 4),
            ("dangle5", D5, 1, 1),
            ("dangle3", D3, 1, 1),
        ):
            for key, value in self.p[name].items():
                key, index = tuple(key), 0
                for x in key[:pd]:
                    index = 16 * index + self.pcode(x)
                for x in key[pd:pd + bd]:
                    index = 4 * index + BASES.index(x)
                self.par[offset + index] = self.integer(value)
        self.par[TETRA:TETRA + 4096] = 0
        for word, value in self.p.get("tetraloops", {}).items():
            if len(word) == 6:
                k = 0
                for b in word:
                    k = 4 * k + BASES.index(b)
                self.par[TETRA + k] = self.integer(value)

    @staticmethod
    def integer(x):
        return int(round(100.0 * float(x)))

    @staticmethod
    def pcode(word):
        return 4 * BASES.index(word[0]) + BASES.index(word[1])

    def size_energy(self, name, n):
        tab = self.p[name]
        if n <= 30:
            return self.integer(tab[n])
        x = float(tab[30]) + float(self.p["loop_extrapolation"]) * math.log(n / 30.0)
        return int(100.0 * x + 1e-7)

    def encode(self, d):
        row = np.full(10, -1, dtype=np.int64)
        row[9] = 0
        support = set()

        def put(k, ps):
            for h, p in enumerate(ps):
                row[k + h] = p
                if p >= 0:
                    support.add(p)

        kind = d[0]
        if kind == "multi_constant":
            ml = self.p["multiloop"]
            row[0] = 0
            row[9] = (self.integer(ml["closing"])
                      + d[1] * self.integer(ml["per_branch"])
                      + d[2] * self.integer(ml["per_unpaired"]))
        elif kind == "terminal":
            row[0] = 1
            put(1, d[1])
        elif kind == "gap":
            row[0] = 2
            _, left, right, a, z = d
            if left is not None:
                put(1, left)
                support.add(a)
            if right is not None:
                put(3, right)
                support.add(z)
            row[5], row[6] = a, z
        else:
            _, outer, inner = d
            i, j = outer
            put(1, (i, j))
            if inner is None:
                n = j - i - 1
                if n < 3:
                    raise ValueError("Short hairpin")
                row[9] = self.size_energy("hairpin", n)
                if n == 3:
                    row[0] = 3
                else:
                    row[0] = 4
                    put(3, (i + 1, j - 1))
                    row[5] = n
                    if n == 4:
                        support.update(range(i + 1, j))
            else:
                p, q = inner
                a, b = p - i - 1, j - q - 1
                put(3, (q, p))
                if a == b == 0:
                    row[0] = 5
                elif a == 0 or b == 0:
                    row[9] = self.size_energy("bulge", a + b)
                    row[0] = 5 if a + b == 1 else 6
                elif a == b == 1:
                    row[0] = 7
                    put(5, (i + 1, j - 1))
                elif a == 1 and b == 2:
                    row[0] = 8
                    put(5, (i + 1, q + 1, j - 1))
                elif a == 2 and b == 1:
                    row[0] = 8
                    put(1, (q, p))
                    put(3, (i, j))
                    put(5, (q + 1, i + 1, p - 1))
                elif a == b == 2:
                    row[0] = 9
                    put(5, (i + 1, p - 1, q + 1, j - 1))
                else:
                    row[0] = 10
                    ni = self.p["ninio"]
                    row[9] = (
                        self.size_energy("interior", a + b)
                        + min(self.integer(ni["max"]),
                              self.integer(ni["per_nt"]) * abs(a - b)))
                    put(5, (i + 1, j - 1, q + 1, p - 1))
        return row, tuple(sorted(support))


@jit(inline="always")
def positive_loss(g):
    if g <= 0:
        return 0.0
    x = .01 * g
    return 2.0 * x + x * x


@jit(inline="always")
def loss(g):
    if g > 0:
        return positive_loss(g)
    # Safety margins must not collectively outweigh a small real violation.
    return .00015 * max(-.2, .01 * g)


@jit(nogil=True)
def anneal(start, sizes, pos, codes, data, par, fp, fu, vp, vf,
           fcptr, fcid, fccoef, cp, cu, tc, weights,
           unary, active, steps, seed, target_weight, temp_hi, temp_lo):
    np.random.seed(seed)
    state = start.copy()
    nu, nf, nc = len(state), len(data), len(weights)
    n = 0
    for u in range(nu):
        for k in range(2):
            n = max(n, pos[u, k] + 1)
    b = np.zeros(n, dtype=np.int64)
    mutable = np.empty(nu, dtype=np.int64)
    nm, objective = 0, 0.0
    for u in range(nu):
        for k in range(2):
            if pos[u, k] >= 0:
                b[pos[u, k]] = codes[u, state[u], k]
        objective += unary[u, state[u]]
        if active[u] and sizes[u] > 1:
            mutable[nm] = u
            nm += 1
    energies = np.empty(nf, dtype=np.int64)
    gaps = np.zeros(nc, dtype=np.int64)
    et = 0
    for f in range(nf):
        e = factor_energy(f, data, b, par)
        energies[f] = e
        et += tc[f] * e
        for k in range(fcptr[f], fcptr[f + 1]):
            gaps[fcid[k]] += fccoef[k] * e
    objective += .01 * target_weight * et
    penalty = 0.0
    violated = np.empty(nc, dtype=np.int64)
    vwhere = np.full(nc, -1, dtype=np.int64)
    nv = 0
    for c in range(nc):
        objective += weights[c] * loss(gaps[c])
        penalty += weights[c] * positive_loss(gaps[c])
        if gaps[c] > 0:
            violated[nv], vwhere[c] = c, nv
            nv += 1
    best, lex = state.copy(), state.copy()
    best_obj, lex_penalty, lex_obj = objective, penalty, objective
    if nm == 0:
        return best, lex
    fstamp = np.zeros(nf, dtype=np.int64)
    new_energy = np.empty(nf, dtype=np.int64)
    touched_f = np.empty(nf, dtype=np.int64)
    cstamp = np.zeros(nc, dtype=np.int64)
    cdelta = np.zeros(nc, dtype=np.int64)
    touched_c = np.empty(nc, dtype=np.int64)
    changed_u = np.empty(12, dtype=np.int64)
    old_state = np.empty(12, dtype=np.int64)
    temperature = temp_hi
    cooling = math.exp(math.log(temp_lo / temp_hi) / max(1, steps - 1))
    for step in range(steps):
        stamp = step + 1
        chosen = -1
        if nv and np.random.random() < .92:
            chosen = violated[np.random.randint(nv)]
        elif nc and np.random.random() < .3:
            chosen = np.random.randint(nc)
        u = -1
        if chosen >= 0:
            lo, hi = cp[chosen], cp[chosen + 1]
            if hi > lo:
                for attempt in range(12):
                    q = cu[np.random.randint(lo, hi)]
                    if active[q] and sizes[q] > 1:
                        u = q
                        break
        if u < 0:
            u = mutable[np.random.randint(nm)]
        anchor = u
        r = np.random.random()
        patch_size = 1
        if r < .36:
            patch_size = 2
        if r < .16:
            patch_size = 3 + np.random.randint(6)
        nchanged, ntf, unary_delta = 0, 0, 0.0
        for patch in range(patch_size):
            if patch:
                u = -1
                if chosen >= 0 and np.random.random() < .76:
                    lo, hi = cp[chosen], cp[chosen + 1]
                    if hi > lo:
                        u = cu[np.random.randint(lo, hi)]
                else:
                    lo, hi = vp[anchor], vp[anchor + 1]
                    if hi > lo:
                        f = vf[np.random.randint(lo, hi)]
                        lo2, hi2 = fp[f], fp[f + 1]
                        if hi2 > lo2:
                            u = fu[np.random.randint(lo2, hi2)]
                if u < 0:
                    u = mutable[np.random.randint(nm)]
            if not active[u] or sizes[u] <= 1:
                continue
            duplicate = False
            for k in range(nchanged):
                if changed_u[k] == u:
                    duplicate = True
                    break
            if duplicate:
                continue
            old = state[u]
            new = np.random.randint(sizes[u] - 1)
            if new >= old:
                new += 1
            changed_u[nchanged], old_state[nchanged] = u, old
            nchanged += 1
            state[u] = new
            unary_delta += unary[u, new] - unary[u, old]
            for k in range(2):
                if pos[u, k] >= 0:
                    b[pos[u, k]] = codes[u, new, k]
            for k in range(vp[u], vp[u + 1]):
                f = vf[k]
                if fstamp[f] != stamp:
                    fstamp[f] = stamp
                    touched_f[ntf] = f
                    ntf += 1
        ntc, target_delta = 0, 0
        for k in range(ntf):
            f = touched_f[k]
            e = factor_energy(f, data, b, par)
            new_energy[f] = e
            de = e - energies[f]
            target_delta += tc[f] * de
            if de == 0:
                continue
            for j in range(fcptr[f], fcptr[f + 1]):
                c = fcid[j]
                if cstamp[c] != stamp:
                    cstamp[c], cdelta[c] = stamp, 0
                    touched_c[ntc] = c
                    ntc += 1
                cdelta[c] += fccoef[j] * de
        delta = unary_delta + .01 * target_weight * target_delta
        pd = 0.0
        for k in range(ntc):
            c = touched_c[k]
            old, new = gaps[c], gaps[c] + cdelta[c]
            delta += weights[c] * (loss(new) - loss(old))
            pd += weights[c] * (positive_loss(new) - positive_loss(old))
        accept = delta <= 0.0
        if not accept and delta / temperature < 700.0:
            accept = np.random.random() < math.exp(-delta / temperature)
        if accept:
            for k in range(ntf):
                f = touched_f[k]
                energies[f] = new_energy[f]
            for k in range(ntc):
                c = touched_c[k]
                new = gaps[c] + cdelta[c]
                if gaps[c] <= 0 and new > 0:
                    violated[nv], vwhere[c] = c, nv
                    nv += 1
                elif gaps[c] > 0 and new <= 0:
                    at = vwhere[c]
                    nv -= 1
                    replacement = violated[nv]
                    violated[at], vwhere[replacement], vwhere[c] = replacement, at, -1
                gaps[c] = new
            objective += delta
            penalty = max(0.0, penalty + pd)
            if objective < best_obj - 1e-10:
                best_obj, best = objective, state.copy()
            if (penalty < lex_penalty - 1e-8
                    or (abs(penalty - lex_penalty) <= 1e-8
                        and objective < lex_obj - 1e-10)):
                lex_penalty, lex_obj, lex = penalty, objective, state.copy()
        else:
            for k in range(nchanged):
                u, old = changed_u[k], old_state[k]
                state[u] = old
                for j in range(2):
                    if pos[u, j] >= 0:
                        b[pos[u, j]] = codes[u, old, j]
        temperature *= cooling
    return best, lex


@jit(nogil=True)
def screen_states(states, pos, codes, data, par, fcptr, fcid, fccoef, tc, weights):
    n = 0
    for u in range(len(pos)):
        for k in range(2):
            n = max(n, pos[u, k] + 1)
    b = np.zeros(n, dtype=np.int64)
    gaps = np.zeros(len(weights), dtype=np.int64)
    out = np.zeros((len(states), 3), dtype=np.float64)
    for s in range(len(states)):
        for u in range(len(pos)):
            for k in range(2):
                if pos[u, k] >= 0:
                    b[pos[u, k]] = codes[u, states[s, u], k]
        gaps[:] = 0
        et = 0
        for f in range(len(data)):
            e = factor_energy(f, data, b, par)
            et += tc[f] * e
            for k in range(fcptr[f], fcptr[f + 1]):
                gaps[fcid[k]] += fccoef[k] * e
        maximum, total = 0.0, 0.0
        for c in range(len(weights)):
            maximum = max(maximum, .01 * gaps[c])
            total += weights[c] * positive_loss(gaps[c])
        out[s, 0], out[s, 1], out[s, 2] = maximum, total, .01 * et
    return out


@jit(nogil=True)
def factor_table(f, data, par, base, variables, sizes, pos, codes):
    total = 1
    for u in variables:
        total *= sizes[u]
    vals = np.empty(total, dtype=np.int64)
    b = base.copy()
    for index in range(total):
        q = index
        for k in range(len(variables) - 1, -1, -1):
            u = variables[k]
            v = q % sizes[u]
            q //= sizes[u]
            for j in range(2):
                if pos[u, j] >= 0:
                    b[pos[u, j]] = codes[u, v, j]
        vals[index] = factor_energy(f, data, b, par)
    return vals


@jit(nogil=True)
def joint_enumeration(start, variables, sizes, pos, codes, data, par,
                      vp, vf, fcptr, fcid, fccoef, weights,
                      primary, total, seed, capacity):
    """Enumerate a patch, ranking against every learned cut, not just one cut."""
    np.random.seed(seed)
    nu, nv, nc, nf = len(start), len(variables), len(weights), len(data)
    hmax = nv
    kept = np.empty((hmax + 1, capacity, nu), dtype=np.int64)
    scores = np.full((hmax + 1, capacity), 1e100, dtype=np.float64)
    counts = np.zeros(hmax + 1, dtype=np.int64)
    state = start.copy()
    for k in range(nv):
        state[variables[k]] = 0
    n = 0
    for u in range(nu):
        for k in range(2):
            n = max(n, pos[u, k] + 1)
    b = np.zeros(n, dtype=np.int64)
    for u in range(nu):
        for k in range(2):
            if pos[u, k] >= 0:
                b[pos[u, k]] = codes[u, state[u], k]
    energies = np.empty(nf, dtype=np.int64)
    gaps = np.zeros(nc, dtype=np.int64)
    for f in range(nf):
        energies[f] = factor_energy(f, data, b, par)
        for j in range(fcptr[f], fcptr[f + 1]):
            gaps[fcid[j]] += fccoef[j] * energies[f]
    objective = 0.0
    for c in range(nc):
        objective += weights[c] * positive_loss(gaps[c])
    direction = np.ones(nv, dtype=np.int64)
    cstamp = np.zeros(nc, dtype=np.int64)
    delta = np.zeros(nc, dtype=np.int64)
    touched = np.empty(nc, dtype=np.int64)
    hamming = 0
    for k in range(nv):
        u = variables[k]
        if state[u] != start[u]:
            hamming += 1
    for index in range(total):
        if hamming > 0 and gaps[primary] <= 0:
            # Tiny randomized tie-breaking preserves neutral, diverse repairs.
            value = max(0.0, objective) + np.random.random() * 1e-7
            count = counts[hamming]
            slot = count
            if count >= capacity:
                slot = 0
                for k in range(1, capacity):
                    if scores[hamming, k] > scores[hamming, slot]:
                        slot = k
            if count < capacity or value < scores[hamming, slot]:
                if count < capacity:
                    counts[hamming] += 1
                scores[hamming, slot] = value
                for u in range(nu):
                    kept[hamming, slot, u] = state[u]
        if index + 1 == total:
            break
        selected, value = -1, -1
        for k in range(nv):
            u = variables[k]
            v = state[u] + direction[k]
            if 0 <= v < sizes[u]:
                selected, value = u, v
                break
            direction[k] = -direction[k]
        if selected < 0:
            break
        old = state[selected]
        if old != start[selected]:
            hamming -= 1
        state[selected] = value
        if value != start[selected]:
            hamming += 1
        for j in range(2):
            if pos[selected, j] >= 0:
                b[pos[selected, j]] = codes[selected, value, j]
        nt = 0
        stamp = index + 1
        for k in range(vp[selected], vp[selected + 1]):
            f = vf[k]
            e = factor_energy(f, data, b, par)
            de = e - energies[f]
            energies[f] = e
            if de == 0:
                continue
            for j in range(fcptr[f], fcptr[f + 1]):
                c = fcid[j]
                if cstamp[c] != stamp:
                    cstamp[c], delta[c] = stamp, 0
                    touched[nt] = c
                    nt += 1
                delta[c] += fccoef[j] * de
        for k in range(nt):
            c = touched[k]
            old_gap, new_gap = gaps[c], gaps[c] + delta[c]
            objective += weights[c] * (
                positive_loss(new_gap) - positive_loss(old_gap))
            gaps[c] = new_gap
    return kept, counts, scores


class Cut:
    def __init__(self, terms, support, rival, witness, weight, protected, serial):
        self.terms, self.support = terms, support
        self.rival, self.witness = rival, witness
        self.weight, self.protected, self.serial = float(weight), protected, serial


class Graph:
    def __init__(self, target, model, run, rng, units, energy, local=False):
        self.target, self.model, self.run, self.rng = target, model, run, rng
        self.u, self.energy, self.local = units, energy, local
        self.desc = Counter(descriptors(target))
        self.ids, self.rows, self.supports = {}, [], []
        self.target_counts = {}
        self.cuts, self.by_rival = [], {}
        self.bad, self.signatures = set(), set()
        self.serial, self.packed, self.dirty = 0, None, True
        self._data = None
        self.enum_seen = set()
        for d, count in self.desc.items():
            self.target_counts[self.factor(d)] = count

    def factor(self, descriptor):
        if descriptor in self.ids:
            return self.ids[descriptor]
        row, ps = self.energy.encode(descriptor)
        support = tuple(sorted({self.u.where[p][0] for p in ps}))
        f = len(self.rows)
        self.ids[descriptor] = f
        self.rows.append(row)
        self.supports.append(support)
        self.dirty, self._data = True, None
        return f

    def data(self):
        if self._data is None:
            self._data = np.asarray(self.rows, dtype=np.int64).reshape((-1, 10))
        return self._data

    def add(self, rival, seq, weight=1.0, protected=False):
        if (not rival or rival == self.target or len(rival) != self.u.n
                or rival in self.by_rival or rival in self.bad
                or self.run.remaining() < .5):
            return False
        try:
            pairs, children, _ = tree(rival)
            if any(not children[p] and p[1] - p[0] < 4 for p in pairs):
                self.bad.add(rival)
                return False
            if any(seq[i] + seq[j] not in CANON for i, j in pairs):
                return False
            other = Counter(descriptors(rival))
            diff = dict(self.desc - other)
            for d, count in (other - self.desc).items():
                diff[d] = -count
            terms = {}
            for d, coefficient in diff.items():
                f = self.factor(d)
                terms[f] = terms.get(f, 0) + coefficient
            terms = {f: c for f, c in terms.items() if c}
            signature = tuple(sorted(terms.items()))
            if not terms or signature in self.signatures:
                return False
            exact = (self.model.vienna185_energy(seq, self.target)
                     - self.model.vienna185_energy(seq, rival))
            b, data = self.u.bases(self.u.states(seq)), self.data()
            predicted = sum(c * int(factor_energy(f, data, b, self.energy.par))
                            for f, c in terms.items())
            if not math.isfinite(exact) or abs(exact - .01 * predicted) > .025:
                self.bad.add(rival)
                return False
            support = set()
            for f in terms:
                support.update(self.supports[f])
            self.serial += 1
            cut = Cut(terms, tuple(sorted(support)), rival, seq,
                      weight, protected, self.serial)
            self.cuts.append(cut)
            self.by_rival[rival] = cut
            self.signatures.add(signature)
            self.dirty = True
            return True
        except Exception:
            return False

    def values(self, state):
        b, data = self.u.bases(state), self.data()
        return np.asarray([factor_energy(f, data, b, self.energy.par)
                           for f in range(len(data))], dtype=np.int64)

    def expand(self, hot):
        if not hot:
            return set(range(len(self.u.positions)))
        out = set(hot)
        for f in self.target_counts:
            support = self.supports[f]
            if any(q in hot for q in support):
                out.update(support)
        return out

    def prune(self, seq):
        limit = 190 if self.local else 370
        if len(self.cuts) <= limit + 35:
            return
        vals = self.values(self.u.states(seq))
        ranked = []
        for k, c in enumerate(self.cuts):
            gap = sum(v * int(vals[f]) for f, v in c.terms.items())
            priority = (int(c.protected), int(gap >= -30),
                        int(len(c.support) <= 20),
                        int(c.serial > self.serial - 65),
                        min(0, gap), c.serial)
            ranked.append((priority, k))
        ranked.sort(reverse=True)
        keep = {k for _, k in ranked[:limit]}
        self.cuts = [c for k, c in enumerate(self.cuts) if k in keep]
        self.by_rival = {c.rival: c for c in self.cuts}
        self.signatures = {tuple(sorted(c.terms.items())) for c in self.cuts}
        self.dirty = True

    def pack(self):
        if self.packed is not None and not self.dirty:
            return self.packed
        used = set(self.target_counts)
        for cut in self.cuts:
            used.update(cut.terms)
        ids = sorted(used)
        remap = {f: k for k, f in enumerate(ids)}
        nu = len(self.u.positions)
        data = np.asarray([self.rows[f] for f in ids], dtype=np.int64).reshape((-1, 10))
        fp, fu, per_var = [0], [], [[] for _ in range(nu)]
        for k, f in enumerate(ids):
            for q in self.supports[f]:
                fu.append(q)
                per_var[q].append(k)
            fp.append(len(fu))
        vp, vf = [0], []
        for entries in per_var:
            vf.extend(entries)
            vp.append(len(vf))
        per_factor = [[] for _ in ids]
        cp, cu, weights = [0], [], []
        for k, cut in enumerate(self.cuts):
            for f, coeff in cut.terms.items():
                per_factor[remap[f]].append((k, coeff))
            cu.extend(cut.support)
            cp.append(len(cu))
            weights.append(cut.weight)
        fcptr, fcid, fccoef = [0], [], []
        for entries in per_factor:
            for k, coefficient in entries:
                fcid.append(k)
                fccoef.append(coefficient)
            fcptr.append(len(fcid))
        tc = np.zeros(len(ids), dtype=np.int64)
        for f, count in self.target_counts.items():
            tc[remap[f]] = count

        def ints(x):
            return np.asarray(x, dtype=np.int64)

        self.packed = (
            self.u.sizes, self.u.pos, self.u.codes, data, self.energy.par,
            ints(fp), ints(fu), ints(vp), ints(vf),
            ints(fcptr), ints(fcid), ints(fccoef), ints(cp), ints(cu), tc,
            np.asarray(weights, dtype=np.float64))
        self.dirty = False
        return self.packed

    def screen(self, states):
        p = self.pack()
        return screen_states(np.ascontiguousarray(states, dtype=np.int64),
                             p[1], p[2], p[3], p[4],
                             p[9], p[10], p[11], p[14], p[15])


def localized_rivals(target, structure):
    if not structure or structure == target:
        return []
    tp, sp = set(tree(target)[0]), set(tree(structure)[0])
    common = sorted(tp & sp, key=lambda p: p[1] - p[0])
    groups = defaultdict(list)
    for sign, pairs in ((-1, tp - sp), (1, sp - tp)):
        for i, j in pairs:
            owner = None
            for a, b in common:
                if a < i and j < b:
                    owner = (a, b)
                    break
            groups[owner].append((i, j, sign))
    answer = []
    for changes in groups.values():
        changes.sort()
        clusters, current, end = [], [], -1
        for change in changes:
            if current and change[0] > end:
                clusters.append(current)
                current, end = [], -1
            current.append(change)
            end = max(end, change[1])
        if current:
            clusters.append(current)
        for cluster in clusters:
            chars = list(target)
            for i, j, sign in cluster:
                if sign < 0:
                    chars[i] = chars[j] = "."
            for i, j, sign in cluster:
                if sign > 0:
                    chars[i], chars[j] = "(", ")"
            s = "".join(chars)
            if s != target:
                answer.append(s)
    return list(dict.fromkeys(answer))


def initial_cuts(graph, seq):
    u = graph.u
    ordered = sorted(u.pairs, key=lambda p: (u.hlen[p], p))
    for p in ordered:
        chars = list(graph.target)
        chars[p[0]] = chars[p[1]] = "."
        graph.add("".join(chars), seq, weight=1.6, protected=True)
    for first in ordered:
        if u.hlen[first] > 2:
            continue
        deleted, p = [], first
        for depth in range(4):
            if depth and u.hlen[p] > 3:
                break
            deleted.append(p)
            if depth:
                chars = list(graph.target)
                for i, j in deleted:
                    chars[i] = chars[j] = "."
                graph.add("".join(chars), seq, weight=1.2,
                          protected=(depth == 1))
            children = u.children[p]
            if len(children) != 1:
                break
            p = children[0]


class LocalResult:
    def __init__(self, seq, structure, mfe, et, target, pairset):
        self.seq, self.structure = seq, structure
        self.mfe, self.target_energy = mfe, et
        self.valid, self.violations = True, 0
        self.gap = max(0.0, float(et - mfe))
        actual = set(tree(structure)[0])
        self.missing = tuple(sorted(pairset - actual))
        self.extra = tuple(sorted(actual - pairset))
        self.wrong_pairs = self.missing + self.extra
        self.bp_distance = len(self.wrong_pairs)
        self.solved = structure == target

    @property
    def key(self):
        return not self.solved, self.gap, self.bp_distance


class Pool:
    def __init__(self, target, model, run, rng, units, local=False):
        self.target, self.model, self.run, self.rng = target, model, run, rng
        self.u, self.local = units, local
        self.best, self.elite, self.cache = None, [], {}
        self.pairset = set(units.pairs)
        self.last_gain = time.monotonic()
        self.best_score = float("inf")
        self.archive, self.stamps, self.serial = [], {}, 0

    @staticmethod
    def score(r):
        if r is None:
            return float("inf")
        return (-1e8 if r.solved else
                r.gap + .035 * r.bp_distance + .8 * getattr(r, "violations", 0))

    def anchor(self, randomize=True):
        if not self.elite:
            return self.best
        best = self.score(self.elite[0])
        near = [r for r in self.elite if self.score(r) <= best + .105][:12]
        if randomize and len(near) > 1 and self.rng.random() < .65:
            return self.rng.choice(near)
        return self.elite[0]

    def remember(self, r):
        if r is None:
            return
        self.cache[r.seq] = r
        old = self.best.key if self.best is not None else None
        if self.best is None or r.key < self.best.key:
            self.best = r
        score = self.score(r)
        if score < self.best_score - 1e-8 or (old is not None and self.best.key < old):
            self.best_score = min(self.best_score, score)
            self.last_gain = time.monotonic()
        if not r.valid or not r.structure:
            return
        if r.structure not in self.archive:
            self.archive.append(r.structure)
            self.archive = self.archive[-24:]
        if r.seq in self.stamps:
            return
        self.serial += 1
        self.stamps[r.seq] = self.serial
        self.elite.append(r)
        order = lambda x: (self.score(x), -self.stamps.get(x.seq, 0))
        self.elite.sort(key=order)
        if len(self.elite) > 48:
            ordered = self.elite
            keep = ordered[:12]
            for x in sorted(ordered, key=lambda r: r.key)[:5]:
                if all(x.seq != y.seq for y in keep):
                    keep.append(x)
            for x in sorted(ordered, key=lambda r: (r.bp_distance, r.gap))[:4]:
                if all(x.seq != y.seq for y in keep):
                    keep.append(x)
            for x in ordered[12:]:
                if all(sum(a != b for a, b in zip(x.seq, y.seq))
                       >= max(3, self.u.n // 55) for y in keep):
                    keep.append(x)
                if len(keep) >= 34:
                    break
            self.elite = sorted(keep, key=order)

    def evaluate(self, seq):
        if seq in self.cache:
            return self.cache[seq]
        if self.local:
            structure, mfe = self.model.vienna185_fold(seq)
            et = self.model.vienna185_energy(seq, self.target)
            r = LocalResult(seq, structure, mfe, et, self.target, self.pairset)
        else:
            r = self.model.evaluate(seq)
        self.remember(r)
        return r

    def many(self, seqs):
        out, fresh = [], []
        for seq in dict.fromkeys(seqs):
            if seq in self.cache:
                out.append(self.cache[seq])
            else:
                fresh.append(seq)
        if self.local:
            for seq in fresh:
                if self.run.remaining() < .5:
                    break
                try:
                    out.append(self.evaluate(seq))
                except Exception:
                    pass
        elif fresh and self.run.remaining() > .5:
            try:
                results = list(self.model.evaluate_many(fresh))
                for r in results:
                    self.remember(r)
                out.extend(results)
            except Exception:
                for seq in fresh:
                    if self.run.remaining() < .5:
                        break
                    try:
                        out.append(self.evaluate(seq))
                    except Exception:
                        pass
        return out


def learn(graph, results):
    valid = [r for r in results if r is not None and r.valid
             and r.structure and not r.solved]
    if not valid:
        return
    valid.sort(key=Pool.score)
    selected = valid[:6]
    for r in (min(valid, key=lambda r: r.key),
              min(valid, key=lambda r: (r.bp_distance, r.gap))):
        if all(x.seq != r.seq for x in selected):
            selected.append(r)
    for r in selected:
        if graph.run.remaining() < .6:
            break
        try:
            et = r.target_energy
            if et is None:
                et = graph.model.vienna185_energy(r.seq, graph.target)
            candidates = []
            for rival in localized_rivals(graph.target, r.structure):
                if rival in graph.by_rival or rival in graph.bad:
                    continue
                er = graph.model.vienna185_energy(r.seq, rival)
                if math.isfinite(er) and et - er >= -.2:
                    candidates.append((et - er, rival))
            candidates.sort(reverse=True)
            for _, rival in candidates[:12]:
                graph.add(rival, r.seq, weight=1.1)
            graph.add(r.structure, r.seq, weight=.7 if graph.local else .35)
        except Exception:
            pass
    graph.prune(selected[0].seq)


def seed_sequence(target, model, u, rng, start=None):
    if isinstance(start, str) and len(start) == len(target):
        return u.normalize(start)
    fixed = ["N"] * len(target)
    for p, b in u.locked.items():
        fixed[p] = b
    try:
        ans = model.vienna185_min_energy_sequence(target, fixed="".join(fixed), k=1)
        if ans:
            return u.normalize(ans[0][0])
    except Exception:
        pass
    z = []
    for opts in u.options:
        preferred = [k for k, w in enumerate(opts) if w in ("GC", "CG", "A")]
        z.append(rng.choice(preferred) if preferred else rng.randrange(len(opts)))
    return u.sequence(z)


def select_states(pool, graph, states, count, rng, exploration=1):
    unique, seen = [], set()
    for z in states:
        key = z.tobytes()
        if key not in seen:
            seen.add(key)
            unique.append(z)
    if not unique:
        return []
    vals = graph.screen(unique)
    ranked = sorted(range(len(unique)), key=lambda k: (
        float(vals[k, 0] + .09 * vals[k, 1] + .0000003 * vals[k, 2]),
        rng.random()))
    out, chosen = [], set()

    def take(k):
        s = pool.u.sequence(unique[k])
        if s not in pool.cache and s not in chosen:
            chosen.add(s)
            out.append(s)

    for k in ranked:
        take(k)
        if len(out) >= max(1, count - exploration):
            break
    tail = ranked[:max(25, count * 8)]
    rng.shuffle(tail)
    for k in tail:
        take(k)
        if len(out) >= count:
            break
    return out


def neighborhoods(pool, graph, result, rng, amount=110):
    u = pool.u
    z = u.states(result.seq)
    hot = graph.expand(u.focus(result))
    focus = [q for q in hot if u.sizes[q] > 1]
    if not focus:
        focus = [q for q in range(len(z)) if u.sizes[q] > 1]
    if not focus:
        return []
    rng.shuffle(focus)
    states = []
    for q in focus[:55]:
        for v in range(int(u.sizes[q])):
            if v != z[q]:
                zz = z.copy()
                zz[q] = v
                states.append(zz)
    edges = [graph.supports[f] for f in graph.target_counts
             if len(graph.supports[f]) >= 2
             and any(q in hot for q in graph.supports[f])]
    rng.shuffle(edges)
    for support in edges[:7]:
        mutable = [q for q in support if u.sizes[q] > 1]
        if len(mutable) < 2:
            continue
        a, b = rng.sample(mutable, 2)
        for x in range(int(u.sizes[a])):
            for y in range(int(u.sizes[b])):
                if x == z[a] and y == z[b]:
                    continue
                zz = z.copy()
                zz[a], zz[b] = x, y
                states.append(zz)
    for _ in range(amount):
        zz = z.copy()
        for __ in range(rng.choice((2, 2, 3, 3, 4, 6, 8))):
            q = rng.choice(focus)
            zz[q] = rng.randrange(int(u.sizes[q]))
        states.append(zz)
    if pool.elite and u.pairs:
        for _ in range(7):
            donor = rng.choice(pool.elite[:min(22, len(pool.elite))])
            a, b = rng.choice(u.pairs)
            if b - a <= 150:
                states.append(u.states(result.seq[:a] + donor.seq[a:b + 1]
                                       + result.seq[b + 1:]))
    return states


def anneal_job(graph, result, rng, steps, local=False, diversify=False, freeze=None):
    u = graph.u
    start = u.states(result.seq)
    hot = graph.expand(u.focus(result))
    nu = len(start)
    active = np.ones(nu, dtype=np.int8)
    if local:
        for q in range(nu):
            active[q] = int(q in hot or rng.random() < .02)
    if freeze:
        for q in freeze:
            active[q] = 0
    for q in range(nu):
        if u.sizes[q] <= 1:
            active[q] = 0
        elif diversify and active[q] and rng.random() < (.20 if q in hot else .04):
            start[q] = rng.randrange(int(u.sizes[q]))
    unary = np.zeros((nu, 6), dtype=np.float64)
    trust = rng.choice((.00005, .0002, .0007, .0015))
    if diversify:
        trust *= .15
    for q, opts in enumerate(u.options):
        for v in range(len(opts)):
            unary[q, v] = rng.random() * .00015
            if v != start[q]:
                unary[q, v] += trust * (.25 if q in hot else 1.0)
    return (
        start, *graph.pack(), unary, active, int(steps),
        rng.randrange(1, 2147483647),
        rng.choice((.00001, .00004, .0001)),
        rng.uniform(.22, .8) * (1.4 if diversify else 1.0),
        rng.choice((.00008, .0002, .0005)))


def choose_primary(graph, result, rng):
    direct = set(localized_rivals(graph.target, result.structure))
    direct.add(result.structure)
    vals = graph.values(graph.u.states(result.seq))
    hot = graph.u.focus(result, radius=1)
    ranked = []
    for cut in graph.cuts:
        gap = sum(c * int(vals[f]) for f, c in cut.terms.items())
        overlap = len(hot.intersection(cut.support))
        if gap < -1 or not overlap:
            continue
        product = 1
        for q in cut.support:
            product *= int(graph.u.sizes[q])
            if product > 10000000:
                break
        rank = (int(cut.rival in direct), int(gap > 0),
                int(product <= 1200000),
                gap / math.sqrt(max(1, len(cut.support))), -len(cut.support))
        ranked.append((rank, rng.random(), cut))
    if not ranked:
        return None
    ranked.sort(key=lambda x: (x[0], x[1]), reverse=True)
    if rng.random() < .72:
        return ranked[0][2]
    return rng.choice(ranked[:min(4, len(ranked))])[2]


def exact_repair(pool, graph, result, rng, primary=None, limit=420000):
    if not HAVE_NUMBA or pool.run.remaining() < 1.1:
        return [], primary
    cut = primary or choose_primary(graph, result, rng)
    if cut is None:
        return [], None
    u = pool.u
    variables = [q for q in cut.support if u.sizes[q] > 1]
    if not variables:
        return [], cut
    hot = u.focus(result, radius=1)
    rng.shuffle(variables)
    full_product = 1
    for q in variables:
        full_product *= int(u.sizes[q])
    if full_product > limit:
        variables.sort(key=lambda q: (q not in hot, rng.random()))
        chosen, product = [], 1
        for q in variables:
            if product * int(u.sizes[q]) <= limit:
                chosen.append(q)
                product *= int(u.sizes[q])
        variables = chosen
    else:
        product = full_product
        # Compensating mutations just outside the primary cut can be necessary.
        neighbors = list(graph.expand(set(variables)) - set(variables))
        rng.shuffle(neighbors)
        for q in neighbors:
            if u.sizes[q] > 1 and product * int(u.sizes[q]) <= limit:
                variables.append(q)
                product *= int(u.sizes[q])
                if len(variables) >= len(cut.support) + 2:
                    break
    if not variables:
        return [], cut
    key = (result.seq, cut.rival, tuple(sorted(variables)), graph.serial // 35)
    if key in graph.enum_seen:
        return [], cut
    graph.enum_seen.add(key)
    if len(graph.enum_seen) > 1600:
        graph.enum_seen.clear()
    p = graph.pack()
    primary_index = next((k for k, c in enumerate(graph.cuts) if c is cut), -1)
    if primary_index < 0:
        return [], cut
    kept, counts, scores = joint_enumeration(
        u.states(result.seq), np.asarray(variables, dtype=np.int64),
        p[0], p[1], p[2], p[3], p[4], p[7], p[8],
        p[9], p[10], p[11], p[15],
        primary_index, int(product), rng.randrange(1, 2147483647), 10)
    states, closest = [], []
    for h in range(1, len(counts)):
        for k in range(int(counts[h])):
            z = kept[h, k].copy()
            states.append(z)
            if len(closest) < 2:
                seq = u.sequence(z)
                if seq not in pool.cache:
                    closest.append(seq)
    if not states:
        return [], cut
    answer = select_states(pool, graph, states, 7 if pool.local else 6, rng)
    for seq in closest:
        if seq not in answer:
            answer.append(seq)
    return answer, cut


def cp_repair(graph, result, rng, seconds=1.15, primary=None, whole=False,
              allowed=None, cores=2):
    if cp_model is None or not HAVE_NUMBA or graph.run.remaining() < seconds + .5:
        return None
    started = time.monotonic()
    try:
        u = graph.u
        state, data = u.states(result.seq), graph.data()
        base, values = u.bases(state), graph.values(state)
        mutable = {q for q in range(len(state)) if u.sizes[q] > 1}
        if allowed is not None:
            mutable.intersection_update(allowed)
        primary = primary or choose_primary(graph, result, rng)
        if not mutable or (primary is None and not whole):
            return None
        if whole:
            active = set(mutable)
        else:
            active = mutable.intersection(primary.support)
            if not active:
                return None
            limit = max(len(active), rng.choice((18, 24, 30)))
            for _ in range(2):
                more = list(graph.expand(active).intersection(mutable) - active)
                rng.shuffle(more)
                active.update(more[:max(0, limit - len(active))])
        aset, active = set(active), sorted(active)
        relevant = []
        for c in graph.cuts:
            if not aset.intersection(c.support):
                continue
            gap = sum(v * int(values[f]) for f, v in c.terms.items())
            rank = (int(c is primary), int(gap >= -25),
                    int(len(c.support) <= 22), int(c.protected), gap, c.serial)
            relevant.append((rank, c, gap))
        relevant.sort(key=lambda x: x[0], reverse=True)
        cp = cp_model.CpModel()
        xs = {}
        for q in active:
            xs[q] = cp.NewIntVar(0, int(u.sizes[q]) - 1, "x%d" % q)
            cp.AddHint(xs[q], int(state[q]))
        cache, entries = {}, 0
        failed = set()

        def factor(f):
            nonlocal entries
            if f in cache:
                return cache[f]
            vs = [q for q in graph.supports[f] if q in aset]
            if not vs:
                v = int(values[f])
                cache[f] = (v, v, v, False)
                return cache[f]
            total = 1
            for q in vs:
                total *= int(u.sizes[q])
            if total > 10000 or entries + total > (180000 if whole else 100000):
                failed.add(f)
                raise ValueError("Table budget")
            vals = factor_table(f, data, graph.energy.par, base,
                                np.asarray(vs, dtype=np.int64),
                                u.sizes, u.pos, u.codes)
            entries += total
            lo, hi = int(vals.min()), int(vals.max())
            if lo == hi:
                cache[f] = (lo, lo, hi, False)
                return cache[f]
            strides, stride = [], 1
            for q in reversed(vs):
                strides.append(stride)
                stride *= int(u.sizes[q])
            strides.reverse()
            ix = cp.NewIntVar(0, total - 1, "i%d" % f)
            cp.Add(ix == sum(xs[q] * s for q, s in zip(vs, strides)))
            ev = cp.NewIntVar(lo, hi, "e%d" % f)
            cp.AddElement(ix, vals.tolist(), ev)
            cp.AddHint(ev, int(values[f]))
            cache[f] = (ev, lo, hi, True)
            return cache[f]

        objective, count = [], 0
        primary_added = primary is None
        for _, cut, old_gap in relevant[:140 if whole else 90]:
            if time.monotonic() - started > seconds * .52:
                break
            if any(f in failed for f in cut.terms):
                continue
            expr, upper, varying = [], 0, False
            try:
                for f, coeff in cut.terms.items():
                    ev, lo, hi, changed = factor(f)
                    expr.append(coeff * ev)
                    upper += coeff * (hi if coeff > 0 else lo)
                    varying = varying or changed
            except Exception:
                continue
            if not varying:
                continue
            expression = sum(expr)
            # Preserve satisfied local constraints, but do not make an unrelated,
            # presently violated cut a hard infeasibility.
            hard = (cut is primary
                    or (old_gap <= 0 and len(cut.support) <= 26))
            if hard:
                cp.Add(expression <= 0)
                if cut is primary:
                    primary_added = True
            elif upper > 0:
                slack = cp.NewIntVar(0, max(0, upper), "s%d" % count)
                cp.Add(expression <= slack)
                objective.append(max(2, int(24 * cut.weight)) * slack)
            count += 1
        if not count or not primary_added:
            return None
        # Exact pair-count (GC/GU/AU min/max) & CONSECUTIVE_* linear constraints
        rinfo = _qu.extract_rules(graph.model, graph.target, u.pairs)
        q_penalties = []
        if rinfo["constrained"]:
            active_pair_exprs = {}
            base_pos_vars = {}
            for q in active:
                ps = u.positions[q]
                opts = list(u.options[q])
                if len(ps) == 2:
                    active_pair_exprs[(min(ps[0], ps[1]), max(ps[0], ps[1]))] = (xs[q], opts)
                if rinfo["has_consec"]:
                    for k_pos, pos_idx in enumerate(ps):
                        vals_b = [_qu.BINDEX[w[k_pos]] for w in opts]
                        if len(set(vals_b)) == 1:
                            continue
                        if len(ps) == 1 and vals_b == [0, 1, 2, 3]:
                            base_pos_vars[pos_idx] = xs[q]
                        else:
                            bv = cp.NewIntVar(0, 3, "bp%d" % pos_idx)
                            cp.AddElement(xs[q], vals_b, bv)
                            base_pos_vars[pos_idx] = bv
            q_penalties = _qu.add_cpsat_quota_constraints(
                cp, cp, rinfo, result.seq, active_pair_exprs, base_pos_vars,
                penalty_weight=50000,
            )
        for q in active:
            cost = [rng.randrange(0, 4) + (rng.choice((1, 3, 6))
                    if v != int(state[q]) else 0)
                    for v in range(int(u.sizes[q]))]
            cv = cp.NewIntVar(min(cost), max(cost), "u%d" % q)
            cp.AddElement(xs[q], cost, cv)
            objective.append(cv)
        cp.Minimize(sum(objective) + sum(q_penalties))
        available = seconds - (time.monotonic() - started)
        if available < .08:
            return None
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = min(
            available, max(.05, graph.run.remaining() - .5))
        solver.parameters.num_search_workers = max(1, min(2, cores))
        solver.parameters.random_seed = rng.randrange(1, 2147483647)
        status = solver.Solve(cp)
        if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return None
        z = state.copy()
        for q in active:
            z[q] = solver.Value(xs[q])
        return u.sequence(z)
    except Exception:
        return None


def module_tasks(u):
    hard = {}
    for p in reversed(u.pairs):
        children = u.children[p]
        value = int(u.hlen[p] == 1)
        if len(children) == 1:
            q = children[0]
            a, b = q[0] - p[0] - 1, p[1] - q[1] - 1
            if a + b and min(u.hlen[p], u.hlen[q]) <= 2:
                value += 1
        hard[p] = value + sum(hard[q] for q in children)
    candidates = []
    for p in u.pairs:
        a, b = p
        parent = u.parent[p]
        if (14 <= b - a + 1 <= 125 and hard[p] >= 1
                and (parent is None or parent[1] - parent[0] + 1 > 125
                     or len(u.children[parent]) > 1)):
            candidates.append(p)
    repeated = defaultdict(list)
    for a, b in u.pairs:
        if 14 <= b - a + 1 <= 90 and hard[(a, b)] >= 2:
            repeated[u.target[a:b + 1]].append((a, b))
    groups = sorted([v for v in repeated.values() if len(v) > 1],
                    key=lambda v: v[0][1] - v[0][0], reverse=True)
    selected = []
    for group in groups:
        a, b = group[0]
        if any(any(c <= a and b <= d for c, d in old) for old in selected):
            continue
        selected.append(group)
        candidates.extend(group)
        if len(selected) >= 2:
            break
    grouped = {}
    for a, b in candidates:
        pattern = u.target[a:b + 1]
        locks = tuple(sorted((p - a, v) for p, v in u.locked.items() if a <= p <= b))
        key = pattern, locks
        if key not in grouped:
            grouped[key] = {"key": key, "occurrences": [], "hard": hard[(a, b)]}
        if (a, b) not in grouped[key]["occurrences"]:
            grouped[key]["occurrences"].append((a, b))
        grouped[key]["hard"] = max(grouped[key]["hard"], hard[(a, b)])
    tasks = sorted(grouped.values(), key=lambda t: (
        -(t["hard"] + 2 * (len(t["occurrences"]) - 1)), -len(t["key"][0])))[:7]
    return sorted(tasks, key=lambda t: len(t["key"][0]))


def diverse_words(pool, graph, words, rng, deadline):
    words = list(dict.fromkeys(words))
    if not words:
        return words
    walkers = list(words)
    attempts = 0
    while (time.monotonic() < deadline and pool.run.remaining() > .8
           and len(words) < 14 and attempts < 1700):
        states = []
        for _ in range(18):
            attempts += 1
            parent = rng.choice(walkers[-24:])
            z = pool.u.states(parent)
            if attempts <= 12:
                for helix in pool.u.helices:
                    if rng.random() < .45:
                        for i, j in helix:
                            q = pool.u.where[i][0]
                            word = pool.u.options[q][int(z[q])]
                            alt = word.translate(str.maketrans("ACGU", "UGCA"))
                            if alt in pool.u.options[q]:
                                z[q] = pool.u.options[q].index(alt)
            else:
                for __ in range(rng.choice((1, 1, 2, 2, 3, 4, 6))):
                    q = rng.randrange(len(z))
                    z[q] = rng.randrange(int(pool.u.sizes[q]))
            states.append(z)
        chosen = select_states(pool, graph, states, 10, rng, exploration=2)
        if not chosen:
            continue
        results = pool.many(chosen)
        learn(graph, results)
        for r in results:
            if r.solved:
                walkers.append(r.seq)
                if all(sum(a != b for a, b in zip(r.seq, w)) >= 3 for w in words):
                    words.append(r.seq)
                    if len(words) >= 14:
                        break
    return words[:14]


def export_cuts(graph, seq, limit=65):
    try:
        vals = graph.values(graph.u.states(seq))
        ranked = []
        for c in graph.cuts:
            if len(c.support) > 28:
                continue
            gap = sum(v * int(vals[f]) for f, v in c.terms.items())
            ranked.append(((int(gap >= -50), -len(c.support),
                            c.serial), c))
        ranked.sort(key=lambda x: x[0], reverse=True)
        return [(c.rival, c.witness) for _, c in ranked[:limit]]
    except Exception:
        return []


def solve_piece(target, model, run, rng, energy, locked, start, seconds, cores):
    deadline = time.monotonic() + min(seconds, max(0.0, run.remaining() - 1))
    u = Units(target, locked)
    pool = Pool(target, model, run, rng, u, local=True)
    cur = pool.evaluate(seed_sequence(target, model, u, rng, start))
    graph = Graph(target, model, run, rng, u, energy, local=True)
    initial_cuts(graph, cur.seq)
    learn(graph, [cur])
    last_cp, last_inverse = time.monotonic(), time.monotonic()
    iteration = 0
    steps = min(24000, max(6500, 250 * len(u.positions)))
    if not cur.solved and deadline - time.monotonic() > 2:
        seq = cp_repair(graph, cur, rng, seconds=1.3, whole=True, cores=cores)
        if seq:
            r = pool.evaluate(seq)
            learn(graph, [r])
    while (not pool.best.solved and time.monotonic() < deadline
           and run.remaining() > 1):
        iteration += 1
        parent = pool.anchor()
        if iteration % 4 == 0 and cur is not None:
            parent = cur
        forced = []
        primary = None
        if parent.bp_distance <= 16 and iteration % 2 == 0:
            seqs, primary = exact_repair(pool, graph, parent, rng, limit=330000)
            forced.extend(seqs)
        if HAVE_NUMBA:
            for z in anneal(*anneal_job(
                    graph, parent, rng, steps,
                    local=(iteration % 3 == 0), diversify=(iteration % 4 == 0))):
                forced.append(u.sequence(z))
        states = neighborhoods(pool, graph, parent, rng, amount=80)
        chosen = select_states(pool, graph, states, 10, rng)
        now = time.monotonic()
        if (now - last_cp > 5 and deadline - now > 1.4
                and cp_model is not None):
            seq = cp_repair(graph, parent, rng, seconds=1.15,
                            primary=primary, whole=(iteration % 4 == 0), cores=cores)
            if seq:
                forced.insert(0, seq)
            last_cp = time.monotonic()
        results = pool.many(forced + chosen)
        learn(graph, results)
        if results:
            nxt = min(results, key=pool.score)
            if pool.score(nxt) <= pool.score(cur) + .25:
                cur = nxt
        now = time.monotonic()
        if (not pool.best.solved and now - pool.last_gain > 4
                and now - last_inverse > 8 and deadline - now > 3
                and len(target) <= 115):
            try:
                ans = model.vienna185_inverse_fold(
                    pool.anchor().seq, target, max_seconds=2.2,
                    locked=tuple(locked), seed=rng.randrange(1, 2147483647))
                if ans.get("sequence"):
                    r = pool.evaluate(u.normalize(ans["sequence"]))
                    learn(graph, [r])
            except Exception:
                pass
            last_inverse = time.monotonic()
    solved = [r.seq for r in pool.elite if r.solved]
    if pool.best.solved:
        solved.insert(0, pool.best.seq)
    if solved:
        words = diverse_words(
            pool, graph, solved, rng,
            min(deadline + .5, time.monotonic() + 2.0))
        return words, True, export_cuts(graph, words[0])
    anchor = pool.anchor()
    return [anchor.seq], False, export_cuts(graph, anchor.seq)


def build_modules(target, model, run, rng, u, energy, cores):
    tasks = module_tasks(u)
    if not tasks or run.remaining() < 20:
        return []
    deadline = time.monotonic() + min(145.0, .19 * run.remaining())
    modules = []
    for index, task in enumerate(tasks):
        left = deadline - time.monotonic()
        if left < 2 or run.remaining() < 7:
            break
        pattern, lock_items = task["key"]
        locks = dict(lock_items)
        a, b = task["occurrences"][0]
        local_u = Units(pattern, locks)
        start = seed_sequence(pattern, model, local_u, rng)
        inside = sorted([m for m in modules
                         if a <= m["a"] and m["b"] <= b
                         and (m["a"], m["b"]) != (a, b)],
                        key=lambda m: m["b"] - m["a"])
        for child in inside:
            c, d = child["a"] - a, child["b"] - a
            start = start[:c] + rng.choice(child["seqs"]) + start[d + 1:]
        allocation = min(29.0, max(3.0, left / max(1, len(tasks) - index)))
        try:
            words, solved, cuts = solve_piece(
                pattern, model, run, rng, energy, locks,
                local_u.normalize(start), allocation, cores)
            for a, b in task["occurrences"]:
                modules.append({"a": a, "b": b, "pattern": pattern,
                                "key": task["key"], "seqs": list(words),
                                "solved": solved, "cuts": cuts,
                                "last_refresh": 0.0})
            run.log("module length=%d copies=%d solved=%s variants=%d" %
                    (len(pattern), len(task["occurrences"]), solved, len(words)))
        except Exception:
            pass
    return modules


def add_module_cuts(graph, modules, seed):
    for m in modules:
        a, b = m["a"], m["b"]
        for rival, witness in m.get("cuts", ()):
            if graph.run.remaining() < 2:
                return
            full_rival = graph.target[:a] + rival + graph.target[b + 1:]
            full_witness = seed[:a] + witness + seed[b + 1:]
            graph.add(full_rival, full_witness, weight=1.05)


def initial_population(pool, seed, modules, rng):
    u = pool.u
    ordered = sorted(modules, key=lambda m: m["b"] - m["a"])
    seqs = [seed]
    rinfo = _qu.extract_rules(pool.model, pool.target, u.pairs)
    for es in (getattr(pool.model, "extra_starts", None) or [])[:6]:
        if isinstance(es, str) and len(es) == u.n:
            ns = u.normalize(es)
            if ns not in seqs:
                seqs.append(ns)
    if rinfo["constrained"]:
        for s in list(seqs):
            _, _, _, tot = _qu.counts_and_shortfall(s, rinfo)
            if tot > 0:
                rs = _qu.repair_seq_quota(s, rinfo, rng)
                if rs not in seqs:
                    seqs.append(rs)
    for attempt in range(min(22, 6 + 2 * len(modules))):
        seq = seed
        covered = set()
        for m in ordered:
            a, b = m["a"], m["b"]
            seq = seq[:a] + rng.choice(m["seqs"]) + seq[b + 1:]
            covered.update(range(a, b + 1))
        z = u.states(seq)
        if attempt >= 5:
            for helix in u.helices:
                if len(helix) < 4:
                    continue
                for i, j in helix[1:-1]:
                    q = u.where[i][0]
                    if i in covered or j in covered or rng.random() > .7:
                        continue
                    opts = [k for k, word in enumerate(u.options[q])
                            if word in ("GC", "CG")]
                    if opts:
                        z[q] = rng.choice(opts)
        seqs.append(u.sequence(z))
    return pool.many(seqs)


def harvest_modules(modules, results):
    for r in results:
        if r is None or not r.valid or not r.structure:
            continue
        for m in modules:
            a, b = m["a"], m["b"]
            if r.structure[a:b + 1] != m["pattern"]:
                continue
            word = r.seq[a:b + 1]
            if word in m["seqs"]:
                continue
            m["solved"] = True
            m["seqs"].append(word)
            if len(m["seqs"]) > 24:
                # Keep several initial witnesses as well as recent contextual variants.
                m["seqs"] = m["seqs"][:5] + m["seqs"][-19:]


def stable_core(u, modules, result):
    frozen = set()
    if not result or not result.structure:
        return frozen
    hot = u.focus(result, radius=1)
    for m in modules:
        a, b = m["a"], m["b"]
        if (not m["solved"]
                or result.structure[a:b + 1] != m["pattern"]):
            continue
        for q, ps in enumerate(u.positions):
            if q not in hot and all(a + 1 <= p <= b - 1 for p in ps):
                frozen.add(q)
    return frozen


def module_candidates(pool, graph, parent, modules, rng, count=4):
    ranked = []
    for m in modules:
        a, b = m["a"], m["b"]
        bad = sum(a <= i <= b or a <= j <= b for i, j in parent.wrong_pairs)
        rank = (int(bad > 0), bad / math.sqrt(b - a + 1), rng.random())
        ranked.append((rank, m))
    ranked.sort(key=lambda x: x[0], reverse=True)
    states, forced = [], []
    for _, m in ranked[:3]:
        a, b = m["a"], m["b"]
        words = list(m["seqs"])
        rng.shuffle(words)
        for word in words:
            seq = pool.u.normalize(parent.seq[:a] + word + parent.seq[b + 1:])
            if seq not in pool.cache:
                states.append(pool.u.states(seq))
        if states and len(forced) == 0 and m["solved"]:
            # One unscreened block replacement prevents a learned-cut surrogate
            # from permanently excluding a contextual repair.
            for word in words[:4]:
                seq = pool.u.normalize(parent.seq[:a] + word + parent.seq[b + 1:])
                if seq not in pool.cache:
                    forced.append(seq)
                    break
    selected = select_states(pool, graph, states, count, rng, exploration=1)
    return list(dict.fromkeys(selected + forced))


def refresh_module(pool, graph, modules, energy, rng, cores, seconds=5.0):
    cur = pool.anchor(False)
    ranked = []
    now = time.monotonic()
    for m in modules:
        if now - m.get("last_refresh", 0) < 45:
            continue
        a, b = m["a"], m["b"]
        wrong = sum(a <= i < j <= b for i, j in cur.wrong_pairs)
        if wrong:
            ranked.append((wrong / math.sqrt(b - a + 1), rng.random(), m))
    if not ranked:
        return []
    ranked.sort(key=lambda x: x[:2], reverse=True)
    m = ranked[0][2]
    a, b = m["a"], m["b"]
    words, solved, cuts = solve_piece(
        m["pattern"], pool.model, pool.run, rng, energy,
        dict(m["key"][1]), cur.seq[a:b + 1], seconds, cores)
    for other in modules:
        if other["key"] == m["key"]:
            other["seqs"] = list(dict.fromkeys(other["seqs"] + words))[-24:]
            other["solved"] = other["solved"] or solved
            other["cuts"] = cuts
            other["last_refresh"] = time.monotonic()
    add_module_cuts(graph, [m], cur.seq)
    return [pool.u.normalize(cur.seq[:a] + word + cur.seq[b + 1:]) for word in words]


def fallback(pool):
    u, rng = pool.u, pool.rng
    while pool.run.remaining() > .8 and pool.best is not None and not pool.best.solved:
        try:
            parent = pool.anchor()
            z = u.states(parent.seq)
            focus = list(u.focus(parent)) or list(range(len(z)))
            proposals = []
            for _ in range(95):
                zz = z.copy()
                for __ in range(rng.choice((1, 1, 2, 2, 3, 5, 8))):
                    q = rng.choice(focus)
                    zz[q] = rng.randrange(int(u.sizes[q]))
                s = u.sequence(zz)
                if s not in pool.cache:
                    proposals.append(s)
            ranked = []
            rivals = pool.archive[-7:]
            for seq in dict.fromkeys(proposals):
                et = pool.model.vienna185_energy(seq, pool.target)
                er = min((pool.model.vienna185_energy(seq, s) for s in rivals),
                         default=float("inf"))
                bound = max(0.0, et - er) if math.isfinite(er) else 0.0
                ranked.append((bound, rng.random(), seq))
            ranked.sort()
            if not ranked:
                break
            pool.many([x[2] for x in ranked[:10]])
        except Exception:
            break
    return pool.best.seq if pool.best is not None else "A" * u.n


def main(target, model, run, rng):
    u = Units(target, dict(getattr(model, "locked", {}) or {}))
    pool = Pool(target, model, run, rng, u)
    rinfo = _qu.extract_rules(model, target, u.pairs)
    run.phase("initialization")
    seed = seed_sequence(target, model, u, rng, getattr(model, "start", None))
    cur = pool.evaluate(seed)
    if cur.solved:
        return cur.seq
    if rinfo["constrained"] and getattr(cur, "violations", 0) > 0:
        rs = _qu.repair_seq_quota(seed, rinfo, rng)
        if rs != seed:
            rc = pool.evaluate(rs)
            if rc.solved:
                return rc.seq
            if pool.score(rc) < pool.score(cur):
                cur = rc
                seed = rs
    try:
        cores = max(1, min(2, int(run.resources().get("n_cores", 1))))
    except Exception:
        cores = 1
    try:
        energy = Energy(model)
        graph = Graph(target, model, run, rng, u, energy)
        run.phase("compile_energy_search")
        if HAVE_NUMBA:
            anneal(*anneal_job(graph, cur, rng, 1))
        graph.screen([u.states(seed)])
    except Exception:
        run.phase("judge_refinement")
        return fallback(pool)

    modules = []
    if HAVE_NUMBA and run.remaining() > 35:
        run.phase("hierarchical_motif_design")
        modules = build_modules(target, model, run, rng, u, energy, cores)
    run.phase("assemble_modules")
    initial = initial_population(pool, seed, modules, rng)
    if pool.best.solved:
        return pool.best.seq
    cur = pool.anchor(False)
    harvest_modules(modules, initial)
    run.phase("local_energy_constraints")
    initial_cuts(graph, cur.seq)
    add_module_cuts(graph, modules, cur.seq)
    learn(graph, initial + [cur])
    graph.prune(cur.seq)

    executor = ThreadPoolExecutor(max_workers=cores) if HAVE_NUMBA else None
    iteration, failures = 0, 0
    steps = min(18000, max(6000, 55 * len(u.positions)))
    last_cp = time.monotonic() - 5
    last_refresh = time.monotonic()
    last_log = time.monotonic()
    last_enum = 0.0
    last_restart = time.monotonic()
    enum_seconds = 0.0

    try:
        while run.remaining() > 1:
            if pool.best.solved:
                return pool.best.seq
            iteration += 1
            now = time.monotonic()
            stalled = now - pool.last_gain
            parent = pool.anchor()
            if iteration % 3 == 0 and cur is not None:
                if pool.score(cur) <= pool.best_score + min(1.0, .15 + .012 * stalled):
                    parent = cur
            if iteration % 13 == 0:
                parent = pool.best
            elif iteration % 7 == 0 and pool.elite:
                parent = rng.choice(pool.elite[:min(22, len(pool.elite))])
            forced, primary = [], None
            try:
                should_enum = (
                    parent.bp_distance <= 5
                    or (parent.bp_distance <= 20 and iteration % 3 == 0)
                    or (stalled > 12 and iteration % 5 == 0))
                if (HAVE_NUMBA and should_enum
                        and now - last_enum > max(.3, min(1.4, enum_seconds * 1.3))
                        and run.remaining() > 2):
                    run.phase("joint_thermodynamic_repair")
                    before = time.monotonic()
                    limit = 800000 if parent.bp_distance <= 6 and stalled > 3 else 310000
                    seqs, primary = exact_repair(
                        pool, graph, parent, rng, limit=limit)
                    forced.extend(seqs)
                    enum_seconds = time.monotonic() - before
                    last_enum = time.monotonic()

                run.phase("screened_neighborhood_search")
                states = neighborhoods(
                    pool, graph, parent, rng,
                    amount=110 if stalled < 10 else 170)
                chosen = select_states(pool, graph, states, 5, rng)
                if modules and (iteration % 3 == 0 or parent.bp_distance <= 10):
                    forced.extend(module_candidates(
                        pool, graph, parent, modules, rng, count=3))

                if HAVE_NUMBA and run.remaining() > 1.4:
                    run.phase("counterexample_annealing")
                    freeze = stable_core(u, modules, parent)
                    jobs = [anneal_job(
                        graph, parent, rng, steps,
                        local=(iteration % 4 != 0),
                        diversify=(stalled > 5 and iteration % 3 == 0),
                        freeze=freeze if iteration % 4 else None)]
                    if cores > 1:
                        second = pool.anchor()
                        if iteration % 4 == 0 and pool.elite:
                            second = rng.choice(pool.elite[:min(20, len(pool.elite))])
                        freeze2 = stable_core(u, modules, second)
                        jobs.append(anneal_job(
                            graph, second, rng, steps,
                            local=(iteration % 3 == 0),
                            diversify=(stalled > 7),
                            freeze=freeze2 if iteration % 3 else None))
                    before = time.monotonic()
                    futures = [executor.submit(anneal, *job) for job in jobs]
                    for future in futures:
                        for z in future.result():
                            seq = u.sequence(z)
                            if seq not in pool.cache:
                                forced.append(seq)
                    duration = max(.005, time.monotonic() - before)
                    steps = int(max(2600, min(45000,
                        steps * max(.65, min(1.3, .065 / duration)))))

                if rinfo["constrained"]:
                    hot_p = list(dict.fromkeys(
                        (min(p_i, u.pt[p_i]), max(p_i, u.pt[p_i]))
                        for p_i in u.focus(parent)
                        if u.pt[p_i] >= 0
                    )) if hasattr(u, "pt") else []
                    if not hot_p:
                        hot_p = [
                            (min(a, b), max(a, b))
                            for pair in (list(getattr(parent, "missing", ())) + list(getattr(parent, "extra", ())))
                            for a, b in (pair,)
                            if (min(a, b), max(a, b)) in rinfo["pair_set"]
                        ]
                    if not hot_p:
                        hot_p = list(rinfo["pairs"])
                    q_sw = _qu.quota_preserving_swaps(parent.seq, rinfo, hot_p, rng, max_out=28)
                    if getattr(parent, "violations", 0) > 0:
                        q_sw.insert(0, _qu.repair_seq_quota(parent.seq, rinfo, rng))
                    forced.extend(q_sw[:12])

                now = time.monotonic()
                cp_stale = 1.5 if rinfo["constrained"] else 5
                cp_cd = (6 if parent.bp_distance <= 10 else 12) if rinfo["constrained"] else (15 if parent.bp_distance <= 10 else 24)
                if (cp_model is not None and stalled > cp_stale
                        and now - last_cp > cp_cd
                        and run.remaining() > 2.8):
                    run.phase("hard_local_repair")
                    primary = primary or choose_primary(graph, parent, rng)
                    seq = cp_repair(
                        graph, parent, rng, seconds=1.6 if rinfo["constrained"] else 1.35,
                        primary=primary, cores=cores)
                    if seq is not None and seq not in pool.cache:
                        forced.insert(0, seq)
                    last_cp = time.monotonic()

                forced = list(dict.fromkeys(forced))
                if len(forced) > 12:
                    keep = forced[:2]
                    compact = select_states(
                        pool, graph, [u.states(s) for s in forced], 9, rng)
                    forced = list(dict.fromkeys(keep + compact))
                seqs = list(dict.fromkeys(forced + chosen))
                if not seqs:
                    z = u.states(parent.seq)
                    hot = list(graph.expand(u.focus(parent)))
                    if not hot:
                        hot = list(range(len(z)))
                    for _ in range(rng.randint(2, 9)):
                        q = rng.choice(hot)
                        z[q] = rng.randrange(int(u.sizes[q]))
                    seqs = [u.sequence(z)]
                if run.remaining() < 1.5:
                    seqs = seqs[:2]
                run.phase("judge_candidates")
                results = pool.many(seqs)
                if pool.best.solved:
                    return pool.best.seq
                harvest_modules(modules, results)
                run.phase("learn_counterexamples")
                learn(graph, results)
                if results:
                    ordered = sorted(results, key=pool.score)
                    nxt = ordered[0]
                    near = [r for r in ordered
                            if pool.score(r) <= pool.score(nxt) + .06]
                    if len(near) > 1:
                        nxt = rng.choice(near)
                    delta = pool.score(nxt) - pool.score(cur)
                    temperature = min(.65, .07 + .009 * stalled)
                    if delta <= 0 or rng.random() < math.exp(-min(700.0, delta / temperature)):
                        cur = nxt
                failures = 0
            except Exception as exc:
                failures += 1
                try:
                    run.log("retry: " + str(exc)[:150])
                except Exception:
                    pass
                if failures >= 4:
                    break

            now = time.monotonic()
            if (modules and now - pool.last_gain > 24
                    and now - last_refresh > 48 and run.remaining() > 10):
                run.phase("contextual_motif_repair")
                try:
                    replacements = refresh_module(
                        pool, graph, modules, energy, rng, cores, seconds=5.0)
                    results = pool.many(replacements)
                    harvest_modules(modules, results)
                    learn(graph, results)
                    if pool.best.solved:
                        return pool.best.seq
                    if results:
                        candidate = min(results, key=pool.score)
                        if pool.score(candidate) <= pool.score(cur) + .5:
                            cur = candidate
                except Exception:
                    pass
                last_refresh = time.monotonic()

            # An independent modular assembly is cheap insurance against a
            # narrow, old elite trapping every subsequent search.
            if (modules and now - pool.last_gain > 55
                    and now - last_restart > 65 and run.remaining() > 8):
                run.phase("diverse_modular_restart")
                try:
                    base = rng.choice(pool.elite[:min(16, len(pool.elite))]).seq
                    proposals = []
                    for _ in range(10):
                        seq = base
                        for m in sorted(modules, key=lambda x: x["b"] - x["a"]):
                            if m["solved"] or rng.random() < .7:
                                a, b = m["a"], m["b"]
                                seq = seq[:a] + rng.choice(m["seqs"]) + seq[b + 1:]
                        z = u.states(seq)
                        frozen = stable_core(u, modules, pool.anchor(False))
                        for h in u.helices:
                            if len(h) >= 4 and rng.random() < .6:
                                for i, j in h[1:-1]:
                                    q = u.where[i][0]
                                    if q not in frozen:
                                        opts = [k for k, w in enumerate(u.options[q])
                                                if w in ("GC", "CG")]
                                        if opts:
                                            z[q] = rng.choice(opts)
                        proposals.append(z)
                    selected = select_states(pool, graph, proposals, 5, rng)
                    results = pool.many(selected)
                    harvest_modules(modules, results)
                    learn(graph, results)
                    if pool.best.solved:
                        return pool.best.seq
                    if results:
                        cur = min(results, key=pool.score)
                except Exception:
                    pass
                last_restart = time.monotonic()

            if time.monotonic() - last_log > 25:
                try:
                    anchor = pool.anchor(False)
                    run.log("gap=%.3f bp=%d anchor_gap=%.3f anchor_bp=%d cuts=%d steps=%d" %
                            (pool.best.gap, pool.best.bp_distance,
                             anchor.gap, anchor.bp_distance, len(graph.cuts), steps))
                except Exception:
                    pass
                last_log = time.monotonic()
    finally:
        if executor is not None:
            executor.shutdown(wait=True)
    if run.remaining() > 1 and not pool.best.solved:
        run.phase("judge_refinement")
        return fallback(pool)
    return pool.best.seq


def design(target, model, run, rng):
    try:
        return main(target, model, run, rng)
    except Exception:
        try:
            best = getattr(run, "best", None)
            if best is not None and getattr(best, "solved", False):
                return best.seq
            u = Units(target, dict(getattr(model, "locked", {}) or {}))
            pool = Pool(target, model, run, rng, u)
            if best is not None and getattr(best, "seq", None):
                pool.remember(best)
            else:
                pool.evaluate(seed_sequence(
                    target, model, u, rng, getattr(model, "start", None)))
            return fallback(pool)
        except Exception:
            try:
                best = getattr(run, "best", None)
                if best is not None and getattr(best, "seq", None):
                    return best.seq
                u = Units(target, dict(getattr(model, "locked", {}) or {}))
                seq = u.sequence([rng.randrange(len(opts)) for opts in u.options])
                try:
                    model.evaluate(seq)
                except Exception:
                    pass
                return seq
            except Exception:
                try:
                    start = getattr(model, "start", None)
                    seq = (start if isinstance(start, str) and len(start) == len(target)
                           else "A" * len(target))
                    try:
                        model.evaluate(seq)
                    except Exception:
                        pass
                    return seq
                except Exception:
                    return ""