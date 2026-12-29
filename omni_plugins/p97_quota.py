"""Tie-aware, adversary-guided RNA inverse folding for ViennaRNA 1.8.5."""

import collections
import heapq
import itertools
import math
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import quota_utils as _qu


_PAIRS = ("GC", "CG", "AU", "UA", "GU", "UG")
_PAIR_WEIGHT = {
    "GC": 4.0, "CG": 4.0, "AU": 1.2,
    "UA": 1.2, "GU": 0.35, "UG": 0.35,
}


class _Designer:
    def __init__(self, target, model, run, rng):
        self.target, self.model, self.run, self.rng = target, model, run, rng
        self.n = len(target)
        self.pt = [-1] * self.n
        stack = []
        for i, c in enumerate(target):
            if c == "(":
                stack.append(i)
            elif c == ")" and stack:
                j = stack.pop()
                self.pt[i], self.pt[j] = j, i

        self.locked = {}
        for p, b in getattr(model, "locked", {}).items():
            try:
                p = int(p)
                b = str(b).upper().replace("T", "U")
                if 0 <= p < self.n and b in "ACGU":
                    self.locked[p] = b
            except Exception:
                pass

        self.units, self.domains = [], []
        self.uid = [-1] * self.n
        for i, j in enumerate(self.pt):
            if 0 <= j < i:
                continue
            positions = (i, j) if j > i else (i,)
            domain = _PAIRS if j > i else tuple("ACGU")
            allowed = tuple(
                v for v in domain
                if all(p not in self.locked or self.locked[p] == b
                       for p, b in zip(positions, v))
            )
            if not allowed:
                allowed = tuple(domain)
            u = len(self.units)
            self.units.append(positions)
            self.domains.append(allowed)
            for p in positions:
                self.uid[p] = u
        self.rinfo = _qu.extract_rules(model, target)
        self.extra_starts = list(getattr(model, "extra_starts", None) or [])

        self.value_indices = [
            {v: k for k, v in enumerate(domain)} for domain in self.domains
        ]
        self.mutable = [u for u, d in enumerate(self.domains) if len(d) > 1]
        self.mutable_set = set(self.mutable)

        self.stems, self.stem_of = [], {}
        for i, j in enumerate(self.pt):
            if j <= i:
                continue
            if i > 0 and j + 1 < self.n and self.pt[i - 1] == j + 1:
                continue
            pairs = []
            a, b = i, j
            while a < b and self.pt[a] == b:
                pairs.append((a, b))
                a, b = a + 1, b - 1
            us = [self.uid[a] for a, b in pairs]
            h = len(self.stems)
            self.stems.append((pairs, us))
            for u in us:
                self.stem_of[u] = h

        self.loops, self.loop_info = [], []
        self.unit_loops = [[] for _ in self.units]
        closings = [None] + [(i, j) for i, j in enumerate(self.pt) if j > i]
        for closing in closings:
            lo, hi = (-1, self.n) if closing is None else closing
            branches, unpaired = [], []
            k = lo + 1
            while k < hi:
                if self.pt[k] > k:
                    branches.append((k, self.pt[k]))
                    k = self.pt[k] + 1
                else:
                    unpaired.append(k)
                    k += 1

            if closing is None:
                kind = "external"
            elif not branches:
                kind = "hairpin"
            elif len(branches) == 1:
                kind = "stack" if not unpaired else "interior"
            else:
                kind = "multi"

            boundary = ([] if closing is None else [closing]) + branches
            relevant = {p for pair in boundary for p in pair}
            ups = set(unpaired)
            if kind == "hairpin":
                if len(unpaired) <= 4:
                    relevant.update(unpaired)
                elif unpaired:
                    relevant.update((unpaired[0], unpaired[-1]))
            elif kind in ("stack", "interior"):
                if len(unpaired) <= 6:
                    relevant.update(unpaired)
                else:
                    for a, b in boundary:
                        relevant.update(p for p in (a - 1, a + 1, b - 1, b + 1)
                                        if p in ups)
            else:
                for a, b in boundary:
                    relevant.update(p for p in (a - 1, a + 1, b - 1, b + 1)
                                    if p in ups)

            group = {self.uid[p] for p in unpaired}
            group.update(self.uid[a] for a, b in boundary)
            energetic = {self.uid[p] for p in relevant}
            li = len(self.loops)
            self.loops.append(tuple(sorted(group)))
            self.loop_info.append(dict(
                kind=kind, closing=closing, branches=branches,
                unpaired=unpaired, energetic=tuple(sorted(energetic))
            ))
            for u in group:
                self.unit_loops[u].append(li)

        self.neighbors = []
        for u, positions in enumerate(self.units):
            ns = set()
            for p in positions:
                for q in range(max(0, p - 2), min(self.n, p + 3)):
                    ns.add(self.uid[q])
            for li in self.unit_loops[u]:
                group = self.loop_info[li]["energetic"]
                if len(group) <= 12:
                    ns.update(group)
            ns.discard(u)
            self.neighbors.append(tuple(v for v in sorted(ns)
                                        if v in self.mutable_set))

        self.deletions = {}
        self.singleton_stems = []
        for h, (pairs, us) in enumerate(self.stems):
            if len(pairs) <= 3:
                chars = list(target)
                for i, j in pairs:
                    chars[i] = chars[j] = "."
                self.deletions[h] = "".join(chars)
            if len(pairs) == 1:
                self.singleton_stems.append(h)

        self.energy_fn = getattr(model, "vienna185_energy", None)
        if self.energy_fn is None:
            self.energy_fn = model.energy
        self.loop_fn = getattr(model, "vienna185_loop_energies", None)

        self.cache = {}
        self.rivals = collections.OrderedDict()
        self.archive = []
        self.near = []
        self.best = self.found = None
        self.repair_counts = collections.Counter()
        self.focus_times = {}
        self.last_focus = -1e30
        self.motif_banks = {}
        self.landscapes = {}
        self.landscape_failures = set()
        self.factor_cache = collections.OrderedDict()
        self.factor_cells = 0
        self.protected = set()
        self.rival_scopes = {}

        self.finish_states = collections.OrderedDict()
        self.last_finish = -1e30
        self.finish_calls = 0

        try:
            self.workers = max(1, int(run.resources().get("n_cores", 1)))
        except Exception:
            self.workers = 1

    def phase(self, name):
        try:
            self.run.phase(name)
        except Exception:
            pass

    def log(self, text):
        try:
            self.run.log(text)
        except Exception:
            pass

    def energy(self, seq, structure):
        try:
            value = float(self.energy_fn(seq, structure))
            return value if math.isfinite(value) else float("inf")
        except Exception:
            return float("inf")

    @staticmethod
    def metric(r):
        try:
            if r.solved:
                return -1e6
            if not r.valid or not math.isfinite(r.gap):
                return 1e12
            return float(r.gap) + 0.025 * min(100, r.bp_distance)
        except Exception:
            return 1e12

    @staticmethod
    def hamming(a, b):
        return sum(x != y for x, y in zip(a, b))

    @staticmethod
    def near_enough(r):
        try:
            return r.valid and (
                (r.bp_distance <= 20 and r.gap <= 1.8)
                or (r.bp_distance <= 6 and r.gap <= 2.8)
                or (r.bp_distance <= 32 and r.gap <= 0.30)
            )
        except Exception:
            return False

    def value(self, seq, u):
        return "".join(seq[p] for p in self.units[u])

    def assign(self, chars, u, value):
        for p, b in zip(self.units[u], value):
            chars[p] = b

    def product_size(self, group):
        size = 1
        for u in group:
            size *= len(self.domains[u])
        return size

    def remember(self, r):
        if r is None:
            return
        fresh = r.seq not in self.cache
        self.cache[r.seq] = r
        if r.solved:
            self.found = r
        if self.best is None or r.key < self.best.key:
            self.best = r

        if r.structure and r.structure != self.target:
            self.rivals[r.structure] = None
            self.rivals.move_to_end(r.structure)
            while len(self.rivals) > 48:
                self.rivals.popitem(last=False)

        if not fresh:
            return

        if self.near_enough(r):
            self.near.append(r)
            if len(self.near) > 48:
                ordered = sorted(self.near, key=self.metric)
                kept = ordered[:8]
                by_bp = sorted(
                    self.near,
                    key=lambda q: (q.bp_distance, q.gap, self.metric(q)))
                for q in by_bp[:6]:
                    if all(q.seq != p.seq for p in kept):
                        kept.append(q)
                structures = {q.structure for q in kept}
                for q in ordered[8:]:
                    if q.structure not in structures:
                        kept.append(q)
                        structures.add(q.structure)
                    elif all(self.hamming(q.seq, p.seq) >= 3 for p in kept):
                        kept.append(q)
                    if len(kept) >= 28:
                        break
                self.near = kept

        if r.valid and math.isfinite(r.gap):
            self.archive.append(r)
            if len(self.archive) > 25:
                ordered = sorted(self.archive, key=self.metric)
                kept = ordered[:2]
                for q in ordered[2:]:
                    if self.metric(q) > self.metric(ordered[0]) + 4.0:
                        continue
                    if all(self.hamming(q.seq, p.seq) >= 5 for p in kept):
                        kept.append(q)
                    if len(kept) >= 16:
                        break
                for q in ordered:
                    if len(kept) >= 7:
                        break
                    if all(q.seq != p.seq for p in kept):
                        kept.append(q)
                self.archive = kept

    def evaluate(self, seqs):
        unique, seen = [], set()
        for seq in seqs:
            if isinstance(seq, str) and len(seq) == self.n and seq not in seen:
                seen.add(seq)
                unique.append(seq)
        missing = [s for s in unique if s not in self.cache]
        if missing and self.run.remaining() > 0.45:
            try:
                for r in self.model.evaluate_many(missing):
                    self.remember(r)
            except Exception:
                for seq in missing:
                    if self.run.remaining() < 0.45 or self.found is not None:
                        break
                    if seq in self.cache:
                        continue
                    try:
                        self.remember(self.model.evaluate(seq))
                    except Exception:
                        pass
        return [self.cache[s] for s in unique if s in self.cache]

    def pick_value(self, u, old=None, uniform=False):
        choices = [v for v in self.domains[u] if v != old]
        if not choices:
            return old if old is not None else self.domains[u][0]
        if uniform:
            return self.rng.choice(choices)
        if len(self.units[u]) == 2:
            weights = [_PAIR_WEIGHT[v] for v in choices]
        else:
            weights = [{"A": 3.5, "C": 1.2, "G": 1.4, "U": 1.0}[v]
                       for v in choices]
        return self.rng.choices(choices, weights=weights, k=1)[0]

    def change(self, chars, u, uniform=False):
        self.assign(chars, u, self.pick_value(u, self.value(chars, u), uniform))

    def random_sequence(self):
        chars = ["A"] * self.n
        for u, positions in enumerate(self.units):
            value = ("A" if len(positions) == 1 and "A" in self.domains[u]
                     else self.pick_value(u))
            self.assign(chars, u, value)
        return "".join(chars)

    def initialize(self):
        self.phase("initialization")
        plain = self.random_sequence()
        candidates = []
        start = getattr(self.model, "start", None)
        if isinstance(start, str) and len(start) == self.n:
            candidates.append(start)
            if self.rinfo["constrained"]:
                candidates.append(_qu.repair_seq_quota(start, self.rinfo, self.rng, energy_fn=lambda s: self.energy(s, self.target)))
        for es in self.extra_starts[:6]:
            if isinstance(es, str) and len(es) == self.n:
                candidates.append(es)
                if self.rinfo["constrained"]:
                    candidates.append(_qu.repair_seq_quota(es, self.rinfo, self.rng, energy_fn=lambda s: self.energy(s, self.target)))

        sensitive = set()
        if self.loop_fn is not None:
            try:
                for term in self.loop_fn(plain, self.target):
                    sensitive.update(term.positions)
            except Exception:
                pass
        if not sensitive:
            for p in range(self.n):
                if self.pt[p] >= 0:
                    sensitive.update(range(max(0, p - 2), min(self.n, p + 3)))

        dp = getattr(self.model, "vienna185_min_energy_sequence", None)
        if dp is not None:
            for attempt in range(4):
                if self.run.remaining() < 3:
                    break
                fixed = ["N"] * self.n
                for u, positions in enumerate(self.units):
                    if len(positions) == 1:
                        p = positions[0]
                        if p not in sensitive:
                            fixed[p] = ("A" if "A" in self.domains[u]
                                        else self.domains[u][0])
                    else:
                        us = self.stems[self.stem_of[u]][1]
                        internal = len(us) >= 4 and u not in (us[0], us[-1])
                        probability = (0.86 if internal else
                                       (0.16 if len(us) >= 4 else 0.07))
                        if self.rng.random() < probability:
                            gc = [v for v in self.domains[u]
                                  if v in ("GC", "CG")]
                            value = self.rng.choice(gc) if gc else self.pick_value(u)
                            for p, b in zip(positions, value):
                                fixed[p] = b
                for p, b in self.locked.items():
                    fixed[p] = b
                try:
                    answers = dp(self.target, fixed="".join(fixed),
                                 k=2 if attempt == 0 else 1)
                    candidates.extend(s for s, e in answers)
                except Exception:
                    pass

        candidates.append(plain)
        if self.rinfo["constrained"]:
            extra_r = []
            for s in candidates[:6]:
                _, _, _, tot = _qu.counts_and_shortfall(s, self.rinfo)
                if tot > 0:
                    extra_r.append(_qu.repair_seq_quota(s, self.rinfo, self.rng, energy_fn=lambda sq: self.energy(sq, self.target)))
            candidates.extend(extra_r[:4])
        results = self.evaluate(candidates)
        if not results:
            return None
        cur = min(results, key=self.metric)
        if self.found is not None or not self.mutable:
            return cur

        inverse = getattr(self.model, "vienna185_inverse_fold", None)
        if inverse is not None and self.run.remaining() > 20:
            self.phase("inverse_bootstrap")
            try:
                answer = inverse(
                    cur.seq, self.target,
                    max_seconds=min(3.0, self.run.remaining() * 0.02),
                    locked=tuple(self.locked), give_up=True,
                    seed=self.rng.getrandbits(31))
                results = self.evaluate([answer.get("sequence")])
                if results:
                    cur = min([cur] + results, key=self.metric)
            except Exception:
                pass
        return cur

    def active_rivals(self, cur):
        et = self.energy(cur.seq, self.target)
        ranked = []
        for structure in self.rivals:
            e = self.energy(cur.seq, structure)
            if math.isfinite(e):
                ranked.append((et - e, structure))
        ranked.sort(reverse=True)

        deleted = []
        for h, structure in self.deletions.items():
            e = self.energy(cur.seq, structure)
            if math.isfinite(e):
                deleted.append((et - e, h, structure))
        deleted.sort(reverse=True)

        structures = []
        if cur.structure and cur.structure != self.target:
            structures.append(cur.structure)
        structures.extend(s for d, s in ranked[:5] if d >= -2.0)
        structures.extend(self.deletions[h] for h in self.singleton_stems)
        structures.extend(s for d, h, s in deleted[:5] if d >= -1.2)
        if len(structures) < 5:
            structures.extend(s for d, s in ranked[:3])
        return tuple(dict.fromkeys(structures))

    def surrogate(self, seq, active, ceiling=float("inf")):
        et = self.energy(seq, self.target)
        if not math.isfinite(et):
            return None
        differences = []
        bound = 0.0
        for structure in active:
            e = self.energy(seq, structure)
            if math.isfinite(e):
                d = et - e
                differences.append(d)
                if d > bound:
                    bound = d
                    if bound > ceiling + 0.10:
                        return None
        soft = sum(math.exp(max(-40.0, min(0.0, (d - bound) / 0.30)))
                   for d in differences)
        return bound + 0.080 * math.log1p(soft) + 0.00003 * et

    def hot_bag(self, cur):
        weights = {u: 0.20 for u in self.mutable}
        wrong = tuple(getattr(cur, "missing", ())) + tuple(
            getattr(cur, "extra", ()))
        for pair in wrong:
            for p in pair:
                if not 0 <= p < self.n:
                    continue
                u = self.uid[p]
                if u in weights:
                    weights[u] += 11
                for q in range(max(0, p - 2), min(self.n, p + 3)):
                    v = self.uid[q]
                    if v in weights:
                        weights[v] += 3
                h = self.stem_of.get(u)
                if h is not None:
                    for v in self.stems[h][1]:
                        if v in weights:
                            weights[v] += 2
                for li in self.unit_loops[u]:
                    group = self.loop_info[li]["energetic"]
                    if len(group) <= 14:
                        for v in group:
                            if v in weights:
                                weights[v] += 1
        bag = []
        for u, weight in weights.items():
            bag.extend([u] * max(1, min(40, int(2 * weight))))
        return bag or self.mutable[:]

    @staticmethod
    def term_signature(term):
        return (str(term.kind), repr(term.closing), repr(term.inner),
                tuple(int(p) for p in term.positions))

    def term_units(self, term):
        return tuple(sorted({self.uid[p] for p in term.positions
                             if 0 <= p < self.n}))

    def rival_scope(self, cur):
        structure = cur.structure
        if not structure or structure == self.target or self.loop_fn is None:
            return ()
        if structure in self.rival_scopes:
            return self.rival_scopes[structure]
        try:
            ta = list(self.loop_fn(cur.seq, self.target))
            tb = list(self.loop_fn(cur.seq, structure))
            sa = {self.term_signature(t) for t in ta}
            sb = {self.term_signature(t) for t in tb}
            scope = set()
            for terms, other in ((ta, sb), (tb, sa)):
                for term in terms:
                    if self.term_signature(term) not in other:
                        scope.update(self.term_units(term))
            group = tuple(sorted(scope.intersection(self.mutable_set)))
            if len(self.rival_scopes) > 192:
                self.rival_scopes.clear()
            self.rival_scopes[structure] = group
            return group
        except Exception:
            return ()

    def _factor(self, structure, term_index, term, group, reference, deadline):
        group = tuple(group)
        group_set = set(group)
        positions = tuple(int(p) for p in term.positions)
        exterior = tuple(p for p in positions if self.uid[p] not in group_set)
        context = "".join(reference[p] for p in exterior)
        key = (self.term_signature(term), group, context)

        item = self.factor_cache.get(key)
        if item is None:
            shape = tuple(len(self.domains[u]) for u in group)
            count = self.product_size(group)
            item = dict(shape=shape, count=count, cursor=0,
                        data=np.empty(count, dtype=np.float64))
            self.factor_cache[key] = item
            self.factor_cells += count
            while len(self.factor_cache) > 2500 or self.factor_cells > 1200000:
                old_key, old = self.factor_cache.popitem(last=False)
                self.factor_cells -= old["count"]
                if old_key == key:
                    break
        else:
            self.factor_cache.move_to_end(key)

        count, cursor = item["count"], item["cursor"]
        if cursor >= count:
            return item["data"].reshape(item["shape"])
        if not group:
            item["data"][0] = float(term.energy)
            item["cursor"] = 1
            return item["data"].reshape(())

        chars = list(reference)
        domains = [self.domains[u] for u in group]
        iterator = itertools.islice(itertools.product(*domains), cursor, None)
        for index, values in enumerate(iterator, cursor):
            if index % 24 == 0 and (
                    time.monotonic() >= deadline or self.run.remaining() < 1):
                item["cursor"] = index
                return None
            for u, value in zip(group, values):
                self.assign(chars, u, value)
            try:
                terms = self.loop_fn("".join(chars), structure)
                if not isinstance(terms, (list, tuple)):
                    terms = list(terms)
                item["data"][index] = float(terms[term_index].energy)
            except Exception:
                item["cursor"] = index
                return None
            item["cursor"] = index + 1
        return item["data"].reshape(item["shape"])

    def _new_landscape(self, cur, h):
        if self.loop_fn is None or h not in self.deletions:
            return None
        rival = self.deletions[h]
        try:
            ta = list(self.loop_fn(cur.seq, self.target))
            tb = list(self.loop_fn(cur.seq, rival))
            sa = {self.term_signature(t) for t in ta}
            sb = {self.term_signature(t) for t in tb}
            changed_a = [k for k, t in enumerate(ta)
                         if self.term_signature(t) not in sb]
            changed_b = [k for k, t in enumerate(tb)
                         if self.term_signature(t) not in sa]

            scope = set()
            for terms, indices in ((ta, changed_a), (tb, changed_b)):
                for k in indices:
                    scope.update(self.term_units(terms[k]))
            group = tuple(sorted(scope.intersection(self.mutable_set)))
            count = self.product_size(group)
            if not group or len(group) > 12 or count > 262144:
                return None

            group_set = set(group)
            descriptors, target_descriptors = [], []
            boundary = set()
            changed_a = set(changed_a)
            for k, term in enumerate(ta):
                sub = tuple(u for u in self.term_units(term) if u in group_set)
                dc = 1.0 if k in changed_a else 0.0
                ec = 1.0 if sub else 0.0
                if dc or ec:
                    descriptor = (self.target, k, term, sub, dc, ec)
                    descriptors.append(descriptor)
                    if ec:
                        target_descriptors.append(descriptor)
                        boundary.update(p for p in term.positions
                                        if self.uid[p] not in group_set)
            for k in changed_b:
                term = tb[k]
                sub = tuple(u for u in self.term_units(term) if u in group_set)
                descriptors.append((rival, k, term, sub, -1.0, 0.0))

            shape = tuple(len(self.domains[u]) for u in group)
            factor_work = sum(self.product_size(d[3]) for d in descriptors)
            method = ("factor" if factor_work <= max(512, 0.20 * count)
                      or (count > 65536 and factor_work <= 16000)
                      else "direct")
            if method == "direct" and count > 65536:
                return None

            codes = np.indices(shape, dtype=np.int8).reshape(
                len(group), count).T.copy()
            boundary = tuple(sorted(boundary))
            landscape = dict(
                h=h, rival=rival, group=group, shape=shape, count=count,
                codes=codes, method=method, reference=cur.seq,
                descriptors=descriptors, target_descriptors=target_descriptors,
                boundary=boundary,
                context="".join(cur.seq[p] for p in boundary),
                d=np.zeros(count, dtype=np.float64),
                et=np.zeros(count, dtype=np.float64),
                progress=0, complete=False, feasible=None,
                minimum=float("inf")
            )
            self.landscapes[h] = landscape
            return landscape
        except Exception:
            return None

    def _broadcast_factor(self, factor, sub, landscape):
        axes = set(sub)
        shape = tuple(len(self.domains[u]) if u in axes else 1
                      for u in landscape["group"])
        return factor.reshape(shape)

    def landscape_for(self, cur, h, deadline):
        if h in self.landscape_failures:
            return None
        landscape = self.landscapes.get(h)
        if landscape is None:
            landscape = self._new_landscape(cur, h)
            if landscape is None:
                self.landscape_failures.add(h)
                return None
        if landscape["complete"]:
            return landscape

        shape = landscape["shape"]
        reference = landscape["reference"]
        if landscape["method"] == "factor":
            descriptors = landscape["descriptors"]
            while landscape["progress"] < len(descriptors):
                if time.monotonic() >= deadline:
                    return None
                structure, k, term, sub, dc, ec = descriptors[
                    landscape["progress"]]
                factor = self._factor(
                    structure, k, term, sub, reference, deadline)
                if factor is None:
                    return None
                expanded = self._broadcast_factor(factor, sub, landscape)
                if dc:
                    landscape["d"].reshape(shape)[:] += dc * expanded
                if ec:
                    landscape["et"].reshape(shape)[:] += ec * expanded
                landscape["progress"] += 1
        else:
            chars = list(reference)
            codes = landscape["codes"]
            for index in range(landscape["progress"], landscape["count"]):
                if index % 48 == 0 and (
                        time.monotonic() >= deadline or self.run.remaining() < 1):
                    landscape["progress"] = index
                    return None
                for axis, u in enumerate(landscape["group"]):
                    self.assign(chars, u, self.domains[u][int(codes[index, axis])])
                seq = "".join(chars)
                et = self.energy(seq, self.target)
                er = self.energy(seq, landscape["rival"])
                landscape["d"][index] = et - er
                landscape["et"][index] = et
                landscape["progress"] = index + 1

        landscape["d"] = np.round(landscape["d"], 2)
        landscape["complete"] = True
        landscape["minimum"] = float(np.min(landscape["d"]))
        landscape["feasible"] = np.flatnonzero(landscape["d"] <= 0.005)
        self.log("Cached motif: stem=%d variables=%d states=%d support=%.3f (%s)" %
                 (h, len(landscape["group"]), landscape["count"],
                  landscape["minimum"], landscape["method"]))
        return landscape

    def landscape_index(self, seq, landscape):
        index = 0
        for u, length in zip(landscape["group"], landscape["shape"]):
            code = self.value_indices[u].get(self.value(seq, u))
            if code is None:
                return None
            index = index * length + code
        return index

    def landscape_sequence(self, reference, landscape, index):
        chars = list(reference)
        for axis, u in enumerate(landscape["group"]):
            code = int(landscape["codes"][index, axis])
            self.assign(chars, u, self.domains[u][code])
        return "".join(chars)

    def refresh_target_table(self, landscape, reference, deadline):
        context = "".join(reference[p] for p in landscape["boundary"])
        if context == landscape["context"]:
            return True
        target = np.zeros(landscape["shape"], dtype=np.float64)
        for descriptor in landscape["target_descriptors"]:
            structure, k, term, sub, dc, ec = descriptor
            factor = self._factor(
                structure, k, term, sub, reference, deadline)
            if factor is None:
                return False
            target += self._broadcast_factor(factor, sub, landscape)
        landscape["et"] = target.reshape(-1)
        landscape["context"] = context
        return True

    def protect_if_feasible(self, cur):
        for h, landscape in self.landscapes.items():
            if (not landscape["complete"] or
                    len(self.stems[h][1]) != 1 or
                    landscape["minimum"] < -0.75 or
                    not len(landscape["feasible"])):
                continue
            index = self.landscape_index(cur.seq, landscape)
            if index is not None and landscape["d"][index] <= 0.005:
                self.protected.add(h)

    def project(self, chars, exclude=None):
        if not self.protected:
            return chars
        for _ in range(2):
            changed = False
            for h in sorted(self.protected):
                if h == exclude:
                    continue
                landscape = self.landscapes[h]
                index = self.landscape_index(chars, landscape)
                if index is not None and landscape["d"][index] <= 0.005:
                    continue
                feasible = landscape["feasible"]
                if not len(feasible):
                    continue
                current = np.array([
                    self.value_indices[u].get(self.value(chars, u), 0)
                    for u in landscape["group"]
                ], dtype=np.int8)
                states = landscape["codes"][feasible]
                distance = np.sum(states != current, axis=1).astype(np.float64)
                distance += 0.35 * np.maximum(
                    0.0, landscape["d"][feasible] + 0.15)
                take = min(12, len(feasible))
                if take < len(feasible):
                    candidates = np.argpartition(distance, take - 1)[:take]
                else:
                    candidates = np.arange(len(feasible))
                best_distance = float(np.min(distance[candidates]))
                weights = [
                    math.exp(-2.5 * (float(distance[k]) - best_distance))
                    for k in candidates
                ]
                k = int(self.rng.choices(list(candidates), weights=weights, k=1)[0])
                state = int(feasible[k])
                for axis, u in enumerate(landscape["group"]):
                    code = int(landscape["codes"][state, axis])
                    self.assign(chars, u, self.domains[u][code])
                changed = True
            if not changed:
                break
        return chars

    def satisfies_protected(self, seq):
        for h in self.protected:
            landscape = self.landscapes[h]
            index = self.landscape_index(seq, landscape)
            if index is None or landscape["d"][index] > 0.005:
                return False
        return True

    def offer(self, heap, seq, active, limit, serial, seen=None):
        if seq in self.cache:
            return
        if seen is not None:
            if seq in seen:
                return
            seen.add(seq)
        ceiling = -heap[0][0] if len(heap) >= limit else float("inf")
        score = self.surrogate(seq, active, ceiling)
        if score is None:
            return
        item = (-score, serial, seq)
        if len(heap) < limit:
            heapq.heappush(heap, item)
        elif score < -heap[0][0]:
            heapq.heapreplace(heap, item)

    def ordinary_candidates(self, cur, active, iteration=0):
        heap, seen = [], set()
        bag = self.hot_bag(cur)
        banks = list(self.motif_banks.values())
        trials = 104 if cur.gap < 8 else 80
        systematic = []
        if cur.bp_distance <= 10 and iteration % 5 == 0:
            counts = collections.Counter(bag)
            hot = list(counts)
            self.rng.shuffle(hot)
            hot.sort(key=lambda u: -counts[u])
            for u in hot[:12]:
                for value in self.domains[u]:
                    if value != self.value(cur.seq, u):
                        systematic.append((u, value))
            self.rng.shuffle(systematic)

        for serial in range(trials + len(systematic)):
            if serial % 20 == 0 and self.run.remaining() < 0.9:
                break
            chars = list(cur.seq)
            if serial < len(systematic):
                u, value = systematic[serial]
                self.assign(chars, u, value)
            else:
                u = self.rng.choice(bag)
                mode = self.rng.random()
                if banks and mode < 0.16:
                    pattern = self.rng.choice(self.rng.choice(banks))
                    for v, value in pattern:
                        self.assign(chars, v, value)
                    if self.rng.random() < 0.5:
                        self.change(chars, self.rng.choice(bag), uniform=True)
                elif mode < 0.60:
                    self.change(chars, u)
                elif mode < 0.84:
                    self.change(chars, u, uniform=True)
                    nearby = self.neighbors[u]
                    for _ in range(self.rng.randint(1, 3)):
                        v = (self.rng.choice(nearby)
                             if nearby and self.rng.random() < 0.8
                             else self.rng.choice(bag))
                        self.change(chars, v, uniform=True)
                elif mode < 0.95 and u in self.stem_of:
                    us = self.stems[self.stem_of[u]][1]
                    if len(us) > 6:
                        k = self.rng.randrange(len(us))
                        us = us[max(0, k - 2):min(len(us), k + 4)]
                    for v in us:
                        if v not in self.mutable_set:
                            continue
                        old = self.value(chars, v)
                        flipped = old[::-1]
                        if flipped in self.domains[v] and self.rng.random() < 0.8:
                            self.assign(chars, v, flipped)
                        else:
                            self.change(chars, v)
                else:
                    for _ in range(self.rng.randint(3, 7)):
                        self.change(chars, self.rng.choice(bag), uniform=True)
            self.project(chars)
            self.offer(heap, "".join(chars), active, 40, serial, seen)
        if self.rinfo["constrained"]:
            hot_p = list(dict.fromkeys(
                (min(u_pos[0], u_pos[1]), max(u_pos[0], u_pos[1]))
                for u in set(bag)
                for u_pos in (self.units[u],)
                if len(u_pos) == 2
            ))
            if not hot_p:
                hot_p = list(self.rinfo["pairs"])
            q_swaps = _qu.quota_preserving_swaps(cur.seq, self.rinfo, hot_p, self.rng, max_out=36)
            if getattr(cur, "violations", 0) > 0:
                q_swaps.insert(0, _qu.repair_seq_quota(cur.seq, self.rinfo, self.rng, energy_fn=lambda sq: self.energy(sq, self.target)))
            for k, qs in enumerate(q_swaps):
                self.offer(heap, qs, active, 56, trials + len(systematic) + k, seen)
        return heap

    def primary_group(self, h, cap=65536, randomize=False):
        core = [u for u in self.stems[h][1] if u in self.mutable_set]
        if not core:
            return []
        indices = set()
        for u in (self.stems[h][1][0], self.stems[h][1][-1]):
            indices.update(self.unit_loops[u])
        priority = {"interior": 0, "hairpin": 1, "multi": 2,
                    "external": 3, "stack": 4}
        candidates = []
        for li in sorted(indices):
            info = self.loop_info[li]
            if info["kind"] == "stack":
                continue
            group = list(dict.fromkeys(
                core + [u for u in info["energetic"] if u in self.mutable_set]))
            size = self.product_size(group)
            if size <= cap and len(group) <= 10:
                jitter = self.rng.random() * 0.8 if randomize else 0
                candidates.append((priority[info["kind"]] + jitter, size, group))
        if candidates:
            return min(candidates, key=lambda x: (x[0], x[1]))[2]
        return core

    def repair_group(self, cur, cap=12288):
        # A shifted rival can depend on mismatches absent from the target's
        # missing pairs. Include those exact energetic dependencies when small.
        scope = self.rival_scope(cur) if cur.bp_distance <= 24 else ()
        if 2 <= len(scope) <= 10 and self.product_size(scope) <= cap:
            return list(scope)

        hs = []
        for i, j in getattr(cur, "missing", ()):
            h = self.stem_of.get(self.uid[i])
            if h is not None:
                length = len(self.stems[h][1])
                weight = (1 + 2.0 / length) / (1 + 0.18 * self.repair_counts[h])
                hs.append((h, weight))
        if hs:
            h = self.rng.choices(hs, weights=[w for h, w in hs], k=1)[0][0]
            self.repair_counts[h] += 1
            group = self.primary_group(h, cap, randomize=True)
        else:
            endpoints = [p for pair in getattr(cur, "extra", ()) for p in pair]
            u = (self.uid[self.rng.choice(endpoints)] if endpoints
                 else self.rng.choice(self.mutable))
            group = [u] if u in self.mutable_set else []
        if not group:
            group = [self.rng.choice(self.mutable)]

        priorities = collections.defaultdict(float)
        for u in group:
            for v in self.neighbors[u]:
                if v not in group:
                    priorities[v] += 1
            for p in self.units[u]:
                for distance in (1, 2):
                    for q in (p - distance, p + distance):
                        if 0 <= q < self.n:
                            v = self.uid[q]
                            if v in self.mutable_set and v not in group:
                                priorities[v] += 3.0 / distance
        size = self.product_size(group)
        order = sorted(
            priorities,
            key=lambda u: priorities[u] * self.rng.uniform(0.7, 1.3),
            reverse=True)
        for u in order:
            new_size = size * len(self.domains[u])
            if len(group) < 8 and new_size <= cap:
                group.append(u)
                size = new_size
        return group

    def cooperative_candidates(self, cur, active):
        group = self.repair_group(cur, cap=4096)
        if len(group) < 2:
            return self.ordinary_candidates(cur, active)
        domains = []
        for u in group:
            values = list(self.domains[u])
            self.rng.shuffle(values)
            domains.append(values)

        heap, seen = [], set()
        deadline = time.monotonic() + min(
            0.50, max(0.08, self.run.remaining() * 0.025))
        size = self.product_size(group)
        if size <= 1024:
            iterator = itertools.product(*domains)
        else:
            def draws():
                old = [self.value(cur.seq, u) for u in group]
                for k in range(2400):
                    if k % 3 == 0:
                        values = old[:]
                        count = self.rng.randint(2, min(4, len(group)))
                        for a in self.rng.sample(range(len(group)), count):
                            values[a] = self.rng.choice(domains[a])
                        yield values
                    else:
                        yield [self.rng.choice(d) for d in domains]
            iterator = draws()

        for serial, values in enumerate(iterator):
            if serial % 24 == 0 and (
                    self.run.remaining() < 1 or time.monotonic() >= deadline):
                break
            chars = list(cur.seq)
            for u, value in zip(group, values):
                self.assign(chars, u, value)
            self.project(chars)
            self.offer(heap, "".join(chars), active, 48, serial, seen)
        return heap

    def choose_batch(self, heap, repair=False, count=None):
        ordered = sorted((-a, seq) for a, serial, seq in heap)
        if not ordered:
            return []
        if count is None:
            count = 4 if repair else min(4, max(2, self.workers))
        chosen = [ordered.pop(0)]
        while ordered and len(chosen) < count:
            k = min(
                range(len(ordered)),
                key=lambda k: ordered[k][0]
                - (0.032 if repair else 0.022)
                * min(self.hamming(ordered[k][1], s) for _, s in chosen)
                + self.rng.uniform(0, 0.025 if repair else 0.065))
            chosen.append(ordered.pop(k))
        return [s for score, s in chosen]

    def _landscape_candidates(self, cur, landscape, active):
        self.refresh_target_table(
            landscape, cur.seq,
            time.monotonic() + min(0.35, max(0.01, self.run.remaining() - 1.0)))
        group = landscape["group"]
        current = np.array([
            self.value_indices[u].get(self.value(cur.seq, u), 0) for u in group
        ], dtype=np.int8)
        distance = np.sum(
            (landscape["codes"] != current) *
            np.array([len(self.units[u]) for u in group], dtype=np.int8),
            axis=1).astype(np.float64)
        d, et = landscape["d"], landscape["et"]
        current_index = self.landscape_index(cur.seq, landscape)
        et0 = (float(et[current_index]) if current_index is not None
               else float(np.min(et)))

        feasible = landscape["feasible"]
        eligible = (feasible if len(feasible) else
                    np.flatnonzero(d <= landscape["minimum"] + 0.30))
        if not len(eligible):
            return []

        score = (np.maximum(0.0, d) +
                 0.018 * np.logaddexp(0.0, d / 0.16) +
                 0.008 * (et - et0) + 0.0025 * distance)

        def best_indices(values, ids, number):
            number = min(number, len(ids))
            if not number:
                return []
            if number < len(ids):
                positions = np.argpartition(values[ids], number - 1)[:number]
                chosen = ids[positions]
            else:
                chosen = ids
            return [int(x) for x in chosen[np.argsort(values[chosen])]]

        indices = best_indices(score, eligible, 220)
        indices += best_indices(d + 0.0005 * (et - et0), eligible, 64)
        indices += best_indices(
            distance + 0.2 * np.maximum(0.0, d + 0.15), eligible, 48)
        for _ in range(min(120, len(eligible))):
            indices.append(int(eligible[self.rng.randrange(len(eligible))]))
        indices = list(dict.fromkeys(indices))

        bank_indices = indices[:48]
        bank_indices += best_indices(d + 0.001 * distance, eligible, 24)
        for _ in range(min(24, len(eligible))):
            bank_indices.append(int(eligible[self.rng.randrange(len(eligible))]))
        patterns, used = [], set()
        for index in bank_indices:
            if index in used:
                continue
            used.add(index)
            patterns.append(tuple(
                (u, self.domains[u][int(landscape["codes"][index, axis])])
                for axis, u in enumerate(group)))
            if len(patterns) >= 96:
                break
        if patterns:
            self.motif_banks[landscape["h"]] = patterns

        heap, seen = [], set()
        for serial, index in enumerate(indices):
            if serial % 32 == 0 and self.run.remaining() < 0.9:
                break
            chars = list(self.landscape_sequence(cur.seq, landscape, index))
            self.project(chars, exclude=landscape["h"])
            self.offer(heap, "".join(chars), active, 72, serial, seen)
        return self.choose_batch(heap, repair=True, count=8)

    def _coordinate_motif(self, cur, h, active, deadline):
        rival = self.deletions[h]
        group = list(self.primary_group(h, cap=65536))
        if self.loop_fn is not None:
            try:
                ta = list(self.loop_fn(cur.seq, self.target))
                tb = list(self.loop_fn(cur.seq, rival))
                sa = {self.term_signature(t) for t in ta}
                sb = {self.term_signature(t) for t in tb}
                extra = set()
                for terms, other in ((ta, sb), (tb, sa)):
                    for term in terms:
                        if self.term_signature(term) not in other:
                            extra.update(self.term_units(term))
                extra = sorted(extra.intersection(self.mutable_set).difference(group))
                self.rng.shuffle(extra)
                group += extra[:max(0, 18 - len(group))]
            except Exception:
                pass
        if not group:
            return []

        base_et = self.energy(cur.seq, self.target)
        memo, records = {}, {}
        best = [float("inf"), cur.seq]

        def assess(chars):
            key = tuple(self.value(chars, u) for u in group)
            if key in memo:
                return memo[key]
            seq = "".join(chars)
            et = self.energy(seq, self.target)
            er = self.energy(seq, rival)
            delta = et - er
            if not math.isfinite(delta):
                delta = 1e6
            memo[key] = (delta, et, seq)
            if delta < best[0]:
                best[:] = [delta, seq]
            if math.isfinite(et):
                records[seq] = (delta, et)
            return memo[key]

        assess(list(cur.seq))
        restarts = 0
        while time.monotonic() < deadline and restarts < 36:
            if restarts == 0:
                chars = list(cur.seq)
            elif restarts % 3 == 0:
                chars = list(best[1])
                for _ in range(self.rng.randint(2, max(2, len(group)))):
                    u = self.rng.choice(group)
                    self.assign(chars, u, self.rng.choice(self.domains[u]))
            else:
                chars = list(cur.seq)
                for u in group:
                    self.assign(chars, u, self.rng.choice(self.domains[u]))
            delta, et, seq = assess(chars)
            for _ in range(4):
                changed = False
                order = group[:]
                self.rng.shuffle(order)
                for u in order:
                    if time.monotonic() >= deadline:
                        break
                    old = self.value(chars, u)
                    bv, bd, be = old, delta, et
                    values = list(self.domains[u])
                    self.rng.shuffle(values)
                    for value in values:
                        self.assign(chars, u, value)
                        dd, ee, ss = assess(chars)
                        if dd < bd - 1e-7 or (
                                abs(dd - bd) <= 1e-7 and ee < be - 1e-7):
                            bv, bd, be = value, dd, ee
                    self.assign(chars, u, bv)
                    changed |= bv != old
                    delta, et = bd, be
                if not changed or time.monotonic() >= deadline:
                    break
            restarts += 1

        preliminary = sorted(
            records,
            key=lambda s: max(0.0, records[s][0]) +
            0.012 * math.log1p(math.exp(
                max(-30.0, min(30.0, records[s][0] / 0.18)))) +
            0.007 * (records[s][1] - base_et))
        raw = sorted(records, key=lambda s: (records[s][0], records[s][1]))
        candidates = list(dict.fromkeys(preliminary[:100] + raw[:48]))
        heap, seen = [], set()
        for serial, seq in enumerate(candidates):
            if self.run.remaining() < 0.9:
                break
            chars = list(seq)
            self.project(chars)
            self.offer(heap, "".join(chars), active, 56, serial, seen)
        return self.choose_batch(heap, repair=True, count=6)

    def focused_repair(self, cur, h, seconds=6.0):
        if h not in self.deletions or self.run.remaining() < 2:
            return []
        self.phase("cached_motif_repair")
        began = time.monotonic()
        self.focus_times[h] = began
        self.last_focus = began
        deadline = began + min(seconds, max(0.2, self.run.remaining() - 1.2))
        active = list(self.active_rivals(cur))
        if self.deletions[h] not in active:
            active.insert(0, self.deletions[h])

        landscape = self.landscape_for(cur, h, deadline - 0.20)
        if landscape is not None and landscape["complete"]:
            seqs = self._landscape_candidates(cur, landscape, active)
        elif h in self.landscape_failures:
            seqs = self._coordinate_motif(
                cur, h, active, min(deadline, time.monotonic() + 2.0))
        else:
            seqs = []

        results = self.evaluate(seqs)
        for r in results:
            if r.valid:
                self.protect_if_feasible(r)
        return results

    def focus_choice(self, cur):
        now = time.monotonic()
        et = self.energy(cur.seq, self.target)
        weights = collections.defaultdict(float)
        for i, j in getattr(cur, "missing", ()):
            h = self.stem_of.get(self.uid[i])
            if h not in self.deletions:
                continue
            landscape = self.landscapes.get(h)
            cached = landscape is not None and landscape["complete"]
            cooldown = 5.0 if cached else 22.0
            if now - self.focus_times.get(h, -1e30) < cooldown:
                continue
            d = et - self.energy(cur.seq, self.deletions[h])
            if d < -0.05:
                continue
            length = len(self.stems[h][1])
            weights[h] += (1.0 + 3.0 / length) * (1.0 + max(0.0, d))
        if not weights:
            return None
        hs = sorted(weights)
        return self.rng.choices(hs, weights=[weights[h] for h in hs], k=1)[0]

    def precondition(self, cur):
        if self.run.remaining() < 30 or self.found is not None:
            return cur
        et = self.energy(cur.seq, self.target)
        fragile = []
        for h in self.singleton_stems:
            d = et - self.energy(cur.seq, self.deletions[h])
            if d >= -0.02:
                fragile.append((d, h))
        fragile.sort(reverse=True)
        for d, h in fragile[:2]:
            results = self.focused_repair(cur, h, seconds=7.0)
            if self.found is not None:
                return self.found
            feasible = []
            for r in results:
                support = self.energy(r.seq, self.target) - self.energy(
                    r.seq, self.deletions[h])
                if support <= 0.005 and self.metric(r) <= self.metric(cur) + 5:
                    feasible.append(r)
            if feasible:
                cur = min(feasible, key=self.metric)
            elif results:
                cur = min([cur] + results, key=self.metric)
            self.protect_if_feasible(cur)
        return cur

    def finish_order(self, cur):
        weights = collections.defaultdict(float)
        direct = set()
        wrong = tuple(getattr(cur, "missing", ())) + tuple(
            getattr(cur, "extra", ()))
        for pair in wrong:
            for p in pair:
                if not 0 <= p < self.n:
                    continue
                u = self.uid[p]
                direct.add(u)
                weights[u] += 100
                for q in range(max(0, p - 3), min(self.n, p + 4)):
                    weights[self.uid[q]] += 18.0 / (1 + abs(q - p))
                for li in self.unit_loops[u]:
                    info = self.loop_info[li]
                    for v in info["energetic"]:
                        weights[v] += 12 if info["kind"] != "stack" else 6
                    for q in info["unpaired"]:
                        weights[self.uid[q]] += 1.5
                h = self.stem_of.get(u)
                if h is not None:
                    for v in self.stems[h][1]:
                        weights[v] += 8
        scope = self.rival_scope(cur)
        if len(scope) <= 32:
            for u in scope:
                weights[u] += 24
        local = [u for u in self.mutable if weights[u] > 0]
        self.rng.shuffle(local)
        local.sort(key=lambda u: -weights[u])
        rest = [u for u in self.mutable if weights[u] <= 0]
        self.rng.shuffle(rest)
        return local + rest, len(local), direct

    def finish_score(self, seq, active, et0, cap, priority):
        et = self.energy(seq, self.target)
        if not math.isfinite(et):
            return None
        bound, pressure = 0.0, 0.0
        for structure in active:
            er = self.energy(seq, structure)
            if math.isfinite(er):
                d = et - er
                # This is a genuine lower bound, not a strict-gap test.
                if d > cap + 0.005:
                    return None
                bound = max(bound, d)
                pressure += max(-1.0, min(1.0, d))
            else:
                pressure -= 1.0
        return (6.0 * bound + 0.012 * pressure
                + 0.001 * max(0.0, et - et0) + priority)

    def _new_finish_jobs(self, cur, state):
        """Finite iterators are exhausted before advancing to the next stage."""
        stage = state["stage"]
        order = state["order"]
        direct = state["direct"]
        nlocal = state["nlocal"]
        cut = min(len(order), max(24, min(64, nlocal)))
        old = {u: self.value(cur.seq, u) for u in order}

        if stage in (0, 2):
            selected = order[:cut] if stage == 0 else order[cut:]

            def singles():
                for rank, u in enumerate(selected):
                    values = [v for v in self.domains[u] if v != old[u]]
                    self.rng.shuffle(values)
                    for value in values:
                        yield ((u, value),), 0.0003 * min(rank, 80)
            return singles()

        if stage == 1:
            selected = order[:min(20, max(10, nlocal))]
            ranks = {u: k for k, u in enumerate(selected)}
            pairs = list(itertools.combinations(selected, 2))
            self.rng.shuffle(pairs)
            pairs.sort(key=lambda uv: (
                0 if uv[0] in direct or uv[1] in direct else 1,
                ranks[uv[0]] + ranks[uv[1]]
                - (5 if uv[1] in self.neighbors[uv[0]] else 0)))

            def doubles():
                for rank, (u, v) in enumerate(pairs):
                    aa = [x for x in self.domains[u] if x != old[u]]
                    bb = [x for x in self.domains[v] if x != old[v]]
                    values = list(itertools.product(aa, bb))
                    self.rng.shuffle(values)
                    for x, y in values:
                        yield ((u, x), (v, y)), 0.003 + 0.00002 * rank
            return doubles()

        if stage == 3:
            scope = self.rival_scope(cur)
            if (2 <= len(scope) <= 9
                    and self.product_size(scope) <= 16384):
                domains = []
                for u in scope:
                    values = list(self.domains[u])
                    self.rng.shuffle(values)
                    domains.append(values)

                def joint():
                    for values in itertools.product(*domains):
                        yield tuple(zip(scope, values)), 0.008
                return joint()

            selected = order[:min(14, len(order))]
            triples = list(itertools.combinations(selected, 3))
            self.rng.shuffle(triples)
            triples.sort(key=lambda us: (
                0 if any(u in direct for u in us) else 1,
                sum(order.index(u) for u in us)))
            triples = triples[:90]

            def triples_iter():
                for us in triples:
                    choices = [
                        [x for x in self.domains[u] if x != old[u]]
                        for u in us
                    ]
                    size = math.prod(len(d) for d in choices)
                    if size <= 36:
                        values = list(itertools.product(*choices))
                        self.rng.shuffle(values)
                    else:
                        values = [
                            tuple(self.rng.choice(d) for d in choices)
                            for _ in range(36)
                        ]
                    for vv in values:
                        yield tuple(zip(us, vv)), 0.009
            return triples_iter()

        if stage == 4:
            state["inverse_pending"] = True
            return iter(())

        def exploration():
            selected = order[:min(36, len(order))]
            if not selected:
                return
            banks = list(self.motif_banks.values())
            for k in range(900):
                changes = {}
                if banks and k % 4 == 0:
                    pattern = self.rng.choice(self.rng.choice(banks))
                    changes.update(pattern)
                count = self.rng.randint(2, min(5, len(selected))) \
                    if len(selected) >= 2 else 1
                for u in self.rng.sample(selected, count):
                    changes[u] = self.pick_value(u, old[u], uniform=True)
                yield tuple(changes.items()), 0.012
        return exploration()

    def _finish_queue(self, cur, state, active, deadline):
        """Keep every surviving enumerated candidate, including all exact ties."""
        items, seen = [], set()
        et0 = self.energy(cur.seq, self.target)
        examined = 0
        while time.monotonic() < deadline and examined < 192:
            if state.get("jobs") is None:
                state["jobs"] = self._new_finish_jobs(cur, state)
                if state.get("inverse_pending"):
                    state["jobs"] = None
                    state["stage"] += 1
                    break
            try:
                changes, priority = next(state["jobs"])
            except StopIteration:
                state["jobs"] = None
                state["stage"] += 1
                if items:
                    break
                continue

            examined += 1
            chars = list(cur.seq)
            for u, value in changes:
                self.assign(chars, u, value)

            # Do not replace an enumerated assignment by a random projection.
            # A protected deletion with positive support cannot be a solution.
            seq = "".join(chars)
            if seq in self.cache or seq in seen:
                continue
            seen.add(seq)
            if not self.satisfies_protected(seq):
                continue
            cap = max(0.0, float(cur.gap))
            if state["stage"] >= 5:
                cap += 0.15
            score = self.finish_score(seq, active, et0, cap, priority)
            if score is not None:
                items.append((score, examined, seq))

        items.sort()
        return [seq for score, serial, seq in items]

    def _finish_inverse(self, cur, deadline):
        inverse = getattr(self.model, "vienna185_inverse_fold", None)
        available = min(0.8, deadline - time.monotonic() - 0.12)
        if inverse is None or available <= 0.18:
            return []
        region = None
        endpoints = sorted({
            p for pair in cur.wrong_pairs for p in pair
            if 0 <= p < self.n
        })
        if endpoints:
            lo, hi = endpoints[0], endpoints[-1]
            containers = [
                (j - i, i, j)
                for i, j in enumerate(self.pt)
                if j > i and i <= lo and j >= hi
            ]
            if containers:
                span, a, b = min(containers)
                if span + 1 <= max(80, min(160, self.n // 2)):
                    region = (a, b)
        try:
            answer = inverse(
                cur.seq, self.target, max_seconds=available,
                region=region, locked=tuple(self.locked), give_up=False,
                seed=self.rng.getrandbits(31))
            return self.evaluate([answer.get("sequence")])
        except Exception:
            return []

    def finish(self, cur, seconds=1.5):
        if self.run.remaining() < 1.0:
            return []
        self.phase("tie_aware_finish")
        began = time.monotonic()
        self.finish_calls += 1
        deadline = began + min(seconds, max(0.1, self.run.remaining() - 0.7))
        state = self.finish_states.get(cur.seq)
        if state is None:
            order, nlocal, direct = self.finish_order(cur)
            state = dict(
                stage=0, jobs=None, queue=[], cursor=0,
                order=order, nlocal=nlocal, direct=direct,
                calls=0, next_time=0.0, result=cur)
            self.finish_states[cur.seq] = state
            while len(self.finish_states) > 48:
                self.finish_states.popitem(last=False)
        else:
            self.finish_states.move_to_end(cur.seq)
        state["calls"] += 1

        active = self.active_rivals(cur)
        results = []
        batch_size = min(6, max(2, 2 * self.workers))
        try:
            while time.monotonic() < deadline and self.run.remaining() > 0.7:
                queue, cursor = state["queue"], state["cursor"]
                if cursor >= len(queue):
                    if state.get("inverse_pending"):
                        if deadline - time.monotonic() < 0.30:
                            break
                        state["inverse_pending"] = False
                        rr = self._finish_inverse(cur, deadline)
                        results.extend(rr)
                        if self.found is not None or any(
                                self.metric(r) < self.metric(cur) - 1e-7
                                for r in rr):
                            break
                        continue
                    build_deadline = min(
                        deadline - 0.06, time.monotonic() + 0.16)
                    if build_deadline <= time.monotonic():
                        break
                    queue = self._finish_queue(
                        cur, state, active, build_deadline)
                    state["queue"], state["cursor"] = queue, 0
                    cursor = 0
                    if not queue:
                        continue

                batch = []
                while cursor < len(queue) and len(batch) < batch_size:
                    seq = queue[cursor]
                    cursor += 1
                    if seq not in self.cache:
                        batch.append(seq)
                state["cursor"] = cursor
                if not batch:
                    continue
                rr = self.evaluate(batch)
                results.extend(rr)
                if self.found is not None:
                    break
                if any(self.metric(r) < self.metric(cur) - 1e-7 for r in rr):
                    break
        finally:
            self.last_finish = time.monotonic()
            state["next_time"] = self.last_finish + (
                0.15 if cur.gap <= 0.05 else 1.0)
        return results

    def near_anchor(self):
        now = time.monotonic()
        candidates, seen = [], set()
        for r in self.near + self.archive:
            if r.seq in seen or not self.near_enough(r):
                continue
            seen.add(r.seq)
            state = self.finish_states.get(r.seq)
            if state is not None and state["next_time"] > now:
                continue
            candidates.append(r)
        if not candidates:
            return None

        best_metric = min(self.metric(r) for r in candidates)
        candidates = [
            r for r in candidates
            if self.metric(r) <= best_metric + 0.65
        ]

        def rank(r):
            state = self.finish_states.get(r.seq)
            calls = state["calls"] if state is not None else 0
            stage = state["stage"] if state is not None else 0
            # Keep working on the best basin, but do not permanently starve a
            # slightly higher-gap sequence with a much simpler remaining error.
            return (self.metric(r) + 0.025 * min(calls, 12)
                    + 0.018 * min(stage, 8),
                    r.bp_distance, r.gap)
        return min(candidates, key=rank)

    def escape(self, cur):
        self.phase("escape")
        ordered = sorted(self.archive, key=self.metric)
        eligible = [r for r in ordered if self.satisfies_protected(r.seq)]
        if eligible:
            ordered = eligible
        base = ((ordered[0] if self.rng.random() < 0.70
                 else self.rng.choice(ordered[:min(8, len(ordered))]))
                if ordered else cur)
        chars = list(base.seq)
        bag = self.hot_bag(base)
        for _ in range(self.rng.randint(3, 8)):
            self.change(chars, self.rng.choice(bag), uniform=True)
        if self.motif_banks and self.rng.random() < 0.75:
            pattern = self.rng.choice(
                self.rng.choice(list(self.motif_banks.values())))
            for u, value in pattern:
                self.assign(chars, u, value)
        self.project(chars)
        seqs = ["".join(chars)]

        dp = getattr(self.model, "vienna185_min_energy_sequence", None)
        if dp is not None and self.run.remaining() > 4:
            try:
                group = self.repair_group(base)
                free = set(group)
                for u in group:
                    free.update(self.neighbors[u])
                if len(free) > 24:
                    extra = sorted(free.difference(group))
                    self.rng.shuffle(extra)
                    free = set(group + extra[:max(0, 24 - len(group))])
                fixed = list(base.seq)
                for u in free:
                    for p in self.units[u]:
                        if p not in self.locked:
                            fixed[p] = "N"
                for seq, e in dp(self.target, fixed="".join(fixed), k=1):
                    chars = list(seq)
                    self.project(chars)
                    seqs.append("".join(chars))
            except Exception:
                pass
        results = self.evaluate(seqs)
        good = [r for r in results if self.metric(r) <= self.metric(base) + 3]
        if good:
            candidate = min(good, key=self.metric)
            if self.metric(candidate) <= self.metric(base) or self.rng.random() < 0.8:
                return candidate
        return base

    def solve(self):
        cur = self.initialize()
        if cur is None:
            return None
        if self.found is not None:
            return self.found.seq
        if not self.mutable:
            return cur.seq

        cur = self.precondition(cur)
        if self.found is not None:
            return self.found.seq

        now = time.monotonic()
        last_repair, last_restart, last_progress = now - 5, now, now
        best_cost = min((self.metric(r) for r in self.archive),
                        default=self.metric(cur))
        iterations = 0
        self.log("Initialized: gap=%.3f bp=%d" % (cur.gap, cur.bp_distance))

        while self.run.remaining() > 0.9 and self.found is None:
            now = time.monotonic()
            results = []
            anchor = self.near_anchor()
            if anchor is not None:
                cooldown = 0.20 if anchor.gap <= 0.05 else 1.8
                if now - self.last_finish > cooldown and self.run.remaining() > 1.2:
                    if anchor.gap <= 0.05:
                        seconds = 2.8
                    elif anchor.bp_distance <= 4 and anchor.gap <= 1.05:
                        seconds = 1.8
                    elif anchor.gap <= 0.35:
                        seconds = 1.5
                    else:
                        seconds = 0.9
                    results = self.finish(anchor, seconds=seconds)
                    if self.found is not None:
                        break
                    if self.metric(cur) > self.metric(anchor) + 0.15:
                        cur = anchor

            now = time.monotonic()
            if not results and now - last_restart > 43:
                cur = self.escape(cur)
                last_restart = time.monotonic()
                last_repair = last_restart - 5
                if self.found is not None:
                    break

            near = cur.bp_distance <= 14 or cur.gap <= 2.5
            if (not results and near and now - self.last_focus > 5.0
                    and self.run.remaining() > 3):
                h = self.focus_choice(cur)
                if h is not None:
                    landscape = self.landscapes.get(h)
                    cached = landscape is not None and landscape["complete"]
                    results = self.focused_repair(
                        cur, h, seconds=0.8 if cached else 6.0)
                    last_repair = time.monotonic()

            if self.found is not None:
                break
            if not results:
                self.phase("search")
                active = self.active_rivals(cur)
                stalled = time.monotonic() - last_progress
                repair = (iterations >= 3 and cur.gap < 14
                          and stalled > 5.0
                          and time.monotonic() - last_repair > 10
                          and self.run.remaining() > 2
                          and not (cur.gap <= 0.05 and cur.bp_distance <= 4))
                if repair:
                    self.phase("cooperative_repair")
                    heap = self.cooperative_candidates(cur, active)
                    last_repair = time.monotonic()
                else:
                    heap = self.ordinary_candidates(cur, active, iterations)
                seqs = self.choose_batch(heap, repair)
                if not seqs:
                    chars = list(cur.seq)
                    bag = self.hot_bag(cur)
                    for _ in range(self.rng.randint(2, 5)):
                        self.change(chars, self.rng.choice(bag), uniform=True)
                    self.project(chars)
                    seqs = ["".join(chars)]
                results = self.evaluate(seqs)

            if self.found is not None:
                break
            valid = [r for r in results if self.metric(r) < 1e11]
            if valid:
                candidate = min(valid, key=self.metric)
                old_cost, new_cost = self.metric(cur), self.metric(candidate)
                age = time.monotonic() - last_restart
                stalled = time.monotonic() - last_progress
                temperature = (0.065 + 0.30 * max(0, 1 - age / 39)
                               + min(0.22, stalled / 260))
                if anchor is not None and anchor.gap <= 0.05:
                    temperature = min(temperature, 0.09)
                if self.run.remaining() < 30:
                    temperature = 0.08
                delta = new_cost - old_cost
                accept = delta <= 1e-9
                if not accept and new_cost < best_cost + 4:
                    accept = self.rng.random() < math.exp(
                        -min(700, delta / temperature))
                if accept:
                    cur = candidate
                    self.protect_if_feasible(cur)
                if new_cost < best_cost - 1e-7:
                    best_cost = new_cost
                    last_progress = time.monotonic()
                    self.log("Improved: gap=%.3f bp=%d" %
                             (candidate.gap, candidate.bp_distance))
            iterations += 1

        if self.found is not None:
            return self.found.seq
        return self.best.seq if self.best is not None else cur.seq


def _fallback(target, model, run, rng):
    n = len(target)
    pt, stack = [-1] * n, []
    for i, c in enumerate(target):
        if c == "(":
            stack.append(i)
        elif c == ")" and stack:
            j = stack.pop()
            pt[i], pt[j] = j, i

    locked = {}
    for p, b in getattr(model, "locked", {}).items():
        try:
            p = int(p)
            b = str(b).upper().replace("T", "U")
            if 0 <= p < n and b in "ACGU":
                locked[p] = b
        except Exception:
            pass

    chars = ["A"] * n
    for p, b in locked.items():
        chars[p] = b
    for i, j in enumerate(pt):
        if j > i:
            allowed = [v for v in _PAIRS
                       if (i not in locked or locked[i] == v[0])
                       and (j not in locked or locked[j] == v[1])]
            if allowed:
                chars[i], chars[j] = rng.choice(allowed)

    cur = None
    try:
        previous = run.best
        if previous is not None and previous.valid and len(previous.seq) == n:
            chars = list(previous.seq)
            cur = previous
            if previous.solved:
                return previous.seq
    except Exception:
        pass

    if cur is None:
        cur = model.evaluate("".join(chars))
    movable = [i for i in range(n) if i not in locked]
    while run.remaining() > 0.9 and not cur.solved and movable:
        candidate = list(chars)
        wrong = [p for pair in cur.wrong_pairs for p in pair
                 if 0 <= p < n and p not in locked]
        i = (rng.choice(wrong) if wrong and rng.random() < 0.8
             else rng.choice(movable))
        j = pt[i]
        if j >= 0:
            a, b = min(i, j), max(i, j)
            allowed = [v for v in _PAIRS
                       if (a not in locked or locked[a] == v[0])
                       and (b not in locked or locked[b] == v[1])]
            if not allowed:
                continue
            candidate[a], candidate[b] = rng.choice(allowed)
        else:
            candidate[i] = rng.choice("ACGU")
        if rng.random() < 0.25:
            for q in (i - 1, i + 1):
                if 0 <= q < n and pt[q] < 0 and q not in locked:
                    candidate[q] = rng.choice("ACGU")
        try:
            r = model.evaluate("".join(candidate))
        except Exception:
            continue
        if r.solved:
            return r.seq
        delta = _Designer.metric(r) - _Designer.metric(cur)
        if delta <= 0 or rng.random() < math.exp(
                -min(700, max(0.0, delta) / 0.17)):
            chars, cur = candidate, r
    try:
        if run.best is not None:
            return run.best.seq
    except Exception:
        pass
    return cur.seq


def design(target, model, run, rng):
    try:
        return _Designer(target, model, run, rng).solve()
    except Exception as exc:
        try:
            run.log("Recovering from %s" % type(exc).__name__)
        except Exception:
            pass
        try:
            return _fallback(target, model, run, rng)
        except Exception:
            try:
                best = run.best
                if best is not None:
                    return best.seq
            except Exception:
                pass
            return None