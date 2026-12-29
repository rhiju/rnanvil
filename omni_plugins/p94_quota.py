"""Hierarchical RNA design with cached rival energies and multivalued local repair."""

import bisect
import itertools
import math
import operator
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import quota_utils as _qu

_PAIRS = ("GC", "CG", "AU", "UA", "GU", "UG")
_PAIR_SET = frozenset(_PAIRS)


def _parse(s):
    pt = [-1] * len(s)
    parent = [-1] * len(s)
    children = {}
    stack = []
    pairs = []
    for i, c in enumerate(s):
        if c == "(":
            p = stack[-1] if stack else -1
            parent[i] = p
            children.setdefault(p, []).append(i)
            stack.append(i)
        elif c == ")":
            j = stack.pop()
            pt[i] = j
            pt[j] = i
            pairs.append((j, i))
    pairs.sort()
    return pt, pairs, parent, children


def _pair_set(s):
    return set(_parse(s)[1])


def _field(obj, name, default=None):
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _phase(run, name):
    try:
        run.phase(name)
    except Exception:
        pass


def _log(run, message):
    try:
        run.log(message)
    except Exception:
        pass


def _getter(positions, n):
    positions = tuple(positions)
    if len(positions) == n:
        return None
    if not positions:
        return lambda seq: ()
    return operator.itemgetter(*positions)


class _LocalResult:
    def __init__(self, seq, structure, mfe, target_energy, intended):
        actual = _pair_set(structure)
        self.seq = seq
        self.structure = structure
        self.mfe = mfe
        self.target_energy = target_energy
        self.gap = max(0.0, float(target_energy) - float(mfe))
        self.missing = tuple(sorted(intended - actual))
        self.extra = tuple(sorted(actual - intended))
        self.bp_distance = len(self.missing) + len(self.extra)
        self.solved = self.bp_distance == 0
        self.valid = True
        self.violations = 0

    @property
    def wrong_pairs(self):
        return self.missing + self.extra

    @property
    def key(self):
        return not self.solved, self.gap, self.bp_distance


class _Search:
    def __init__(self, target, model, run, rng, full=True, locked=None):
        self.target = target
        self.model = model
        self.run = run
        self.rng = rng
        self.full = full
        self.n = len(target)
        self.pt, self.pairs, self.parent, self.children = _parse(target)
        self.intended = set(self.pairs)
        self.locked = dict(locked or {})
        self.energy_fn = getattr(model, "vienna185_energy", None)
        if self.energy_fn is None:
            self.energy_fn = model.energy
        self.fold_fn = getattr(model, "vienna185_fold", None)
        self.loop_fn = getattr(model, "vienna185_loop_energies", None)

        self.units = []
        self.domains = []
        self.unit_at = [-1] * self.n
        for i in range(self.n):
            j = self.pt[i]
            if 0 <= j < i:
                continue
            positions = (i, j) if j >= 0 else (i,)
            domain = _PAIRS if j >= 0 else tuple("ACGU")
            domain = tuple(
                value for value in domain
                if all(p not in self.locked or self.locked[p] == b
                       for p, b in zip(positions, value))
            )
            u = len(self.units)
            self.units.append(positions)
            self.domains.append(domain)
            for p in positions:
                self.unit_at[p] = u

        self.mutable = [u for u, d in enumerate(self.domains) if len(d) > 1]
        self.mutable_set = set(self.mutable)
        self.neighbors = [set() for _ in self.units]
        for p in range(self.n - 1):
            a, b = self.unit_at[p], self.unit_at[p + 1]
            if a != b:
                self.neighbors[a].add(b)
                self.neighbors[b].add(a)

        self.helices = []
        for i, j in self.pairs:
            if i > 0 and self.pt[i - 1] == j + 1:
                continue
            helix = []
            a, b = i, j
            while a < b and self.pt[a] == b:
                helix.append((a, b))
                a += 1
                b -= 1
            self.helices.append(helix)

        self.cache = {}
        self.target_energy_cache = {}
        self.best = None
        self.elites = []
        self.pool = {}
        self.serial = 0
        self.target_terms = None
        self.target_groups = []
        self.factor_tables = {}
        self.static_added = False
        self.macros = []
        self.end = float("inf")
        self.round = 0
        self.stale = 0
        self.best_metric = float("inf")
        self.last_improvement = time.monotonic()
        self.energy_bias = .0008
        self.last_repair = -1e30
        self.repair_count = 0
        self.repair_visits = {}
        try:
            self.batch = max(1, min(2, int(run.resources()["n_cores"])))
        except Exception:
            self.batch = 1

    def expired(self):
        return time.monotonic() >= self.end or self.run.remaining() < 1.15

    def compatible(self, seq):
        if not isinstance(seq, str) or len(seq) != self.n:
            return False
        return all(
            "".join(seq[p] for p in positions) in domain
            for positions, domain in zip(self.units, self.domains)
        )

    def random_sequence(self):
        chars = ["A"] * self.n
        for positions, domain in zip(self.units, self.domains):
            if not domain:
                return ""
            if len(positions) == 2:
                gc = [v for v in domain if v in ("GC", "CG")]
                value = self.rng.choice(
                    gc if gc and self.rng.random() < .83 else domain
                )
            else:
                value = (
                    "A" if "A" in domain and self.rng.random() < .85
                    else self.rng.choice(domain)
                )
            for p, b in zip(positions, value):
                chars[p] = b
        return "".join(chars)

    @staticmethod
    def metric(result):
        if result is None:
            return float("inf")
        if result.solved:
            return -1e9
        gap = float(result.gap)
        if not math.isfinite(gap):
            return 1e8 + result.bp_distance
        return gap + .035 * result.bp_distance + 10 * getattr(
            result, "violations", 0
        )

    def energy(self, seq, structure):
        is_target = structure == self.target
        if is_target and seq in self.target_energy_cache:
            return self.target_energy_cache[seq]
        try:
            value = float(self.energy_fn(seq, structure))
            if not math.isfinite(value):
                value = float("inf")
        except Exception:
            value = float("inf")
        if is_target:
            if len(self.target_energy_cache) > 24000:
                self.target_energy_cache.clear()
            self.target_energy_cache[seq] = value
        return value

    @staticmethod
    def _term_key(term):
        positions = tuple(sorted(set(_field(term, "positions", ()))))
        return (
            _field(term, "kind"),
            repr(_field(term, "closing")),
            repr(_field(term, "inner")),
            positions,
        )

    def _loop_data(self, seq, structure):
        answer = {}
        if self.loop_fn is not None:
            for term in self.loop_fn(seq, structure):
                key = self._term_key(term)
                answer[key] = (key[-1], float(_field(term, "energy", 0.0)))
        return answer

    def _prepare_terms(self, seq):
        if self.target_terms is not None:
            return
        try:
            data = self._loop_data(seq, self.target)
            self.target_terms = {key: value[0] for key, value in data.items()}
        except Exception:
            self.target_terms = {}
        for positions in self.target_terms.values():
            group = tuple(sorted({
                self.unit_at[p] for p in positions
                if 0 <= p < self.n and self.unit_at[p] in self.mutable_set
            }))
            if len(group) > 1:
                self.target_groups.append(group)
                for u in group:
                    self.neighbors[u].update(v for v in group if v != u)

    def _support(self, structure, seq):
        self._prepare_terms(seq)
        positions = set()
        groups = []
        exact = False
        if self.loop_fn is not None and self.target_terms:
            try:
                rival = {
                    key: value[0]
                    for key, value in self._loop_data(seq, structure).items()
                }
                for key in set(self.target_terms) ^ set(rival):
                    ps = self.target_terms.get(key, rival.get(key, ()))
                    positions.update(ps)
                    group = tuple(sorted({
                        self.unit_at[p] for p in ps
                        if 0 <= p < self.n
                        and self.unit_at[p] in self.mutable_set
                    }))
                    if len(group) > 1:
                        groups.append(group)
                exact = True
            except Exception:
                pass

        focus_positions = set(positions)
        if not focus_positions:
            for a, b in self.intended ^ _pair_set(structure):
                for p in (a, b):
                    focus_positions.update(
                        range(max(0, p - 2), min(self.n, p + 3))
                    )
        support = tuple(sorted({
            self.unit_at[p] for p in focus_positions
            if 0 <= p < self.n and self.unit_at[p] in self.mutable_set
        }))
        # Only proven loop dependencies may be used as a memoization key.
        signature_positions = tuple(sorted(positions)) if exact else tuple(
            range(self.n)
        )
        return support, groups, signature_positions

    def add_rival(self, structure, seq, static=False):
        if not structure or structure == self.target or len(structure) != self.n:
            return
        self.serial += 1
        if structure in self.pool:
            record = self.pool[structure]
            record["age"] = self.serial
            record["static"] |= static
            return
        support, groups, positions = self._support(structure, seq)
        actual = _pair_set(structure)
        self.pool[structure] = dict(
            structure=structure,
            support=support,
            groups=groups,
            age=self.serial,
            static=static,
            extra=tuple(actual - self.intended),
            signature=_getter(positions, self.n),
            memo={},
        )

    def difference(self, seq, record, target_energy=None):
        getter = record["signature"]
        signature = seq if getter is None else getter(seq)
        memo = record["memo"]
        if signature in memo:
            return memo[signature]
        if any(seq[i] + seq[j] not in _PAIR_SET for i, j in record["extra"]):
            value = -1e6
        else:
            if target_energy is None:
                target_energy = self.energy(seq, self.target)
            er = self.energy(seq, record["structure"])
            value = target_energy - er if math.isfinite(er) else -1e6
        if len(memo) >= 3500:
            memo.clear()
        memo[signature] = value
        return value

    def _register(self, result):
        self.cache[result.seq] = result
        if self.best is None or result.key < self.best.key:
            self.best = result
        if result.valid and result.target_energy is not None:
            self.target_energy_cache[result.seq] = float(result.target_energy)

        value = self.metric(result)
        if value + 1e-8 < self.best_metric:
            self.best_metric = value
            self.stale = 0
            self.last_improvement = time.monotonic()

        if not result.valid:
            return
        self._prepare_terms(result.seq)
        self.add_rival(result.structure, result.seq)

        candidates = []
        seen = set()
        for item in self.elites + [result]:
            if item.seq not in seen:
                seen.add(item.seq)
                candidates.append(item)
        selected = []
        orders = (
            sorted(candidates, key=self.metric),
            sorted(candidates, key=lambda r: (r.bp_distance, r.gap)),
            sorted(candidates, key=lambda r: (r.gap, r.bp_distance)),
        )
        for order, limit in zip(orders, (7, 2, 2)):
            added = 0
            for item in order:
                if item in selected:
                    continue
                if len(selected) >= 3 and any(
                    sum(a != b for a, b in zip(item.seq, old.seq)) < 2
                    for old in selected
                ):
                    continue
                selected.append(item)
                added += 1
                if added >= limit:
                    break
        selected.sort(key=self.metric)
        self.elites = selected[:11]

    def evaluate(self, seqs):
        unique = []
        seen = set()
        for seq in seqs:
            if isinstance(seq, str) and seq not in seen and self.compatible(seq):
                seen.add(seq)
                unique.append(seq)
        new = [seq for seq in unique if seq not in self.cache]

        for start in range(0, len(new), self.batch):
            if self.expired():
                break
            batch = new[start:start + self.batch]
            results = []
            if self.full:
                try:
                    results = list(self.model.evaluate_many(batch))
                except Exception:
                    for seq in batch:
                        if self.expired():
                            break
                        try:
                            results.append(self.model.evaluate(seq))
                        except Exception:
                            pass
            elif self.fold_fn is not None:
                for seq in batch:
                    if self.expired():
                        break
                    try:
                        structure, mfe = self.fold_fn(seq)
                        results.append(_LocalResult(
                            seq, structure, mfe,
                            self.energy(seq, self.target), self.intended
                        ))
                    except Exception:
                        pass
            for result in results:
                if result is not None:
                    self._register(result)
            if self.best is not None and self.best.solved:
                break
        return [self.cache[seq] for seq in unique if seq in self.cache]

    def add_static_rivals(self, seq):
        if self.static_added:
            return
        self.static_added = True
        short = {h[0][0]: h for h in self.helices if len(h) <= 3}
        deletions = []
        for helix in short.values():
            deletions.append(tuple(helix))
            if len(helix) == 2:
                deletions.extend((pair,) for pair in helix)

        following = {}
        incoming = set()
        for outer, helix in short.items():
            children = self.children.get(helix[-1][0], ())
            if len(children) == 1 and children[0] in short:
                following[outer] = children[0]
                incoming.add(children[0])
        for head in short:
            if head in incoming:
                continue
            chain = [head]
            while chain[-1] in following and len(chain) < 20:
                chain.append(following[chain[-1]])
            for a in range(len(chain)):
                removed = []
                for b in range(a, len(chain)):
                    removed.extend(short[chain[b]])
                    if b > a and (
                        b - a <= 6 or (a == 0 and b == len(chain) - 1)
                    ):
                        deletions.append(tuple(removed))

        seen = set()
        for removed in deletions:
            if self.expired():
                break
            key = tuple(sorted(removed))
            if key in seen:
                continue
            seen.add(key)
            chars = list(self.target)
            for i, j in removed:
                chars[i] = chars[j] = "."
            self.add_rival("".join(chars), seq, static=True)
            if len(seen) >= 70:
                break

    def active_rivals(self, seq, cap=None):
        et = self.energy(seq, self.target)
        ranked = [
            (self.difference(seq, record, et), record["age"], record)
            for record in list(self.pool.values())
        ]
        ranked.sort(key=lambda x: (x[0], x[1]), reverse=True)
        if cap is None:
            cap = 14 if self.full else 10
        chosen = [item[2] for item in ranked[:max(1, cap - 3)]]
        recent = sorted(
            self.pool.values(), key=lambda r: r["age"], reverse=True
        )
        chosen_structures = {r["structure"] for r in chosen}
        for record in recent:
            if record["structure"] not in chosen_structures:
                chosen.append(record)
                chosen_structures.add(record["structure"])
            if len(chosen) >= cap:
                break
        if len(self.pool) > 115:
            keep = {record["structure"] for _, _, record in ranked[:70]}
            keep.update(record["structure"] for record in recent[:25])
            self.pool = {
                structure: record for structure, record in self.pool.items()
                if structure in keep
            }
        return chosen

    def score(self, seq, active):
        et = self.energy(seq, self.target)
        if not math.isfinite(et):
            return 1e12
        largest = 0.0
        total = 0.0
        for record in active:
            violation = self.difference(seq, record, et) + .06
            if violation > 0:
                total += violation
                largest = max(largest, violation)
        return largest + .08 * total + self.energy_bias * et

    def lower_bound(self, seq, active):
        et = self.energy(seq, self.target)
        if not math.isfinite(et):
            return float("inf"), float("inf")
        largest = 0.0
        soft = 0.0
        for record in active:
            difference = self.difference(seq, record, et)
            largest = max(largest, difference)
            soft += max(0.0, difference + .08)
        return largest, soft

    def focus(self, current, active):
        weights = {}
        groups = []
        if current is not None:
            for a, b in current.wrong_pairs:
                for p in (a, b):
                    u = self.unit_at[p]
                    if u in self.mutable_set:
                        weights[u] = weights.get(u, 0) + 6
            record = self.pool.get(current.structure)
            if record is not None:
                for u in record["support"]:
                    weights[u] = weights.get(u, 0) + 2
                groups.extend(record["groups"])
        for record in active[:4]:
            for u in record["support"]:
                weights[u] = weights.get(u, 0) + 1
            groups.extend(record["groups"])
        for u in list(weights):
            for v in self.neighbors[u]:
                if v in self.mutable_set:
                    weights.setdefault(v, 1)
        if not weights:
            weights = dict.fromkeys(self.mutable, 1)
        bag = []
        for u, weight in weights.items():
            bag.extend([u] * min(14, weight))
        return bag, groups or self.target_groups

    def _change_unit(self, chars, u):
        positions = self.units[u]
        old = "".join(chars[p] for p in positions)
        alternatives = [v for v in self.domains[u] if v != old]
        if not alternatives:
            return
        if len(positions) == 2 and self.rng.random() < .25 and old[::-1] in alternatives:
            value = old[::-1]
        elif len(positions) == 2 and self.rng.random() < .30:
            gc = [v for v in alternatives if v in ("GC", "CG")]
            value = self.rng.choice(gc or alternatives)
        else:
            value = self.rng.choice(alternatives)
        for p, b in zip(positions, value):
            chars[p] = b

    def mutate(self, seq, focus, groups, hot=False):
        if not self.mutable:
            return seq
        chars = list(seq)
        probability = self.rng.random()
        if self.macros and probability < .045:
            lo, hi, replacement = self.rng.choice(self.macros)
            chars[lo:hi + 1] = replacement
            candidate = "".join(chars)
            return candidate if self.compatible(candidate) else seq

        u = (
            self.rng.choice(focus)
            if focus and self.rng.random() < .92
            else self.rng.choice(self.mutable)
        )
        selected = {u}
        if probability < .64:
            pass
        elif probability < .81:
            near = [v for v in self.neighbors[u] if v in self.mutable_set]
            if near:
                selected.add(self.rng.choice(near))
        elif probability < .95 and groups:
            relevant = [group for group in groups if u in group]
            group = self.rng.choice(relevant or groups)
            count = min(len(group), self.rng.randint(2, 6 if hot else 4))
            selected.update(self.rng.sample(list(group), count))
        elif self.helices and self.rng.random() < .6:
            units = [
                self.unit_at[a] for a, _ in self.rng.choice(self.helices)
                if self.unit_at[a] in self.mutable_set
            ]
            if units:
                start = self.rng.randrange(len(units))
                selected.update(units[start:start + self.rng.randint(2, 6)])
        else:
            bag = list(set(focus)) if focus else self.mutable
            selected.update(
                self.rng.sample(bag, min(len(bag), self.rng.randint(2, 6)))
            )
        for v in selected:
            self._change_unit(chars, v)
        return "".join(chars)

    def _bank_add(self, bank, members, seq, value, limit=18):
        if seq in self.cache or seq in members or not math.isfinite(value):
            return
        priority = value + self.rng.random() * 1e-6
        if len(bank) >= limit and priority >= bank[-1][0]:
            return
        bisect.insort(bank, (priority, seq))
        members.add(seq)
        if len(bank) > limit:
            _, old = bank.pop()
            members.discard(old)

    def refine(self, base, active, focus, groups, steps, temperature, sweep=False):
        bank = []
        members = set()
        memo = {}

        def score(seq):
            if seq not in memo:
                memo[seq] = self.score(seq, active)
            return memo[seq]

        seq = base
        value = score(seq)
        if sweep:
            units = list(set(focus)) or list(self.mutable)
            self.rng.shuffle(units)
            for index, u in enumerate(units[:85]):
                if index % 8 == 0 and self.expired():
                    break
                old = "".join(base[p] for p in self.units[u])
                for replacement in self.domains[u]:
                    if replacement == old:
                        continue
                    chars = list(base)
                    for p, b in zip(self.units[u], replacement):
                        chars[p] = b
                    candidate = "".join(chars)
                    self._bank_add(bank, members, candidate, score(candidate))
            return bank, seq

        for step in range(steps):
            if step % 16 == 0 and self.expired():
                break
            candidate = self.mutate(seq, focus, groups, hot=temperature > .5)
            if candidate == seq:
                continue
            candidate_value = score(candidate)
            self._bank_add(bank, members, candidate, candidate_value)
            fraction = step / max(1, steps - 1)
            t = .009 + temperature * (1 - fraction) ** 1.5
            delta = candidate_value - value
            if delta <= 0 or (
                delta < 35 * t and self.rng.random() < math.exp(-delta / t)
            ):
                seq, value = candidate, candidate_value
        return bank, seq

    def _choose_candidates(self, bank, exploratory):
        ordered = []
        seen = set()
        for value, seq in sorted(bank):
            if seq not in self.cache and seq not in seen:
                seen.add(seq)
                ordered.append((value, seq))
        if not ordered:
            return [s for s in exploratory if s not in self.cache][:self.batch]
        chosen = [ordered[0][1]]
        if self.batch > 1:
            if exploratory and self.rng.random() < .18:
                alternatives = [
                    s for s in exploratory
                    if s not in self.cache and s not in chosen
                ]
                if alternatives:
                    chosen.append(self.rng.choice(alternatives))
            if len(chosen) < self.batch:
                alternatives = [
                    (value, seq) for value, seq in ordered[1:16]
                    if value <= ordered[0][0] + .6
                ]
                if alternatives:
                    _, seq = max(
                        alternatives,
                        key=lambda item: (
                            sum(a != b for a, b in zip(item[1], chosen[0]))
                            - 8 * (item[0] - ordered[0][0])
                        ),
                    )
                    chosen.append(seq)
                elif len(ordered) > 1:
                    chosen.append(ordered[1][1])
        return chosen

    def _near_best(self):
        near = [
            r for r in self.elites
            if r.valid and r.bp_distance <= 24 and r.gap <= 3.5
        ]
        return min(near, key=self.metric) if near else None

    def _factor(self, key, positions, energy, seq):
        descriptor = self.factor_tables.get(key)
        if descriptor is None:
            descriptor = dict(
                key=key,
                positions=positions,
                getter=_getter(positions, self.n),
                units=frozenset(
                    self.unit_at[p] for p in positions
                    if self.unit_at[p] in self.mutable_set
                ),
                values={},
            )
            self.factor_tables[key] = descriptor
        getter = descriptor["getter"]
        signature = seq if getter is None else getter(seq)
        descriptor["values"][signature] = int(round(100 * energy))
        return descriptor

    def _factor_value(self, descriptor, structure, seq):
        getter = descriptor["getter"]
        signature = seq if getter is None else getter(seq)
        values = descriptor["values"]
        if signature in values:
            return values[signature]
        data = self._loop_data(seq, structure)
        for key, (positions, energy) in data.items():
            other = self.factor_tables.get(key)
            if other is None:
                continue
            get = other["getter"]
            sig = seq if get is None else get(seq)
            cache = other["values"]
            if len(cache) > 3000:
                cache.clear()
            cache[sig] = int(round(100 * energy))
        return values[signature]

    def _constraint_repair(self, base, until):
        """Solve exact, multivalued local energy-difference factor models."""
        if (
            self.loop_fn is None or not base.valid or base.extra
            or not base.missing or base.bp_distance > 20
        ):
            return base
        try:
            from ortools.sat.python import cp_model
        except Exception:
            return base

        best = base
        for attempt in range(2):
            now = time.monotonic()
            if self.expired() or until - now < .8 or best.extra or best.solved:
                break
            stop = until if attempt else now + .62 * (until - now)
            try:
                target_data = self._loop_data(best.seq, self.target)
                self.add_rival(best.structure, best.seq)
                current_record = self.pool[best.structure]
                records = [current_record]
                current_support = set(current_record["support"])

                # A nearby deletion competitor can otherwise undo the repair.
                for record in self.active_rivals(best.seq, cap=9):
                    if (
                        record is current_record or record["extra"]
                        or not current_support.intersection(record["support"])
                        or self.difference(best.seq, record) < -.25
                    ):
                        continue
                    records.append(record)
                    break

                models = []
                all_dependencies = []
                support = set()
                for record in records:
                    rival = record["structure"]
                    rival_data = self._loop_data(best.seq, rival)
                    factors = []
                    for data, other, sign, structure in (
                        (target_data, rival_data, 1, self.target),
                        (rival_data, target_data, -1, rival),
                    ):
                        for key in set(data) - set(other):
                            positions, energy = data[key]
                            descriptor = self._factor(
                                key, positions, energy, best.seq
                            )
                            factors.append((sign, structure, descriptor, energy))
                            support.update(descriptor["units"])
                            all_dependencies.append(descriptor["units"])
                    models.append(factors)
                if not support:
                    break

                weights = {u: 1.0 + self.rng.random() * 2 for u in support}
                for pair in best.wrong_pairs:
                    for p in pair:
                        u = self.unit_at[p]
                        if u in weights:
                            weights[u] += 22
                        for q in range(max(0, p - 2), min(self.n, p + 3)):
                            v = self.unit_at[q]
                            if v in weights:
                                weights[v] += 4
                selected = set(sorted(support, key=lambda u: -weights[u])[:30])

                domains = {}
                for u in selected:
                    old = "".join(best.seq[p] for p in self.units[u])
                    alternatives = []
                    for replacement in self.domains[u]:
                        if replacement == old:
                            continue
                        chars = list(best.seq)
                        for p, b in zip(self.units[u], replacement):
                            chars[p] = b
                        candidate = "".join(chars)
                        delta = self.difference(candidate, current_record)
                        alternatives.append((
                            delta + self.rng.random() * .0001, replacement
                        ))
                    alternatives.sort()
                    alternatives = [value for _, value in alternatives]
                    if attempt or self.repair_count % 3 == 0:
                        if len(alternatives) > 1 and self.rng.random() < .55:
                            k = self.rng.randrange(len(alternatives))
                            alternatives[0], alternatives[k] = (
                                alternatives[k], alternatives[0]
                            )
                    domains[u] = [old] + alternatives

                row_cap = min(
                    7000, max(600, int((stop - time.monotonic() - .7) * 1000))
                )
                while selected:
                    scopes = {
                        tuple(sorted(deps & selected))
                        for deps in all_dependencies
                    }
                    products = []
                    total = 0
                    largest = 0
                    for scope in scopes:
                        size = math.prod(len(domains[u]) for u in scope)
                        products.append((scope, size))
                        total += size
                        largest = max(largest, len(scope))
                    if total <= row_cap and largest <= 8:
                        break
                    gains = {}
                    for scope, size in products:
                        for u in scope:
                            gains[u] = gains.get(u, 0.0) + size / len(domains[u])
                    if not gains:
                        break
                    u = max(
                        gains,
                        key=lambda v: gains[v] / (weights[v] ** .8)
                    )
                    if len(domains[u]) > 2 and largest <= 8:
                        domains[u].pop()
                    else:
                        selected.remove(u)
                    if time.monotonic() + .5 >= stop:
                        break
                if not selected or time.monotonic() + .5 >= stop:
                    continue

                problem = cp_model.CpModel()
                ordered_units = sorted(selected)
                variables = {
                    u: problem.NewIntVar(0, len(domains[u]) - 1, "u%d" % u)
                    for u in ordered_units
                }
                changed = {}
                for u in ordered_units:
                    b = problem.NewBoolVar("c%d" % u)
                    problem.Add(variables[u] != 0).OnlyEnforceIf(b)
                    problem.Add(variables[u] == 0).OnlyEnforceIf(b.Not())
                    changed[u] = b
                problem.Add(sum(changed.values()) >= 1)

                gaps = []
                gap_bounds = []
                interrupted = False
                table_end = stop - min(1.0, max(.45, .20 * (stop - now)))

                for model_index, factors in enumerate(models):
                    grouped = {}
                    for sign, structure, descriptor, energy in factors:
                        deps = tuple(sorted(descriptor["units"] & selected))
                        grouped.setdefault(deps, []).append(
                            (sign, structure, descriptor, energy)
                        )
                    constant = 0
                    factor_variables = []
                    lower = 0
                    upper = 0
                    for deps, group in grouped.items():
                        if not deps:
                            constant += sum(
                                sign * int(round(100 * energy))
                                for sign, _, _, energy in group
                            )
                            continue
                        rows = []
                        choices = [range(len(domains[u])) for u in deps]
                        for row_index, assignment in enumerate(
                            itertools.product(*choices)
                        ):
                            if row_index % 32 == 0 and (
                                self.expired() or time.monotonic() >= table_end
                            ):
                                interrupted = True
                                break
                            chars = list(best.seq)
                            for u, value in zip(deps, assignment):
                                if value:
                                    for p, b in zip(
                                        self.units[u], domains[u][value]
                                    ):
                                        chars[p] = b
                            seq = "".join(chars)
                            value = sum(
                                sign * self._factor_value(
                                    descriptor, structure, seq
                                )
                                for sign, structure, descriptor, _ in group
                            )
                            rows.append(tuple(assignment) + (value,))
                        if interrupted:
                            break
                        lo = min(row[-1] for row in rows)
                        hi = max(row[-1] for row in rows)
                        if lo == hi:
                            constant += lo
                        else:
                            variable = problem.NewIntVar(
                                lo, hi, "f%d_%d" % (
                                    model_index, len(factor_variables)
                                )
                            )
                            problem.AddAllowedAssignments(
                                [variables[u] for u in deps] + [variable], rows
                            )
                            factor_variables.append(variable)
                            lower += lo
                            upper += hi
                    if interrupted:
                        break
                    lo, hi = constant + lower, constant + upper
                    gap = problem.NewIntVar(lo, hi, "g%d" % model_index)
                    problem.Add(gap == constant + sum(factor_variables))
                    gaps.append(gap)
                    gap_bounds.append((lo, hi))
                if interrupted or not gaps:
                    continue

                worst = problem.NewIntVar(
                    max(lo for lo, _ in gap_bounds),
                    max(hi for _, hi in gap_bounds), "worst"
                )
                problem.AddMaxEquality(worst, gaps)
                problem.Minimize(10000 * worst + sum(changed.values()))
                solver = cp_model.CpSolver()
                solver.parameters.num_search_workers = self.batch
                solver.parameters.random_seed = self.rng.randrange(1, 2 ** 30)
                solver.parameters.max_time_in_seconds = min(
                    .40, max(.03, stop - time.monotonic() - .25)
                )
                status = solver.Solve(problem)
                if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                    continue

                optimum = int(solver.Value(worst))
                first_assignment = [
                    int(solver.Value(variables[u])) for u in ordered_units
                ]

                def make_sequence(assignment):
                    chars = list(best.seq)
                    for u, value in zip(ordered_units, assignment):
                        if value:
                            for p, b in zip(self.units[u], domains[u][value]):
                                chars[p] = b
                    return "".join(chars)

                candidates = []
                candidate_set = set()
                first = make_sequence(first_assignment)
                # Equality is intentionally feasible: judge tie-breaking counts.
                problem.Add(worst <= max(0, optimum))
                for index in range(7):
                    if self.expired() or time.monotonic() + .12 >= stop:
                        break
                    problem.Minimize(sum(
                        self.rng.randint(18, 35) * changed[u]
                        for u in ordered_units
                    ))
                    solver.parameters.max_time_in_seconds = min(
                        .14, max(.015, stop - time.monotonic() - .08)
                    )
                    status = solver.Solve(problem)
                    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                        break
                    assignment = [
                        int(solver.Value(variables[u])) for u in ordered_units
                    ]
                    seq = make_sequence(assignment)
                    if seq not in self.cache and seq not in candidate_set:
                        candidates.append(seq)
                        candidate_set.add(seq)
                    problem.AddForbiddenAssignments(
                        [variables[u] for u in ordered_units], [assignment]
                    )
                    if index == 3 and optimum < 0:
                        problem.Add(worst <= max(optimum, -5))

                if first not in self.cache and first not in candidate_set:
                    candidates.append(first)
                for start in range(0, len(candidates), self.batch):
                    if self.expired() or time.monotonic() >= until:
                        break
                    results = self.evaluate(candidates[start:start + self.batch])
                    if self.best is not None and self.best.solved:
                        return self.best
                    if results:
                        candidate = min(results, key=self.metric)
                        if self.metric(candidate) < self.metric(best):
                            best = candidate
            except Exception:
                break
        return best

    def _repair_regions(self, base):
        wrong = {p for pair in base.wrong_pairs for p in pair}
        regions = set()
        for p in wrong:
            containing = [i for i, j in self.pairs if i <= p <= j]
            containing.sort(key=lambda i: self.pt[i] - i)
            added = 0
            for i in containing:
                while (
                    self.parent[i] >= 0
                    and self.parent[i] == i - 1
                    and self.pt[self.parent[i]] == self.pt[i] + 1
                ):
                    i = self.parent[i]
                j = self.pt[i]
                if 16 <= j - i + 1 <= 165 and (i, j) not in regions:
                    regions.add((i, j))
                    added += 1
                if added >= 3:
                    break
        ranked = []
        for lo, hi in regions:
            covered = sum(lo <= p <= hi for p in wrong)
            visits = self.repair_visits.get((lo, hi), 0)
            priority = covered / ((hi - lo + 1) ** .55) / (1 + .22 * visits)
            ranked.append((-priority, hi - lo + 1, lo, hi))
        ranked.sort()
        return [(lo, hi) for _, _, lo, hi in ranked[:5]]

    def _motif_repair(self, base, until):
        regions = self._repair_regions(base)
        if not regions:
            return base
        tool = getattr(self.model, "vienna185_inverse_fold", None)
        best = base
        for region_index, (lo, hi) in enumerate(regions[:3]):
            if time.monotonic() + .4 >= until or self.expired():
                break
            self.repair_visits[(lo, hi)] = self.repair_visits.get((lo, hi), 0) + 1
            local_locked = {
                p - lo: b for p, b in self.locked.items() if lo <= p <= hi
            }
            local = _Search(
                self.target[lo:hi + 1], self.model, self.run, self.rng,
                full=False, locked=local_locked
            )
            local.end = min(self.end, until)
            chunk = best.seq[lo:hi + 1]
            local.evaluate([chunk])
            bad = [
                local.unit_at[p - lo]
                for pair in best.wrong_pairs for p in pair
                if lo <= p <= hi
                and local.unit_at[p - lo] in local.mutable_set
            ] or local.mutable
            seeds = [chunk]
            seeds.extend(_min_energy_starts(local, count=2))
            if local.mutable:
                for attempt in range(3):
                    seq = chunk
                    for _ in range(2 + attempt * 2):
                        seq = local.mutate(seq, bad, local.target_groups, hot=True)
                    seeds.append(seq)

            replacements = []
            for start in seeds:
                if time.monotonic() + .3 >= until or self.expired():
                    break
                replacement = start
                if tool is not None:
                    allowance = min(
                        .65 if local.n < 80 else 1.0,
                        max(0.0, until - time.monotonic() - .2)
                    )
                    if allowance >= .15:
                        try:
                            answer = tool(
                                start, local.target, max_seconds=allowance,
                                locked=tuple(sorted(local_locked)),
                                give_up=False,
                                seed=self.rng.randrange(1, 2 ** 31)
                            )
                            candidate = answer.get("sequence")
                            if local.compatible(candidate):
                                replacement = candidate
                        except Exception:
                            pass
                local.evaluate([replacement])
                if local.compatible(replacement):
                    replacements.append(replacement)
                if len(replacements) >= self.batch:
                    results = self.evaluate([
                        best.seq[:lo] + seq + best.seq[hi + 1:]
                        for seq in replacements
                    ])
                    replacements = []
                    if self.best is not None and self.best.solved:
                        return self.best
                    if results:
                        candidate = min(results, key=self.metric)
                        if self.metric(candidate) < self.metric(best):
                            best = candidate

            if replacements and time.monotonic() < until:
                results = self.evaluate([
                    best.seq[:lo] + seq + best.seq[hi + 1:]
                    for seq in replacements
                ])
                if results:
                    candidate = min(results, key=self.metric)
                    if self.metric(candidate) < self.metric(best):
                        best = candidate
                if self.best is not None and self.best.solved:
                    return self.best

            if (
                local.best is not None and not local.best.solved
                and time.monotonic() + .5 < until
            ):
                allowance = min(2.3, max(0.0, until - time.monotonic() - .2))
                result = local.search([local.best.seq] + seeds[:2], allowance)
                if result is not None:
                    results = self.evaluate([
                        best.seq[:lo] + result.seq + best.seq[hi + 1:]
                    ])
                    if results and self.metric(results[0]) < self.metric(best):
                        best = results[0]
                    if self.best is not None and self.best.solved:
                        return self.best

            if local.best is not None and local.best.solved:
                macro = (lo, hi, local.best.seq)
                if macro not in self.macros:
                    self.macros.append(macro)
                    self.macros = self.macros[-35:]
            if region_index == 0 and self.metric(best) < self.metric(base):
                return best
        return best

    def _polish(self, base, until, doubles=False):
        active = self.active_rivals(base.seq, cap=10)
        record = self.pool.get(base.structure)
        if record is not None and all(r is not record for r in active):
            active.insert(0, record)
        weights = {}
        for pair in base.wrong_pairs:
            for p in pair:
                u = self.unit_at[p]
                if u in self.mutable_set:
                    weights[u] = weights.get(u, 0) + 12
                    for v in self.neighbors[u]:
                        if v in self.mutable_set:
                            weights[v] = weights.get(v, 0) + 1
                for q in range(max(0, p - 2), min(self.n, p + 3)):
                    v = self.unit_at[q]
                    if v in self.mutable_set:
                        weights[v] = weights.get(v, 0) + 2
        if record is not None:
            for u in record["support"]:
                weights[u] = weights.get(u, 0) + 3
        units = list(weights)
        self.rng.shuffle(units)
        units.sort(key=lambda u: -weights[u])
        units = units[:22 if doubles else 70]
        if not units:
            return base
        alternatives = {
            u: [
                value for value in self.domains[u]
                if value != "".join(base.seq[p] for p in self.units[u])
            ]
            for u in units
        }
        bank = []
        members = set()
        cutoff = max(.00001, float(base.gap) + .015)

        def consider(changes):
            chars = list(base.seq)
            for u, value in changes:
                for p, b in zip(self.units[u], value):
                    chars[p] = b
            seq = "".join(chars)
            if seq in self.cache or seq in members:
                return
            bound, soft = self.lower_bound(seq, active)
            if bound <= cutoff:
                self._bank_add(
                    bank, members, seq,
                    bound + .025 * soft + self.rng.random() * .0002,
                    limit=110 if doubles else 180
                )

        if doubles:
            for ai, u in enumerate(units):
                if time.monotonic() + .12 >= until or self.expired():
                    break
                for v in units[ai + 1:]:
                    if time.monotonic() + .12 >= until:
                        break
                    for x in alternatives[u]:
                        if time.monotonic() + .12 >= until:
                            break
                        for y in alternatives[v]:
                            consider(((u, x), (v, y)))
        else:
            for u in units:
                if time.monotonic() + .12 >= until or self.expired():
                    break
                for x in alternatives[u]:
                    consider(((u, x),))

        best = base
        pending = [seq for _, seq in bank]
        evaluated = 0
        while pending and time.monotonic() + .15 < until and not self.expired():
            if evaluated and evaluated % 12 == 0:
                active = self.active_rivals(best.seq, cap=10)
                ranked = []
                for seq in pending:
                    bound, soft = self.lower_bound(seq, active)
                    if bound <= max(.00001, best.gap + .015):
                        ranked.append((
                            bound + .025 * soft + self.rng.random() * .0002, seq
                        ))
                ranked.sort()
                pending = [seq for _, seq in ranked]
                if not pending:
                    break
            batch = pending[:self.batch]
            del pending[:self.batch]
            results = self.evaluate(batch)
            evaluated += len(batch)
            if self.best is not None and self.best.solved:
                return self.best
            if results:
                candidate = min(results, key=self.metric)
                if self.metric(candidate) + 1e-8 < self.metric(best):
                    best = candidate
                    if (
                        best.bp_distance < base.bp_distance
                        or best.gap < base.gap - .09
                    ):
                        return best
        return best

    def repair(self, base, seconds):
        until = min(self.end, time.monotonic() + seconds)
        self.repair_count += 1
        best = base
        try:
            deletion = not best.extra and best.bp_distance <= 20
            if deletion:
                best = self._constraint_repair(
                    best, min(until, time.monotonic() + min(7.0, seconds * .48))
                )
                if best.solved or self.expired():
                    return best

            # Cheap exhaustive moves are preferable to redesigning an already
            # correct surrounding module when only a tie or one pair remains.
            if best.bp_distance <= 6 and best.gap <= .4:
                best = self._polish(
                    best,
                    min(until, time.monotonic() + min(3.5, seconds * .23)),
                    doubles=False
                )
                if best.solved or self.expired():
                    return best
                if time.monotonic() + .5 < until:
                    candidate = self._polish(
                        best,
                        min(until, time.monotonic() + min(4.5, seconds * .28)),
                        doubles=True
                    )
                    if self.metric(candidate) < self.metric(best):
                        best = candidate
                if best.solved or self.expired():
                    return best

            if time.monotonic() + .7 < until:
                motif_until = min(
                    until, time.monotonic() + min(6.0, seconds * .38)
                )
                best = self._motif_repair(best, motif_until)
            if best.solved or self.expired():
                return best
            if time.monotonic() + .4 < until:
                candidate = self._polish(best, until, doubles=False)
                if self.metric(candidate) < self.metric(best):
                    best = candidate
        except Exception:
            pass
        return best

    def search(self, starts, seconds, yield_on_stall=True):
        now = time.monotonic()
        self.end = min(
            now + max(0.0, seconds),
            now + max(0.0, self.run.remaining() - 1.2)
        )
        started = now
        observed = self.evaluate(starts)
        if self.best is not None and self.best.solved:
            return self.best
        if not observed and not self.elites:
            return self.best
        current = min(observed or self.elites, key=self.metric)
        self.add_static_rivals(current.seq)

        while not self.expired() and self.mutable:
            if self.best is not None and self.best.solved:
                break
            now = time.monotonic()
            if (
                self.full and yield_on_stall
                and now - started > 55
                and now - self.last_improvement > 65
            ):
                break
            self.round += 1
            self.stale += 1
            near = self._near_best() if self.full else None
            if near is not None:
                interval = 9.0 if near.bp_distance <= 6 else 20.0
                if (
                    now - self.last_repair >= interval
                    and self.end - now > 3 and self.run.remaining() > 4
                ):
                    _phase(self.run, "focused_repair")
                    allowance = min(
                        18.0, max(2.0, .10 * self.run.remaining()),
                        self.end - time.monotonic() - .2
                    )
                    repaired = self.repair(near, allowance)
                    self.last_repair = time.monotonic()
                    _phase(self.run, "negative_design")
                    if self.best is not None and self.best.solved:
                        break
                    if repaired is not None:
                        current = repaired

            if self.elites and (
                self.round % 13 == 0 or self.rng.random() < .08
            ):
                count = min(len(self.elites), 4 if self.stale < 35 else 9)
                current = self.rng.choice(self.elites[:count])
            if near is not None and self.rng.random() < .35:
                current = near

            self.energy_bias = (
                self.rng.uniform(-.0004, .0004)
                if current.gap <= .15 and current.bp_distance <= 18 else .0008
            )
            self.add_rival(current.structure, current.seq)
            active = self.active_rivals(current.seq)
            focus, groups = self.focus(current, active)
            bank = []
            exploratory = []
            sweep = self.round % 6 == 1
            if sweep:
                found, last = self.refine(
                    current.seq, active, focus, groups, 0, 0, sweep=True
                )
                bank.extend(found)
                exploratory.append(last)

            for replica in range(1 if sweep else 2):
                if self.expired():
                    break
                base = current.seq
                if replica and self.elites and self.rng.random() < .35:
                    base = self.rng.choice(
                        self.elites[:min(6, len(self.elites))]
                    ).seq
                if replica and (self.stale > 25 or self.round % 19 == 0):
                    for _ in range(self.rng.randint(3, 8)):
                        base = self.mutate(base, focus, groups, hot=True)
                temperature = .09 if replica == 0 else .36
                if self.stale > 18:
                    temperature *= 2
                if self.stale > 65:
                    temperature *= 1.6
                found, last = self.refine(
                    base, active, focus, groups,
                    125 if self.full else 175, temperature
                )
                bank.extend(found)
                exploratory.append(last)

            candidates = self._choose_candidates(bank, exploratory)
            if not candidates and not self.expired():
                seq = current.seq
                for _ in range(3 + min(12, self.stale // 10)):
                    seq = self.mutate(seq, focus, groups, hot=True)
                candidates = [seq]
            results = self.evaluate(candidates)
            if self.best is not None and self.best.solved:
                break
            if results:
                candidate = min(results, key=self.metric)
                delta = self.metric(candidate) - self.metric(current)
                temperature = .18 + min(self.stale, 100) * .006
                if delta <= 1e-8 or (
                    delta < 20 * temperature
                    and self.rng.random()
                    < .16 * math.exp(-max(0.0, delta) / temperature)
                ):
                    current = candidate
            if self.stale and self.stale % 35 == 0 and self.elites:
                current = self.rng.choice(
                    self.elites[:min(7, len(self.elites))]
                )
        return self.best


def _modules(search, maximum=140):
    selected = []

    def visit(i):
        j = search.pt[i]
        if j - i + 1 <= maximum:
            if j - i + 1 >= 12:
                selected.append((i, j))
            return
        for child in search.children.get(i, ()):
            visit(child)

    for i in search.children.get(-1, ()):
        visit(i)
    return selected


def _min_energy_starts(search, count=2):
    tool = getattr(search.model, "vienna185_min_energy_sequence", None)
    if tool is None:
        return []
    starts = []
    for attempt in range(count):
        if search.run.remaining() < 2 or search.expired():
            break
        fixed = ["N"] * search.n
        for p, b in search.locked.items():
            fixed[p] = b
        probability = (.46, .73, .88)[attempt % 3]
        for helix in search.helices:
            if len(helix) < 3:
                continue
            for i, j in helix:
                if search.rng.random() > probability:
                    continue
                domain = search.domains[search.unit_at[i]]
                if not domain:
                    continue
                gc = [value for value in domain if value in ("GC", "CG")]
                value = search.rng.choice(gc or domain)
                fixed[i], fixed[j] = value
        try:
            for seq, _ in tool(search.target, fixed="".join(fixed), k=1):
                if search.compatible(seq):
                    starts.append(seq)
        except Exception:
            pass
    return starts


def _native_start(search, start, seconds):
    tool = getattr(search.model, "vienna185_inverse_fold", None)
    seconds = min(seconds, max(0.0, search.end - time.monotonic() - .2))
    if (
        tool is None or seconds < .1
        or search.run.remaining() < seconds + 1.5
    ):
        return None
    try:
        answer = tool(
            start, search.target, max_seconds=seconds,
            locked=tuple(sorted(search.locked)),
            give_up=search.n > 160,
            seed=search.rng.randrange(1, 2 ** 31)
        )
        seq = answer.get("sequence")
        return seq if search.compatible(seq) else None
    except Exception:
        return None


def _attempt(target, model, run, rng, seconds):
    locked = getattr(model, "locked", {})
    full = _Search(target, model, run, rng, full=True, locked=locked)
    begun = time.monotonic()
    deadline = min(
        begun + max(0.0, seconds),
        begun + max(0.0, run.remaining() - 1.25)
    )
    full.end = deadline
    _phase(run, "initialization")
    starts = _min_energy_starts(full, count=2)
    rinfo = _qu.extract_rules(model, target, full.pairs)
    supplied = getattr(model, "start", None)
    if supplied and full.compatible(supplied):
        starts.append(supplied)
        if rinfo["constrained"]:
            starts.append(_qu.repair_seq_quota(supplied, rinfo, rng))
    for es in (getattr(model, "extra_starts", None) or [])[:6]:
        if es and full.compatible(es) and es not in starts:
            starts.append(es)
            if rinfo["constrained"]:
                starts.append(_qu.repair_seq_quota(es, rinfo, rng))
    starts.append(full.random_sequence())
    if rinfo["constrained"]:
        extra_rep = []
        for s in starts[:4]:
            _, _, _, tot = _qu.counts_and_shortfall(s, rinfo)
            if tot > 0:
                extra_rep.append(_qu.repair_seq_quota(s, rinfo, rng))
        starts.extend(extra_rep[:3])
    full.evaluate(starts)
    if full.best is not None and full.best.solved:
        return full
    if not full.elites:
        return full

    assembled = min(full.elites, key=full.metric).seq
    if len(target) > 160 and deadline - time.monotonic() > 20:
        _phase(run, "motif_design")
        regions = _modules(full)
        stage_end = min(
            deadline - 8.0,
            time.monotonic() + min(65.0, .42 * seconds)
        )
        for index, (lo, hi) in enumerate(regions):
            if run.remaining() < 6 or time.monotonic() >= stage_end:
                break
            local = _Search(
                target[lo:hi + 1], model, run, rng, full=False,
                locked={p - lo: b for p, b in locked.items() if lo <= p <= hi}
            )
            local.end = stage_end
            chunk = assembled[lo:hi + 1]
            if not local.evaluate([chunk]):
                continue
            if not local.best.solved:
                available = max(0.0, stage_end - time.monotonic())
                allowance = min(
                    21.0,
                    max(3.0, available / max(1, len(regions) - index)),
                    available
                )
                begin = time.monotonic()
                native = _native_start(local, chunk, min(.9, allowance * .12))
                seeds = [chunk]
                if native is not None:
                    seeds.append(native)
                local.search(
                    seeds, max(0.0, allowance - (time.monotonic() - begin))
                )
            if local.best is not None:
                replacement = local.best.seq
                assembled = assembled[:lo] + replacement + assembled[hi + 1:]
                full.evaluate([assembled])
                if local.best.solved:
                    full.macros.append((lo, hi, replacement))
                if full.best is not None and full.best.solved:
                    return full

    _phase(run, "negative_design")
    seeds = [assembled]
    if full.best is not None:
        seeds.append(full.best.seq)
    if deadline - time.monotonic() > 35:
        native = _native_start(full, assembled, 1.8)
        if native is not None:
            seeds.append(native)
    full.search(seeds, max(0.0, deadline - time.monotonic()))
    return full


def _fallback(target, model, run, rng):
    try:
        search = _Search(
            target, model, run, rng,
            full=True, locked=getattr(model, "locked", {})
        )
        existing = getattr(run, "best", None)
        seq = (
            existing.seq
            if existing is not None and search.compatible(existing.seq)
            else search.random_sequence()
        )
        initial = search.evaluate([seq])
        if not initial:
            return existing.seq if existing is not None else None
        current = initial[0]
        best = current
        while run.remaining() > 1.3 and not best.solved and search.mutable:
            focus = [
                search.unit_at[p]
                for pair in current.wrong_pairs for p in pair
                if search.unit_at[p] in search.mutable_set
            ] or search.mutable
            candidates = []
            for _ in range(search.batch):
                candidate = current.seq
                for _ in range(1 if rng.random() < .8 else rng.randint(2, 5)):
                    candidate = search.mutate(candidate, focus, [], hot=True)
                candidates.append(candidate)
            for result in search.evaluate(candidates):
                if result.key < best.key:
                    best = result
                delta = search.metric(result) - search.metric(current)
                if delta <= 0 or (
                    delta < 4
                    and rng.random() < .04 * math.exp(-max(0.0, delta) / .5)
                ):
                    current = result
            if rng.random() < .04:
                current = best
        observed = getattr(run, "best", None)
        return observed.seq if observed is not None else best.seq
    except Exception:
        try:
            best = getattr(run, "best", None)
            return best.seq if best is not None else None
        except Exception:
            return None


def design(target, model, run, rng):
    try:
        archive = []
        attempt_number = 0
        while run.remaining() > 3.0:
            observed = getattr(run, "best", None)
            if observed is not None and observed.solved:
                return observed.seq
            remaining = run.remaining()
            if attempt_number and remaining < 65 and archive:
                _phase(run, "final_portfolio_repair")
                viable = [s for s in archive if s.elites]
                if viable:
                    chosen = min(
                        viable,
                        key=lambda s: min(s.metric(r) for r in s.elites)
                    )
                    seeds = [
                        r.seq for r in sorted(
                            chosen.elites, key=chosen.metric
                        )[:3]
                    ]
                    chosen.last_repair = -1e30
                    chosen.search(
                        seeds, max(0.0, run.remaining() - 1.3),
                        yield_on_stall=False
                    )
                    break

            if remaining > 230:
                allowance = 170.0
            elif remaining > 115 and attempt_number:
                allowance = remaining - 55.0
            else:
                allowance = remaining - 1.4
            allowance = max(0.0, min(170.0, allowance))
            attempt_number += 1
            if attempt_number > 1:
                _log(run, "Independent design restart %d" % attempt_number)
            before = time.monotonic()
            try:
                search = _attempt(target, model, run, rng, allowance)
            except Exception as exc:
                _log(run, "Restart recovery: " + type(exc).__name__)
                if time.monotonic() - before < .2:
                    return _fallback(target, model, run, rng)
                continue
            if search.best is not None and search.best.solved:
                return search.best.seq
            if search.elites:
                archive.append(search)
                archive.sort(
                    key=lambda s: min(s.metric(r) for r in s.elites)
                )
                archive = archive[:4]
            if time.monotonic() - before < .2:
                return _fallback(target, model, run, rng)

        best = getattr(run, "best", None)
        if best is not None:
            return best.seq
        return _fallback(target, model, run, rng)
    except Exception as exc:
        _log(run, "Recovering search: " + type(exc).__name__)
        return _fallback(target, model, run, rng)