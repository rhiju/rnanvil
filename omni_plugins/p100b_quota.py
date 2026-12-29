"""Rival-guided RNA inverse folding with coordinated helix/mismatch moves."""

import heapq
import itertools
import math
import operator
import os
import sys
import time
from collections import OrderedDict

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import quota_utils as _qu


_PAIRS = ("GC", "CG", "AU", "UA", "GU", "UG")
_PAIR_SET = frozenset(_PAIRS)


def _parse(structure):
    pt = [-1] * len(structure)
    stack = []
    for i, ch in enumerate(structure):
        if ch == "(":
            stack.append(i)
        elif ch == ")":
            j = stack.pop()
            pt[i] = j
            pt[j] = i
    return pt


def _fitness(result):
    if result.solved:
        return -1.0e6
    return float(result.gap) + 0.025 * result.bp_distance + 0.5 * getattr(result, "violations", 0)


def _field(obj, name, default=None):
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


class _Helix:
    def __init__(self, pairs, positions, flanks, combinations):
        self.pairs = pairs
        self.positions = positions
        self.flanks = flanks
        self.combinations = combinations
        self.groups = []
        self.by_pattern = {}
        self.done = set()
        self.low = float("inf")
        self.weights = []
        self.expanded = False

    def refresh(self):
        self.groups.sort(key=lambda g: g[0])
        self.low = min((g[0] for g in self.groups), default=0.0)
        self.weights = [
            math.exp(-min(60.0, max(0.0, g[0] - self.low) / 0.75))
            for g in self.groups
        ]


class _Rival:
    def __init__(self, structure, energy, extras, dependencies):
        self.structure = structure
        self.energy = energy
        self.extras = extras
        self.cache = {}
        self.keyer = None
        if dependencies is not None and len(dependencies) <= 100:
            if dependencies:
                self.keyer = operator.itemgetter(*dependencies)
            else:
                self.keyer = lambda seq: ()

    def difference(self, seq, target_energy):
        if self.keyer is not None:
            key = self.keyer(seq)
            cached = self.cache.get(key)
            if cached is not None:
                return cached
        else:
            key = None

        value = self.energy(seq, self.structure)
        difference = target_energy - value if math.isfinite(value) else -1.0e6

        if self.keyer is not None:
            if len(self.cache) >= 6000:
                self.cache.clear()
            self.cache[key] = difference
        return difference


class _Search:
    def __init__(self, target, model, run, rng):
        self.target = target
        self.model = model
        self.run = run
        self.rng = rng
        self.n = len(target)
        self.pt = _parse(target)
        self.pairs = [(i, j) for i, j in enumerate(self.pt) if j > i]
        self.pair_set = set(self.pairs)
        self.locked = dict(getattr(model, "locked", {}) or {})
        self.rinfo = _qu.extract_rules(model, target, self.pairs)
        self.extra_starts = list(getattr(model, "extra_starts", None) or [])
        self.energy = getattr(model, "vienna185_energy", model.energy)
        self.loop_energy = getattr(model, "vienna185_loop_energies", None)

        self.allowed = {}
        for i, j in self.pairs:
            self.allowed[(i, j)] = [
                p for p in _PAIRS
                if (i not in self.locked or self.locked[i] == p[0])
                and (j not in self.locked or self.locked[j] == p[1])
            ]

        self.results = {}
        self.elite = []
        self.best = None
        self.solved = None
        self.best_fitness = float("inf")
        self.last_progress = time.monotonic()

        self.helices = []
        self.position_owners = [[] for _ in target]
        self.pair_owner = [-1] * self.n
        self.archive = OrderedDict()
        self.critical = set()
        self.target_terms = None
        self.active_unpaired = []
        self.free_unpaired = [
            i for i in range(self.n)
            if self.pt[i] < 0 and i not in self.locked
        ]

        try:
            cores = int(run.resources().get("n_cores", 1))
        except Exception:
            cores = 1
        self.batch_size = max(2, min(8, 3 * cores))

    def phase(self, name):
        try:
            self.run.phase(name)
        except Exception:
            pass

    def record(self, result):
        self.results[result.seq] = result
        if result.solved:
            self.solved = result

        if self.best is None or result.key < self.best.key:
            self.best = result
            self.last_progress = time.monotonic()

        if not result.valid or not math.isfinite(result.gap):
            return

        fit = _fitness(result)
        if fit < self.best_fitness - 1.0e-7:
            self.best_fitness = fit
            self.last_progress = time.monotonic()

        # Keep several genuinely different basins, rather than many nearly
        # identical points from the same neutral plateau.
        remove = []
        for old in self.elite:
            if old.seq == result.seq:
                return
            distance = sum(a != b for a, b in zip(old.seq, result.seq))
            if distance < 4:
                if _fitness(old) <= fit:
                    return
                remove.append(old)
        if remove:
            self.elite = [r for r in self.elite if r not in remove]
        self.elite.append(result)
        self.elite.sort(key=_fitness)
        del self.elite[16:]

    def evaluate(self, seqs):
        unique = list(dict.fromkeys(seqs))
        fresh = [s for s in unique if s not in self.results]
        if fresh and self.run.remaining() > 0.25:
            try:
                values = list(self.model.evaluate_many(fresh))
                for value in values:
                    self.record(value)
            except Exception:
                for seq in fresh:
                    if self.run.remaining() < 0.3:
                        break
                    try:
                        self.record(self.model.evaluate(seq))
                    except Exception:
                        continue
                    if self.solved is not None:
                        break
        return [self.results[s] for s in unique if s in self.results]

    def term_signatures(self, seq, structure):
        if self.loop_energy is None:
            return None
        pt = _parse(structure)
        output = {}
        for term in self.loop_energy(seq, structure):
            positions = tuple(sorted(set(_field(term, "positions", ()))))
            signature = (
                _field(term, "kind", ""),
                positions,
                tuple(pt[p] for p in positions),
            )
            output[signature] = positions
        return output

    def add_rival(self, structure, witness, critical=False):
        if not structure or structure == self.target:
            return
        if critical:
            self.critical.add(structure)
        if structure in self.archive:
            self.archive.move_to_end(structure)
            return

        rpt = _parse(structure)
        rpairs = {(i, j) for i, j in enumerate(rpt) if j > i}
        extras = tuple(sorted(rpairs - self.pair_set))
        dependencies = None

        if self.target_terms is not None:
            try:
                other = self.term_signatures(witness, structure)
                if other is not None:
                    deps = set()
                    for key, positions in self.target_terms.items():
                        if key not in other:
                            deps.update(positions)
                    for key, positions in other.items():
                        if key not in self.target_terms:
                            deps.update(positions)
                    for i, j in self.pair_set.symmetric_difference(rpairs):
                        deps.add(i)
                        deps.add(j)
                    dependencies = tuple(sorted(deps))
            except Exception:
                dependencies = None

        self.archive[structure] = _Rival(
            structure, self.energy, extras, dependencies
        )
        while len(self.archive) > 280:
            victim = next(
                (s for s in self.archive if s not in self.critical), None
            )
            if victim is None:
                break
            del self.archive[victim]

    def learn(self, result):
        structure = result.structure
        if not result.valid or not structure or structure == self.target:
            return

        self.add_rival(structure, result.seq)
        rpt = _parse(structure)
        rpairs = {(i, j) for i, j in enumerate(rpt) if j > i}
        common = self.pair_set & rpairs
        removed = self.pair_set - rpairs
        added = rpairs - self.pair_set

        # Extract independent local competitors. Otherwise changing one remote
        # base can invalidate a whole archived fold and hide its other defects.
        owners = [-1] * self.n
        stack = []
        for i in range(self.n):
            j = self.pt[i]
            if 0 <= j < i and (j, i) in common:
                if stack:
                    stack.pop()
            owners[i] = stack[-1] if stack else -1
            if j > i and (i, j) in common:
                stack.append(i)

        groups = {}
        for pair in removed:
            groups.setdefault(owners[pair[0]], []).append(
                (pair[0], pair[1], 0)
            )
        for pair in added:
            groups.setdefault(owners[pair[0]], []).append(
                (pair[0], pair[1], 1)
            )

        components = []
        for arcs in groups.values():
            arcs.sort()
            component = []
            right = -1
            for arc in arcs:
                if component and arc[0] > right:
                    components.append(component)
                    component = []
                    right = -1
                component.append(arc)
                right = max(right, arc[1])
            if component:
                components.append(component)

        components.sort(key=len)
        for component in components[:8]:
            chars = list(self.target)
            for i, j, kind in component:
                if kind == 0:
                    chars[i] = chars[j] = "."
            valid = True
            for i, j, kind in component:
                if kind == 1:
                    if chars[i] != "." or chars[j] != ".":
                        valid = False
                        break
                    chars[i], chars[j] = "(", ")"
            if valid:
                local = "".join(chars)
                if local != structure:
                    self.add_rival(local, result.seq)

    def build_helices(self):
        for i, j in self.pairs:
            if i > 0 and j + 1 < self.n and self.pt[i - 1] == j + 1:
                continue
            pairs = []
            a, b = i, j
            while a < b and self.pt[a] == b:
                pairs.append((a, b))
                a += 1
                b -= 1

            c, d = pairs[-1]
            flank_set = set()
            for p in (i - 1, j + 1, c + 1, d - 1):
                if 0 <= p < self.n and self.pt[p] < 0:
                    flank_set.add(p)

            if d - c - 1 == 4 and all(
                self.pt[p] < 0 for p in range(c + 1, d)
            ):
                flank_set.update(range(c + 1, d))

            flanks = sorted(p for p in flank_set if p not in self.locked)
            alphabets = ["ACGU"] * len(flanks)
            number = 4 ** len(flanks)
            if number <= 512:
                combinations = list(itertools.product(*alphabets))
            else:
                combinations = [
                    tuple(self.base[p] for p in flanks),
                    tuple("A" for _ in flanks),
                ]
                for _ in range(510):
                    combinations.append(
                        tuple(self.rng.choice("ACGU") for _ in flanks)
                    )
                combinations = list(dict.fromkeys(combinations))

            positions = sorted(
                flank_set | {p for pair in pairs for p in pair}
            )
            h = _Helix(pairs, positions, flanks, combinations)
            hid = len(self.helices)
            self.helices.append(h)
            for p in positions:
                self.position_owners[p].append(hid)
            for a, b in pairs:
                self.pair_owner[a] = self.pair_owner[b] = hid

    def initial_patterns(self, h):
        choices = []
        for pair in h.pairs:
            allowed = self.allowed[pair]
            strong = [p for p in allowed if p in ("GC", "CG")]
            choices.append(strong or allowed)

        if any(not c for c in choices):
            return []

        count = math.prod(len(c) for c in choices)
        if count <= 32:
            patterns = list(itertools.product(*choices))
        else:
            patterns = [
                tuple(c[0] for c in choices),
                tuple(c[-1] for c in choices),
            ]
            for _ in range(30):
                patterns.append(tuple(self.rng.choice(c) for c in choices))

        current = tuple(self.base[i] + self.base[j] for i, j in h.pairs)
        patterns.append(current)
        return list(dict.fromkeys(patterns))

    def build_patterns(self, h, patterns, deadline):
        for pattern in patterns:
            if pattern in h.done:
                continue
            if time.monotonic() > deadline or self.run.remaining() < 2.0:
                break

            chars = list(self.base)
            acceptable = True
            for (i, j), pair in zip(h.pairs, pattern):
                if pair not in self.allowed[(i, j)]:
                    acceptable = False
                    break
                chars[i], chars[j] = pair
            if not acceptable:
                h.done.add(pattern)
                continue

            scored = []
            for number, combination in enumerate(h.combinations):
                if number % 128 == 0:
                    if time.monotonic() > deadline:
                        break
                for p, base in zip(h.flanks, combination):
                    chars[p] = base
                seq = "".join(chars)
                value = self.energy(seq, self.target)
                if math.isfinite(value):
                    template = "".join(chars[p] for p in h.positions)
                    scored.append((value, template))

            if not scored:
                continue
            scored = sorted(set(scored))
            minimum = scored[0][0]

            # Retain both excellent target-energy moves and diverse nearby
            # alternatives, including some useful non-minimal mismatches.
            chosen = scored[:20]
            nearby = [x for x in scored if x[0] <= minimum + 1.5]
            wider = [x for x in scored if x[0] <= minimum + 3.0]
            if nearby:
                chosen += self.rng.sample(nearby, min(16, len(nearby)))
            if wider:
                chosen += self.rng.sample(wider, min(4, len(wider)))
            chosen = sorted(set(chosen))

            group = (minimum, chosen, pattern)
            h.groups.append(group)
            h.by_pattern[pattern] = group
            h.done.add(pattern)

        if not h.groups:
            template = "".join(self.base[p] for p in h.positions)
            pattern = tuple(self.base[i] + self.base[j] for i, j in h.pairs)
            group = (self.minimum_energy, [(self.minimum_energy, template)],
                     pattern)
            h.groups.append(group)
            h.by_pattern[pattern] = group

        h.refresh()

    def expand(self, hid):
        h = self.helices[hid]
        if h.expanded:
            return

        choices = [self.allowed[p] for p in h.pairs]
        if any(not c for c in choices):
            h.expanded = True
            return

        if math.prod(len(c) for c in choices) <= 216:
            patterns = list(itertools.product(*choices))
        else:
            patterns = self.initial_patterns(h)
            bases = [g[2] for g in h.groups[:4]]
            for pattern in bases:
                for k, allowed in enumerate(choices):
                    for pair in allowed:
                        changed = list(pattern)
                        changed[k] = pair
                        patterns.append(tuple(changed))
            patterns = list(dict.fromkeys(patterns))
            if len(patterns) > 80:
                patterns = patterns[:16] + self.rng.sample(patterns[16:], 64)

        self.build_patterns(
            h, patterns,
            time.monotonic() + min(3.0, self.run.remaining() * 0.05)
        )
        h.expanded = True

    def pick_template(self, h):
        group = self.rng.choices(h.groups, weights=h.weights, k=1)[0]
        variants = group[1]
        index = min(len(variants) - 1,
                    int((self.rng.random() ** 2.0) * len(variants)))
        return variants[index][1]

    @staticmethod
    def apply(chars, h, template):
        for p, base in zip(h.positions, template):
            chars[p] = base

    def focus(self, result):
        weights = [0.25] * len(self.helices)
        for i, j in result.missing:
            for p in (i, j):
                hid = self.pair_owner[p]
                if hid >= 0:
                    weights[hid] += 3.0
        for i, j in result.extra:
            for p in (i, j):
                for hid in self.position_owners[p]:
                    weights[hid] += 1.0
        return weights

    def active_rivals(self, result):
        et = result.target_energy
        if et is None or not math.isfinite(et):
            et = self.energy(result.seq, self.target)

        entries = list(self.archive.values())
        scored = [(r.difference(result.seq, et), k, r)
                  for k, r in enumerate(entries)]
        scored.sort(key=lambda x: x[0], reverse=True)

        chosen = {}
        critical_entries = [
            item for item in scored if item[2].structure in self.critical
        ]
        for _, _, rival in critical_entries[:40]:
            chosen[rival.structure] = rival

        dynamic = [
            item for item in scored
            if item[2].structure not in self.critical
        ]
        for _, _, rival in dynamic[:12]:
            chosen[rival.structure] = rival
        for rival in entries[-7:]:
            chosen[rival.structure] = rival

        invalid = []
        for gap, age, rival in dynamic:
            if gap > -1.0e5:
                continue
            bad = sum(
                result.seq[i] + result.seq[j] not in _PAIR_SET
                for i, j in rival.extras
            )
            invalid.append((bad, -age, rival))
        invalid.sort(key=lambda item: (item[0], item[1]))
        for _, _, rival in invalid[:5]:
            chosen[rival.structure] = rival

        if entries:
            for rival in self.rng.sample(entries, min(3, len(entries))):
                chosen[rival.structure] = rival

        active = list(chosen.values())
        active.sort(
            key=lambda r: r.difference(result.seq, et), reverse=True
        )
        return active

    def proposals(self, current, step):
        rng = self.rng
        source = current.seq
        weights = self.focus(current)
        count = len(self.helices)
        output = {}

        def emit(chars):
            seq = "".join(chars)
            if seq != source and seq not in self.results:
                output[seq] = None

        if count:
            ordered = sorted(
                range(count),
                key=lambda k: weights[k] * (0.7 + rng.random()),
                reverse=True,
            )

            for hid in ordered[:min(6, count)]:
                h = self.helices[hid]
                groups = list(h.groups[:4])
                attempts = 0
                while len(groups) < min(8, len(h.groups)) and attempts < 30:
                    group = rng.choices(h.groups, weights=h.weights, k=1)[0]
                    if group not in groups:
                        groups.append(group)
                    attempts += 1

                for group in groups:
                    variants = group[1]
                    templates = [v[1] for v in variants[:4]]
                    for _ in range(2):
                        templates.append(rng.choice(variants)[1])
                    for template in templates:
                        chars = list(source)
                        self.apply(chars, h, template)
                        emit(chars)

            links = []
            for i, j in current.extra:
                a, b = self.pair_owner[i], self.pair_owner[j]
                if a >= 0 and b >= 0 and a != b:
                    links.append((a, b))

            for _ in range(90):
                u = rng.random()
                number = 1 if u < 0.45 else (2 if u < 0.92 else 3)
                number = min(number, count)
                ids = []
                if number >= 2 and links and rng.random() < 0.6:
                    ids.extend(rng.choice(links))
                attempts = 0
                while len(set(ids)) < number and attempts < 20:
                    ids.append(rng.choices(range(count), weights=weights, k=1)[0])
                    ids = list(dict.fromkeys(ids))
                    attempts += 1
                chars = list(source)
                for hid in ids[:number]:
                    h = self.helices[hid]
                    self.apply(chars, h, self.pick_template(h))
                emit(chars)

            # Recombine independently learned helix/mismatch assignments.
            if len(self.elite) > 1:
                for _ in range(8):
                    other = rng.choice(self.elite).seq
                    chars = list(source)
                    number = min(count, rng.randint(2, 6))
                    for hid in rng.sample(range(count), number):
                        for p in self.helices[hid].positions:
                            chars[p] = other[p]
                    emit(chars)

        pair_candidates = list(dict.fromkeys(
            (min(i, self.pt[i]), max(i, self.pt[i]))
            for pair in current.wrong_pairs for i in pair if self.pt[i] >= 0
        ))
        if not pair_candidates:
            pair_candidates = list(self.pairs)
        rng.shuffle(pair_candidates)
        for i, j in pair_candidates[:10]:
            for pair in self.allowed[(i, j)]:
                if pair == source[i] + source[j]:
                    continue
                chars = list(source)
                chars[i], chars[j] = pair
                emit(chars)

        wrong_unpaired = list(dict.fromkeys(
            p for pair in current.wrong_pairs for p in pair
            if self.pt[p] < 0 and p not in self.locked
        ))
        unpaired = wrong_unpaired + self.active_unpaired
        if not unpaired:
            unpaired = self.free_unpaired

        for _ in range(36):
            if not unpaired:
                break
            p = rng.choice(unpaired)
            chars = list(source)
            chars[p] = rng.choice("AAAGGCU")
            emit(chars)

        if wrong_unpaired:
            for _ in range(5):
                chars = list(source)
                for p in wrong_unpaired:
                    if rng.random() < 0.7:
                        chars[p] = "A"
                emit(chars)

        if self.rinfo["constrained"]:
            hot_p = list(dict.fromkeys(pair_candidates))
            for s in _qu.quota_preserving_swaps(source, self.rinfo, hot_p, rng, max_out=40):
                if s != source and s not in self.results:
                    output[s] = None
            if getattr(current, "violations", 0) > 0:
                rs = _qu.repair_seq_quota(source, self.rinfo, rng, energy_fn=lambda s: self.energy(s, self.target))
                if rs != source and rs not in self.results:
                    output[rs] = None
            else:
                # Quota-repair a few promising raw edits so constraints stay clean
                extra_rep = []
                for s in list(output)[:20]:
                    _, _, _, tot = _qu.counts_and_shortfall(s, self.rinfo)
                    if tot > 0:
                        rs = _qu.repair_seq_quota(s, self.rinfo, rng)
                        if rs != source and rs not in self.results:
                            extra_rep.append(rs)
                for rs in extra_rep[:12]:
                    output[rs] = None

        sequences = list(output)
        if len(sequences) > 480:
            sequences = sequences[:300] + rng.sample(sequences[300:], 180)
        return sequences

    def shortlist(self, sequences, current, active, temperature):
        heap = []
        ceiling = current.gap + max(0.8, 2.5 * temperature)
        rng = self.rng

        for number, seq in enumerate(sequences):
            if number % 32 == 0 and self.run.remaining() < 0.8:
                break

            et = self.energy(seq, self.target)
            if not math.isfinite(et):
                continue
            penalty = 0.008 * max(0.0, et - self.minimum_energy)
            noise = 0.07 * rng.random()
            cutoff = ceiling
            if len(heap) >= 64:
                cutoff = min(cutoff, -heap[0][0] + 0.10)

            bound = -1.0e6
            rejected = False
            for rival in active:
                difference = rival.difference(seq, et)
                bound = max(bound, difference)
                if bound + penalty + noise > cutoff:
                    rejected = True
                    break
            if rejected:
                continue

            score = max(-0.6, bound) + penalty + noise
            item = (-score, rng.random(), seq)
            if len(heap) < 64:
                heapq.heappush(heap, item)
            elif score < -heap[0][0]:
                heapq.heapreplace(heap, item)

        ranked = sorted([(-x[0], x[2]) for x in heap])
        selected = []
        minimum_distance = 3 if self.n >= 60 else 1

        for _, seq in ranked:
            if all(
                sum(a != b for a, b in zip(seq, old)) >= minimum_distance
                for old in selected
            ):
                selected.append(seq)
                if len(selected) >= max(1, self.batch_size - 2):
                    break

        remaining = [seq for _, seq in ranked[:40] if seq not in selected]
        while remaining and len(selected) < self.batch_size:
            index = min(
                len(remaining) - 1,
                int((rng.random() ** 2.0) * len(remaining)),
            )
            selected.append(remaining.pop(index))
        return selected

    def shake(self, source, strength):
        chars = list(source.seq)
        if self.helices:
            weights = self.focus(source)
            ids = set()
            for _ in range(min(strength, len(self.helices)) * 3):
                ids.add(self.rng.choices(
                    range(len(self.helices)), weights=weights, k=1
                )[0])
                if len(ids) >= min(strength, len(self.helices)):
                    break
            for hid in ids:
                h = self.helices[hid]
                self.apply(chars, h, self.pick_template(h))
        return "".join(chars)

    def solve(self):
        self.phase("initialization")

        chars = ["A"] * self.n
        for i, j in self.pairs:
            options = self.allowed[(i, j)]
            if not options:
                raise ValueError("Incompatible locked target pair")
            chars[i], chars[j] = options[0]
        for p, base in self.locked.items():
            chars[p] = base
        base = "".join(chars)

        try:
            fixed = ["N"] * self.n
            for p, letter in self.locked.items():
                fixed[p] = letter
            seeds = self.model.vienna185_min_energy_sequence(
                self.target, fixed="".join(fixed), k=1
            )
            if seeds:
                base = seeds[0][0]
        except Exception:
            pass

        self.base = base
        self.minimum_energy = self.energy(base, self.target)
        self.evaluate([base])
        if self.solved is not None:
            return self.solved.seq

        try:
            self.target_terms = self.term_signatures(base, self.target)
        except Exception:
            self.target_terms = None

        self.build_helices()
        if not self.helices:
            return self.best.seq if self.best else base

        self.phase("helix_library")
        deadline = time.monotonic() + min(15.0, self.run.remaining() * 0.06)
        for h in self.helices:
            self.build_patterns(h, self.initial_patterns(h), deadline)

        active_positions = set()
        if self.target_terms is not None:
            for positions in self.target_terms.values():
                active_positions.update(positions)
        else:
            for h in self.helices:
                active_positions.update(h.positions)
        self.active_unpaired = [
            p for p in sorted(active_positions)
            if self.pt[p] < 0 and p not in self.locked
        ]

        # Deleting a helix is always a legal competitor. These constraints
        # prevent apparent negative-design progress obtained by making another
        # short target helix thermodynamically impossible.
        for h in self.helices:
            chars = list(self.target)
            for i, j in h.pairs:
                chars[i] = chars[j] = "."
            self.add_rival("".join(chars), base, critical=True)

        self.phase("diverse_starts")
        starts = []
        supplied = getattr(self.model, "start", None)
        if supplied and len(supplied) == self.n:
            starts.append(supplied)
            if self.rinfo["constrained"]:
                starts.append(_qu.repair_seq_quota(supplied, self.rinfo, self.rng, energy_fn=lambda s: self.energy(s, self.target)))
        for es in self.extra_starts[:6]:
            if es and len(es) == self.n:
                starts.append(es)
                if self.rinfo["constrained"]:
                    starts.append(_qu.repair_seq_quota(es, self.rinfo, self.rng, energy_fn=lambda s: self.energy(s, self.target)))
        if self.rinfo["constrained"]:
            starts.append(_qu.repair_seq_quota(base, self.rinfo, self.rng, energy_fn=lambda s: self.energy(s, self.target)))

        for _ in range(20):
            if self.run.remaining() < 2.0:
                break
            chars = list(base)
            groups = []
            order = list(range(len(self.helices)))
            self.rng.shuffle(order)
            for hid in order:
                h = self.helices[hid]
                group = self.rng.choices(h.groups, weights=h.weights, k=1)[0]
                groups.append((hid, group))
                variant = group[1][int(
                    (self.rng.random() ** 2.0) * len(group[1])
                )][1]
                self.apply(chars, h, variant)

            # Optimize mismatch context without erasing the chosen helix codes.
            self.rng.shuffle(groups)
            for hid, group in groups:
                h = self.helices[hid]
                current_seq = "".join(chars)
                best_energy = self.energy(current_seq, self.target)
                best_chars = chars
                for _, template in group[1][:6]:
                    trial = list(chars)
                    self.apply(trial, h, template)
                    value = self.energy("".join(trial), self.target)
                    if value < best_energy - 1.0e-7 or (
                        abs(value - best_energy) < 1.0e-7
                        and self.rng.random() < 0.25
                    ):
                        best_energy, best_chars = value, trial
                chars = best_chars
            starts.append("".join(chars))

        initial = self.evaluate(starts)
        if self.solved is not None:
            return self.solved.seq

        for result in list(self.results.values()):
            self.learn(result)

        valid = [
            r for r in self.results.values()
            if r.valid and math.isfinite(r.gap)
        ]
        if not valid:
            return self.best.seq if self.best else base
        current = min(valid, key=_fitness)
        local_best = _fitness(current)
        stuck = 0
        restarts = 0
        step = 0
        last_log = time.monotonic()

        self.phase("rival_guided_search")
        while self.run.remaining() > 1.1 and self.solved is None:
            step += 1
            no_progress = time.monotonic() - self.last_progress
            temperature = (
                0.045
                + min(0.60, stuck * 0.014)
                + min(0.45, no_progress / 180.0)
            )

            active = self.active_rivals(current)
            proposals = self.proposals(current, step)
            selected = self.shortlist(
                proposals, current, active, temperature
            )

            if not selected:
                for _ in range(8):
                    candidate = self.shake(current, 2 + restarts % 4)
                    if candidate not in self.results:
                        selected = [candidate]
                        break

            values = self.evaluate(selected)
            if self.solved is not None:
                return self.solved.seq

            values = [
                r for r in values if r.valid and math.isfinite(r.gap)
            ]
            for value in values:
                self.learn(value)

            if values:
                values.sort(key=_fitness)
                proposal = values[0]
                if len(values) > 1 and self.rng.random() < 0.12:
                    proposal = self.rng.choice(values[:3])
                delta = _fitness(proposal) - _fitness(current)
                if delta <= 0.0 or self.rng.random() < math.exp(
                    -min(700.0, delta / max(temperature, 1.0e-6))
                ):
                    current = proposal

            if _fitness(current) < local_best - 1.0e-7:
                local_best = _fitness(current)
                stuck = 0
            else:
                stuck += 1

            # Introduce weaker canonical pair types only when needed; the
            # initial library concentrates on stable short-helix designs.
            if step % 45 == 0 and self.run.remaining() > 8.0:
                weights = self.focus(current)
                expandable = [
                    k for k, h in enumerate(self.helices) if not h.expanded
                ]
                if expandable and (no_progress > 6.0 or step >= 135):
                    hid = max(
                        expandable,
                        key=lambda k: weights[k] * (0.5 + self.rng.random()),
                    )
                    self.expand(hid)

            if stuck >= 45 or step % 150 == 0:
                restarts += 1
                if self.elite:
                    if self.rng.random() < 0.25:
                        parent = self.rng.choice(self.elite)
                    else:
                        low = _fitness(self.elite[0])
                        weights = [
                            math.exp(-min(
                                50.0,
                                max(0.0, _fitness(r) - low)
                                / max(0.45, temperature),
                            ))
                            for r in self.elite
                        ]
                        parent = self.rng.choices(
                            self.elite, weights=weights, k=1
                        )[0]
                else:
                    parent = current

                current = parent
                strength = 2 + restarts % 5
                candidate = self.shake(parent, strength)
                shaken = self.evaluate([candidate])
                if self.solved is not None:
                    return self.solved.seq
                if shaken and shaken[0].valid:
                    current = shaken[0]
                    self.learn(current)
                local_best = _fitness(current)
                stuck = 0

            if time.monotonic() - last_log > 30.0:
                if self.best is not None:
                    try:
                        self.run.log(
                            "step=%d gap=%.3f bp=%d rivals=%d"
                            % (step, self.best.gap,
                               self.best.bp_distance, len(self.archive))
                        )
                    except Exception:
                        pass
                last_log = time.monotonic()

        return self.best.seq if self.best is not None else base


def _fallback(target, model, run, rng):
    pt = _parse(target)
    pairs = [(i, j) for i, j in enumerate(pt) if j > i]
    locked = dict(getattr(model, "locked", {}) or {})
    allowed = {}
    for i, j in pairs:
        allowed[(i, j)] = [
            p for p in _PAIRS
            if (i not in locked or locked[i] == p[0])
            and (j not in locked or locked[j] == p[1])
        ]

    try:
        current = run.best
    except Exception:
        current = None

    if current is None or len(current.seq) != len(target):
        seq = ["A"] * len(target)
        for i, j in pairs:
            options = allowed[(i, j)]
            if options:
                seq[i], seq[j] = rng.choice(options)
        for p, letter in locked.items():
            seq[p] = letter
        current = model.evaluate("".join(seq))

    while run.remaining() > 0.6 and not current.solved:
        seq = list(current.seq)
        wrong = [p for pair in current.wrong_pairs for p in pair]
        for _ in range(1 if rng.random() < 0.8 else rng.randint(2, 4)):
            p = rng.choice(wrong) if wrong and rng.random() < 0.8 else rng.randrange(len(seq))
            q = pt[p]
            if q >= 0:
                i, j = min(p, q), max(p, q)
                options = allowed[(i, j)]
                if options:
                    seq[i], seq[j] = rng.choice(options)
            elif p not in locked:
                seq[p] = rng.choice("AAAAGGCU")
        result = model.evaluate("".join(seq))
        delta = _fitness(result) - _fitness(current)
        if result.solved or delta <= 0 or (
            math.isfinite(delta) and rng.random() < math.exp(-min(700, delta / 0.25))
        ):
            current = result
    return current.seq


def design(target, model, run, rng):
    try:
        return _Search(target, model, run, rng).solve()
    except Exception as exc:
        try:
            run.log("Switching to fallback: " + str(exc)[:160])
        except Exception:
            pass
        try:
            return _fallback(target, model, run, rng)
        except Exception:
            return None