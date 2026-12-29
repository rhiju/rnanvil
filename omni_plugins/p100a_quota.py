"""Inverse folding by exact-energy constraint generation and adaptive local search."""

import collections
import itertools
import math
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import quota_utils as _qu


_BASES = "ACGU"
_PAIRS = ("GC", "CG", "AU", "UA", "GU", "UG")
_BINDEX = {b: i for i, b in enumerate(_BASES)}
_PINDEX = {p: i for i, p in enumerate(_PAIRS)}
_PAIR_SET = frozenset(_PAIRS)


def _parse(structure):
    pt = [-1] * len(structure)
    stack = []
    pairs = []
    for i, c in enumerate(structure):
        if c == "(":
            stack.append(i)
        elif c == ")":
            j = stack.pop()
            pt[i], pt[j] = j, i
            pairs.append((j, i))
    if stack:
        raise ValueError("Unbalanced structure")
    return pt, sorted(pairs)


def _score(result):
    if not result.valid:
        return float("inf")
    return result.gap + 0.065 * result.bp_distance + 0.5 * getattr(result, "violations", 0)


def _cent(value):
    return int(round(100.0 * float(value)))


def _ref_value(ref, seq):
    if ref[0] == "b":
        return _BINDEX[seq[ref[1]]]
    return _PINDEX.get(seq[ref[1]] + seq[ref[2]], 6)


def _remaining(run):
    try:
        return run.remaining()
    except Exception:
        return 0.0


class _Thermodynamics:
    """Small exact energy factors, checked against the judge's energy evaluator."""

    def __init__(self, model, run, rng):
        self.model = model
        self.run = run
        self.rng = rng
        self.params = model.vienna185_params()
        self.learned = {}
        self.cache = {}
        self.group_cache = {}
        self.serial = 0
        self.energy_fn = getattr(model, "vienna185_energy", model.energy)
        self.loops_fn = getattr(
            model, "vienna185_loop_energies", model.loop_energies
        )

    def _parameter(self, name, key, default=0.0):
        try:
            table = self.params[name]
            if isinstance(table, dict):
                return float(table.get(key, default))
            return float(table[key])
        except Exception:
            return float(default)

    def _size(self, name, n):
        if n <= 30:
            return _cent(self._parameter(name, n))
        base = _cent(self._parameter(name, 30))
        extrapolation = float(self.params.get("loop_extrapolation", 1.07856))
        return base + int(100.0 * extrapolation * math.log(n / 30.0))

    def value(self, name, refs, extra, values):
        if any(r[0] == "p" and v == 6 for r, v in zip(refs, values)):
            return 0

        learned = self.learned.get(name)
        if learned is not None:
            return learned.get(tuple(values), 0)

        def pair(k):
            return _PAIRS[values[k]]

        def base(k):
            return _BASES[values[k]]

        if name == "au":
            return (
                _cent(self.params.get("terminal_au", 0.5))
                if pair(0) in ("AU", "UA", "GU", "UG")
                else 0
            )
        if name == "stack":
            return _cent(self._parameter("stack", (pair(0), pair(1)[::-1])))
        if name == "hm":
            return _cent(
                self._parameter(
                    "mismatch_hairpin", (pair(0), base(1), base(2))
                )
            )
        if name == "im":
            return _cent(
                self._parameter(
                    "mismatch_interior", (pair(0), base(1), base(2))
                )
            )
        if name == "imr":
            return _cent(
                self._parameter(
                    "mismatch_interior", (pair(0)[::-1], base(1), base(2))
                )
            )
        if name == "i11":
            key = (pair(0), pair(1)[::-1], base(2), base(3))
            return _cent(self._parameter("int11", key))
        if name == "i21":
            key = (pair(0), pair(1)[::-1], base(2), base(3), base(4))
            return _cent(self._parameter("int21", key))
        if name == "i21r":
            key = (pair(1)[::-1], pair(0), base(2), base(3), base(4))
            return _cent(self._parameter("int21", key))
        if name == "i22":
            key = (
                pair(0), pair(1)[::-1],
                base(2), base(3), base(4), base(5),
            )
            return _cent(self._parameter("int22", key))
        if name == "tetra":
            text = pair(0)[0] + "".join(base(k) for k in range(1, 5)) + pair(0)[1]
            return _cent(self._parameter("tetraloops", text))
        if name in ("d5", "d3"):
            p = pair(0)
            if extra and extra[0]:
                p = p[::-1]
            table = "dangle5" if name == "d5" else "dangle3"
            return min(0, _cent(self._parameter(table, (p, base(1)))))
        if name == "competition":
            left = pair(0)[::-1] if extra[0] else pair(0)
            right = pair(1)[::-1] if extra[1] else pair(1)
            b = base(2)
            return min(
                0,
                _cent(self._parameter("dangle3", (left, b))),
                _cent(self._parameter("dangle5", (right, b))),
            )
        raise ValueError("Unknown energy factor")

    def _group_value(self, group, seq):
        answer = group["constant"]
        for name, refs, extra in group["terms"]:
            answer += self.value(
                name, refs, extra, tuple(_ref_value(r, seq) for r in refs)
            )
        return answer

    def numeric(self, expression, seq):
        constant, factors = expression
        answer = constant
        for (name, refs, extra), coefficient in factors.items():
            answer += coefficient * self.value(
                name, refs, extra, tuple(_ref_value(r, seq) for r in refs)
            )
        return answer

    def _actual_loops(self, seq, structure):
        answer = {}
        for term in self.loops_fn(seq, structure):
            closing = term.closing
            if closing is not None:
                closing = tuple(int(x) for x in closing)
            answer[closing] = answer.get(closing, 0) + _cent(term.energy)
        return answer

    def _groups(self, structure):
        pt, pairs = _parse(structure)
        n = len(structure)

        def children(lo, hi):
            answer = []
            p = lo
            while p <= hi:
                if pt[p] > p:
                    answer.append((p, pt[p]))
                    p = pt[p] + 1
                else:
                    p += 1
            return answer

        groups = []

        def make(kind, closing):
            return {
                "kind": kind,
                "closing": closing,
                "constant": 0,
                "terms": [],
                "extra_scopes": [],
            }

        def add(g, name, refs, extra=()):
            g["terms"].append((name, tuple(refs), tuple(extra)))

        def pref(p):
            return ("p", p[0], p[1])

        def bref(p):
            return ("b", p)

        def gap(g, left, right, lo, hi):
            size = hi - lo + 1
            if size <= 0:
                return
            if size == 1:
                add(
                    g, "competition",
                    (left[0], right[0], bref(lo)),
                    (left[1], right[1]),
                )
            else:
                add(g, "d3", (left[0], bref(lo)), (left[1],))
                add(g, "d5", (right[0], bref(hi)), (right[1],))

        def multi_or_external(closing, branches):
            external = closing is None
            g = make("external" if external else "multi", closing)
            nodes = [(pref(p), False) for p in branches]
            for node in nodes:
                add(g, "au", (node[0],))

            if external:
                if branches:
                    first, last = branches[0], branches[-1]
                    if first[0] > 0:
                        add(g, "d5", (nodes[0][0], bref(first[0] - 1)), (False,))
                    if last[1] + 1 < n:
                        add(g, "d3", (nodes[-1][0], bref(last[1] + 1)), (False,))
                    for k in range(len(branches) - 1):
                        gap(
                            g, nodes[k], nodes[k + 1],
                            branches[k][1] + 1, branches[k + 1][0] - 1,
                        )
                for p, q in branches:
                    adjacent = []
                    if p > 0 and pt[p - 1] < 0:
                        adjacent.append(bref(p - 1))
                    if q + 1 < n and pt[q + 1] < 0:
                        adjacent.append(bref(q + 1))
                    g["extra_scopes"].append((pref((p, q)),) + tuple(adjacent))
            else:
                i, j = closing
                outer = (pref(closing), True)
                add(g, "au", (outer[0],))
                ml = self.params.get("multiloop", {})
                unpaired = j - i - 1 - sum(q - p + 1 for p, q in branches)
                g["constant"] += _cent(
                    float(ml.get("closing", 3.4))
                    + (len(branches) + 1) * float(ml.get("per_branch", 0.4))
                    + unpaired * float(ml.get("per_unpaired", 0.0))
                )
                gap(g, outer, nodes[0], i + 1, branches[0][0] - 1)
                for k in range(len(branches) - 1):
                    gap(
                        g, nodes[k], nodes[k + 1],
                        branches[k][1] + 1, branches[k + 1][0] - 1,
                    )
                gap(g, nodes[-1], outer, branches[-1][1] + 1, j - 1)

                adjacent = []
                if pt[i + 1] < 0:
                    adjacent.append(bref(i + 1))
                if pt[j - 1] < 0:
                    adjacent.append(bref(j - 1))
                g["extra_scopes"].append((outer[0],) + tuple(adjacent))
                for p, q in branches:
                    adjacent = []
                    if pt[p - 1] < 0:
                        adjacent.append(bref(p - 1))
                    if pt[q + 1] < 0:
                        adjacent.append(bref(q + 1))
                    g["extra_scopes"].append((pref((p, q)),) + tuple(adjacent))
            return g

        groups.append(multi_or_external(None, children(0, n - 1)))
        ninio = self.params.get("ninio", {})
        for i, j in pairs:
            inside = children(i + 1, j - 1)
            outer = pref((i, j))
            if not inside:
                size = j - i - 1
                g = make("hairpin", (i, j))
                g["constant"] = self._size("hairpin", size)
                if size == 3:
                    add(g, "au", (outer,))
                elif size >= 4:
                    add(g, "hm", (outer, bref(i + 1), bref(j - 1)))
                    if size == 4:
                        add(
                            g, "tetra",
                            (outer,) + tuple(bref(p) for p in range(i + 1, j)),
                        )
                groups.append(g)
            elif len(inside) > 1:
                groups.append(multi_or_external((i, j), inside))
            else:
                p, q = inside[0]
                inner = pref((p, q))
                a, b = p - i - 1, j - q - 1
                g = make("interior", (i, j))
                if a == 0 and b == 0:
                    g["kind"] = "stack"
                    add(g, "stack", (outer, inner))
                elif a == 0 or b == 0:
                    g["constant"] = self._size("bulge", a + b)
                    if a + b == 1:
                        add(g, "stack", (outer, inner))
                    else:
                        add(g, "au", (outer,))
                        add(g, "au", (inner,))
                elif a == 1 and b == 1:
                    add(g, "i11", (outer, inner, bref(i + 1), bref(j - 1)))
                elif a == 1 and b == 2:
                    add(
                        g, "i21",
                        (outer, inner, bref(i + 1), bref(q + 1), bref(j - 1)),
                    )
                elif a == 2 and b == 1:
                    add(
                        g, "i21r",
                        (outer, inner, bref(q + 1), bref(i + 1), bref(p - 1)),
                    )
                elif a == 2 and b == 2:
                    add(
                        g, "i22",
                        (
                            outer, inner, bref(i + 1), bref(p - 1),
                            bref(q + 1), bref(j - 1),
                        ),
                    )
                else:
                    g["constant"] = self._size("interior", a + b)
                    g["constant"] += _cent(
                        min(
                            float(ninio.get("max", 3.0)),
                            float(ninio.get("per_nt", 0.5)) * abs(a - b),
                        )
                    )
                    add(g, "im", (outer, bref(i + 1), bref(j - 1)))
                    add(g, "imr", (inner, bref(q + 1), bref(p - 1)))
                groups.append(g)
        return groups

    def _fit_group(self, structure, group):
        """Oracle-based anchored factorization for exceptional loop conventions."""
        _, pairs = _parse(structure)
        baseline = ["A"] * len(structure)
        for i, j in pairs:
            baseline[i], baseline[j] = "G", "C"

        scopes = [tuple(set(refs)) for _, refs, _ in group["terms"]]
        scopes.extend(tuple(set(s)) for s in group["extra_scopes"])
        subsets = set()
        for scope in scopes:
            scope = tuple(sorted(scope))
            if len(scope) > 6:
                raise ValueError("Energy factor too large")
            for size in range(1, len(scope) + 1):
                subsets.update(itertools.combinations(scope, size))
        subsets = sorted(subsets, key=lambda s: (len(s), s))
        closing = group["closing"]

        def query(assignment):
            if _remaining(self.run) < 1.0:
                raise TimeoutError()
            work = list(baseline)
            for ref, value in assignment.items():
                if ref[0] == "b":
                    work[ref[1]] = _BASES[value]
                else:
                    work[ref[1]], work[ref[2]] = _PAIRS[value]
            return self._actual_loops("".join(work), structure).get(closing, 0)

        base_energy = query({})
        fitted = {}
        terms = []
        for scope in subsets:
            proper = [
                s for s in fitted
                if len(s) < len(scope) and set(s).issubset(scope)
            ]
            ranges = [range(1, 6) if r[0] == "p" else range(1, 4) for r in scope]
            table = {}
            for values in itertools.product(*ranges):
                assignment = dict(zip(scope, values))
                residual = query(assignment) - base_energy
                for sub in proper:
                    residual -= fitted[sub].get(
                        tuple(assignment[r] for r in sub), 0
                    )
                if residual:
                    table[tuple(values)] = residual
            if table:
                fitted[scope] = table
                self.serial += 1
                name = "_oracle_%d" % self.serial
                self.learned[name] = table
                terms.append((name, scope, ()))

        return {
            "kind": group["kind"],
            "closing": closing,
            "constant": base_energy,
            "terms": terms,
            "extra_scopes": [],
        }

    def expression(self, structure, witness):
        cached = self.cache.get(structure)
        if cached is not None:
            actual = _cent(self.energy_fn(witness, structure))
            if self.numeric(cached, witness) == actual:
                return cached
            self.cache.pop(structure, None)
            self.group_cache.clear()

        groups = self._groups(structure)
        _, pairs = _parse(structure)
        sequences = [witness]
        baseline = ["A"] * len(structure)
        random_seq = [self.rng.choice(_BASES) for _ in structure]
        for i, j in pairs:
            baseline[i], baseline[j] = "G", "C"
            random_seq[i], random_seq[j] = self.rng.choice(_PAIRS)
        sequences.extend(("".join(baseline), "".join(random_seq)))
        actual = [self._actual_loops(s, structure) for s in sequences]
        calibrated = []

        for group in groups:
            key = (
                group["kind"], group["closing"], group["constant"],
                tuple(group["terms"]),
                tuple(group["extra_scopes"]),
            )
            old = self.group_cache.get(key)
            if old is not None and all(
                self._group_value(old, s) == a.get(group["closing"], 0)
                for s, a in zip(sequences, actual)
            ):
                calibrated.append(old)
                continue

            differences = [
                a.get(group["closing"], 0) - self._group_value(group, s)
                for s, a in zip(sequences, actual)
            ]
            if len(set(differences)) == 1:
                group = dict(group)
                group["constant"] += differences[0]
            else:
                group = self._fit_group(structure, group)
                if not all(
                    self._group_value(group, s) == a.get(group["closing"], 0)
                    for s, a in zip(sequences, actual)
                ):
                    raise ValueError("Nonlocal energy convention")
            self.group_cache[key] = group
            calibrated.append(group)

        constant = sum(g["constant"] for g in calibrated)
        factors = collections.Counter(
            spec for g in calibrated for spec in g["terms"]
        )
        expression = (constant, factors)
        for s in sequences:
            if self.numeric(expression, s) != _cent(self.energy_fn(s, structure)):
                raise ValueError("Energy validation failed")
        self.cache[structure] = expression
        return expression


class _ConstraintSearch:
    def __init__(self, owner, thermo, active):
        from ortools.sat.python import cp_model

        self.cp = cp_model
        self.owner = owner
        self.thermo = thermo
        self.problem = cp_model.CpModel()
        self.active = set(active)
        self.refs = {}
        self.domains = {}
        self.factor_vars = {}
        self.factor_info = []
        self.compatibility = {}
        self.cuts = {}
        self.n_rows = 0
        self.no_goods = 0

        for p in range(owner.n):
            if p in owner.locked:
                domain = [_BINDEX[owner.locked[p]]]
            elif owner.pt[p] >= 0 or p in self.active:
                domain = list(range(4))
            else:
                domain = [0]
            ref = ("b", p)
            self.domains[ref] = domain
            self.refs[ref] = self._var(domain, "b%d" % p)

        for k, (i, j) in enumerate(owner.pairs):
            domain = [_PINDEX[p] for p in owner.pair_domains[k]]
            if not domain:
                raise ValueError("Empty pairing domain")
            ref = ("p", i, j)
            self.domains[ref] = domain
            var = self._var(domain, "t%d" % k)
            self.refs[ref] = var
            rows = [
                [_BINDEX[_PAIRS[x][0]], _BINDEX[_PAIRS[x][1]], x]
                for x in domain
            ]
            self.problem.AddAllowedAssignments(
                [self.refs[("b", i)], self.refs[("b", j)], var], rows
            )

        witness = owner.best.seq
        self.target_expression = thermo.expression(owner.target, witness)
        self.target_linear = self._linear(self.target_expression)
        # Exact pair-count (GC/GU/AU min/max) & CONSECUTIVE_* CP-SAT constraints
        self.quota_penalties = []
        if getattr(owner, "rinfo", None) and owner.rinfo.get("constrained"):
            active_pair_exprs = {}
            for k, (i, j) in enumerate(owner.pairs):
                if len(self.domains[("p", i, j)]) > 1:
                    active_pair_exprs[(i, j)] = (self.refs[("p", i, j)], list(_PAIRS))
            base_pos_vars = {
                p: self.refs[("b", p)]
                for p in range(owner.n)
                if len(self.domains[("b", p)]) > 1
            }
            self.quota_penalties = _qu.add_cpsat_quota_constraints(
                self.cp,
                self.problem,
                owner.rinfo,
                witness,
                active_pair_exprs,
                base_pos_vars,
                penalty_weight=500000,
            )

    def _var(self, domain, name):
        return self.problem.NewIntVarFromDomain(
            self.cp.Domain.FromValues(list(domain)), name
        )

    def _ref(self, ref):
        old = self.refs.get(ref)
        if old is not None:
            return old
        _, i, j = ref
        rows = []
        possible = set()
        for a in self.domains[("b", i)]:
            for b in self.domains[("b", j)]:
                pair = _BASES[a] + _BASES[b]
                t = _PINDEX.get(pair, 6)
                rows.append([a, b, t])
                possible.add(t)
        domain = sorted(possible)
        var = self._var(domain, "p%d_%d" % (i, j))
        self.refs[ref] = var
        self.domains[ref] = domain
        self.problem.AddAllowedAssignments(
            [self.refs[("b", i)], self.refs[("b", j)], var], rows
        )
        return var

    def _factor(self, spec):
        old = self.factor_vars.get(spec)
        if old is not None:
            return old
        name, refs, extra = spec
        unique = tuple(dict.fromkeys(refs))
        for ref in unique:
            self._ref(ref)
        variable_refs = tuple(r for r in unique if len(self.domains[r]) > 1)
        fixed = {
            r: self.domains[r][0] for r in unique if len(self.domains[r]) == 1
        }
        if not variable_refs:
            result = self.thermo.value(
                name, refs, extra, tuple(fixed[r] for r in refs)
            )
            self.factor_vars[spec] = result
            return result

        rows = []
        outputs = set()
        ranges = [self.domains[r] for r in variable_refs]
        if math.prod(len(d) for d in ranges) > 20000:
            raise ValueError("Large energy table")
        for assignment in itertools.product(*ranges):
            values = dict(fixed)
            values.update(zip(variable_refs, assignment))
            result = self.thermo.value(
                name, refs, extra, tuple(values[r] for r in refs)
            )
            rows.append(list(assignment) + [result])
            outputs.add(result)
        if len(outputs) == 1:
            result = next(iter(outputs))
            self.factor_vars[spec] = result
            return result
        self.n_rows += len(rows)
        if self.n_rows > 450000:
            raise ValueError("Constraint model too large")
        result = self.problem.NewIntVar(
            min(outputs), max(outputs), "e%d" % len(self.factor_vars)
        )
        self.problem.AddAllowedAssignments(
            [self.refs[r] for r in variable_refs] + [result], rows
        )
        self.factor_vars[spec] = result
        self.factor_info.append((result, spec))
        return result

    def _linear(self, expression):
        constant, terms = expression
        return constant + sum(
            coefficient * self._factor(spec)
            for spec, coefficient in terms.items() if coefficient
        )

    def _compatible_pair(self, pair):
        ref = ("p", pair[0], pair[1])
        self._ref(ref)
        domain = self.domains[ref]
        if 6 not in domain:
            return True
        if len(domain) == 1:
            return False
        old = self.compatibility.get(ref)
        if old is not None:
            return old
        valid = self.problem.NewBoolVar("v%d" % len(self.compatibility))
        self.problem.Add(self.refs[ref] != 6).OnlyEnforceIf(valid)
        self.problem.Add(self.refs[ref] == 6).OnlyEnforceIf(valid.Not())
        self.compatibility[ref] = valid
        return valid

    def add(self, structure, witness, permanent=False):
        if not structure or structure == self.owner.target or structure in self.cuts:
            return
        _, pairs = _parse(structure)
        literals = []
        for pair in pairs:
            if pair in self.owner.pair_set:
                continue
            valid = self._compatible_pair(pair)
            if valid is False:
                self.cuts[structure] = None
                return
            if valid is not True:
                literals.append(valid)

        expression = self.thermo.expression(structure, witness)
        constant = expression[0] - self.target_expression[0]
        difference = collections.Counter(expression[1])
        difference.subtract(self.target_expression[1])
        linear = constant + sum(
            coefficient * self._factor(spec)
            for spec, coefficient in difference.items() if coefficient
        )

        margin = self.problem.NewIntVar(0, 25, "m%d" % len(self.cuts))
        if literals:
            if len(literals) == 1:
                compatible = literals[0]
            else:
                compatible = self.problem.NewBoolVar("c%d" % len(self.cuts))
                self.problem.AddBoolAnd(literals).OnlyEnforceIf(compatible)
                self.problem.AddBoolOr(
                    [compatible] + [v.Not() for v in literals]
                )
            self.problem.Add(linear >= margin).OnlyEnforceIf(compatible)
        else:
            self.problem.Add(linear >= margin)
        self.cuts[structure] = (margin, 3 if permanent else 10)

    def forbid(self, seq):
        refs = [
            ("b", p) for p in range(self.owner.n)
            if len(self.domains[("b", p)]) > 1
        ]
        if refs:
            self.problem.AddForbiddenAssignments(
                [self.refs[r] for r in refs],
                [[_ref_value(r, seq) for r in refs]],
            )
            self.no_goods += 1

    def propose(self, hint, seconds, iteration):
        objective = []
        recent = list(self.cuts)[-6:]
        for structure, item in self.cuts.items():
            if item is not None:
                margin, weight = item
                if structure in recent:
                    weight += 8
                objective.append(100 * weight * margin)
        objective.append(-2 * self.target_linear)

        rng = self.owner.rng
        for p in range(self.owner.n):
            ref = ("b", p)
            if len(self.domains[ref]) > 1:
                coefficient = rng.randrange(-5, 6)
                if coefficient:
                    objective.append(coefficient * self.refs[ref])
        for qp in self.quota_penalties:
            objective.append(-qp)
        self.problem.Maximize(sum(objective))

        self.problem.ClearHints()
        if hint:
            for ref, var in self.refs.items():
                value = _ref_value(ref, hint)
                if value in self.domains[ref]:
                    self.problem.AddHint(var, value)
            for var, (name, refs, extra) in self.factor_info:
                values = tuple(_ref_value(r, hint) for r in refs)
                self.problem.AddHint(
                    var, self.thermo.value(name, refs, extra, values)
                )

        solver = self.cp.CpSolver()
        solver.parameters.max_time_in_seconds = max(0.05, seconds)
        solver.parameters.num_search_workers = min(
            2, max(1, self.owner.cores)
        )
        solver.parameters.random_seed = rng.randrange(1, 2147483647)
        solver.parameters.cp_model_presolve = True
        status = solver.Solve(self.problem)
        if status in (self.cp.OPTIMAL, self.cp.FEASIBLE):
            seq = "".join(
                _BASES[solver.Value(self.refs[("b", p)])]
                for p in range(self.owner.n)
            )
            return "candidate", seq
        if status == self.cp.INFEASIBLE:
            return "infeasible", None
        return "unknown", None


class _Designer:
    def __init__(self, target, model, run, rng):
        self.target = target
        self.model = model
        self.run = run
        self.rng = rng
        self.n = len(target)
        self.pt, self.pairs = _parse(target)
        self.pair_set = set(self.pairs)
        self.pid = [-1] * self.n
        self.locked = {
            int(p): str(b).upper().replace("T", "U")
            for p, b in (getattr(model, "locked", {}) or {}).items()
        }
        self.cores = 1
        try:
            self.cores = int(run.resources().get("n_cores", 1))
        except Exception:
            pass

        self.pair_domains = []
        for k, (i, j) in enumerate(self.pairs):
            self.pid[i] = self.pid[j] = k
            self.pair_domains.append(tuple(
                p for p in _PAIRS
                if (i not in self.locked or self.locked[i] == p[0])
                and (j not in self.locked or self.locked[j] == p[1])
            ))

        lookup = {p: k for k, p in enumerate(self.pairs)}
        self.helices = []
        self.ph = [-1] * len(self.pairs)
        for i, j in self.pairs:
            if (i - 1, j + 1) in lookup:
                continue
            helix = []
            a, b = i, j
            while (a, b) in lookup:
                helix.append(lookup[a, b])
                a, b = a + 1, b - 1
            hid = len(self.helices)
            self.helices.append(helix)
            for k in helix:
                self.ph[k] = hid

        self.nearest = [-1] * self.n
        endpoints = [
            (p, self.ph[k]) for k, pair in enumerate(self.pairs) for p in pair
        ]
        if endpoints:
            for p in range(self.n):
                self.nearest[p] = min(endpoints, key=lambda x: abs(x[0] - p))[1]

        self.results = {}
        self.elites = {}
        self.structures = collections.OrderedDict()
        self.permanent = {}
        self.best = None
        self.solved = False
        self.active = set()
        self.repair_positions = [set() for _ in self.pairs]
        self.unpaired = [
            p for p in range(self.n)
            if self.pt[p] < 0 and p not in self.locked
        ]
        self.energy_cache = {}
        self.energy_fn = getattr(model, "vienna185_energy", model.energy)
        self.chains = []
        self.last_log = 0.0
        self.last_progress = time.monotonic()
        self.low_score = float("inf")
        self.walk_iteration = 0
        self.rinfo = _qu.extract_rules(model, target, self.pairs)
        self.extra_starts = list(getattr(model, "extra_starts", None) or [])

    def phase(self, text):
        try:
            self.run.phase(text)
        except Exception:
            pass

    def log(self, text):
        try:
            self.run.log(text)
        except Exception:
            pass

    def energy(self, seq, structure=None):
        if structure is not None:
            return float(self.energy_fn(seq, structure))
        if seq not in self.energy_cache:
            if len(self.energy_cache) > 80000:
                self.energy_cache.clear()
            self.energy_cache[seq] = float(self.energy_fn(seq, self.target))
        return self.energy_cache[seq]

    def record(self, result):
        if result is None:
            return
        self.results[result.seq] = result
        if not result.valid:
            return
        if result.target_energy is not None:
            self.energy_cache[result.seq] = float(result.target_energy)
        if self.best is None or result.key < self.best.key:
            self.best = result
            now = time.monotonic()
            if now - self.last_log > 5.0 or result.solved:
                self.last_log = now
                self.log(
                    "gap=%.3f bp=%d folds=%d rivals=%d"
                    % (
                        result.gap, result.bp_distance,
                        len(self.results), len(self.structures),
                    )
                )
        score = _score(result)
        if score < self.low_score - 0.015:
            self.low_score = score
            self.last_progress = time.monotonic()
        if result.solved:
            self.solved = True

        self.elites[result.seq] = result
        if len(self.elites) > 90:
            ordered = sorted(self.elites.values(), key=_score)
            kept = ordered[:36]
            kept.extend(sorted(ordered, key=lambda r: r.key)[:8])
            self.elites = {r.seq: r for r in kept}

        if result.structure and not result.solved:
            old = self.structures.pop(result.structure, None)
            count = old[0] + 1 if old is not None else 1
            self.structures[result.structure] = (count, result.seq)
            if len(self.structures) > 500:
                self.structures.popitem(last=False)

    def evaluate(self, sequences):
        sequences = list(dict.fromkeys(s for s in sequences if s))
        unseen = [s for s in sequences if s not in self.results]
        for start in range(0, len(unseen), 2):
            if _remaining(self.run) < 0.3 or self.solved:
                break
            batch = unseen[start:start + 2]
            try:
                for result in self.model.evaluate_many(batch):
                    self.record(result)
            except Exception:
                for seq in batch:
                    if _remaining(self.run) < 0.25 or self.solved:
                        break
                    try:
                        self.record(self.model.evaluate(seq))
                    except Exception:
                        pass
        return [self.results[s] for s in sequences if s in self.results]

    def basic(self):
        seq = ["A"] * self.n
        for p, b in self.locked.items():
            if 0 <= p < self.n:
                seq[p] = b
        for k, (i, j) in enumerate(self.pairs):
            domain = self.pair_domains[k]
            if domain:
                preferred = [p for p in domain if p in ("GC", "CG")]
                seq[i], seq[j] = self.rng.choice(preferred or domain)
        return "".join(seq)

    def initialize(self):
        self.phase("initialization")
        seeds = []
        tool = getattr(self.model, "vienna185_min_energy_sequence", None)
        fixed = ["N"] * self.n
        for p, b in self.locked.items():
            if 0 <= p < self.n:
                fixed[p] = b
        if tool is not None and _remaining(self.run) > 2.0:
            try:
                seeds.extend(s for s, _ in tool(
                    self.target, fixed="".join(fixed), k=3
                ))
            except Exception:
                pass
        start = getattr(self.model, "start", None)
        if start and len(start) == self.n:
            seeds.append(start)
            if self.rinfo["constrained"]:
                seeds.append(_qu.repair_seq_quota(start, self.rinfo, self.rng, energy_fn=self.energy))
        for es in self.extra_starts[:6]:
            if es and len(es) == self.n:
                seeds.append(es)
                if self.rinfo["constrained"]:
                    seeds.append(_qu.repair_seq_quota(es, self.rinfo, self.rng, energy_fn=self.energy))
        basic_s = self.basic()
        seeds.append(basic_s)
        if self.rinfo["constrained"]:
            repaired_extra = []
            for s in list(seeds):
                _, _, _, tot = _qu.counts_and_shortfall(s, self.rinfo)
                if tot > 0:
                    repaired_extra.append(_qu.repair_seq_quota(s, self.rinfo, self.rng, energy_fn=self.energy))
            seeds.extend(repaired_extra[:6])
        self.evaluate(seeds)
        if self.solved or self.best is None:
            return

        try:
            terms = self.model.vienna185_loop_energies(
                self.best.seq, self.target
            )
            for term in terms:
                positions = set(int(p) for p in term.positions)
                active = {
                    p for p in positions
                    if self.pt[p] < 0 and p not in self.locked
                }
                self.active.update(active)
                affected = {self.pid[p] for p in positions if self.pid[p] >= 0}
                for k in affected:
                    self.repair_positions[k].update(active)
        except Exception:
            for i, j in self.pairs:
                for p in (i - 1, i + 1, j - 1, j + 1):
                    if 0 <= p < self.n and self.pt[p] < 0 and p not in self.locked:
                        self.active.add(p)

        diverse = []
        for attempt in range(7):
            if _remaining(self.run) < 2.0:
                break
            seq = list(self.basic())
            if tool is not None:
                pair_fixed = ["N"] * self.n
                for p, b in self.locked.items():
                    if 0 <= p < self.n:
                        pair_fixed[p] = b
                for i, j in self.pairs:
                    pair_fixed[i], pair_fixed[j] = seq[i], seq[j]
                try:
                    answer = tool(
                        self.target, fixed="".join(pair_fixed), k=1
                    )
                    if answer:
                        seq = list(answer[0][0])
                except Exception:
                    pass
            else:
                self.polish(seq, set(range(len(self.pairs))), 0.12)
            diverse.append("".join(seq))
        self.evaluate(diverse)

        if self.best is None:
            return
        for helix in self.helices:
            if len(helix) > 5:
                continue
            structure = list(self.target)
            for k in helix:
                i, j = self.pairs[k]
                structure[i] = structure[j] = "."
            self.permanent["".join(structure)] = self.best.seq
        self.permanent["." * self.n] = self.best.seq

        ordered = sorted(self.elites.values(), key=_score)
        self.chains = ordered[:4]
        while self.chains and len(self.chains) < 4:
            self.chains.append(self.rng.choice(ordered))

    def polish(self, seq, changed, temperature):
        positions = set()
        for k in changed:
            positions.update(self.repair_positions[k])
        positions = list(positions)
        self.rng.shuffle(positions)
        for p in positions[:12]:
            old = seq[p]
            options = []
            for b in _BASES:
                seq[p] = b
                options.append((self.energy("".join(seq)), b))
            minimum = min(e for e, _ in options)
            if temperature <= 0.001:
                seq[p] = min(options)[1]
            else:
                weights = [
                    math.exp(-min(60.0, max(0.0, e - minimum)) / temperature)
                    * (1.08 if b == "A" else 1.0)
                    for e, b in options
                ]
                seq[p] = self.rng.choices(options, weights=weights, k=1)[0][1]
            if not math.isfinite(minimum):
                seq[p] = old

    def mutate(self, result, heavy=False):
        rng = self.rng
        seq = list(result.seq)
        changed = set()
        kind = rng.random()
        wrong = result.wrong_pairs

        if self.pairs and (kind < 0.62 or heavy):
            if wrong and rng.random() < 0.82:
                p = rng.choice(rng.choice(wrong))
                hid = self.nearest[p]
            else:
                hid = rng.randrange(len(self.helices))
            hids = [hid]
            if heavy or kind < 0.14:
                if result.extra and rng.random() < 0.8:
                    a, b = rng.choice(result.extra)
                    hids.extend((self.nearest[a], self.nearest[b]))
                else:
                    hids.append(rng.randrange(len(self.helices)))
            for h in set(x for x in hids if x >= 0):
                ids = list(self.helices[h])
                if not heavy and kind > 0.43:
                    ids = [rng.choice(ids)]
                flip = rng.random() < 0.25
                for k in ids:
                    i, j = self.pairs[k]
                    old = seq[i] + seq[j]
                    choices = [p for p in self.pair_domains[k] if p != old]
                    if not choices:
                        continue
                    if flip and old[::-1] in choices:
                        new = old[::-1]
                    else:
                        preferred = [p for p in choices if p in ("GC", "CG")]
                        new = rng.choice(
                            preferred if preferred and rng.random() < 0.87
                            else choices
                        )
                    seq[i], seq[j] = new
                    changed.add(k)
            if changed and rng.random() < 0.76:
                temperature = rng.choice((0.0, 0.08, 0.18, 0.35, 0.65))
                self.polish(seq, changed, temperature)

        elif self.unpaired:
            wrong_unpaired = [
                p for pair in wrong for p in pair
                if self.pt[p] < 0 and p not in self.locked
            ]
            if wrong_unpaired and rng.random() < 0.78:
                p = rng.choice(wrong_unpaired)
            elif self.active and rng.random() < 0.94:
                p = rng.choice(tuple(self.active))
            else:
                p = rng.choice(self.unpaired)
            options = [b for b in _BASES if b != seq[p]]
            seq[p] = "A" if seq[p] != "A" and rng.random() < 0.35 else rng.choice(options)
            if rng.random() < 0.22:
                h = self.nearest[p]
                nearby = set()
                if h >= 0:
                    for k in self.helices[h]:
                        nearby.update(self.repair_positions[k])
                nearby.discard(p)
                if nearby:
                    q = rng.choice(tuple(nearby))
                    seq[q] = rng.choice(_BASES)
        return "".join(seq)

    def prediction(self, seq, rivals):
        target_energy = self.energy(seq)
        maximum = target_energy
        soft = max(0.0, target_energy) ** 2
        for structure, extras in rivals:
            if any(seq[i] + seq[j] not in _PAIR_SET for i, j in extras):
                continue
            energy = self.energy(seq, structure)
            if not math.isfinite(energy):
                continue
            difference = target_energy - energy
            maximum = max(maximum, difference)
            if difference > -0.15:
                soft += (difference + 0.15) ** 2
        return maximum + 0.012 * math.sqrt(soft) + 0.001 * target_energy

    def walk_step(self):
        if not self.chains or self.solved or _remaining(self.run) < 0.8:
            return []
        self.walk_iteration += 1
        rng = self.rng
        if rng.random() < 0.4:
            ci = min(range(len(self.chains)), key=lambda k: _score(self.chains[k]))
        else:
            ci = self.walk_iteration % len(self.chains)
        current = self.chains[ci]
        stale = time.monotonic() - self.last_progress
        cycle = (self.walk_iteration % 80) / 80.0
        temperature = 0.10 + 0.65 * (1.0 - cycle) ** 2
        if stale > 45.0:
            temperature += 0.25

        recent = list(self.structures.items())[-24:]
        rivals = []
        for structure, _ in recent:
            _, pairs = _parse(structure)
            rivals.append((structure, tuple(set(pairs) - self.pair_set)))
        for structure in self.permanent:
            _, pairs = _parse(structure)
            rivals.append((structure, tuple(set(pairs) - self.pair_set)))

        candidates = {}
        if self.rinfo["constrained"]:
            hot_p = list(dict.fromkeys(
                (min(i, self.pt[i]), max(i, self.pt[i]))
                for pair in current.wrong_pairs for i in pair if self.pt[i] >= 0
            ))
            if not hot_p:
                hot_p = list(self.pairs)
            for s in _qu.quota_preserving_swaps(current.seq, self.rinfo, hot_p, rng, max_out=24):
                if s != current.seq and s not in self.results and s not in candidates:
                    candidates[s] = self.prediction(s, rivals)
            if getattr(current, "violations", 0) > 0:
                rs = _qu.repair_seq_quota(current.seq, self.rinfo, rng, energy_fn=self.energy)
                if rs != current.seq and rs not in self.results and rs not in candidates:
                    candidates[rs] = self.prediction(rs, rivals) - 10.0
        for attempt in range(48):
            if len(candidates) >= 36 or _remaining(self.run) < 0.65:
                break
            seq = self.mutate(
                current,
                heavy=(attempt % 11 == 10 or (stale > 70 and attempt % 7 == 0)),
            )
            if seq == current.seq or seq in self.results or seq in candidates:
                continue
            candidates[seq] = self.prediction(seq, rivals)
        if not candidates:
            self.chains[ci] = rng.choice(list(self.elites.values()))
            return []

        ordered = sorted(candidates, key=candidates.get)
        chosen = [ordered[0]]
        others = [s for s in ordered[1:12] if s != chosen[0]]
        if others:
            if rng.random() < 0.7:
                chosen.append(others[0])
            else:
                minimum = min(candidates[s] for s in others)
                weights = [
                    math.exp(-min(50.0, candidates[s] - minimum) / temperature)
                    for s in others
                ]
                chosen.append(rng.choices(others, weights=weights, k=1)[0])
        answers = [r for r in self.evaluate(chosen) if r.valid]
        if answers:
            best = min(answers, key=_score)
            delta = _score(best) - _score(current)
            if delta <= 0 or rng.random() < math.exp(-min(100.0, delta) / temperature):
                self.chains[ci] = best

        if self.walk_iteration % 28 == 0 and self.elites:
            ordered = sorted(self.elites.values(), key=_score)
            worst = max(range(len(self.chains)), key=lambda k: _score(self.chains[k]))
            self.chains[worst] = rng.choice(ordered[:24])
        return answers

    def _build_constraints(self, thermo, active, limit=100):
        cutter = _ConstraintSearch(self, thermo, active)
        for structure, witness in self.permanent.items():
            if _remaining(self.run) < 2.0:
                break
            cutter.add(structure, witness, permanent=True)

        history = list(self.structures.items())
        selected = history[-max(10, limit - 25):]
        frequent = sorted(history, key=lambda x: x[1][0], reverse=True)[:25]
        seen = set()
        for structure, (_, witness) in selected + frequent:
            if structure in seen or _remaining(self.run) < 2.0:
                continue
            seen.add(structure)
            cutter.add(structure, witness)
        return cutter

    def search(self):
        if self.best is None or self.solved:
            return

        thermo = None
        cutter = None
        cp_enabled = True
        failures = 0
        rebuilds = 0
        active = set(self.active)
        hint = self.best.seq

        try:
            self.phase("energy_factorization")
            thermo = _Thermodynamics(self.model, self.run, self.rng)
            cutter = self._build_constraints(thermo, active)
        except Exception as exc:
            cp_enabled = False
            self.log("Using adaptive search: %s" % type(exc).__name__)

        iteration = 0
        last_native = time.monotonic()
        while _remaining(self.run) > 0.9 and not self.solved:
            iteration += 1
            cp_candidate = False

            if cp_enabled and cutter is not None and _remaining(self.run) > 1.5:
                try:
                    self.phase("constraint_learning")
                    allowance = 0.7 + 0.018 * len(cutter.cuts)
                    allowance *= 1.0 + min(3, failures) * 0.7
                    allowance = min(7.0, allowance, _remaining(self.run) - 0.6)
                    status, seq = cutter.propose(hint, allowance, iteration)

                    if status == "candidate":
                        failures = 0
                        cp_candidate = True
                        answers = self.evaluate([seq])
                        if answers:
                            result = answers[0]
                            hint = result.seq
                            if self.solved:
                                break
                            if not result.valid:
                                cutter.forbid(seq)
                            else:
                                predicted_target = thermo.numeric(
                                    cutter.target_expression, seq
                                )
                                inconsistent = (
                                    predicted_target != _cent(result.target_energy)
                                )
                                previous_cut = result.structure in cutter.cuts
                                if previous_cut and result.gap > 0.015:
                                    inconsistent = True

                                if inconsistent:
                                    thermo.cache.pop(self.target, None)
                                    if result.structure:
                                        thermo.cache.pop(result.structure, None)
                                    thermo.group_cache.clear()
                                    rebuilds += 1
                                    if rebuilds > 4:
                                        raise ValueError("Repeated energy mismatch")
                                    cutter = self._build_constraints(
                                        thermo, active, limit=85
                                    )
                                else:
                                    cutter.add(result.structure, seq)
                                    if previous_cut or result.gap <= 0.015:
                                        cutter.forbid(seq)
                                if self.chains:
                                    worst = max(
                                        range(len(self.chains)),
                                        key=lambda k: _score(self.chains[k]),
                                    )
                                    if _score(result) < _score(self.chains[worst]) + 0.8:
                                        self.chains[worst] = result

                    elif status == "infeasible":
                        inactive = set(self.unpaired) - active
                        if inactive:
                            active.update(inactive)
                            cutter = self._build_constraints(
                                thermo, active, limit=90
                            )
                            failures = 0
                            hint = self.best.seq
                        else:
                            raise ValueError("Inconsistent energy constraints")
                    else:
                        failures += 1

                    if (
                        cutter is not None
                        and (
                            len(cutter.cuts) > 155
                            or cutter.n_rows > 300000
                            or cutter.no_goods > 180
                        )
                        and _remaining(self.run) > 5.0
                    ):
                        cutter = self._build_constraints(
                            thermo, active, limit=100
                        )
                        hint = self.best.seq
                except Exception as exc:
                    self.log("Constraint search paused: %s" % type(exc).__name__)
                    cp_enabled = False
                    cutter = None

            walk_count = 0
            if not cp_enabled:
                walk_count = 1
            elif not cp_candidate:
                walk_count = 3
            elif iteration % 3 == 0:
                walk_count = 2
            elif time.monotonic() - self.last_progress > 40.0:
                walk_count = 1

            new_results = []
            if walk_count:
                self.phase("adaptive_search")
                for _ in range(walk_count):
                    if _remaining(self.run) < 0.9 or self.solved:
                        break
                    new_results.extend(self.walk_step())

            if cp_enabled and cutter is not None:
                try:
                    for result in sorted(new_results, key=_score)[:3]:
                        if result.valid and not result.solved:
                            cutter.add(result.structure, result.seq)
                    if new_results and self.rng.random() < 0.25:
                        valid = [r for r in new_results if r.valid]
                        if valid:
                            hint = min(valid, key=_score).seq
                except Exception:
                    cp_enabled = False
                    cutter = None

            now = time.monotonic()
            if (
                not cp_enabled
                and now - last_native > 100.0
                and now - self.last_progress > 35.0
                and _remaining(self.run) > 12.0
            ):
                last_native = now
                tool = getattr(self.model, "vienna185_inverse_fold", None)
                if tool is not None:
                    try:
                        self.phase("native_polish")
                        base = min(self.elites.values(), key=_score)
                        answer = tool(
                            base.seq,
                            self.target,
                            max_seconds=min(7.0, _remaining(self.run) - 2.0),
                            locked=tuple(self.locked),
                            seed=self.rng.getrandbits(31),
                        )
                        seq = answer.get("sequence")
                        answers = self.evaluate([seq]) if seq else []
                        if answers and self.chains:
                            self.chains[-1] = answers[0]
                    except Exception:
                        pass

            if failures >= 5 and cp_enabled:
                # More local evidence is often better than another long SAT solve.
                self.phase("adaptive_search")
                for _ in range(8):
                    if _remaining(self.run) < 1.0 or self.solved:
                        break
                    self.walk_step()
                failures = 2
                hint = min(self.elites.values(), key=_score).seq
                try:
                    cutter = self._build_constraints(
                        thermo, active, limit=100
                    )
                except Exception:
                    cp_enabled = False


def _emergency(target, model, run, rng):
    pt, pairs = _parse(target)
    locked = dict(getattr(model, "locked", {}) or {})
    domains = {}
    seq = ["A"] * len(target)
    for p, b in locked.items():
        if 0 <= p < len(seq):
            seq[p] = b
    for i, j in pairs:
        choices = [
            p for p in _PAIRS
            if (i not in locked or locked[i] == p[0])
            and (j not in locked or locked[j] == p[1])
        ]
        domains[i, j] = choices
        if choices:
            preferred = [p for p in choices if p in ("GC", "CG")]
            seq[i], seq[j] = rng.choice(preferred or choices)

    current = getattr(run, "best", None)
    if current is None and _remaining(run) > 0.3:
        current = model.evaluate("".join(seq))
    if current is None:
        return "".join(seq)
    best = current
    iteration = 0
    while _remaining(run) > 0.7 and not best.solved:
        iteration += 1
        work = list(current.seq)
        if current.wrong_pairs and rng.random() < 0.85:
            p = rng.choice(rng.choice(current.wrong_pairs))
        elif work:
            p = rng.randrange(len(work))
        else:
            break
        q = pt[p]
        if q >= 0:
            i, j = min(p, q), max(p, q)
            choices = domains[i, j]
            if not choices:
                continue
            work[i], work[j] = rng.choice(choices)
        elif p not in locked:
            work[p] = rng.choice("AAAAGCU")
        else:
            continue
        result = model.evaluate("".join(work))
        if result.key < best.key:
            best = result
        temperature = 0.12 + 0.6 * (1.0 - (iteration % 150) / 150.0)
        delta = _score(result) - _score(current)
        if delta <= 0 or rng.random() < math.exp(-min(100.0, delta) / temperature):
            current = result
        if iteration % 400 == 0:
            current = best
    return best.seq


def design(target, model, run, rng):
    solver = None
    try:
        solver = _Designer(target, model, run, rng)
        solver.initialize()
        if not solver.solved:
            solver.search()
        if solver.best is not None:
            return solver.best.seq
    except Exception as exc:
        try:
            run.log("Recovering from %s" % type(exc).__name__)
        except Exception:
            pass

    try:
        return _emergency(target, model, run, rng)
    except Exception:
        try:
            best = run.best
            if best is not None:
                return best.seq
        except Exception:
            pass
        try:
            if solver is not None and solver.best is not None:
                return solver.best.seq
        except Exception:
            pass
        return None