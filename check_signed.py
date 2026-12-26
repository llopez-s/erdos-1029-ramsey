"""Exact signed tree calculations for counting.tex, Sections 3, 4 and 6.

The first algorithm enumerates trajectories of the full system. The second
builds the root and single-clause distributions from independent branches.
No random simulation is used. A clause is a dict {variable: forbidden bit}.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod

STEPS = (1, 2, 3, 4)
TIMES = (0,) + STEPS                       # 0 means no offer
WEIGHT = (2, 1, 1, 1, 1)
U = Q(1, sum(WEIGHT))
SOFT = {1: Q(1, 2), 2: Q(1, 3)}
AUGMENT = ((0, 0), (1, 0), (0, 1))         # neutral, demand, obstruction


def chance(t, a, b):
    if t not in SOFT:
        return int(a > 0 and b == 0)
    return SOFT[t]**b


def outcomes(probabilities):
    """Sets of variables that flip, with positive probability."""
    choices = [[(i, val, p if val else 1-p) for val in (0, 1)
                if (p if val else 1-p)] for i, p in probabilities.items()]
    for row in product(*choices):
        yield tuple(i for i, val, _ in row if val), prod(p for _, _, p in row)


def toggled(bits, change):
    return tuple(c ^ int(v in change) for v, c in enumerate(bits))


def bad(clause, bits):
    return all(bits[v] == c for v, c in clause.items())


def counts(clauses, bits, offered, v, t):
    """Direct rule in the whole system."""
    a = b = 0
    for e in clauses:
        if v not in e:
            continue
        if t in SOFT:
            if len(e.keys() & offered) >= 2:
                continue
            if bad(e, bits):
                a += 1
            if bad(e, toggled(bits, (v,))):
                b += 1
        else:
            if bad(e, bits):
                a += 1
            if bits[v] != e[v] and not any(
                    x not in offered and bits[x] != e[x] for x in e):
                b += 1
    return a, b


def check_reversal(clauses, n):
    """Check all simultaneous kernels against the retained energy."""
    total = 0
    for which in product((0, 1), repeat=n):
        offered = {v for v in range(n) if which[v]}
        used = [e for e in clauses if len(e.keys() & offered) < 2]
        for t, x in SOFT.items():
            flows = {}
            for bits in product((0, 1), repeat=n):
                energy = sum(bad(e, bits) for e in used)
                p = {v: chance(t, *counts(clauses, bits, offered, v, t))
                     for v in offered}
                for change, mass in outcomes(p):
                    flows[bits, toggled(bits, change)] = x**energy * mass
            for (a, b), flow in flows.items():
                assert flows.get((b, a), 0) == flow
            total += len(flows)
    return total


def exact(clauses, n):
    """Full process, counting with integer weights of common denominator."""
    freq = Counter()
    degree = [sum(v in e for e in clauses) for v in range(n)]
    common = 6**sum(degree)
    roots = 0
    for times in product(TIMES, repeat=n):
        mult = prod(WEIGHT[t] for t in times)
        law = {x: common * mult for x in product((0, 1), repeat=n)}
        roots += len(law)
        for t in STEPS:
            offered = {v for v in range(n) if times[v] == t}
            new = Counter()
            for bits, w in law.items():
                p = {}
                for v in offered:
                    a, b = counts(clauses, bits, offered, v, t)
                    for i, (da, db) in enumerate(AUGMENT):
                        z = chance(t, a+da, b+db)
                        numer = w * z.numerator
                        assert numer % z.denominator == 0
                        freq["response", v, bits[v], t, i] += numer // z.denominator
                        if i == 0:
                            p[v] = z
                for change, prob in outcomes(p):
                    end = toggled(bits, change)
                    numer = w * prob.numerator
                    assert numer % prob.denominator == 0
                    mass = numer // prob.denominator
                    new[end] += mass
                    for j, e in enumerate(clauses):
                        if bad(e, end):
                            if t not in SOFT:
                                assert bad(e, bits)
                            freq["failure", j, t] += mass
                            if len(e.keys() & offered) >= 2:
                                freq["multiple", j, t] += mass
                    for v in range(n):
                        if end[v]:
                            freq["one", v, t] += mass
            law = new
    denom = common * (2 * sum(WEIGHT))**n
    result = Counter()
    for key, w in freq.items():
        result[key] = Q(w, denom) * (2/U if key[0] == "response" else 1)
    return result, roots


def recurse(clauses, n):
    """Use a three-entry response from each branch, never its trajectory."""
    @cache
    def marginal(v, parent, c, t):
        return Q(1, 2) + (U/2) * sum(
            response(v, parent, 1-c, j)[0] - response(v, parent, c, j)[0]
            for j in STEPS if j < t)

    @cache
    def response(v, parent, c, t):
        distribution = {(0, 0): Q(1)}
        for j, e in enumerate(clauses):
            if j == parent or v not in e:
                continue
            if c == e[v]:
                # In a soft round this test also excludes offers now.
                p = single(j, v, t-1, t if t in SOFT else 0)[0]
                da, db = 1, 0
            else:
                adjustment = -U/2 if t in SOFT else U/2
                p = prod(marginal(y, j, e[y], t) + adjustment for y in e if y != v)
                da, db = 0, 1
            new = Counter()
            for (a, b), mass in distribution.items():
                new[a, b] += mass * (1-p)
                new[a+da, b+db] += mass * p
            distribution = new
        return tuple(sum(mass * chance(t, a+da, b+db)
                         for (a, b), mass in distribution.items())
                     for da, db in AUGMENT)

    @cache
    def single(j, frozen, stop, excluded):
        """Evolve only clause j. Store failure and failure with a tie."""
        e = clauses[j]
        variables = tuple(v for v in e if v != frozen)
        target = tuple(e[v] for v in variables)
        ids = range(len(variables))
        failure = multiple = Q(0)
        for times in product(TIMES, repeat=len(variables)):
            if excluded and excluded in times:
                continue
            weight = prod(WEIGHT[t] for t in times) * (U/2)**len(variables)
            law = {x: weight for x in product((0, 1), repeat=len(variables))}
            for t in range(1, stop+1):
                offered = {i for i in ids if times[i] == t}
                if not offered:
                    continue
                new = Counter()
                for bits, mass in law.items():
                    witnesses = {i for i in ids if bits[i] != target[i]}
                    p = {}
                    for i in offered:
                        extra = 0
                        if t in SOFT:
                            if len(offered) == 1:
                                if not witnesses:
                                    extra = 1
                                elif witnesses == {i}:
                                    extra = 2
                        elif not witnesses:
                            extra = 1
                        elif i in witnesses and witnesses <= offered:
                            extra = 2
                        p[i] = response(variables[i], j, bits[i], t)[extra]
                    for change, prob in outcomes(p):
                        new[toggled(bits, change)] += mass * prob
                law = new
            value = law.get(target, 0)
            failure += value
            if times.count(stop) >= 2:
                multiple += value
        return failure, multiple

    result = Counter()
    for v, t in product(range(n), STEPS):
        result["one", v, t] = marginal(v, None, 1, t+1)
        for c in (0, 1):
            values = response(v, None, c, t)
            assert values[2] <= values[0] <= values[1]
            for i, z in enumerate(values):
                result["response", v, c, t, i] = z
    for j, t in product(range(len(clauses)), STEPS):
        z, tie = single(j, None, t, 0)
        result["failure", j, t] = z
        result["multiple", j, t] = tie
    return result


def check():
    systems = [
        [{0: 0, 1: 1}, {1: 0, 2: 1}, {2: 1, 3: 0}],
        [{0: 0, 1: 1, 2: 0}, {0: 1, 3: 1}, {0: 1, 4: 0}],
        [{0: 0, 1: 0}, {0: 1, 2: 1, 3: 0}, {2: 0, 4: 1}],
    ]
    total = checks = flows = 0
    for clauses in systems:
        n = len(set().union(*clauses))
        flows += check_reversal(clauses, n)
        actual, roots = exact(clauses, n)
        predicted = recurse(clauses, n)
        assert actual == predicted, (actual - predicted, predicted - actual)
        checks += len(predicted)
        total += roots
    print(f"Signed clauses: {total:,} initial states with times, {checks} exact "
          f"probabilities, {flows:,} balanced transitions.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    check()
