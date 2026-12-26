"""Exact finite checks of the simultaneous rule and its branch identities.

A clause (c, vs) forbids all variables in vs having colour c.
Time zero denotes no offer. The two positive times have mass 1/4 each.
These small tests stress the identities, not the asymptotic estimates.
Uses Python 3.10+ and the standard library only.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod

T, u = 2, Q(1, 4)
half = Q(1, 2)


def messages(clauses):
    """Branch messages, with no simulation or enumeration."""
    def children(v, parent, sign):
        for i, (c, vs) in enumerate(clauses):
            if v in vs and c == sign and i != parent:
                yield i, tuple(x for x in vs if x != v)

    @cache
    def permission(v, parent, c, t):
        return prod((1 - prod(marginal(x, e, 1-c, t) + u/2 for x in xs)
                     for e, xs in children(v, parent, 1-c)), start=Q(1))

    @cache
    def demand(v, parent, c, t):
        def unresolved(e, xs):
            return half**len(xs) * prod(
                1 - u * sum(permission(x, e, c, j) for j in range(1, t))
                for x in xs)
        return 1 - prod(1 - unresolved(e, xs)
                        for e, xs in children(v, parent, c))

    @cache
    def marginal(v, parent, c, t):
        def move(a, j):
            return permission(v, parent, a, j) * demand(v, parent, a, j)
        return half + (u/2) * sum(move(1-c, j) - move(c, j)
                                  for j in range(1, t))
    return marginal, permission, demand


def run(clauses, initial, times, skip=None, counts=None, weight=1):
    """Literal process. Each round tests against a frozen colour vector."""
    colour = list(initial)
    permitted = set()
    for t in range(1, T+2):
        change = []
        for v, c in enumerate(colour):
            if counts is not None:
                counts["P", v, c, t] += weight
            if times[v] != t:
                continue
            need, ok = False, True
            for i, (a, vs) in enumerate(clauses):
                if i == skip or v not in vs:
                    continue
                if a == c and all(colour[x] == c for x in vs):
                    need = True
                if a != c and not any(x != v and times[x] != t and
                                      colour[x] == c for x in vs):
                    ok = False
            if counts is not None:
                for key, flag in (("S", ok), ("U", need), ("SU", ok and need)):
                    if flag:
                        counts[key, v, c, t] += weight
            if ok:
                permitted.add(v)
            if ok and need:
                change.append(v)
        for v in change:
            colour[v] ^= 1
        for i, (a, vs) in enumerate(clauses):
            if i != skip and all(colour[x] == a for x in vs):
                assert all(x not in change for x in vs)
    return colour, permitted


def tree_test(clauses):
    n = 1 + max(x for _, vs in clauses for x in vs)
    reached = {0}
    for _, vs in clauses:
        assert len(reached.intersection(vs)) == 1
        reached.update(vs)
    assert reached == set(range(n))
    count, samples = Counter(), 0
    for times in product(range(T+1), repeat=n):
        weight = 2**times.count(0)
        for initial in product((0, 1), repeat=n):
            samples += 1
            final, _ = run(clauses, initial, times, counts=count, weight=weight)
            unique = set()
            for a, xs in clauses:
                sat = [x for x in xs if final[x] != a]
                if len(sat) == 1:
                    unique.add(sat[0])
            for i, (c, vs) in enumerate(clauses):
                cut, allowed = run(clauses, initial, times, skip=i)
                bad = all(final[x] == c for x in vs)
                for v in vs:
                    # Each implication in the private-variable tests.
                    if final[v] == c:
                        assert cut[v] == c
                    if bad:
                        assert initial[v] == c and v not in allowed
                    if initial[v] == c and times[v] == 0:
                        if all(any(x != v and cut[x] == c for x in xs)
                               for a, xs in clauses if a != c and v in xs):
                            assert v not in unique and final[v] == c

    P, S, U = messages(clauses)
    denominator = 8**n
    for v, c, t in product(range(n), (0, 1), range(1, T+2)):
        key = v, None, c, t
        assert Q(count["P", v, c, t], denominator) == P(*key)
        if t <= T:
            given = denominator * u/2
            assert Q(count["S", v, c, t], given) == S(*key)
            assert Q(count["U", v, c, t], given) == U(*key)
            assert Q(count["SU", v, c, t], given) == S(*key) * U(*key)
    return samples


def check():
    shapes = [
        [(0, 1), (1, 2), (2, 3)],
        [(0, 1, 2), (2, 3), (2, 4)],
        [(0, 1), (0, 2, 3), (3, 4)],
    ]
    systems = [tuple(zip(signs, shape)) for shape in shapes
               for signs in product((0, 1), repeat=len(shape))]
    systems += [
        ((0, (0, 1)), (1, (1, 2)), (0, (2, 3)), (0, (3, 4)), (1, (1, 5))),
        ((0, (0, 1, 2)), (1, (0, 3)), (1, (1, 4)), (0, (2, 5))),
    ]
    total = sum(tree_test(system) for system in systems)
    print(f"Offer recursion and branch tests: {len(systems)} trees, "
          f"{total:,} weighted outcomes, exact agreement.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    check()
