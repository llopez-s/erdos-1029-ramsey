"""Finite checks for shared.tex. Python 3.10+ and the standard library only.

Run with python -I -B check_shared.py. No simulation of asymptotic statements.
All bounds tested below are integer identities or exact rational inequalities.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod


def dot(x, y):
    return (x & y).bit_count() & 1


def span(rows):
    S = {0}
    for v in rows:
        if v not in S:
            S |= {x ^ v for x in S}
    return frozenset(S)


def bits(A, B):
    return sum(dot(x, y) << (i * len(B) + j)
               for i, x in enumerate(A) for j, y in enumerate(B))


@lru_cache(None)
def separate(b, u, v):
    result = Counter()
    for vec in product(range(1 << b), repeat=u + v):
        result[bits(vec[:u], vec[u:])] += 1
    assert result[0] == max(result.values())
    rhs = sum((1 << b)**v // len(span(X))**v
              for X in product(range(1 << b), repeat=u))
    assert rhs == result[0]
    # Avoid real powers when testing (7).
    assert result[0]**40 * (1 << (min(u, v) * min(b, max(u, v)))) <= result.total()**40
    return result


def shared_profile(D, b, us):
    h = sum(us)
    positions = list(combinations(range(len(us)), 2))
    tables = [separate(b, us[i], us[j]) for i, j in positions]
    outcomes = defaultdict(Counter)
    for X in product(range(1 << D), repeat=h):
        groups = [X[sum(us[:i]):sum(us[:i+1])] for i in range(len(us))]
        key = tuple(bits(groups[i], groups[j]) for i, j in positions)
        outcomes[span(X)][key] += 1
    count_y = prod(t.total() for t in tables)
    total = 0
    checks = 0
    for S, freqs in outcomes.items():
        p = sum(all(not dot(x, y) for y in S) for x in S).bit_length() - 1
        q = len(S).bit_length() - 1
        assert p + q <= D
        # A basis with alpha_i rows from part i, ignoring dependence
        # after fixing all its values and still requiring rows to lie in S.
        cap = 0
        for ns in product(*(range(u + 1) for u in us)):
            if sum(ns) != q:
                continue
            choices = prod(comb(u, n) for u, n in zip(us, ns))
            free = sum((u - n) * min(q, p + n) for u, n in zip(us, ns))
            cap += choices * (1 << (q * q + free))
        assert max(freqs.values()) <= cap
        mass = sum(freq * prod(tab[bm] for tab, bm in zip(tables, target))
                   for target, freq in freqs.items())
        assert mass <= min(cap * count_y, len(S)**h * prod(t[0] for t in tables))
        total += mass
        checks += len(freqs)
    # A direct full assignment loop on the smallest system checks that the
    # identity is joint equality of two products, not separate vanishing.
    if (D, b, us) == (1, 1, (1, 1)):
        naive = sum(not (a & b) for a, b in product((0, 1), repeat=2))**2
        direct = sum((a & b) == (c & d) for a, b, c, d in product((0, 1), repeat=4))
        assert naive == 9 and total == direct == 10
    return (1 << (D * h)), len(outcomes), checks, count_y * (1 << (D * h))


def check_joint():
    profiles = ((1, 1), (2, 1), (1, 1, 1), (0, 2, 1), (2, 1, 1),
                (2, 2, 1), (1, 1, 1, 1), (2, 2, 2))
    totals = [0] * 4
    systems = 0
    for D, b, us in product(range(4), range(3), profiles):
        if D * sum(us) > 15:
            continue
        totals = [x + y for x, y in zip(totals, shared_profile(D, b, us))]
        systems += 1
    print("mixed systems, X, spans, span-target pairs, weighted assignments:",
          systems, *totals)


def partitions(n, bound):
    if n == 0:
        yield ()
    for a in range(1, min(n, bound) + 1):
        for tail in partitions(n - a, a):
            yield (a,) + tail


def check_costs():
    count = mixed = 0
    for k in range(2, 31):
        for sizes in partitions(k, k):
            t = len(sizes)
            us = [a - 1 for a in sizes]
            h = k - t
            s2 = sum(u*u for u in us)
            B = sum(comb(a, 2) for a in sizes)
            shift = sum(s + w - 1 for s, w in combinations(sizes, 2))
            assert shift == comb(k, 2) - comb(h + 1, 2)
            assert h*(t-1) + 2*B == h*t + s2
            assert (h*t + s2)**2 >= 4*h**3
            count += 1
            if not h or h * 2 < k or h*h < 2*s2:
                continue
            for b in (1, 2, max(1, h//2), k):
                j40 = sum(min(u, v) * min(b, max(u, v))
                          for u, v in combinations(us, 2))
                assert 4 * (b*h + 4*s2) * j40 >= b * h**3
                # (ht+S2)/2 + J/2 >= k sqrt((b+1)k)/3000
                assert ((40*(h*t + s2) + j40) * 3000)**2 >= 80**2 * (b+1)*k**3
                mixed += 1
    print("partitions:", count, "mixed estimates:", mixed)


def omega(x, y, a):
    mask = (1 << a) - 1
    return dot(x & mask, y >> a) ^ dot(y & mask, x >> a)


def check_quotients():
    spaces = quotients = checks = 0
    for a in range(1, 4):
        N = 1 << (2*a)
        V = range(N)
        for q in range(min(a, 2) + 1):
            lines = {span(t) for t in combinations(range(1, N), q)
                     if len(span(t)) == (1 << q) and
                     all(not omega(x, y, a) for x, y in combinations(t, 2))}
            spaces += len(lines)
            for x in range(1, N):
                contained = sum(x in R for R in lines)
                assert contained * (N - 1) == len(lines) * ((1 << q) - 1)
            # Work with the representatives of all cosets of R in R^perp.
            for R in lines:
                reps = [x for x in V if all(not omega(x, t, a) for t in R)
                        and min(x ^ t for t in R) == x]
                size = len(reps)
                assert size == (N >> (2*q))
                rows = [sum(omega(x, y, a) << i for i, y in enumerate(reps))
                        for x in reps]
                assert all(2 * (x ^ y).bit_count() == size
                           for x, y in combinations(rows, 2))
                # Test row and column changes on a proper sublist.
                subset = sum(1 << j for j in range(size) if j % 3 != 1)
                signs = sum(1 << j for j in range(1, size, 4))
                sums = [(-1)**(x % 3) * (subset.bit_count() -
                        2 * ((z ^ signs) & subset).bit_count())
                        for x, z in enumerate(rows)]
                assert sum(v*v for v in sums) == size * subset.bit_count()
                quotients += 1
                checks += comb(size, 2)
            for A in (list(range(N//2)), [x for x in V if x.bit_count() == 2],
                      [x for x in V if x % 3 != 2]):
                # Average over all ambient translations. Each coset
                # is counted exactly 2^q times for each subspace.
                total = len(lines) * N
                first = second = 0
                Aset = set(A)
                for R in lines:
                    for w in V:
                        n = sum((x ^ w) in Aset for x in R)
                        first += n
                        second += n*n
                assert first == len(lines) * len(A) * (1 << q)
                assert second * total - first**2 <= first * total
    print("isotropic spaces:", spaces, "quotient matrices:", quotients,
          "orthogonal row pairs:", checks)


def check_rounding():
    # m is the least integer with 3m^2 >= 2k.
    from math import isqrt
    tests = 0
    for k in (*range(2, 10001), *(10**j for j in range(5, 15))):
        m = isqrt((2*k - 1)//3) + 1
        s = (k + m - 1)//m
        assert 3*(m-1)**2 < 2*k <= 3*m*m
        assert (3*m + 2*s)**2 >= 24*k
        assert max(0, 3*m + 2*s - 5)**2 <= 24*k
        # The union bound on rows works even with 2m+100 floor(log_2 k).
        assert 16*m*k**2 < (1 << (100 * (k.bit_length() - 1)))
        tests += 1
    print("integer rounding checks:", tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_joint()
    check_costs()
    check_quotients()
    check_rounding()
