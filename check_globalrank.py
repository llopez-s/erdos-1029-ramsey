"""Exact finite checks for globalrank.tex. Standard Python 3.10+.

These tests do not certify the estimates for growing k.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            i = value.bit_length()
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def bracket(x, y):
    swapped = ((x & 0x55) << 1) | ((x & 0xAA) >> 1)
    return (swapped & y).bit_count() & 1


def density():
    cases = 0
    for dim, s in ((4, 4), (6, 3)):
        for t in range(s + 1):
            fixed = tuple(1 << i for i in range(t))
            pairs = [(i, j) for i, j in combinations(range(s), 2) if j >= t]
            hist = Counter()
            for rest in product(range(1 << dim), repeat=s - t):
                x = fixed + rest
                hist[tuple(bracket(x[i], x[j]) for i, j in pairs)] += 1
            cases += sum(hist.values())
            ratio = Q(max(hist.values()) * 2 ** len(pairs), sum(hist.values()))
            bound = prod(1 + Q(2) ** (j + s - 2 - dim)
                         for j in range(t + 1, s + 1))
            assert 1 <= ratio <= bound
    return cases


def pair_test():
    # Simultaneous danger with a shared domain. -1 denotes a free bit.
    m, p, tests = 5, Q(1, 10), 0
    for z in range(2, m + 1):
        for u in range(z + 1):
            n = 2 * m - z
            second = (1,) * u + (0,) * (m - u)
            mass = 0
            for y in product((-1, 0, 1), repeat=n):
                if len({v for v in y[:m] if v != -1}) > 1:
                    continue
                seen = {v ^ b for v, b in zip(y[-m:], second) if v != -1}
                if len(seen) > 1:
                    continue
                f = y.count(-1)
                mass += 2**f * 9**(n - f)
            actual = Q(mass, 20**n)
            bound = 4 * ((1 + p) / 2)**n * (2 * p)**min(u, z-u)
            assert actual <= bound
            tests += 1
    return tests


def shift(i, j, a, M, h):
    # Use the transitive orientation.
    left, right = i // a, j // a
    if left == right:
        return None
    if left > right:
        i, j, left, right = j, i, right, left
    return i if h else left, right


def geometry(M, a, k, h):
    n = M * a
    all_pairs = tuple(combinations(range(n), 2))
    names = {edge: shift(*edge, a, M, h) for edge in all_pairs}
    trans = {}
    deg, codeg = Counter(), Counter()
    for S in combinations(range(n), k):
        if len({i // a for i in S}) != k:
            continue
        F = {names[e]: e for e in combinations(S, 2)}
        assert None not in F and len(F) == comb(k, 2)
        trans[S] = F
        deg.update(F.keys())
        codeg.update(combinations(sorted(F), 2))
    expected = a**(k - h) * comb(M - 2, k - 2)
    assert len(deg) == a**h * comb(M, 2) and set(deg.values()) == {expected}
    assert max(codeg.values()) * (M - 2) <= expected * (k - 2)

    counts = Counter()
    for X, Y in combinations(trans, 2):
        F, G = trans[X], trans[Y]
        shared = F.keys() & G.keys()
        if len(shared) < 2:
            continue
        y = len(set(X) & set(Y))
        same = sum(F[b] == G[b] for b in shared)
        assert same == comb(y, 2)
        used = [e for b in shared if F[b] != G[b] for e in (F[b], G[b])]
        assert len(set(used)) == len(used)
        assert {v // a for e in used for v in e} <= {v // a for v in X}
        counts[len(shared), same] += 1

    # Uniform bracket comparison by exact binomial weights.
    p, m = Q(1, 10), comb(k, 2)
    for z, same in counts:
        b = z - same
        value = sum(comb(b, u) * (2*p)**min(u, z-u) for u in range(b + 1))
        value *= Q(2)**(z - m - b)
        assert value <= 2 * (1 + 2*p)**b * Q(2)**(same - m)
    return sum(counts.values()), sum(v for (z, _), v in counts.items() if z == m)


def verify_shifts(h):
    # Compare every assignment to direct clique enumeration.
    M, a, k = 4, 2, 4
    x = (1, 2, 4, 8, 7, 10, 9, 5)
    n = len(x)
    edges = tuple(combinations(range(n), 2))
    g = {e: bracket(x[e[0]], x[e[1]]) for e in edges}
    ids = {e: shift(*e, a, M, h) for e in edges}
    variables = sorted(set(ids.values()) - {None})
    assert len(variables) == a**h * comb(M, 2)
    masks = {e: (0 if v is None else 1 << variables.index(v))
             for e, v in ids.items()}
    supports = {S: tuple(combinations(S, 2)) for S in combinations(range(n), k)}
    patterns = {}
    for S, pairs in supports.items():
        bad = []
        for c in (0, 1):
            positive = negative = 0
            for e in pairs:
                if c ^ g[e]:
                    if not masks[e]:
                        break
                    positive |= masks[e]
                else:
                    negative |= masks[e]
            else:
                if not positive & negative:
                    bad.append((positive | negative, positive))
        patterns[S] = bad
    valid = 0
    tally = Counter()
    distinct = set()
    for assignment in range(1 << len(variables)):
        H = [0] * n
        A = [0] * n
        for e, mask in masks.items():
            i, j = e
            bit = int(bool(assignment & mask))
            H[i] |= bit << j
            H[j] |= bit << i
            A[i] |= (bit ^ g[e]) << j
            A[j] |= (bit ^ g[e]) << i
        distinct.add(tuple(A))
        assert rank(A) <= rank(H) + 4
        if h:
            rows = []
            for part in range(M):
                row = 0
                for l, (v, target) in enumerate(variables):
                    if target == part and (assignment >> l) & 1:
                        row ^= 1 << (v // a)
                rows.append(row)
            assert 2 * rank(rows) <= rank(H) <= 2 * M
        else:
            assert rank(H) == rank([H[i] for i in range(0, n, a)]) <= M
        any_bad = False
        for S, pairs in supports.items():
            actual = len({(A[i] >> j) & 1 for i, j in pairs}) == 1
            assert actual == any(assignment & mask == v for mask, v in patterns[S])
            if actual:
                any_bad = True
                tally[S] += 1
        valid += int(not any_bad)
    assert len(distinct) == 1 << len(variables)
    assert 0 < valid < len(distinct)
    doubles = 0
    for S, pairs in supports.items():
        p_S = Q(tally[S], len(distinct))
        assert p_S == sum(Q(1, 2**mask.bit_count()) for mask, v in patterns[S])
        parts = Counter(i // a for i in S)
        if len(parts) != k - 1:
            continue
        doubles += 1
        part = next(p for p, count in parts.items() if count == 2)
        u, v = (i for i in S if i // a == part)
        bound = Q(2)**(1 - comb(k, 2))
        for w in set(S) - {u, v}:
            if shift(w, u, a, M, h) == shift(w, v, a, M, h):
                bound *= 2 * int(bracket(x[u] ^ x[v], x[w]) == 0)
        assert p_S == bound
    return valid, len(distinct), doubles


def nullity():
    total = 0
    for M in range(1, 7):
        pairs = tuple(combinations(range(M), 2))
        histogram = Counter()
        for bits in product(range(2), repeat=len(pairs)):
            rows = [0] * M
            for b, (i, j) in zip(bits, pairs):
                rows[i] |= b << j
                rows[j] |= b << i
            histogram[M - rank(rows)] += 1
        total += sum(histogram.values())
        for s in range(M + 1):
            tail = sum(c for t, c in histogram.items() if t >= s)
            assert tail * 2**comb(s, 2) <= 4 * sum(histogram.values())
    return total


def triangular():
    total = 0
    for M, a in ((6, 2), (4, 3), (3, 5)):
        histogram = Counter()
        for rows in product(*(range(1 << (i * (a - 1))) for i in range(M))):
            histogram[M - rank(rows)] += 1
        total += sum(histogram.values())
        for s in range(M + 1):
            tail = sum(c for t, c in histogram.items() if t >= s)
            power = (a - 1) * comb(s, 2)
            assert tail * 2**power <= comb(M, s) * sum(histogram.values())
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    print("Label tuples checked", density())
    print("Danger comparisons", pair_test())
    for h in range(2):
        print("h =", h, "pairs with >=2 shared bits, coincident supports",
              geometry(5, 3, 4, h))
        print("h =", h, "valid, all assignments, double tests", verify_shifts(h))
    print("Alternating matrices", nullity())
    print("Triangular row systems", triangular())
