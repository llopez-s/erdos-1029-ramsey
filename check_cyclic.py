"""Exact finite checks for cyclic.tex. Python 3.10+, standard library only.

Run python -I -B check_cyclic.py. These checks do not prove an asymptotic
result. All sets in the first test contain 0 and 1. We quotient further
by affine equivalence and use exact orbit sizes as weights.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb


def insert(pivots, row):
    """Integer elimination, so rank is over the rationals."""
    for i in range(len(row)):
        a = row[i]
        if not a:
            continue
        if i not in pivots:
            pivots[i] = row
            return
        prev = pivots[i]
        row = [x * prev[i] - a * y for x, y in zip(row, prev)]


def bit(x, y, p):
    b = (x - y) % p
    return min(b, p - b)


def rank_gap(A, p):
    k = len(A)
    pivots, first = {}, {}
    for i, j in combinations(range(k), 2):
        b = (A[i] - A[j]) % p
        if b > p // 2:
            b, i, j = p - b, j, i
        if b not in first:
            first[b] = i, j
            continue
        u, v = first[b]
        row = [0] * k
        row[i] += 1
        row[j] -= 1
        row[u] -= 1
        row[v] += 1
        insert(pivots, row)
    d, D = k - 1 - len(pivots), len(first)
    gap = 2 * D - k * d
    assert gap >= 0
    if D == comb(k, 2):
        assert gap == 0
        return "distinct", gap
    # This is weaker than the paper's order-16 genericity tests.
    if k % 2 == 0 and D == (k // 2)**2 and d == k // 2:
        if any(all((v - x) % p in A for x in A) for v in A):
            assert gap == 0
            return "symmetric", gap
    assert gap > 0, (p, A, d, D)
    return "other", gap


def normalizations(A, p):
    # All images containing 0 and 1 are determined by two distinct preimages.
    images = set()
    for x, y in combinations(A, 2):
        r = pow(y - x, -1, p)
        B = [((z - x) * r) % p for z in A]
        images.add(sum(1 << z for z in B))
        images.add(sum(1 << ((1 - z) % p) for z in B))
    return images


def check_projection():
    # Baseline from a second pass without the affine shortcut.
    expected = {
        13: [(4, 9, 2), (0, 0, 2), (0, 0, 4), (0, 0, 5), (0, 0, 12)],
        19: [(40, 18, 2), (0, 0, 1), (0, 5, 2), (0, 0, 4), (0, 0, 6)],
        23: [(84, 24, 2), (20, 0, 1), (0, 30, 2), (0, 0, 4), (0, 0, 4)],
        29: [(180, 33, 2), (220, 0, 1), (0, 105, 2), (0, 0, 3), (0, 0, 2)],
        31: [(220, 36, 2), (364, 0, 1), (10, 140, 2), (0, 0, 3), (0, 0, 2)],
    }
    total, representatives = Counter(), 0
    for p, rows in expected.items():
        for k, expected_row in enumerate(rows, 4):
            seen, count, least = set(), Counter(), k * k
            for tail in combinations(range(2, p), k - 2):
                mask = 3 + sum(1 << x for x in tail)
                if mask in seen:
                    continue
                A = (0, 1) + tail
                orbit = normalizations(A, p)
                assert mask in orbit and seen.isdisjoint(orbit)
                seen.update(orbit)
                representatives += 1
                kind, gap = rank_gap(A, p)
                count[kind] += len(orbit)
                if gap:
                    least = min(least, gap)
            assert len(seen) == count.total() == comb(p - 2, k - 2)
            got = count["distinct"], count["symmetric"], least
            assert got == expected_row, (p, k, got, expected_row)
            total.update(count)
    assert total.total() == 1_124_524
    print("normalised sets:", total.total(), "affine representatives:", representatives)
    print("equality:", total["distinct"], "distinct,", total["symmetric"], "symmetric")


def check_seeds():
    """Compare equal sums on samples with difference relations on each extension."""
    cases = tests = 0
    for p in (13, 31):
        for size in (6, 8, 10):
            Y = tuple(range(size))
            for order in (3, 4, 5):
                for X in combinations(Y, order):
                    reps = {}
                    for a, b, c in product(range(order), repeat=3):
                        row = [0] * order
                        row[a] += 1
                        row[b] -= 1
                        row[c] += 1
                        reps.setdefault((X[a] - X[b] + X[c]) % p, row)
                    if any(y not in reps for y in Y):
                        continue
                    pivots, values = {}, {}
                    for I in combinations_with_replacement(range(order), 6):
                        value = sum(X[i] for i in I) % p
                        coeffs = [I.count(i) for i in range(order)]
                        prev = values.setdefault(value, coeffs)
                        insert(pivots, [x - y for x, y in zip(coeffs, prev)])
                    rank = len(pivots)
                    first = {}
                    for a, b in product(Y, repeat=2):
                        v = [x - y for x, y in zip(reps[a], reps[b])]
                        w = first.setdefault((a - b) % p, v)
                        insert(pivots, [x - y for x, y in zip(v, w)])
                        tests += 1
                    for i, x in enumerate(X):
                        vec = reps[x][:]
                        vec[i] -= 1
                        insert(pivots, vec)
                    assert rank == len(pivots)
                    cases += 1
    print("samples:", cases, "ordered pairs in extensions:", tests)


def check_signed_ranks():
    # Exhaust all subfamilies of the 16 type-C forms on four coordinates.
    # The uncentred incidence forms are included among these.
    roots = []
    for i in range(4):
        row = [0] * 4
        row[i] = 2
        roots.append(row)
        for j in range(i):
            for sign in (-1, 1):
                row = [0] * 4
                row[i], row[j] = 1, sign
                roots.append(row)
    assert len(roots) == 16
    visited = 0

    def visit(i, pivots, h, ordinary):
        nonlocal visited
        if i == len(roots):
            t = len(pivots)
            assert h <= t * t
            if ordinary:
                assert h <= t * (t + 1) // 2
            visited += 1
            return
        visit(i + 1, pivots, h, ordinary)
        other = dict(pivots)
        insert(other, roots[i])
        visit(i + 1, other, h + 1, ordinary and sum(roots[i]) == 0)

    visit(0, {}, 0, True)
    assert visited == 65536
    print("signed subfamilies:", visited)


def check_obstruction():
    # At small sizes there is a real obstruction to the alignment argument.
    # These four half-integral vectors pass all pair tests, but none is a unit.
    rows = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))
    for x, y in combinations(rows, 2):
        for sign in (-1, 1):
            z = tuple(a + sign * b for a, b in zip(x, y))
            assert all(i % 2 == 0 for i in z) and sum(map(abs, z)) == 4
    print("half-integral alignment obstruction: 4 vertices, 12 pair tests")


def exists_clique(p, mask, k):
    # Translate one vertex to zero. Extend a clique by vertices in ascending order.
    possible = [x for x in range(1, p) if mask & (1 << (bit(0, x, p) - 1))]

    def extend(candidates, need):
        if len(candidates) < need:
            return False
        if need <= 1:
            return True
        for i, x in enumerate(candidates[:len(candidates) - need + 1]):
            common = [y for y in candidates[i + 1:]
                      if mask & (1 << (bit(x, y, p) - 1))]
            if extend(common, need - 1):
                return True
        return False

    return extend(possible, k - 1)


def check_distribution():
    # Compare upward closure of all supports with direct clique search.
    trials = 0
    for p in (13, 17, 19, 23):
        q = p // 2
        full = (1 << q) - 1
        counts = []
        for k in range(3, 8):
            success = bytearray(full + 1)
            for tail in combinations(range(1, p), k - 1):
                mask = 0
                for x, y in combinations((0,) + tail, 2):
                    mask |= 1 << (bit(x, y, p) - 1)
                success[mask] = 1
            for i in range(q):
                for b in range(full + 1):
                    if b & (1 << i):
                        success[b] |= success[b ^ (1 << i)]
            for b in range(full + 1):
                assert bool(success[b]) == exists_clique(p, b, k)
                trials += 1
            counts.append(sum(not (success[b] or success[full ^ b])
                              for b in range(full + 1)))
        assert counts == sorted(counts)
        print("p =", p, "valid two-colour assignments, k = 3..7:", counts)
    print("independent comparisons:", trials)


def check_shortcuts():
    # Five summands do not suffice for the extension argument.
    X = (0, 1, 6)
    for length in (5, 6):
        vals = {}
        failure = False
        for I in combinations_with_replacement(X, length):
            target = I.count(6)
            if vals.setdefault(sum(I) % 101, target) != target:
                failure = True
        assert failure == (length == 6)
    # 2=1-0+1, -1=0-1+0 and 5=6-1+0. Under (0,0,1), the
    # images of 2,-1,5 are 0,0,1, violating 2-(-1)=5-2.
    assert 2 - (-1) == 5 - 2 and 0 - 0 != 1 - 0

    # Three events with single-bit intersections need not be jointly independent.
    for centered, expected in ((False, 26), (True, 342)):
        supports = []
        p = 1_000_000_007
        for x, y in combinations((1, 17, 289), 2):
            A = (x, -x, y, -y) if centered else (0, x, y)
            supports.append({bit(i, j, p) for i, j in combinations(A, 2)})
        assert all(len(F & G) == 1 for F, G in combinations(supports, 2))
        union = sorted(set.union(*supports))
        positions = [sum(1 << union.index(z) for z in F) for F in supports]
        avoided = sum(all((b & f) not in (0, f) for f in positions)
                      for b in range(1 << len(union)))
        assert avoided == expected
        m = len(supports[0])
        assert (2**m - 2)**3 * 2**len(union) == (expected + 1) * 2**(3*m)
    print("shortcuts refuted: five summands, joint independence (two families)")


def check_full_supports():
    # A model with carry-free labels for point differences in the triple set.
    total = added = 0
    for d in (1, 2, 3):
        X = (0,) + tuple(16**i for i in range(d))
        coords = {x: tuple(int(x == z) for z in X[1:]) for x in X}
        for a, b, c in product(X, repeat=3):
            phi = tuple(u - v + w for u, v, w in zip(coords[a], coords[b], coords[c]))
            assert coords.setdefault(a - b + c, phi) == phi
        assert len(set(coords.values())) == len(coords)
        values = tuple(sorted(coords))
        Z = tuple(sorted(set(values[:5]) | set(values[-5:]) | set(X)))
        for mask in range(1 << len(Z)):
            if mask.bit_count() < 2:
                continue
            T = [v for i, v in enumerate(Z) if mask & (1 << i)]
            pivots = {}

            def extend(x):
                insert(pivots, [u - v for u, v in zip(coords[x], coords[T[0]])])

            for x in T:
                extend(x)
            f = len(pivots)
            differences = {abs(a - b) for a, b in combinations(T, 2)}
            assert 2 * len(differences) + 1 >= (f + 1) * len(T) - f * (f + 1) // 2
            outside = set()
            for x in X:
                before = len(pivots)
                extend(x)
                if len(pivots) > before:
                    new = {abs(x - y) for y in T}
                    assert not (new & (differences | outside)) and len(new) == len(T)
                    outside.update(new)
            assert len(pivots) == d and len(outside) == (d - f) * len(T)
            total += 1
            added += len(outside)
    print("affine dimension checks:", total, "extra bits:", added)


def check_marking():
    # Given an explicit triangle edge cover, check the marking argument.
    # This does not test the asymptotic graph removal lemma.
    shifts = tuple(range(-8, 21))
    cases = triangles = 0
    for width in range(1, 6):
        for size in range(4, 9):
            for T in combinations(range(10), size):
                P = set(range(-width, width + 1))
                bad = [(u, v) for u, v in product(T, repeat=2) if u - v not in P]
                deleted = [set(), set(), set()]
                for u, v in bad:
                    for z in shifts:
                        edges = ((z, z + u), (z + u, z + u - v), (z, z + u - v))
                        i = (u * z + 2 * v + z * z) % 3
                        deleted[i].add(edges[i])
                        triangles += 1
                marked = []
                for edges in deleted:
                    counts = Counter(j - i for i, j in edges)
                    marked.append({d for d, h in counts.items() if h * 3 >= len(shifts)})
                left = [u for u in T if u not in marked[0] and -u not in marked[1]]
                assert {u - v for u, v in product(left, repeat=2)} <= P | marked[2]
                cases += 1
    print("triangle covers:", cases, "triangles:", triangles)


def check_multiplicity():
    # Normalised dense subsets of short progressions. Reversal is the
    # only other normalisation in the same translation/inversion orbit.
    k, p = 8, 1009
    last = 2 * k - 1
    assert last * last < p
    fibres, orbits = Counter(), set()
    for mid in combinations(range(2, last), k - 3):
        A = (0, 1) + mid + (last,)
        B = tuple(last - x for x in reversed(A))
        orbits.add(min(A, B))
        D = frozenset(bit(x, y, p) for x, y in combinations(A, 2))
        assert {1, last} <= D and max(D) <= last
        fibres[D] += 1
    assert fibres.total() == comb(2 * k - 3, k - 3)
    assert len(fibres) < len(orbits) and len(orbits) * 2 >= fibres.total()
    # If scaled supports coincide, each scale must be a signed multiple
    # of the other by a factor at most last.
    for r, s in product(range(-last, last + 1), repeat=2):
        if r * s % p == 1:
            assert r == s and abs(r) == 1
    print("short progression sets:", fibres.total(), "orbits:", len(orbits),
          "distinct supports:", len(fibres))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_projection()
    check_seeds()
    check_signed_ranks()
    check_obstruction()
    check_distribution()
    check_shortcuts()
    check_full_supports()
    check_marking()
    check_multiplicity()
