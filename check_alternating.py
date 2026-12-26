"""Finite checks for alternating.tex. Standard Python 3.10+.

The asymptotic statements do not depend on these examples.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


def thinning():
    # Test the powers in (row, column, different in both), including
    # all individual edges, against exact enumeration.
    cells = tuple(product(range(3), repeat=2))
    p, q = Q(2, 5), Q(3, 7)
    weights = [Q(0)] * 3
    pairs = list(combinations(cells, 2))
    types = [0 if i == x else 1 if j == y else 2
             for (i, j), (x, y) in pairs]
    prob = [p*q*q, p*p*q, p*p*q*q]
    actual = [Q(0)] * len(pairs)
    unary = {cell: Q(0) for cell in cells}
    for R, C in product(range(8), repeat=2):
        a, b = R.bit_count(), C.bit_count()
        mass = p**a * (1-p)**(3-a) * q**b * (1-q)**(3-b)
        present = {cell for cell in cells
                   if (R >> cell[0]) & (C >> cell[1]) & 1}
        for v in present:
            unary[v] += mass
        for i, (x, y) in enumerate(pairs):
            if x in present and y in present:
                actual[i] += mass
    assert set(unary.values()) == {p*q}
    for i, typ in enumerate(types):
        assert actual[i] == prob[typ]
        weights[typ] += actual[i]
    assert set(types) == {0, 1, 2}
    for a in range(3, 101):
        b = Q(1, 2**(a+6))
        f = b / (20*a)
        h = f / (4*a)
        s = h / 4
        assert 2**(a+1)*b < Q(1, 8)
        assert f-a*h > 2*s and h > 2*s
        assert 3*a*(f+h) < b/2 and b/2 > 2*s
    return len(pairs), weights


def profiles():
    # c=0.  Flags indicate existence of common colour-1 row and
    # column templates. A zero flag allows long colour-0 cliques
    # on distinct rows (or columns) via the off-diagonal bound.
    count = Counter()
    W = tuple(product(range(6), repeat=2))
    for R, C in ((0, 1), (1, 0), (1, 1)):
        for pR, pC, p2 in product(range(2), repeat=3):
            def col(u, v):
                if u == v:
                    return p2
                if u[0] == v[0]:
                    return pR
                if u[1] == v[1]:
                    return pC
                return 0
            c = 0
            if not p2:
                mode = "matching"
                X = Y = [(i, i) for i in range(3)]
            elif not pR and not pC:
                mode = "unused cells"
                X, Y = W[3:7], W[8:12]
            elif R and pR:
                mode, c = "row", 1
                X = Y = [(0, i) for i in range(3)]
            elif C and pC:
                mode, c = "column", 1
                X = Y = [(i, 0) for i in range(3)]
            elif pR:
                assert not R and not pC
                mode = "fresh row"
                X, Y = W[:6], W[6:12]
            else:
                assert not C and not pR
                mode = "fresh column"
                X, Y = W[::6], W[1::6]
            assert all(col(x, y) == c for x, y in product(X, Y))
            count[mode] += 1
    assert len(count) == 6 and sum(count.values()) == 24
    return dict(count)


def common_neighbours():
    # For every graph on five vertices and all ordered samples of
    # size three, count the resulting neighbourhoods and test the
    # double count for 2-subsets with fewer than two common neighbours.
    n, b = 5, 3
    pairs = list(combinations(range(n), 2))
    hits = 0
    for bits in range(1 << len(pairs)):
        adj = [0]*n
        for i, (x, y) in enumerate(pairs):
            if bits >> i & 1:
                adj[x] |= 1 << y
                adj[y] |= 1 << x
        bad = {(x, y): (adj[x] & adj[y]).bit_count() for x, y in pairs
               if (adj[x] & adj[y]).bit_count() < 2}
        total = violations = 0
        for i, j, l in product(range(n), repeat=b):
            mask = adj[i] & adj[j] & adj[l]
            total += mask.bit_count()
            violations += sum((mask >> x) & (mask >> y) & 1 for x, y in bad)
            hits += 1
        assert total == sum(d.bit_count()**b for d in adj)
        assert total * n**(b-1) >= (2*bits.bit_count())**b
        assert violations == sum(s**b for s in bad.values())
    return hits


def grid_converse():
    # Dot products of incidence vectors on the ordered grid and on
    # unordered pairs. Test every pair of two-vertex subsets.
    hist = Counter()
    for labels in (tuple((1 << i) | (1 << (5+j))
                         for i, j in product(range(5), repeat=2)),
                   tuple((1 << i) | (1 << j)
                         for i, j in combinations(range(8), 2))):
        def dot(x, y):
            return (x & y).bit_count()

        def real_diff(x, y):
            return [((x >> i) & 1) - ((y >> i) & 1)
                    for i in range(10)]

        doubles = list(combinations(labels, 2))
        diffs = {e: real_diff(*e) for e in doubles}
        for e, f in product(doubles, repeat=2):
            vals = {dot(x, y) for x, y in product(e, f)}
            assert vals <= {0, 1, 2}
            assert sum(all(dot(x, y) != c for x, y in product(e, f))
                       for c in range(3)) == 3-len(vals)
            if len(vals) == 1:
                assert sum(x*y for x, y in zip(diffs[e], diffs[f])) == 0
            hist[len(vals)] += 1
    return dict(hist)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def compose(a, b):
    return tuple(a[j] for j in b)


def support(p):
    return frozenset(i for i, v in enumerate(p) if i != v)


def commutators():
    checked = 0
    for d in range(3, 7):
        perms = list(permutations(range(d)))
        info = {p: (support(p), inverse(p)) for p in perms}
        for p, q in product(perms, repeat=2):
            common = info[p][0] & info[q][0]
            if len(common) != 1:
                continue
            x, = common
            tau = compose(compose(p, q), compose(info[p][1], info[q][1]))
            assert support(tau) == {x, p[x], q[x]}
            assert tau[x] == p[x] and tau[p[x]] == q[x] and tau[q[x]] == x
            checked += 1
    return checked



def generated(n, gens):
    identity = tuple(range(n))
    stack, group = [identity], {identity}
    while stack:
        p = stack.pop()
        for g in gens:
            h = compose(g, p)
            if h not in group:
                stack.append(h)
                group.add(h)
    return group


def blocks_and_slots():
    # All choices of generating triples on five positions.
    n = 5
    triples = list(combinations(range(n), 3))
    for mask in range(1 << len(triples)):
        components = [{i} for i in range(n)]
        gens = []
        for j, t in enumerate(triples):
            if not (mask >> j & 1):
                continue
            x, y, z = t
            p = list(range(n))
            p[x], p[y], p[z] = y, z, x
            gens.append(tuple(p))
            merged = set(t)
            for c in components:
                if c.intersection(t):
                    merged.update(c)
            components = [c for c in components if c.isdisjoint(t)] + [merged]
        order = 1
        for c in components:
            if len(c) > 1:
                order *= factorial(len(c)) // 2
        group = generated(n, gens)
        assert len(group) == order
        for p in group:
            assert all({p[x] for x in c} == c for c in components)

    # Exhaust all colourings of the fifteen nonempty intervals.
    intervals = list(combinations(range(6), 2))
    slot = {(i, j): (1 << j) - (1 << i) for i, j in intervals}
    minimum = 20
    for mask in range(1 << len(intervals)):
        col = {slot[e]: (mask >> j) & 1 for j, e in enumerate(intervals)}
        success = 0
        for x, y, z in combinations(range(6), 3):
            I, J = slot[x, y], slot[y, z]
            assert I & J == 0 and I | J == slot[x, z]
            if col[I] == col[J] == col[I | J]:
                success += 1
        minimum = min(minimum, success)
    assert minimum > 0
    return 2**len(triples), 2**len(intervals), minimum


def even(p):
    return sum(a > b for a, b in combinations(p, 2)) % 2 == 0


def exchange_grid():
    # Use one large block B and an equally large second block.
    # The vertex is the unordered partition. Both may be largest.
    B, C = frozenset(range(8)), frozenset(range(8, 16))
    W = tuple(product(range(4), repeat=2))
    vertices = {}
    for i, j in W:
        p = list(range(16))
        for a, b in [(i, 8), (4+j, 9)]:
            p[a], p[b] = p[b], p[a]
        assert even(p)
        vertices[i, j] = frozenset(frozenset(p[t] for t in s) for s in (B, C))
    assert len(set(vertices.values())) == 16
    A = [p for p in permutations(range(4)) if even(p)]
    for x, y in product(W, repeat=2):
        images, expected = set(), set()
        for p, q in product(A, repeat=2):
            h = p + tuple(i+4 for i in q) + tuple(range(8, 16))
            def apply(v):
                return frozenset(frozenset(h[i] for i in c) for c in v)
            images.add((apply(vertices[x]), apply(vertices[y])))
        for u, v in product(W, repeat=2):
            if all((x[i] == y[i]) == (u[i] == v[i]) for i in range(2)):
                expected.add((vertices[u], vertices[v]))
        assert images == expected
    return len(W)**2


def natural_supports():
    # Build the crossing-bit map from the actual Alt(4)-orbits.
    A = [p for p in permutations(range(4)) if even(p)]
    X = list(product(range(5), range(4)))
    k, t = 5, 2
    orb = {}
    for u, v in combinations(X, 2):
        i, x = u
        j, y = v
        images = {tuple(sorted(((i, p[x]), (j, p[y])))) for p in A}
        assert len(images) == (6 if i == j else 4 if x == y else 12)
        orb[u, v] = min(images)
    tested = count = 0
    for rules in range(1 << 5):
        reading = {(u, v): e if u[0] != v[0] or rules >> u[0] & 1 else (u, v)
                   for (u, v), e in orb.items()}

        def bits(vertices):
            return frozenset(reading[e] for e in combinations(vertices, 2))

        supports = {bits(W) for W in combinations(X, k)}
        count += len(supports)
        z = reading[(0, 0), (0, 1)]
        packets = set()
        for parts in combinations(range(1, 5), k-t):
            vertices = [(0, x) for x in range(t)] + [(i, t) for i in parts]
            D = bits(vertices)
            assert D in supports and z in D
            assert len(D) == comb(k, 2) - (t-1)*(k-t)
            assert {i for e in D for i, x in e} == set(parts) | {0}
            packets.add(D)
        assert len(packets) == comb(4, k-t)
        tested += len(packets)
        W_z = sum(Q(2, 1 << len(D)) for D in supports if z in D)
        assert W_z >= len(packets) * Q(2, 1 << (comb(k, 2) - (t-1)*(k-t)))
    return tested, count


def quotient_supports():
    # Compute supports directly under a simultaneous swap.
    checks = 0
    for h in (1, 2):
        P, k = 7, 4
        def readings(X):
            return frozenset((i, j, x ^ y) for (i, x), (j, y)
                             in combinations(X, 2))

        families = {readings(tuple(zip(I, labels)))
                    for I in combinations(range(P), k)
                    for labels in product(range(h), repeat=k)}
        assert len(families) == comb(P, k) * h**(k-1)
        T = h**(k-2) * comb(P-k, k-2)
        occupied = {D: frozenset(i for e in D for i in e[:2]) for D in families}
        for D in families:
            # One shared bit alone does not force just two common parts.
            Z = Counter(next(iter(D & E)) for E in families
                        if len(D & E) == 1 and len(occupied[D] & occupied[E]) == 2)
            assert Z == Counter({z: T for z in D})
            checks += 1

    # Whole pairs mixed with singleton parts.
    x, y = Q(1, 4), Q(1, 2)
    assert (x+y)/2 == Q(3, 8)
    assert x*x+x*y+y*y/2 == Q(5, 16)
    P, S, a, b = 4, 6, 2, 4
    vertices = [(i, x) for i in range(P+S) for x in range(2 if i < P else 1)]

    def swap(v):
        i, x = v
        return (i, x ^ int(i < P))

    edges = {(u, v): min((u, v), tuple(sorted((swap(u), swap(v)))))
             for u, v in combinations(vertices, 2)}
    merged = set()
    for I in combinations(range(1, P), a-1):
        for J in combinations(range(P, P+S), b):
            X = [v for v in vertices if v[0] in (0,)+I+J]
            D = frozenset(edges[e] for e in combinations(X, 2))
            assert len(D) == a + 2*comb(a, 2) + a*b + comb(b, 2)
            assert ((0, 0), (0, 1)) in D
            merged.add(D)
    assert len(merged) == comb(P-1, a-1)*comb(S, b)
    return checks, len(merged)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    for test in (thinning, profiles, common_neighbours, grid_converse,
                 commutators, blocks_and_slots, exchange_grid,
                 natural_supports, quotient_supports):
        print(test.__name__, test())
