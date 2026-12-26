"""Finite checks for Abelian symmetries and the local lemma.

Only the Python standard library is needed. The finite counts illustrate
identities used in the paper. They do not prove an asymptotic threshold.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations as choose, product
from math import comb
from random import Random


class Group:
    """Direct product of cyclic groups. Each element has an integer index."""
    def __init__(self, *moduli):
        elements = list(product(*(range(m) for m in moduli)))
        indices = {e: i for i, e in enumerate(elements)}
        self.values = range(len(elements))
        self.plus = [[indices[tuple((a+b) % m for a, b, m in zip(x, y, moduli))]
                      for y in elements] for x in elements]
        self.neg = [row.index(0) for row in self.plus]
        self.sub = [[self.plus[x][self.neg[y]] for y in self.values] for x in self.values]
        self.double = [self.plus[x][x] for x in self.values]

    def subgroup(self, generators):
        elements = {0}
        for g in generators:
            x = g
            while x not in elements:
                elements.update(self.plus[x][a] for a in list(elements))
                x = self.plus[x][x]
        return frozenset(elements)


def action(group, generators, interior):
    """Build the individual edge orbits directly via simultaneous shifts."""
    kernels = [group.subgroup(s) for s in generators]
    cosets = [[min(group.plus[x][y] for y in k) for x in group.values]
              for k in kernels]
    verts = [(i, u) for i, row in enumerate(cosets) for u in sorted(set(row))]
    indices = {v: i for i, v in enumerate(verts)}
    shifts = [[indices[i, cosets[i][group.plus[u][a]]] for i, u in verts]
              for a in group.values]
    bits, orbits = {}, []
    for edge in choose(range(len(verts)), 2):
        if edge in bits:
            continue
        x, y = edge
        i, j = verts[x][0], verts[y][0]
        if i == j and not interior[i]:
            orbit = [edge]
        else:
            orbit = sorted({tuple(sorted((p[x], p[y]))) for p in shifts})
        for e in orbit:
            assert e not in bits
            bits[e] = len(orbits)
        orbits.append(orbit)
    # Verify the exact degree statements used by the anchor lemma.
    for edges in orbits:
        neighbours = defaultdict(set)
        for x, y in edges:
            neighbours[x].add(y)
            neighbours[y].add(x)
        for x, ns in neighbours.items():
            i, j = verts[x][0], verts[min(ns)][0]
            if i == j:
                assert len(ns) <= 2
            else:
                assert {shifts[a][min(ns)] for a in kernels[i]} == ns
    return verts, bits, kernels, shifts


def check_actions():
    trials = [
        (Group(2, 2, 2), [(1,), (2,), (3,), (4,), (5,)], 5),
        (Group(2, 2, 2), [(1, 2), (1, 4), (2, 4), (1,), (2,)], 5),
        (Group(3, 3), [(1,), (3,), (4,), (5,), ()], 5),
        (Group(6), [(), (), (2,), (3,), (1,)], 5),
        (Group(2, 2), [(), (), (), (), ()], 5),
        (Group(7), [(), (), ()], 6),
    ]
    total, recovered = 0, 0
    for g, generators, k in trials:
        t = len(generators)
        for inside in ([False]*t, [True]*t, [i % 2 == 0 for i in range(t)]):
            verts, bits, kernels, shifts = action(g, generators, inside)
            n, m = len(verts), comb(k, 2)
            presentations, anchors = Counter(), set()
            for subset in choose(range(n), k):
                support = frozenset(bits[e] for e in choose(subset, 2))
                assert len(support) >= 2
                presentations[support] += 1
                labels = [verts[x][0] for x in subset]
                if len(set(labels)) != k or any(len(kernels[i]) > 2 for i in labels):
                    continue
                inv = [max(kernels[i]) for i in labels if len(kernels[i]) == 2]
                if len(set(inv)) != len(inv) or any(
                        g.plus[a][b] in inv for a, b in choose(inv, 2)):
                    continue
                assert len(support) == m
                for e in choose(subset, 2):
                    key = (support, e)
                    assert key not in anchors
                    anchors.add(key)
                    recovered += 1
            total += sum(presentations.values())
            assert sum(presentations.values()) == comb(n, k)
            # Scale every probability by 2**(m-1) to keep all sums integral.
            loads = Counter()
            mass = weighted = 0
            for support in presentations:
                units = 1 << (m-len(support))
                mass += units
                weighted += units*len(support)
                for z in support:
                    loads[z] += units
            assert weighted == sum(loads.values())
            assert max(loads.values()) * len(set(bits.values())) >= mass
            print('  ', n, k, ''.join('O' if b else 'I' for b in inside),
                  len(presentations), Q(mass, 1 << (m-1)),
                  Q(max(loads.values()), comb(n-2, k-2)))
    print(f"Actions: {total:,} subsets, {recovered:,} anchored recoveries.")
    assert recovered > 0

def rigidity(g, sample):
    """Enumerate regular actions with a single part and a prescribed edge.

    A planted triangle test accepts exactly those supports whose zero-sum
    triples of distinct names are the actual triangles. Test both recovery
    up to a global sign/translation and the multiplicity at a fixed pair.
    """
    lookup, add, neg, sub, double = {}, g.plus, g.neg, g.sub, g.double
    classes = [min(x, neg[x]) for x in g.values]
    is_binary = not any(double)
    name = [[classes[v] for v in row] for row in sub]
    for a, b in choose(sorted(set(classes)), 2):
        lookup[a, b] = set((classes[add[a][b]], classes[sub[a][b]]))

    def good(A):
        D = sorted({name[x][y] for x, y in choose(A, 2)})
        if len(D) < comb(len(A), 2):
            return None
        observed = set(D)
        possible = sum(1 for a, b in choose(D, 2)
                       for c in lookup[a, b] if c > b and c in observed)
        assert possible >= comb(len(A), 3)
        return tuple(D) if possible == comb(len(A), 3) else None

    def images(A):
        return {tuple(sorted(add[t][x if sign else neg[x]] for x in A))
                for sign, t in product((False, True), g.values)}

    canonical = {}
    cnt = Counter()
    reps = defaultdict(set)
    for A in sample:
        cnt['all'] += 1
        D = good(A)
        if D is None:
            continue
        cnt['good'] += 1
        if D not in canonical:
            canonical[D] = A
            expected = images(A)
            assert all(good(B) == D for B in expected)
            by_edge = Counter(e for B in expected for e in choose(B, 2))
            for (x, y), mult in by_edge.items():
                if double[sub[x][y]] or is_binary:
                    assert mult <= 2
                else:
                    assert mult <= 4
                cnt['four'] += mult == 4
                cnt['two'] += mult == 2
        else:
            assert A in images(canonical[D])
        for e in choose(A, 2):
            reps[D, e].add(A)
    if len(g.values) == 41:
        # The existence of good extensions is asymptotic. For Z/41 and
        # {0,1} there is none among the 9,139 choices for the other points.
        assert cnt['all'] == 9139 and cnt['good'] == 0
    else:
        assert cnt['good'], (len(g.values), cnt)
    cnt['supports'] = len(canonical)
    assert all(len(value) <= 2 for (_, (x, y)), value in reps.items()
               if double[sub[x][y]] or is_binary)
    return cnt


def check_rigidity():
    totals = Counter()
    for moduli in [(2, 2, 2, 2), (4, 2, 2, 2), (3, 3, 3, 2), (41,)]:
        g = Group(*moduli)
        # One endpoint at 0. For the larger groups prescribe 1 as well.
        fixed = (0,) if len(g.values) == 16 else (0, 1)
        subset = (fixed + extra for extra in
                  choose(range(len(fixed), len(g.values)), 5-len(fixed)))
        result = rigidity(g, subset)
        print('  ', moduli, dict(result))
        totals += result
    rng = Random(102926)
    g = Group(103)
    sets = {tuple(sorted(rng.sample(g.values, 5))) for _ in range(500)}
    totals += rigidity(g, sorted(sets))
    assert totals['four'] > 0 and totals['two'] > 0
    print("Triangle recovery:", dict(totals))


def check_two_parts():
    """Both parts use orbit variables. Test orientation with a prescribed pair."""
    g = Group(3, 3, 3, 2)
    order = len(g.values)
    neg, sub, plus = g.neg, g.sub, g.plus
    names = [min(i, neg[i]) for i in g.values]
    sig = [[(names[plus[a][b]], names[sub[a][b]]) for b in g.values]
           for a in g.values]
    n = 2*order
    labels = [i//order for i in range(n)]
    coord = [i % order for i in range(n)]
    diff, bit = {}, {}
    for x, y in choose(range(n), 2):
        v = sub[coord[x]][coord[y]]
        diff[x, y] = names[v]
        bit[x, y] = (labels[x], labels[y], v if labels[x] != labels[y] else names[v])

    def good(A):
        edges = list(choose(A, 2))
        D = frozenset(bit[e] for e in edges)
        if len(D) < 10 or any(not g.double[diff[e]] for e in edges):
            return None
        # For this test use the definition on triples of distinct edges.
        for e, f, u in choose(edges, 3):
            if diff[u] in sig[diff[e]][diff[f]] and len(set(e+f+u)) > 3:
                return None
        return D

    for j in (2, order+2):
        fixed = {0, j}
        seen = set()
        for rest in choose(sorted(set(range(n))-fixed), 3):
            A = tuple(sorted(fixed.union(rest)))
            if A[-1] < order:
                continue
            D = good(A)
            if D is not None:
                assert D not in seen
                seen.add(D)
        assert len(seen) == (1512 if j == 2 else 1728)
        print("Two parts, fixed", "internal" if j == 2 else "cross",
              "edge, unique supports:", len(seen))


def check_forest_ranks():
    """Test the partial-space inequality, with exact integer elimination.

    The residual map after eliminating the pivots is linear. Multiplying
    even when v[p] vanishes ensures the scale is common to all vectors.
    """
    def residue(v, basis):
        for p, row in basis:
            v = tuple(row[p]*x-v[p]*y for x, y in zip(v, row))
        return v

    total = checks = 0
    for prime, k in [(11, 4), (13, 5), (11, 6), (19, 5)]:
        for rest in choose(range(2, prime), k-2):
            A = (0, 1, *rest)
            groups = defaultdict(list)
            for i, j in choose(range(k), 2):
                d = (A[i]-A[j]) % prime
                if d > prime//2:
                    i, j, d = j, i, prime-d
                groups[d].append(tuple(int(t == i)-int(t == j) for t in range(k)))
            forest = [tuple(x-y for x, y in zip(u, vs[0]))
                      for vs in groups.values() for u in vs[1:]]
            r = len(forest)
            assert r == comb(k, 2)-len(groups)
            bases = Counter()

            def extend(basis, start):
                nonlocal checks
                checks += 1
                depth = len(basis)
                bases[depth] += 1
                lost = sum(len(vs) - len({residue(u, basis) for u in vs})
                           for vs in groups.values())
                in_span = sum(not any(residue(v, basis)) for v in forest)
                assert 2*in_span <= 2*lost <= k*depth
                for pos in range(start, len(forest)):
                    v = residue(forest[pos], basis)
                    if any(v):
                        i = next(i for i, x in enumerate(v) if x)
                        extend([*basis, (i, v)], pos+1)

            extend([], 0)
            rank = max(bases)
            ell = 2*r//k
            assert ell <= rank
            # Every independent prefix extends to a basis. For each unordered
            # basis, at most C(rank,ell) of its subsets are prefixes as sets.
            assert bases[ell]*2**ell >= k**ell
            assert bases[rank]*comb(rank, ell) >= bases[ell]
            assert r <= comb(4*rank, 2)
            total += 1
    print(f"Partial relation spaces: {total:,} sets, {checks:,} independent subsets.")


def check_exponents():
    # Normalisation is log_2 of the mass divided by k^2/2.
    a, beta, ell = Q(1, 10000), Q(1, 20000), 128
    cube = a*beta-beta**2-2*beta/2**ell-Q(3, 4)**ell
    assert cube > 0

    def matching(pairs, moved, fixed, cost=0):
        # One choice per pair. Its two endpoints both save cross readings.
        singles = 1 - 2*pairs
        return moved*pairs + fixed*singles - 1 + 2*pairs*singles - cost

    old = matching(Q(1, 8), Q('.4'), Q('.99'))
    assert old == Q('-.02')  # regression for the rejected matching size
    big = matching(Q(1, 20), Q('.4'), Q('.99'))
    small = matching(Q(1, 20), Q('.995')-Q('.4'), Q('.99'))
    high = matching(Q(1, 8), Q('.9'), Q('.96'), a)
    assert (big, small, high) == (Q('.001'), Q('.01075'), Q('.0199'))

    def templates(s, j, f):
        t = Q('.95')
        return (t*Q('.9999')/s + (1-t)*f - t*t*j/(s*s)
                - 2*t*(1-t)/s - (1-t)**2 - a)

    involution = templates(2, 2, Q('.55'))
    groups = min(templates(s, s, Q('.4')) for s in range(3, 257))
    segment = templates(256, 511, Q('.4'))
    assert min(involution, groups, segment) > 0
    print("Normalised matching exponents:", old, big, small, high)
    print("Repeated configurations:", involution, groups, segment)
    print("Cube margin greater than 1 / 500,000,000:", cube > Q(1, 500000000))
    assert cube > Q(1, 500000000)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    check_exponents()
    print("  n k rules distinct_supports W max_load/lambda")
    check_actions()
    check_rigidity()
    check_two_parts()
    check_forest_ranks()
