"""Exact diagnostics for the second version of the diagonal Ramsey paper.

Run python -B check_loglog.py with Python 3.10+ and assertions enabled.
Uses check_endpoint.py for the elementary finite-field implementation.
These finite tests are not part of the proof.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from random import Random

from check_endpoint import Cubic


class Scale(tuple):
    """Monomials in k, u=log(k), kappa and h=kappa^sigma."""

    def __mul__(self, other):
        return Scale(x+y for x, y in zip(self, other, strict=True))

    def __truediv__(self, other):
        return self * (other ** -1)

    def __pow__(self, n):
        return Scale(x*n for x in self)

    def small(self):
        # Lexicographic in the first two exponents. The third may have to
        # pay 1/100 of a positive fourth exponent. Both h and kappa diverge.
        a, b, c, d = self
        if a or b:
            return (a, b) < (0, 0)
        return c + max(F(0), d)/100 < 0 or (c == 0 and d < 0)


def scales():
    k, u, j, h = [Scale(F(i == l) for i in range(4)) for l in range(4)]
    half = F(1, 2)
    r = k**F(1, 3)/(j*u**F(2, 3))
    b, Q, G, K = r*u, k/r, k/(r*u), k*r*u
    ell = G/j**2
    T = ell  # constant factors do not affect a monomial
    A, d1 = r**2*u**half, r*u**F(3, 2)
    H, a0, v0 = k/h, r*h**2/(j**2*u), Q/h**2
    X0, D = j**F(1, 10)*K**half, j**F(1, 10)*K
    nY0, h1 = G/j**F(1, 4), G/j**half
    assert k*r/G**2 == K/(Q*G) == j**-3
    assert K/ell == Q/j
    assert T/X0 == j**F(-3, 5)/u**half
    assert T*X0/K == j**F(-2, 5)/u**half
    assert T*X0**2/k**2 == j**F(-9, 5)
    assert Q == G*u
    ratios = {
        "field": [ell/Q, r/ell, ell**2/(k*r), r**2*u/ell, K/(Q*ell)],
        "overlaps": [r**2/A, b/d1, k*d1/Q**2, A*d1/k, b/Q, r**3/k],
        "priorities": [r*T/H, a0*k/(r*H), r**2*T/(a0*H), r**2/v0,
                       u*r*k/(v0*ell), H*r*T*v0/(k**2*ell), r*h*ell/k,
                       T/v0, T*r*h*(r*k)**half/(k*ell), a0*ell/k,
                       a0*v0/k, a0*b/k, h/j**F(1, 10)],
        "curves": [D/X0**2, j**F(1, 10)*T/X0, h*D/(Q*X0),
                   h*j**F(1, 10)*T/Q, X0/Q, T*X0/K],
        "three samples": [h*K/(Q*nY0), D/(Q*nY0), a0*Q*u/k,
                          r*u/k, X0/Q, T*X0**2/k**2, nY0*K/k**2],
        "small transversals": [k*r/h1**2, u**2*Q/h1**2, r**2*u**3/h1**2,
                               b/h1, ell/h1, D/(Q*G), D/(G**2*r)],
        "regular orbits": [K/(ell*(Q/j**half)), K*j**F(1, 5)/Q**2,
                           k*ell*j**F(1, 5)/(k*Q), T*(r*u)/K, T*a0*b/K,
                           r*T*j**F(1, 50)/k, r*b/k, K*u/(k*r**2)]
    }
    for name, entries in ratios.items():
        for i, item in enumerate(entries):
            assert item.small(), (name, i, item)
    print("scale identities and vanishing ratios:", 6, sum(map(len, ratios.values())))


def groups():
    # Use nonabelian permutation groups as well as cyclic groups. Each test
    # concerns two sets containing the identity. At equality the assertion
    # fails already for {0,1} in Z/4Z.
    cases = passed = edge = 0
    rng = Random(26001226)
    for n, mode in [(4, "cyclic"), (7, "cyclic"), (10, "cyclic"),
                    (3, "symmetric"), (5, "dihedral"), (4, "symmetric")]:
        if mode == "cyclic":
            group = [tuple((a+j) % n for j in range(n)) for a in range(n)]
        elif mode == "dihedral":
            group = [tuple((a+d*j) % n for j in range(n))
                     for d in (1, -1) for a in range(n)]
        else:
            group = list(permutations(range(n)))
        size = len(group)
        inv = [group.index(tuple(x.index(i) for i in range(n))) for x in group]
        mul = [[group.index(tuple(x[y[i]] for i in range(n))) for y in group]
               for x in group]

        def labels(mask):
            return [i for i in range(size) if mask >> i & 1]

        if size <= 10:
            sets = [labels(i) for i in range(1, 1 << size, 2)]
            pairs = product(sets, repeat=2)
        else:
            pairs = ((labels(rng.randrange(1, 1 << size, 2)),
                      labels(rng.randrange(1, 1 << size, 2))) for _ in range(10000))
        for x, y in pairs:
            s = {mul[inv[i]][j] for i in x for j in y}
            cases += 1
            cmp = 2*len(s) - 3*min(len(x), len(y))
            if cmp > 0:
                continue
            closed = all(mul[i][j] in s for i in s for j in s)
            if cmp == 0 and not closed:
                edge += 1
            if cmp < 0:
                assert closed and s.issuperset(x) and s.issuperset(y)
                assert {mul[i][inv[j]] for i in x for j in x} == s
                assert {mul[i][inv[j]] for i in y for j in y} == s
                passed += 1
        if n == 4 and mode == "cyclic":
            assert edge > 0
    print("product pairs, strict passes, failures at equality:", cases, passed, edge)

def table_models():
    # Realise the comparison of represented rows as a group table, with
    # several base rows on either side. Labels are formal triples (i,j,g).
    # In a dense model a common subgroup should be recoverable.
    rng = Random(4581)
    n = 101
    full = set(range(n))
    cases = recover = small = 0

    def choose(uniform):
        keep = rng.choice([70, 75, 96]) if uniform else rng.randrange(1, n)
        return set(rng.sample(range(1, n), keep)) | {0}

    for case in range(1200):
        d, e = rng.randrange(1, 5), rng.randrange(1, 5)
        U = [choose(case % 2) for _ in range(d)]
        V = [choose(case % 2) for _ in range(e)]
        left, right = sum(map(len, U)), sum(map(len, V))
        counts = [[{(b-a) % n for a in x for b in y} for y in V] for x in U]
        c = sum(len(s) for row in counts for s in row)
        avg = F(left, d)
        # Exact form of E|A-B| <= E(2D-A-B), with denominators cleared.
        spread = sum(abs(len(x)-len(y)) for x in U for y in V)
        assert spread <= 2*c - left*e - right*d
        assert e*sum(abs(len(x)-avg) for x in U) <= 2*spread
        for i, x in enumerate(U):
            for j, y in enumerate(V):
                if 2*len(counts[i][j]) < 3*min(len(x), len(y)):
                    assert counts[i][j] == full
                    recover += 1
        if 10*(2*c - left*e - right*d) <= min(left*e, right*d):
            small += 1
            assert any(2*len(counts[i][j]) < 3*min(len(x), len(y))
                       for i, x in enumerate(U) for j, y in enumerate(V))
        cases += 1
    assert small > 0
    print("multiple-base tables, recovered pairs, small total error:", cases, recover, small)


def curve_classes():
    # Positive-dimensional helper X(t)=a*t+b. For z in the cubic field,
    # t -> P_z(X(t)) has degree 3, so four evaluations determine it.
    # In each test we find *all* elements of the field giving each function.
    # We verify decoding under several simulated orders of sending the rows.
    rng = Random(2347)
    elements = classes = complete = decoded = 0
    for p in (5, 7, 11, 13):
        f = Cubic(p)
        for _ in range(6):
            a, b = rng.randrange(1, f.n), rng.randrange(f.n)
            xs = [f.diff(b, f.mul(a, (-t) % p)) for t in range(4)]
            val = [tuple(f.read(x, z) for x in xs) for z in range(f.n)]
            index = {}
            for z, w in enumerate(val):
                index.setdefault(w, []).append(z)
            for members in index.values():
                assert len(members) in (1, 3)
                elements += len(members)
                classes += 1
                complete += int(len(members) == 3)
            for _ in range(8):
                order = list(range(f.n))
                rng.shuffle(order)
                first, messages = {}, []
                for i, z in enumerate(order):
                    w = val[z]
                    if w not in first:
                        first[w] = i
                        messages.append((None, z))
                    else:
                        messages.append((first[w], index[w].index(z)))
                known = []
                for i, j in messages:
                    if i is None:
                        known.append(j)
                    else:
                        assert i < len(known)
                        known.append(index[val[known[i]]][j])
                assert known == order
                decoded += len(known)
    print("curve positions, classes, full classes, decoded:", elements, classes, complete, decoded)


def small_transversal():
    f = Cubic(5)
    r = 3
    F0 = (0, 1, 2)
    readings = (1, 2)
    A = [y for y in range(f.n) if all(f.read(x, y) in readings for x in F0)]
    assert len(A) == 15
    assert A == [21, 22, 26, 46, 63, 64, 76, 77, 83, 86, 87, 95, 99, 117, 118]
    # Send A by the tuple of absolute readings plus a rank.
    buckets = {}
    for y in range(f.n):
        code = tuple(f.read(x, y) for x in F0)
        buckets.setdefault(code, []).append(y)
    assert max(map(len, buckets.values())) <= r**r
    compressed = []
    for y in A:
        code = tuple(f.read(x, y) for x in F0)
        compressed.append((code, buckets[code].index(y)))
    assert A == [buckets[code][rank] for code, rank in compressed]

    possible = []
    for x in range(f.n):
        values = {f.read(x, y) for y in A}
        if 2*r*len(values) < len(A):
            possible.append(x)
            targets = [y for y in A if f.read(x, y) == max(
                values, key=lambda a: sum(f.read(x, z) == a for z in A))]
            assert len(targets) > 2*r and f.read(x, targets[0]) != 0
            choices = [z for z in range(f.n)
                       if f.read(z, targets[0]) != 0 and
                       len({f.read(z, y) for y in targets[:r+1]}) == 1]
            assert x in choices and len(choices) <= r**r
    assert set(F0) <= set(possible)

    # Exhaust every four-element subset of A and every valid nonzero
    # ratio fibre on the whole field.
    tests = max_size = 0
    for T in combinations(A, r+1):
        fibre = {}
        for x in range(f.n):
            v = tuple(f.read(x, y) for y in T)
            if 0 in v:
                continue
            key = tuple(a*pow(v[0], -1, f.p) % f.p for a in v[1:])
            fibre[key] = fibre.get(key, 0) + 1
            tests += 1
        max_size = max(max_size, max(fibre.values()))
    assert max_size <= r**r
    print("witness rows, eligible coordinates, ratio checks, maximum:",
          len(A), len(possible), tests, max_size)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    scales()
    groups()
    table_models()
    curve_classes()
    small_transversal()
