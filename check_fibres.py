"""Exact finite checks for the paper on product distances.

Run python -I -B check_fibres.py from the repository root.
No external packages are used.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


def constant():
    """Lower and upper rational endpoints for the sum in the paper."""
    lo, hi = Q(0), Q(0)
    for m in range(1, 65):
        for x, sign in ((m, -1), (m+1, 1)):
            a = isqrt(10**24*x)
            assert a*a <= 10**24*x < (a+1)**2
            factor = -2 - Q(2*(2*m+1), x) + Q(2*m*(m+1), 3*x*x)
            assert factor < 0
            bounds = [sign*factor*Q(a+i, 10**12) for i in (0, 1)]
            lo += min(bounds)
            hi += max(bounds)
    assert Q(105509, 10**6) < lo <= hi < Q(105510, 10**6)
    assert (Q(9, 32)*(4-lo))**2 < Q(6, 5)
    print("0.105509 < partial integral < 0.105510, gamma^2 < 6/5")


def formulas(n, d, s):
    """Integer numerators of A and D with a common denominator d*n*(n-1)."""
    a, b = sorted([s, d])
    base = d*n*(d-1)*s*(s-1)
    first = a*(a-1)*(3*b-a-1)*n*(n-1)
    assert first % 3 == 0
    z = (s*d) % n
    return first//3-base, d*(n-d)*s*(n-s) - (n-1)*z*(n-z)


def windows():
    tested, sharp, zero = 0, 0, 0
    for n in range(4, 16):
        for d in range(2, n//2+1):
            masks = [sum(1 << ((i+j) % n) for j in range(d)) for i in range(n)]
            for s in range(2, n//2+1):
                A, D = formulas(n, d, s)
                assert D >= 0
                total = 0
                best = None
                for points in combinations(range(n), s):
                    mask = sum(1 << i for i in points)
                    counts = [(mask & block).bit_count() for block in masks]
                    W = n*(n-1)*sum(i*(i-1) for i in counts) - d*n*(d-1)*s*(s-1)
                    assert W >= -D
                    if points == tuple(range(s)):
                        assert W == A
                    tested += 1
                    total += W
                    best = W if best is None else min(W, best)
                assert total == 0
                zero += 1
                assert best == -D
                sharp += 1
    print("Window subsets:", tested, "sharp cases:", sharp, "zero sums:", zero)


def two_lengths():
    """An illustrative finite choice of weights, separate from the limit argument."""
    for m in (8, 16, 32, 64):
        n = m*m
        values = []
        for s in range(2, n//2+1):
            A, D = formulas(n, m//2, s)
            B, E = formulas(n, 2*m, s)
            # Twice the shorter window, once the longer. Clear denominators.
            assert 8*A+B > 0 and 8*D+E > 0
            values.append(Q(8*A+B, 8*D+E))
        ratio = min(values)
        print(f"N={n}: A/D >= {ratio}, so r >= {1+(ratio.numerator-1)//ratio.denominator+1}")


def planes():
    tested = 0
    for p in (2, 3, 5, 7, 11):
        points = list(product(range(p), repeat=2))
        partitions = [[(x*s+y) % p for x, y in points] for s in range(p)]
        partitions.append([x for x, _ in points])
        for i, j in combinations(range(len(points)), 2):
            assert sum(col[i] == col[j] for col in partitions) == 1
            tested += 1
    print("Pairs in affine planes:", tested)


def field_examples():
    """The actual norm in F_(3^5), built with a verified polynomial of degree 5."""
    p, r = 3, 5

    def times(a, b, f):
        work = [0]*(2*r-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                work[i+j] += x*y
        for i in range(len(work)-1, r-1, -1):
            t = work[i]
            for j in range(r):
                work[i-r+j] -= t*f[j]
        return tuple(v % p for v in work[:r])

    def power(x, n, f):
        out = (1, 0, 0, 0, 0)
        while n:
            if n & 1:
                out = times(out, x, f)
            x = times(x, x, f)
            n //= 2
        return out

    X = (0, 1, 0, 0, 0)
    # A monic quintic dividing X^(p^5)-X with no base-field roots
    # must be irreducible since 5 is prime.
    f = next(f for f in product(range(p), repeat=r)
             if all((t**r+sum(c*t**j for j, c in enumerate(f))) % p
                    for t in range(p)) and power(X, p**r, f) == X)
    values = {}
    for z in product(range(p), repeat=r):
        if not any(z[1:]):
            continue
        coords = {}
        for u, v in product(range(p), repeat=2):
            x = list(v*t % p for t in z)
            x[0] = (u+x[0]) % p
            coords[(u, v)] = tuple(x)
        assert len(set(coords.values())) == p*p
        table = []
        for a, b in combinations(coords, 2):
            t = tuple((x-y) % p for x, y in zip(coords[a], coords[b]))
            norm = power(t, (p**r-1)//(p-1), f)
            assert not any(norm[1:]) and norm[0]
            table.append(norm[0])
        values[z] = tuple(table)
    tally = Counter(values.values())
    assert len(tally) <= (p-1)**p
    assert max(tally.values())*(p-1)**p >= p**r-p
    assert all(values[power(z, p, f)] == t for z, t in values.items())
    print("Actual norms over F_243:", len(values), "rows of parameters,",
          len(tally), "tables, maximum fibre", max(tally.values()))


def forms():
    """Finite version of the binary-form pencil using a quadratic extension.

    Work over F_p[i], i^2=-1, for p=3. Enumerate ordered slope lists
    with repetition via their factorisation into linear factors.
    """
    p = 3

    def mul(z, w):
        return ((z[0]*w[0]-z[1]*w[1]) % p, (z[0]*w[1]+z[1]*w[0]) % p)

    def add(z, w):
        return ((z[0]+w[0]) % p, (z[1]+w[1]) % p)

    def scale(z, n):
        return tuple(n*x % p for x in z)

    def binary(slopes):
        terms = [(1, 0)]
        for z in slopes:
            new = [(0, 0)]*(len(terms)+1)
            for i, t in enumerate(terms):
                new[i] = add(new[i], t)
                new[i+1] = add(new[i+1], mul(t, z))
            terms = new
        return tuple(terms)

    def evaluate(slopes):
        col = []
        for u, v in product(range(p), repeat=2):
            if (u, v) == (0, 0):
                continue
            t = (1, 0)
            for z in slopes:
                t = mul(t, add((u, 0), scale(z, v)))
            assert t != (0, 0)
            col.append(t)
        return tuple(col)

    by_data = {}
    pool = [(a, b) for a, b in product(range(p), repeat=2) if b]
    for slopes in product(pool, repeat=4):
        coeffs = binary(slopes)
        by_data.setdefault(evaluate(slopes), set()).add(coeffs)
    different = 0
    for family in by_data.values():
        for A, B in combinations(family, 2):
            diff = tuple(add(a, scale(b, -1)) for a, b in zip(A, B))
            assert diff[1] != (0, 0)
            assert diff == ((0, 0), diff[1], (0, 0), scale(diff[1], -1), (0, 0))
            different += 1
    assert different > 0
    print("Binary forms:", sum(map(len, by_data.values())), "forms,",
          len(by_data), "tables,", different, "distinct pairs with equal data")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep the checks")
    constant()
    windows()
    two_lengths()
    planes()
    field_examples()
    forms()
    print("All checks passed.")
