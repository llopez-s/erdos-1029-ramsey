"""Finite diagnostics for endpoint.tex. Python 3.10+ and the standard library.

All checks use integer or rational arithmetic. The counts here do not certify
any of the asymptotic statements. Run with python -I -B check_endpoint.py.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt
from random import Random


def independent_rank(rows):
    pivots = {}
    for value in rows:
        x = value
        while x:
            col = x.bit_length() - 1
            if col not in pivots:
                pivots[col] = x
                break
            x ^= pivots[col]
    return len(pivots)


def conditional_defects(groups):
    # The rank function of a family of subspaces is used as a finite
    # analogue of transcendence degree. Check the coefficient identities
    # before integration, so this covers every sampling probability.
    n = len(groups)
    rank = [independent_rank(x for i, g in enumerate(groups) if S >> i & 1
                             for x in g)
            for S in range(1 << n)]
    dim = [rank[1 << i] for i in range(n)]
    delta = sum(dim) - rank[-1]
    losses = [0] * n
    drops = [0] * (n - 1)
    pairs = [0] * (n - 1)
    for S in range(1 << n):
        s = S.bit_count()
        remaining = [i for i in range(n) if (S >> i) & 1 == 0]
        for i in remaining:
            increment = rank[S | (1 << i)] - rank[S]
            losses[s] += dim[i] - increment
            for j in remaining:
                if i == j:
                    continue
                Sj = S | (1 << j)
                d = increment - (rank[Sj | (1 << i)] - rank[Sj])
                assert d >= 0
                drops[s] += d
                pairs[s] += int(d > 0)

    assert sum(Fraction(x, n * comb(n - 1, s))
               for s, x in enumerate(losses)) == delta
    for s in range(n - 1):
        # d/dt of sum_s losses[s] t^s(1-t)^(n-1-s)
        assert drops[s] == (s + 1) * losses[s + 1] - (n - 1 - s) * losses[s]
        assert pairs[s] <= drops[s]
    return delta, pairs[0], sum(drops)


def check_conditioning():
    spaces = {(0,)}
    for rows in product(range(8), repeat=3):
        span = {0}
        for a in rows:
            span = span | {x ^ a for x in span}
        spaces.add(tuple(sorted(span)))
    assert len(spaces) == 16
    cases = 0
    count = 0
    for n in (2, 3, 4):
        for groups in combinations_with_replacement(sorted(spaces), n):
            count += conditional_defects(groups)[2]
            cases += 1
    rng = Random(102926)
    for _ in range(200):
        groups = [tuple(rng.randrange(1 << 10) for _ in range(rng.randrange(5)))
                  for _ in range(rng.randrange(3, 10))]
        count += conditional_defects(groups)[2]
        cases += 1
    delta, pairs, _ = conditional_defects([(1,)] * 9)
    assert (delta, pairs) == (8, 72)
    print("rank systems, dimension drops:", cases, count)
    print("dependent ordered pairs before sampling vs. deficiency:", pairs, delta)


def check_poles():
    # A product identity with a replacement that changes both sides.
    # X=(t,t+2,t+3), X'=(t+1/t,t+1,t+4).
    # Y=(s,1/s+2,s^2), Y'=(s+1/s,1,s^2+1).
    # The sums of pole divisors of X and X' differ at zero.
    # This is an example about identities of rational functions, not a
    # claim that these tuples are Frobenius orbits of actual vertices.
    cases = distinct = zeros = 0
    for p in (5, 7, 11, 13, 17, 29, 59, 101):
        for t, s in product(range(1, p), repeat=2):
            x = (t, t + 2, t + 3)
            xx = (t + pow(t, -1, p), t + 1, t + 4)
            y = (s, pow(s, -1, p) + 2, s*s)
            yy = (s + pow(s, -1, p), 1, s*s + 1)

            def P(a, b):
                return ((a[0]-b[0])*(a[1]-b[1])*(a[2]-b[2])) % p
            assert P(x, y) == P(xx, yy)
            cases += 1
            if P(x, y) == 0:
                zeros += 1
            elif all((a-b) % p for a, b in zip(x+y, xx+yy)):
                distinct += 1
    assert distinct > 0
    print("rational identity, distinct nonzero, zeros:", cases, distinct, zeros)

    tests = 0
    for p in (5, 7, 11, 13):
        for r in range(1, p):
            for e in range(4):
                for d in range(1, r + 1):
                    # Enumerate multiplicity vectors by carrying in base p.
                    target = d*p**e
                    digits = []
                    while target:
                        digits.append(target % p)
                        target //= p
                    assert sum(digits) == d and digits[-1] == d
                    # Replacing one summand by p smaller ones would give
                    # at least p summands, more than the number of columns.
                    assert d - 1 + p > r
                    tests += 1
    print("inseparable multiplicity checks:", tests)


def check_groups():
    # Test the two inclusion conditions on every pair of subsets containing
    # the identity in S_3 (a noncommutative example) and in cyclic groups.
    from itertools import permutations
    total = successes = 0
    for n in (3, 5, 6, 8, 9):
        if n == 3:
            elements = list(permutations(range(3)))
        else:
            elements = [tuple((a+j) % n for j in range(n)) for a in range(n)]
        size = len(elements)
        inv = [elements.index(tuple(a.index(i) for i in range(n)))
               for a in elements]
        mul = [[elements.index(tuple(a[b[i]] for i in range(n))) for b in elements]
               for a in elements]
        assert inv[0] == 0 and mul[0] == list(range(size))
        masks = {s: [i for i in range(size) if (s >> i) & 1]
                 for s in range(1, 1 << size, 2)}
        for a, b in product(masks, repeat=2):
            total += 1
            if (all((b >> mul[inv[h]][f]) & 1 for h in masks[a] for f in masks[b])
                    and all((a >> mul[inv[f]][h]) & 1
                            for h in masks[a] for f in masks[b])):
                successes += 1
                assert a == b
                assert all((a >> mul[f][h]) & 1 for h in masks[a] for f in masks[a])
    print("pairs of subsets, common subgroups:", total, successes)


class Cubic:
    """F_p[T]/(T^3-A*T-B), with coordinates packed in base p."""
    def __init__(self, p, modulus=None):
        self.p = p
        self.n = p**3
        if modulus is None:
            modulus = next((a, b) for a in range(1, p) for b in range(1, p)
                           if all((t**3-a*t-b) % p for t in range(p)))
        self.A, self.B = modulus
        assert all((t**3-self.A*t-self.B) % p for t in range(p))
        self.xyz = [(x % p, (x // p) % p, x // (p*p)) for x in range(self.n)]
        f = self.power(p, p)
        ff = self.mul(f, f)
        self.frob = [self.encode(*(x * int(i == 0) + y*self.xyz[f][i]
                                  + z*self.xyz[ff][i] for i in range(3)))
                     for x, y, z in self.xyz]
        self.norm = [self.mul(x, self.mul(y, self.frob[y]))
                     for x, y in enumerate(self.frob)]
        assert all(self.frob[self.frob[y]] == x for x, y in enumerate(self.frob))
        assert self.norm[0] == 0 and all(0 < t < p for t in self.norm[1:])
        assert all(self.norm[x] == self.norm[y] for x, y in enumerate(self.frob))

    def encode(self, a, b, c):
        p = self.p
        return (a % p) + p*((b % p) + p*(c % p))

    def mul(self, x, y):
        a, b, c = self.xyz[x]
        d, e, f = self.xyz[y]
        v = b*f + c*e
        w = c*f
        return self.encode(a*d + self.B*v, a*e + b*d + self.A*v + self.B*w,
                           a*f + b*e + c*d + self.A*w)

    def power(self, x, k):
        a = 1
        while k:
            if k & 1:
                a = self.mul(a, x)
            x = self.mul(x, x)
            k //= 2
        return a

    def diff(self, x, y):
        a, b, c = self.xyz[x]
        d, e, f = self.xyz[y]
        return self.encode(a-d, b-e, c-f)

    def read(self, x, y):
        return self.norm[self.diff(x, y)]

    def orbit(self, x):
        y = self.frob[x]
        return (x,) if y == x else (x, y, self.frob[y])


def check_orbits():
    field = Cubic(29)
    p = field.p
    orb = [field.orbit(x) for x in range(p, field.n)
           if x == min(field.orbit(x))]
    assert len(orb) * 3 == field.n - p
    rng = Random(20261226)
    count = 0
    for _ in range(15000):
        x, y = rng.randrange(field.n), rng.randrange(field.n)
        assert field.norm[field.mul(x, y)] == field.norm[x]*field.norm[y] % p
        assert field.read(x, y) == (-field.read(y, x)) % p
        count += 1
    print("cubic field, modulus T^3-A*T-B:", p, field.A, field.B, "checks:", count)
    two = tests = exact = signed = 0
    for d, e in product((1, 2, 3), repeat=2):
        for _ in range(1400):
            pool = rng.sample(orb, d + e)
            left, right = pool[:d], pool[d:]
            all_rows = {field.read(x, y) for A in left for x in A
                        for B in right for y in B}
            first = {field.read(A[0], y) for A in left for B in right for y in B}
            last = {field.read(x, B[0]) for A in left for x in A for B in right}
            assert all_rows == first == last and 0 not in all_rows
            tests += 1
            if len(all_rows) == 3*d*e:
                exact += 1
                if d > 1 and e > 1:
                    two += 1
                if not any((p-a) in all_rows for a in all_rows):
                    signed += 1
    assert two > 0
    print("multirow tables, no repetition, both multiple, signed compatible:",
          tests, exact, two, signed)

    trials = good = 0
    for _ in range(1000):
        pool = rng.sample(orb, 16)
        R, S = pool[:8], pool[8:]
        for A, B in combinations(R, 2):
            loss = 0
            overlap = 0
            for Y in S:
                a = {field.read(Y[0], x) for x in A}
                b = {field.read(Y[0], x) for x in B}
                loss += 6 - len(a | b)
                overlap += len(a & b)
                # The entry from one point into Y reads the negatives.
                assert a == {(-field.read(A[0], y)) % p for y in Y}
            assert overlap <= loss
            trials += 1
            good += int(4*loss < len(S))
    print("two-orbit tests and passes of the strict loss cutoff:", trials, good)

    field = Cubic(5)
    size = 0
    maxima = [0, 0]
    for anchors in combinations(range(10), 3):
        counts, squared = {}, {}
        for x in range(field.n):
            readings = tuple(field.read(x, y) for y in anchors)
            sq = tuple((w*w) % 5 for w in readings)
            counts[readings] = counts.get(readings, 0) + 1
            squared[sq] = squared.get(sq, 0) + 1
            size += 1
        maxima[0] = max(maxima[0], max(counts.values()))
        maxima[1] = max(maxima[1], max(squared.values()))
    assert maxima[0] <= 3**3 and maxima[1] <= 6**3
    print("finite fibres, maximum raw and squared:", size, *maxima)


def joint_loss_example():
    # An explicit obstruction to adding the losses of two single tests.
    # This checks only the displayed parts and the specified witnesses.
    p = 47
    field = Cubic(p, (-1, -4))
    core = [field.orbit(p + c) for c in (0, 1, 2, 6)]
    exterior = (p+14, p+13)
    parts = core + [exterior]
    assert len(set(x for part in parts for x in part)) == 14
    for A, B in combinations(parts, 2):
        table = [[field.read(x, y) for y in B] for x in A]
        values = {v for row in table for v in row}
        assert 0 not in values and not any(p-v in values for v in values)
        # Regularity of each core part towards all other parts.
        assert all(len(set(row)) == len(B) for row in table)
        if B != exterior:
            assert len(values) == 3
            assert all(len(set(col)) == len(A) for col in zip(*table))
    a, b = map(field.orbit, exterior)
    assert len(set(a+b)) == 6

    def losses(witness):
        return [len(witness) - len({field.read(X[0], y) for y in witness})
                for X in core]

    assert losses(a) == losses(b) == [0]*4
    assert losses(a+b) == [1, 1, 0, 0]
    print("loss on separate and joint tests:",
          sum(losses(a)), sum(losses(b)), sum(losses(a+b)))


def check_exterior():
    trials = fixed = 0
    for r in range(3, 104, 2):
        for h in (1, 7, 26, 107, r+1):
            v = r * h
            for a in range(1, r+1):
                # Multiply everything by four to avoid rounding losses.
                lower = a*(4*v-h) - comb(a, 2)*h
                assert lower >= 2*a*v
                trials += 1
            for s in range(1, r):
                assert 4*(v-h*s)-h >= 3*h*(r-s)
                fixed += 1
    print("exterior cost tests, short part tests:", trials, fixed)


def check_primes():
    def prime(a):
        return a > 1 and all(a % x for x in range(2, 1 + isqrt(a)))

    def least_divisor_excluded(r, p, bound):
        # The finite check is only for the small primes in the sieve.
        # No representation of the large cyclotomic integer is required.
        assert r != p and p % r != 1
        for z in range(2, bound+1):
            if not prime(z):
                continue
            hits = sum(pow(p, i, z) for i in range(r)) % z == 0
            equivalence = (z % r == 1 and p % z != 1 and pow(p, r, z) == 1)
            assert hits == equivalence
            if hits:
                return False
        return True

    trials = accepted = 0
    for r in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        for p in range(37, 401):
            if prime(p) and p % r != 1:
                trials += 1
                accepted += int(least_divisor_excluded(r, p, 12*r))
    print("prime sieve trials, accepted:", trials, accepted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_conditioning()
    check_poles()
    check_groups()
    check_orbits()
    joint_loss_example()
    check_exterior()
    check_primes()
