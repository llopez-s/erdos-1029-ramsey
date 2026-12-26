"""Finite diagnostics for the Ramsey obstruction with two norm factors.

Run python -I -B check_elliptic.py. Only the Python standard library is used.
The small fields below are illustrative and are outside the asymptotic range.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

# Coefficients in ascending order, with no trailing zeroes.
ZERO, ONE, X = (), (1,), (0, 1)


def poly(terms, p):
    arr = [a % p for a in terms]
    while arr and not arr[-1]:
        arr.pop()
    return tuple(arr)


def plus(a, b, p):
    c = list(a) + [0]*max(0, len(b)-len(a))
    for j, v in enumerate(b):
        c[j] += v
    return poly(c, p)


def scale(a, n, p):
    return poly((n*v for v in a), p)


def times(a, b, p):
    c = [0]*(len(a)+len(b))
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                c[i+j] += u*v
    return poly(c, p)


def monic(a, p):
    return scale(a, pow(a[-1], -1, p), p)


def rem(a, f, p):
    assert f[-1] == 1
    c = list(a)
    for i in range(len(c)-len(f), -1, -1):
        lead = c.pop() % p
        if lead:
            for j in range(len(f)-1):
                c[i+j] -= lead*f[j]
    return poly(c, p)


def gcd(a, b, p):
    while b:
        b = monic(b, p)
        a, b = b, rem(a, b, p)
    return monic(a, p)


def power(a, n, f, p):
    v = ONE
    while n:
        if n & 1:
            v = rem(times(v, a, p), f, p)
        a = rem(times(a, a, p), f, p)
        n //= 2
    return v


class Field:
    def __init__(self, p, f):
        self.p, self.f = p, f
        self.r = len(f)-1
        self.size = p**self.r

    def c(self, value):
        return poly([value], self.p)

    def add(self, a, b):
        return plus(a, b, self.p)

    def sub(self, a, b):
        return self.add(a, self.scale(b, -1))

    def scale(self, a, n):
        return scale(a, n, self.p)

    def mul(self, a, b):
        return rem(times(a, b, self.p), self.f, self.p)

    def div(self, a, b):
        assert b
        return self.mul(a, self.pow(b, self.size-2))

    def pow(self, a, n):
        return power(a, n, self.f, self.p)

    def norm(self, a):
        n = self.pow(a, (self.size-1)//(self.p-1))
        assert len(n) <= 1
        return n[0] if n else 0


class Curve:
    def __init__(self, K, a, b):
        self.K, self.a, self.b = K, a, b
        assert (4*a**3 + 27*b*b) % K.p

    def contains(self, point):
        if point is None:
            return True
        x, y = point
        K = self.K
        return K.mul(y, y) == K.add(K.add(K.pow(x, 3), K.scale(x, self.a)), K.c(self.b))

    def add(self, P, Q):
        K = self.K
        if P is None or Q is None:
            return Q if P is None else P
        x, y = P
        u, v = Q
        if x == u:
            if not K.add(y, v):
                return None
            m = K.div(K.add(K.scale(K.mul(x, x), 3), K.c(self.a)), K.scale(y, 2))
        else:
            m = K.div(K.sub(y, v), K.sub(x, u))
        t = K.sub(K.sub(K.mul(m, m), x), u)
        result = t, K.sub(K.mul(m, K.sub(x, t)), y)
        assert self.contains(result)
        return result

    def translate(self, P, T, r):
        arr = [P]
        for _ in range(r-1):
            arr.append(self.add(arr[-1], T))
        assert self.add(arr[-1], T) == P
        return tuple(arr)


def val(a):
    assert len(a) <= 1
    return a[0] if a else 0


def absolute(a, p):
    return min(a, -a % p)


def coeffs(multiples, p):
    """Leading coefficients of the products at O, on a short Weierstrass curve."""
    r = len(multiples)
    out = []
    for j in range(1, (r+1)//2):
        star = -j*pow(2, -1, r) % r
        c = -4*val(multiples[star][1])
        for i in range(r):
            if i not in (0, (-j) % r, star):
                c *= val(multiples[i][0])-val(multiples[(i+j) % r][0])
        out.append(c % p)
    return out


def base(p, r):
    """Choose small examples with a rational point of order r."""
    K = Field(p, X)
    for a in range(p):
        for b in range(1, p):
            if (4*a**3 + 27*b*b) % p == 0:
                continue
            points = [None] + [(K.c(x), K.c(y)) for x, y in product(range(p), repeat=2)
                               if (y*y-x**3-a*x-b) % p == 0]
            if len(points) < 3*r or len(points) % r:
                continue
            C = Curve(K, a, b)
            for T in points[1:]:
                tab = [None]
                for _ in range(r):
                    tab.append(C.add(tab[-1], T))
                if tab[-1] is not None:
                    continue
                tab.pop()
                c = coeffs(tab, p)
                if len({absolute(x, p) for x in c}) == len(c):
                    assert 0 not in c
                    return a, b, T, points, tab, c
    return None


def translated_point(p, r, a, b, T):
    """Find a point W with W^(p)=W+T, using only small polynomial identities.

    Eliminate y from x^p=x(W+T) on the short Weierstrass equation.
    The extra sign possibility W^(p)=-(W+T) implies W^(p^2)=W.
    We retain exactly the degree r factors with r an odd prime.
    """
    u, v = map(val, T)
    f = poly((b, a, 0, 1), p)
    g = plus(f, (v*v,), p)
    z = times(plus(plus(X, (u,), p), (0,)*p+(1,), p),
              poly((u*u, -2*u, 1), p), p)
    numerator = plus(g, scale(z, -1, p), p)
    equation = monic(plus(times(numerator, numerator, p), scale(f, -4*v*v, p), p), p)
    roots = gcd(equation, plus(power(X, p**r, equation, p), scale(X, -1, p), p), p)
    linear = gcd(roots, plus(power(X, p, roots, p), scale(X, -1, p), p), p)
    # Divide by the monic product of the linear factors.
    h = list(roots)
    quotient = [0]*(len(roots)-len(linear)+1)
    for i in range(len(quotient)-1, -1, -1):
        c = h[i+len(linear)-1] % p
        quotient[i] = c
        for j, term in enumerate(linear):
            h[i+j] -= c*term
    assert not poly(h, p)
    modulus = poly(quotient, p)
    assert (len(modulus)-1) % r == 0 and len(modulus) > r
    # Power sums of orders 1,...,r separate the irreducible factors by
    # Newton identities (p>r). Take one nonempty trace class at each step.
    for j in range(1, r+1):
        if len(modulus) == r+1:
            break
        w, tr = power(X, j, modulus, p), ZERO
        for _ in range(r):
            tr = plus(tr, w, p)
            w = power(w, p, modulus, p)
        modulus = next(m for s in range(p) if len(
            m := gcd(modulus, plus(tr, (-s,), p), p)) > 1)
    assert len(modulus) == r+1 and power(X, p**r, modulus, p) == X
    assert gcd(modulus, plus(power(X, p, modulus, p), scale(X, -1, p), p), p) == ONE
    K = Field(p, modulus)
    C = Curve(K, a, b)
    W = X, K.scale(rem(numerator, modulus, p), pow(2*v, -1, p))
    assert C.contains(W) and tuple(K.pow(z, p) for z in W) == C.add(W, T)
    return C, W


def checked_orbits(p, r):
    """Test all translated x-orbits, keeping exceptional pairs in the tally."""
    result = base(p, r)
    if result is None:
        print(f"p={p}, r={r}: no suitable small curve")
        return Counter()
    a, b, T, points, multiples, c = result
    C, W = translated_point(p, r, a, b, T)
    K = C.K
    orbits, counts = {}, Counter(curves=1)
    if p % r not in (1, r-1):
        counts["nonsplit_examples"] += 1
    Z = None
    for u in range(1, (r+1)//2):
        Z = C.add(Z, W)
        by_type = {}
        for R in points:
            P = C.add(Z, R)
            assert tuple(K.pow(x, p) for x in P) == C.add(P, multiples[u])
            if P[0] in by_type:
                continue
            orbit = tuple(A[0] for A in C.translate(P, multiples[u], r))
            assert len(set(orbit)) == r
            assert tuple(K.pow(x, p) for x in orbit) == orbit[1:]+orbit[:1]
            assert not set(orbit).intersection(by_type)
            by_type.update(dict.fromkeys(orbit))
            steps, ratios = [], set()
            for h in range(1, r):
                raw = ONE
                for i in range(r):
                    raw = K.mul(raw, K.sub(orbit[i], orbit[(i+h) % r]))
                value = K.norm(K.sub(orbit[0], orbit[h]))
                assert raw == K.c(value) and value
                j = h*u % r
                coefficient = c[j-1] if 2*j < r else -c[r-j-1]
                ratios.add(value * pow(coefficient, -1, p) % p)
                steps.append(value)
                counts["internal_products"] += 1
            assert len(set(steps)) == r-1 and len(ratios) == 1
            assert all((steps[i]+steps[-1-i]) % p == 0 for i in range(r-1))
            orbits[orbit] = u
        assert len(by_type) == len(points)
    assert len(orbits) == (r-1)//2*(len(points)//r)
    assert len(set().union(*map(set, orbits))) == r*len(orbits)
    counts["orbits"] = len(orbits)
    good = None
    for A, B in combinations(orbits, 2):
        readings = [K.norm(K.sub(A[0], x)) for x in B]
        assert all(readings)
        for h, value in enumerate(readings):
            raw = ONE
            for i in range(r):
                raw = K.mul(raw, K.sub(A[i], B[(i+h) % r]))
            assert raw == K.c(value)
            counts["cross_products"] += 1
        if orbits[A] != orbits[B]:
            assert len(set(readings)) == 1
            counts["different_type_pairs"] += 1
        elif len({absolute(x, p) for x in readings}) == r:
            counts["separated_same_type_pairs"] += 1
            good = A, B
        else:
            counts["exceptional_same_type_pairs"] += 1
    if r == 5 and good:
        A, B = good
        D = next(D for D in orbits if orbits[D] != orbits[A])
        moment(K, [A, B, D])
        counts["moment_examples"] += 1
    print(f"p={p}, r={r}, a={a}, b={b}, #C={len(points)}, T={tuple(map(val,T))}, "
          f"orbits={len(orbits)}, exceptional={counts['exceptional_same_type_pairs']}")
    return counts


def moment(K, orbits):
    """Full enumeration with r=5, three slots, E=F_5 and red interiors.

    Use a common colour for all entries of a table, which is an allowed
    special case for lower bounds. Compare direct moments with the bound
    from weighted overlaps. Here every overlap bound is attained.
    """
    pairs = list(combinations(range(3), 2))
    norms = {(i, j): {absolute(K.norm(K.sub(x, y)), K.p)
                      for x in orbits[i] for y in orbits[j]} for i, j in pairs}
    assert [len(norms[edge]) for edge in pairs] == [5, 1, 1]
    pool, requests = {}, {}
    for Y in permutations(range(5), 3):
        mask = 0
        for i, j in pairs:
            v = absolute((Y[i]-Y[j]) % 5, 5)
            for u in sorted(norms[i, j]):
                key = (i, j, u, v)
                mask |= 1 << pool.setdefault(key, len(pool))
        assert mask.bit_count() == 7
        requests[Y] = mask
    assert len(requests) == 60 and len(pool) == 14
    frequency = Counter(requests.values())
    first = second = 0
    for red in range(1 << len(pool)):
        n_good = sum(n for mask, n in frequency.items() if mask & red == mask)
        first += n_good
        second += n_good*n_good
    assert Fraction(first*2**7, len(requests)*2**14) == 1
    bound = 0
    for Y, Z in product(requests, repeat=2):
        weight = sum(len(norms[i, j]) for i, j in pairs
                     if absolute((Y[i]-Y[j]) % 5, 5) == absolute((Z[i]-Z[j]) % 5, 5))
        assert (requests[Y] & requests[Z]).bit_count() == weight
        bound += 2**weight
    assert Fraction(second*2**14, len(requests)**2 * 2**14) == Fraction(bound, 60**2)
    print(f"  Exact second moment with 16384 table assignments: {Fraction(bound, 60**2)}")


def nodal(p, r):
    """Use the nodal cubic at a root of unity outside the prime field."""
    assert p > 4**r and all(p % t for t in range(2, int(p**.5)+1))
    assert len({pow(p, j, r) for j in range(r-1)}) == r-1
    K = Field(p, (1,)*r)
    assert K.pow(X, r) == ONE and K.pow(X, p) != X
    roots = [K.pow(X, i) for i in range(r)]

    def coords(w):
        den = K.sub(ONE, w)
        return (K.div(w, K.pow(den, 2)),
                K.div(K.mul(w, K.add(ONE, w)), K.scale(K.pow(den, 3), 2)))

    xs = [None] + [coords(w) for w in roots[1:]]
    seen = set()
    for j in range(1, (r+1)//2):
        star = -j*pow(2, -1, r) % r
        leading = K.scale(xs[star][1], -4)
        for h in range(r):
            if h not in (0, r-j, star):
                leading = K.mul(leading, K.sub(xs[h][0], xs[(h+j) % r][0]))
        expected = K.scale(K.pow(K.sub(ONE, roots[j]), r), -2*pow(r**3, -1, p))
        assert leading == expected and leading and leading not in seen
        seen.update([leading, K.scale(leading, -1)])
        for w in [K.c(2), K.c(3)]:
            assert K.pow(w, 2*r) != ONE
            xx = [coords(K.mul(w, h))[0] for h in roots]
            value = ONE
            for i in range(r):
                value = K.mul(value, K.sub(xx[i], xx[(i+j) % r]))
            want = K.mul(K.pow(w, r), K.pow(K.sub(ONE, roots[j]), r))
            want = K.mul(want, K.sub(ONE, K.pow(w, 2*r)))
            assert value == K.div(want, K.pow(K.sub(ONE, K.pow(w, r)), 4))
    return len(seen)//2


def weights():
    """Check all small type counts after thinning the more frequent colour."""
    count = 0
    for r in (5, 7, 11):
        m = (r-1)//2
        for n in range(2, 20):
            sizes = [(n+i)//m for i in range(m)]
            assert sum(sizes) == n
            assert n-1+(r-1)*(max(sizes)-1) <= 3*n
            for available in product(*(range(1+x) for x in sizes)):
                g = sum(available)
                if 2*g < n:
                    continue
                for a in range(1, g+1):
                    chosen = [a*x//g for x in available]
                    left = a-sum(chosen)
                    for i, x in enumerate(available):
                        if left and a*x % g:
                            chosen[i] += 1
                            left -= 1
                    assert not left and sum(chosen) == a
                    assert all(b <= x for b, x in zip(chosen, available))
                    assert a-1+(r-1)*(max(chosen)-1) <= 5*a+2*r
                    count += 1
    return count


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to retain the checks")
    results = Counter()
    for p, r in [(13, 5), (17, 5), (23, 5), (31, 5), (17, 7), (19, 7),
                 (29, 7), (31, 7), (43, 7), (37, 11)]:
        results.update(checked_orbits(p, r))
    assert results["moment_examples"] and results["nonsplit_examples"]
    assert results["different_type_pairs"] and results["exceptional_same_type_pairs"]
    print(dict(results))
    cases = [(1033, 5), (16411, 7), (4194319, 11), (67108879, 13)]
    print("Nodal coefficients:", sum(nodal(p, r) for p, r in cases))
    print("Weighted allocations:", weights())
    print("All checks passed.")


if __name__ == "__main__":
    main()
