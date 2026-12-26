"""Exact checks for multiplicity.tex using Python 3.10+ and no packages.

Finite certificates use rational arithmetic. The enumeration near the end
is a separate small test against labels, including repeated labels.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial

@cache
def zero(e, r, t):
    """Normalised weight of the zero form on t variables."""
    if t == 0:
        return F(1)
    if r == 0:
        assert e == 1
        return F(2**comb(t+1, 2))
    q = F(1, 2**r)
    ans = (2**t*q*q)*zero(e, r, t-1)
    if r >= 2 or e == 1:
        ans += (1-e*q)*(1+2*e*q)*zero(e, r-1, t-1)
    return ans


@cache
def iso(r, t):
    """Alternating space with 2r coordinates."""
    if t == 0:
        return F(1)
    if r == 0:
        return F(2**comb(t, 2))
    return F(1, 4**r)*(2**(t-1)*iso(r, t-1) + (4**r-1)*iso(r-1, t-1))


@cache
def weight(k, a, sign, off=0, e=-1):
    """Weight for n=k-1 variables and r=n+off."""
    n = k-1
    r = n + off
    assert a < r
    h, t = r-a, n-2*a
    assert t >= 0
    pre = F(1)
    for i in range(h+1, r+1):
        pre *= 1-F(1,4**i)
    pre /= 1+e*F(1,2**r)
    if sign == 0:
        assert t > 0
        return pre * (1-F(1,4**h))*iso(h-1,t-1) if h else F(0)
    pre *= 1+e*sign*F(1,2**h)
    return pre*zero(e*sign,h,t) if pre else F(0)


def blue(k):
    n = k-1
    return (n//2, (1, 0, -1, -1, -1, 0, 1, 1)[n%8])


@cache
def cut(k, a, sign, t):
    w = F(0)
    for j in range(t+1):
        m = k-j
        w += (-1)**j*comb(t,j)*F(1,2**(j*k+comb(j,2)))*weight(m+1, a, sign, off=j)
    return w/(1-F(1,2**k)-F(2,4**k))**k


def cblue(k):
    return (k//2,(1,1,1,0,-1,-1,-1,0)[k%8])


def sums(k, sphere):
    m = comb(k,2)
    B = cut(k,*cblue(k),0) if sphere else weight(k,*blue(k))
    W = lambda a, sign, t: cut(k,a,sign,k-t) if sphere else weight(k,a,sign)
    R0, R1 = W(0,1,0), m*W(1,1,2)
    R2 = k*comb(k-1,2)*W(1,1,3) + 3*comb(k,4)*W(2,1,4)
    if k == 6:
        return B, R0, R1, R2
    R3 = (comb(k,3)*W(1,0,3) + comb(k,4)*(4*W(1,1,4)+12*W(2,1,4))
          + comb(k,5)*30*W(2,1,5)+comb(k,6)*15*W(3,1,6))
    return B, R0,R1,R2,R3


def bound(k, sphere,c,tail=F(3)):
    m = comb(k,2)
    p = c/m
    B,*R = sums(k,sphere)
    return (B*(1-p)**m + sum(v*p**j for j,v in enumerate(R)) +
         tail*((1+p)**m-sum(comb(m,j)*p**j for j in range(len(R)))))/2


def bounds():
    for lo, hi, peak, upper in [(6, 10, 6, 74451164),
                                 (11, 12, 12, 74975751),
                                 (13, 21, 13, 74890239),
                                 (22, 39, 39, 74291956)]:
        sphere = (lo == 11)
        if sphere:
            for k in range(lo, hi+1):
                assert F(286, 100)/(1-F(1, 2**k)-F(2, 4**k))**k < 3
        c = F(214 if sphere else 197, 1000)
        val, k = max((bound(k, sphere, c), k) for k in range(lo, hi+1))
        assert k == peak
        assert upper-1 < val*10**8 < upper
        assert val < (F("0.74976") if lo < 22 else F("0.7430320220"))
        print(f"{lo:2}-{hi:2}: peak k={peak:2}, below 0.{upper}")


@cache
def b(j):
    return F(1) if j < 2 else b(j-2)/(1-F(1, 4**(j//2)))


@cache
def z(a):
    assert a >= -1
    return sum((-1)**j*b(j)*F(2)**(-a*j-comb(j, 2)) for j in range(15))


def series():
    # Bound (2^j - 1) by 2^j only in the tail starting with j=7.
    for i, top in [(0, F("2.86")), (1, F(5))]:
        s = sum((2**j-1 if i else 1)*b(j)/2**comb(j, 2) for j in range(7))
        tail = F(3, 2)*F(2)**(7*i-comb(7, 2))/(1-F(2)**(i-7))
        assert s+tail < top
    zerr = F(1, 10**28)
    for a in (-1, 0):
        tail = F(3, 2)*F(2)**(-a*15-comb(15, 2))/(1-F(2)**(-a-15))
        assert tail < (F(1, 10**25) if a == -1 else zerr)
    for a in (-1, 0, 1):
        lo, hi = (("0.52087674", "0.52087675") if a == 0
                  else ("0.64717", "0.64718"))
        assert F(lo)+F(1, 10**25) < z(a) < F(hi)-F(1, 10**25)

    err = F(1, 10**19)
    t = F(1, 5)
    tail = t**15/factorial(15)/(1-t/16)
    assert 2*tail+4*zerr < err

    def values(x):
        terms = [x**j/factorial(j) for j in range(15)]
        neg = sum((-1)**j*y for j, y in enumerate(terms))
        f = (neg+sum(y*z(j) for j, y in enumerate(terms)))/2
        df = (-neg+sum(y*z(j+1) for j, y in enumerate(terms)))/2
        beta = x*x*sum(y*(z(j+2)-z(j+1)) for j, y in enumerate(terms))
        return f, df, beta

    L, U = F(".19706258"), F(".19706259")
    f, df, beta = values(L)
    _, du, beta_u = values(U)
    assert df+err < 0 < du-err
    assert f-err+(U-L)*(df-err) > F(".7430320220")
    assert f+err < F(".7430320221")
    assert beta-err > F(".0062903") and beta_u+err < F(".0062904")
    print("series: derivative bracket, gamma and beta verified")


def large():
    x = F(1, 5)
    assert 1+x+x*x/2/(1-x/3) < F("1.23")
    assert F(".197")**2*F(".64717") > F(".019")
    for k in [40, 41]:
        assert 2*F(".19706259")*k/(k-1) < F(".41")
        n = k-1
        errors = F(2, 2**(n//2))+5*(1+F("1.23"))*F(1, 2**n)
        assert k*k*errors < F(".007")
        j = (k+1)//2
        tail = 3*x**j/factorial(j)/(1-x/(j+1))
        assert k**3*tail < F(".001")
    cycles = 3*F("1.23")*F(".41")**3/(6*(1-F(".41")/40))
    assert cycles+F(".001") < F(".05")
    assert F(".007")+F(".05")/40 < F(".019")
    print("large k: tail constants verified")


def form(k, edges, sphere):
    """Find the radical and Gauss sum by evaluating on vectors."""
    basis = [1 << i for i in range(k)]
    if not sphere:
        basis = [v ^ basis[-1] for v in basis[:-1]]
    vectors = range(1 << k)
    q = [sum((v >> i) & (v >> j) & 1 for i, j in edges) % 2 for v in vectors]
    space = [v for v in vectors if sphere or v.bit_count() % 2 == 0]
    rad = sum(all(q[v ^ u] == q[v] ^ q[u] for u in basis) for v in space)
    chi = sum((-1)**q[v] for v in space)
    a = (len(space).bit_length()-rad.bit_length())//2
    assert len(space) == rad * 4**a
    return (a, int(chi > 0) - int(chi < 0))


def small_patterns():
    count = 0
    for k in (6, 7, 8):
        pairs = list(combinations(range(k), 2))
        for sphere in (False, True):
            assert form(k, pairs, sphere) == (cblue(k) if sphere else blue(k))
            B, *A = sums(k, sphere)
            for j, target in enumerate(A):
                total = F(0)
                for J in combinations(pairs, j):
                    a, s = form(k, J, sphere)
                    isolated = k-len({v for e in J for v in e})
                    total += (cut(k, a, s, isolated) if sphere
                              else weight(k, a, s))
                    count += 1
                assert total == target
    print("classified sparse patterns:", count)


def Q(x, r, sign):
    u, v = x % (1 << r), x >> r
    return ((u & v).bit_count() + (u+v if sign < 0 else 0)) % 2


def direct_four():
    # Order the six edges as 01 02 12 03 13 23. Group the two
    # last labels by their adjacency to the first two, then count
    # their mutual colours with intersections of bit masks.
    pairs = ((0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3))
    count = 0
    for sphere, r, sign in ((False, 2, 1), (False, 2, -1), (False, 3, 1),
                             (False, 3, -1), (True, 4, -1)):
        V = [x for x in range(4**r) if not sphere or (x and not Q(x, r, sign))]
        N = len(V)
        full = (1 << N)-1
        blue_mask = [sum(Q(v ^ w, r, sign) << j for j, w in enumerate(V))
                     for v in V]
        mask = [(m ^ full, m) for m in blue_mask]
        counts = [0]*64
        for i in range(N):
            for j in range(N):
                ij = (blue_mask[i] >> j) & 1
                cells = [mask[i][c % 2] & mask[j][c >> 1] for c in range(4)]
                for h in range(N):
                    start = ij | (((blue_mask[i] >> h) & 1) << 1)
                    start |= ((blue_mask[j] >> h) & 1) << 2
                    for y, cell in enumerate(cells):
                        ones = (blue_mask[h] & cell).bit_count()
                        counts[start | (y << 3)] += cell.bit_count()-ones
                        counts[start | (y << 3) | 32] += ones
        assert sum(counts) == N**4
        for idx, z in enumerate(counts):
            edges = [e for j, e in enumerate(pairs) if idx >> j & 1]
            a, s = form(4, edges, sphere)
            isolated = 4-len({v for e in edges for v in e})
            calc = (cut(4, a, s, isolated) if sphere
                    else weight(4, a, s, r-3, sign))
            assert calc == F(64*z, N**4)
        count += N**4
    print("ordered label quadruples checked in groups:", count)


def transitions():
    """Compare direct and reduced channels for every pattern on four points."""
    m, allbits = 6, 63
    P = [F(i, 4) for i in range(5)]
    # Independent random labels of a 2-dimensional negative plane.
    raw = Counter()
    for vertices in product(range(4), repeat=4):
        raw[sum(Q(x ^ y, 1, -1) << i
                for i, (x, y) in enumerate(combinations(vertices, 2)))] += 1
    count = 0
    for u, v in product(P, repeat=2):
        s, t = max(u, v), min(u, v)
        flip = int(u < v)
        if s+t > 1:
            s, t, flip = 1-t, 1-s, 1-flip
        p = s-t
        w = t/(1-p) if p != 1 else F(0)
        randomise = [w**i*(1-w)**(m-i) for i in range(m+1)]
        tilted = [sum(z*p**((J ^ G).bit_count()) for G, z in raw.items()) +
                  (1-p)**m*raw[J ^ allbits] for J in range(64)]
        for H in range(64):
            direct = F(0)
            for G, z in raw.items():
                a = (G ^ H).bit_count()
                direct += z*(u**a*(1-v)**(m-a) + v**(m-a)*(1-u)**a)
            reduced = sum(tilted[H ^ J ^ (allbits*flip)] *
                          randomise[J.bit_count()] for J in range(64))
            assert direct == reduced
            count += 1
    print("template and transition checks:", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    bounds()
    series()
    large()
    small_patterns()
    direct_four()
    transitions()
