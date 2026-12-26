"""Integer certificate for the kernel bound in interiors.tex.
Run python -I -B check_interiors.py without optimisation flags.
"""
from functools import lru_cache
from math import isqrt, comb, factorial, lcm, prod
from itertools import combinations, permutations, product

# Test vector for the positive semidefinite kernel. Its denominator is W.
W = 10**14
NUM = (
    77565187051530, 7649688812365, 9395322690110, 10348023971265, 10697525283267, 10733247833866,
    11292645398880, 11088400555786, 10662415742436, 10398316350342, 10098241101596, 9760635974656,
    9385159230185, 8972354324313, 8523982114200, 8043349646729, 7535422797174, 7006714902760,
    6464981420210, 5918761966267, 5376828861931, 4847616550274, 4338708038062, 3856439990079,
    3405661892426, 2989655058621, 2610192059249, 2267701225073, 1961495233588, 1690025551650,
    1451132411929, 1242269807098, 1060694287578, 903613805896, 768298028855, 652154597048,
    552777197402, 467971544653, 395764900662, 334403946856, 282344902726, 238238895533,
    200914806817, 169361177840, 142708248816, 120210821906, 101232355525, 85230497101,
    71744124037, 60381872456, 50812077354, 42754016054, 35970331842, 30260510708,
    25455287217, 21411862940, 18009830485, 15147706797, 12739990167, 10714665688,
    9011093577, 7578223515, 6373086040, 5359518966, 4507092900, 3790205195,
    3187316299, 2680306335, 2253933169, 1895376071, 1593851537, 1340289921,
    1127063288, 947756418, 796974124, 670179154, 563555823, 473895306,
    398499152, 335098126, 281783957, 236951928, 199252599, 167551200,
    140893490, 118477032, 99627055, 83776135, 70447126, 59238799,
    49813769, 41888340, 35223915, 29619563, 24905015, 20932751,
    17567099, 14669913, 12092339, 9700364, 20259755,
)
S = 1 << 60
T = 1 << 96

def atanh_twice(a, b):
    """Lower bound for 2T atanh(a/b), with additive error below 256."""
    assert 0 <= 3*a <= b
    z = T*a//b
    u = z*z//T
    total = 0
    for d in range(1, 81, 2):
        total += z//d
        z = z*u//T
    return 2*total

L = atanh_twice(1, 3)

@lru_cache(maxsize=16384)
def logs(n):
    """Enclose S log2(n) by two integers."""
    e = n.bit_length()-1
    z = 1 << e
    if n == z:
        return (e*S, e*S)
    h = atanh_twice(n-z, n+z)
    return (e*S+h*S//(L+256), e*S+1+(h+256)*S//L)

LIMIT = 1 << 14
def logfactorial():
    lo, hi = [0], [0]
    for i in range(1, 2*LIMIT+1):
        a,b = logs(i)
        lo.append(lo[-1]+a)
        hi.append(hi[-1]+b)
    return lo, hi

F,G = logfactorial()

def lb(x, y):
    """Enclose S log2(binomial(x+y,x))."""
    if max(x,y) <= LIMIT:
        return F[x+y]-G[x]-G[y], G[x+y]-F[x]-F[y]
    a,b = logs(x)
    c,d = logs(y)
    e,f = logs(x+y)
    # Continuous entropy minus at most 2+log2(min(x,y)).
    return (x+y)*e-x*b-y*d-2*S-min(b,d), (x+y)*f-x*a-y*c

@lru_cache(maxsize=32768)
def multiplier(x):
    h = isqrt(isqrt(x*S**4))
    return max(24*S, 21*S+h), max(24*S, 21*S+h+1)

def kernel(x, y):
    """Enclose S K(x,y)."""
    a,b = lb(x,y)
    g,h = multiplier(min(x,y))
    a = max(a, 0)  # cancellation may hide a positive logarithm
    den = max(x,y)*24*S
    return a*g//den, b*h//den+1

def certify():
    assert len(NUM) == 101 and min(NUM) > 0
    test = [(1 << i, w) for i,w in enumerate(NUM)]
    energy = sum(a*b*kernel(x,y)[1] for x,a in test for y,b in test)
    assert 100*energy <= 295*S*W**2
    print("upper energy at scale 10^8:", 1+10**8*energy//(S*W**2))
    minv = 10*S*W
    location, count = 0,0
    step = 128
    for i in range(101):
        left = 1 << i
        for j in range(min(left,step) if i < 100 else 1):
            x = left + j*max(1,left//step)
            value = sum(w*kernel(x,y)[0] for y,w in test)
            count += 1
            if value < minv:
                location, minv = x,value
    print("grid points:", count, "lowest lower bound at:", location)
    print("lower potential at scale 10^8:", 10**8*minv//(S*W))
    assert 1000*minv >= 970*S*W
    assert 970*step >= 960*(step+1)
    assert 295*10000*1000 < 801*400*96**2
    assert 12*7*10**5 < 2**25 and 2*6**4 > 7**4
    print("energy <= 2.95, potential >= 0.96, bounded mass < 0.801")

def binary_log(n, bits=88):
    """Floor of 2**bits times log2(n) for the small diagnostic inputs."""
    e = n.bit_length() - 1
    assert 0 <= e < 384
    base = 1 << 384
    lo = hi = n << (384-e)
    digits = e
    for _ in range(bits):
        lo = lo*lo//base
        hi = (hi*hi+base-1)//base
        digits *= 2
        if lo >= 2*base:
            lo //= 2
            hi = (hi+1)//2
            digits += 1
        else:
            assert hi < 2*base
    return digits

def extra_checks():
    """Consistency tests only. No part of the proof relies on them."""
    cases = list(product(range(1, 21), repeat=2))
    cases += [(x, y) for x in (80, 81, 82, 125) for y in (1, 17, 81, 124)]
    cases += [(x, y) for x in (LIMIT, LIMIT+1, 1 << 60) for y in (1, 2, 5)]
    for x, y in cases:
        exact = binary_log(comb(x+y, y))
        lo, hi = lb(x, y)
        assert lo << 28 <= exact <= hi << 28
        # The analytic upper bound may be loose. Check the multiplier too.
        a = min(x,y)
        g, h = multiplier(a)
        if a <= 81:
            assert g == 24*S <= h
        else:
            assert (g-21*S)**4 <= a*S**4 < (h-21*S)**4
    print("checked log-binomial bounds by binary squaring:", len(cases))

    vertices = range(4)
    pairs = list(combinations(vertices, 2))
    count, feasible = 0, 0
    for state in product((0, 1, -1), repeat=len(pairs)):
        edges = [(i,j) if t == 1 else (j,i)
                 for (i,j), t in zip(pairs, state) if t]
        valid = sum(all(order[i] < order[j] for i,j in edges)
                    for order in permutations(vertices))
        degrees = [(sum(a == i for a,b in edges), sum(b == j for a,b in edges))
                   for i,j in edges]
        exponent = lcm(*(r*s for r,s in degrees))
        penalty = prod(comb(r+s, r)**(exponent//(r*s)) for r,s in degrees)
        assert valid**exponent * penalty <= factorial(4)**exponent
        # Each leaf can be used once. Choosing some neighbour always
        # dominates the option of assigning the leaf to no star.
        choices = [tuple(j if i == v else i for i,j in edges if v in (i,j))
                   or (None,) for v in vertices]
        for centres in product(*choices):
            penalty = prod(1 + centres.count(v) for v in vertices)
            assert valid**2 * penalty <= factorial(4)**2
        count += 1
        feasible += (valid != 0)
    assert (count, feasible) == (729, 543)
    print("directed graphs checked:", count, "acyclic:", feasible)

if __name__ == "__main__":
    certify()
    extra_checks()
