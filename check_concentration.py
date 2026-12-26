"""Supplementary checks for concentration.tex, independent of its proof.

Run python -I -B check_concentration.py alongside check_projective.py.
The finite field and order experiments test local steps only.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
from random import Random
from runpy import run_path

Chart = run_path(str(Path(__file__).with_name('check_projective.py')))['Chart']


def vertex(rows):
    # Four active inequalities, written constant + coefficients . x >= 0.
    a = [[Q(c) for c in r[1:]] + [-Q(r[0])] for r in rows]
    for j in range(4):
        pivot = next((i for i in range(j, 4) if a[i][j]), None)
        if pivot is None:
            return
        a[j], a[pivot] = a[pivot], a[j]
        a[j] = [c / a[j][j] for c in a[j]]
        for i in range(4):
            if i != j and a[i][j]:
                a[i] = [x - a[i][j]*y for x, y in zip(a[i], a[j])]
    return tuple(r[4] for r in a)


def max_height(extra):
    # At (h,t,b,d), a=t-b and w=t-h. Use both constraints on r.
    rows = [
        (0,1,0,0,0), (0,0,1,0,0), (0,0,0,1,0), (0,0,0,0,1),
        (1,0,-1,0,0),                       # t <= 1
        (0,0,1,-1,0),                       # t >= b
        (3,-3,0,-3,-1), (3,-3,-1,1,-1),     # h+max(b,a/3)+d/3 <= 1
        (0,-3,3,0,-1), (0,-1,1,-1,0),       # d/3 and b at most w
        extra
    ]
    good = set()
    for active in combinations(rows, 4):
        x = vertex(active)
        if x and all(r[0] + sum(c*z for c, z in zip(r[1:], x)) >= 0 for r in rows):
            good.add(x)
    return max(good)


def exponents():
    for label, halfspace, h, d in [
        ('S, d >= a+h',   (0,-1,-1,1,1), Q(9,20),  Q(21,20)),
        ('S, d >= a+1/2', (-1,0,-2,2,2), Q(13,30), Q(11,10)),
        ('S, large pairs',(-3,-6,2,2,4), Q(43,90), Q(29,30)),
        ('I, d >= 3h',    (0,-3,0,0,1),  Q(2,5),   Q(6,5))
    ]:
        optimum = max_height(halfspace)
        assert optimum == (h, Q(4,5), Q(1,5), d), (label, optimum)
        print(f'{label}  max h = {h} at t = 4/5, b = 1/5, d = {d}')
    assert 480*Q(1,10**6) < Q(1,8)
    assert Q(18,100) > Q(1,8)
    assert 101*Q(1,100) > 1
    assert (3*101)**2 < 2**25  # (e*101)^(1/100) < 2^(1/8)


def directions():
    f = Chart(5)
    p, rng = f.p, Random(1029)
    ds = list(range(f.U + 1))
    m = [[f.form((x,1), (y,1)) for y in ds] for x in ds]
    assert all(m[x][y] == -m[y][x] % p for x, y in product(ds, repeat=2))
    bounds = Counter()
    for _ in range(3000):
        a,b,c,d = rng.sample(ds, 4)
        counts = Counter()
        for x in ds:
            if x not in (a,b,c,d):
                u = pow(m[x][a], -1, p)
                counts[(u*m[x][b] % p, u*m[x][c] % p, u*m[x][d] % p)] += 1
        bounds[max(counts.values())] += 1
    assert max(bounds) <= 6
    print('Four-anchor maximum multiplicity histogram', sorted(bounds.items()))
    # Opposite entries in a crossing table versus a repeated scale ratio.
    for x, y in [(0,1), (1,f.inf), (f.inf,0), (2,22), (54,111)]:
        for a,b,c,d in product(range(1,p), repeat=4):
            cross = f.form((x,a),(y,d)) + f.form((y,b),(x,c))
            assert (cross % p == 0) == ((a*d-b*c) % p == 0)
    # Packet trees. Reconstruct scales from the directions and one seed per
    # component, using only the centre direction on each tree edge.
    total = links = 0
    for _ in range(500):
        labels = rng.sample(f.labels, rng.randrange(3,60))
        adjacency = defaultdict(list)
        for z in rng.sample(ds, rng.randrange(1,9)):
            first = {}
            for i, (x,a) in enumerate(labels):
                reading = a*m[z][x] % p
                if not reading:
                    continue
                j = first.setdefault(reading, i)
                if i != j:
                    adjacency[i].append((j,z))
                    adjacency[j].append((i,z))
        recovered = {}
        for root, (_, a) in enumerate(labels):
            if root in recovered:
                continue
            total += 1
            recovered[root] = a
            stack = [root]
            while stack:
                i = stack.pop()
                for j, z in adjacency[i]:
                    if j not in recovered:
                        u, v = labels[i][0], labels[j][0]
                        recovered[j] = recovered[i]*m[z][u]*pow(m[z][v],-1,p) % p
                        links += 1
                        stack.append(j)
        assert all(recovered[i] == a for i, (_, a) in enumerate(labels))
    print('Packet seeds and recovered scales', total, links)


def orders():
    for s in range(1,8):
        # The two antipodes must enclose all s finite keys in a fixed order.
        one = sum(t[0] == 0 for t in permutations(range(s+1)))
        two = sum(t[0] == 0 and t[-1] == 1 for t in permutations(range(s+2)))
        assert Q(one, factorial(s+1)) == Q(1, s+1)
        assert Q(two, factorial(s+2)) == Q(1, (s+2)*(s+1))
    for j in range(1,30):
        last = 0
        for v in range(j):
            # Inclusion-exclusion on the unit cube intersected with sum <= v+1.
            u = v + 1
            volume = Q(sum((-1)**i * comb(j,i) * (u-i)**j for i in range(u+1)),
                       factorial(j))
            assert last <= volume <= min(1, Q(u**j, factorial(j)))
            last = volume
        assert last == 1
    print('Star comparisons, antipodes and simplex estimates checked')


if __name__ == '__main__':
    exponents()
    directions()
    orders()
