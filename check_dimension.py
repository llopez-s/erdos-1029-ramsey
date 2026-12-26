"""Finite checks for dimension.tex. Run python -I -B check_dimension.py.
These tests use exact integers and fractions. They are separate from the proof.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from runpy import run_path

tools = run_path(str(Path(__file__).with_name('check_globalrank.py')))
rank, bracket = tools['rank'], tools['bracket']


def m(k):
    return k*(k-1)//2


def gauss(n, a):
    if not 0 <= a <= n:
        return 0
    return prod(2**n-2**i for i in range(a)) // prod(2**a-2**i for i in range(a))


def sp_order(r):
    return prod((2**(2*i) - 1)*2**(2*i-1) for i in range(1,r+1))


@lru_cache(None)
def kernel_count(r, k, s, a):
    # Number of maps with fixed Gram matrix of rank 2s and kernel dimension a.
    t = k-2*s-a
    if r < s or t < 0 or t > r-s:
        return 0
    frames = sp_order(r)//sp_order(r-s)
    radical = prod(2**(2*(r-s)-i) - 2**i for i in range(t))
    return gauss(k-2*s, a)*frames*radical


@lru_cache(None)
def matrix_rank(k, bits):
    rows = [0]*k
    for bit, (i,j) in enumerate(combinations(range(k),2)):
        if bits & (1 << bit):
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return rank(rows)


def gram(x):
    return sum(bracket(s,t) << i for i,(s,t) in enumerate(combinations(x,2)))


def histogram():
    total = checks = 0
    for r,k in [(0,3),(1,5),(2,4),(2,5),(3,3)]:
        data = Counter((gram(x), k-rank(x)) for x in product(range(4**r), repeat=k))
        total += sum(data.values())
        for A, a in product(range(2**m(k)), range(k+1)):
            assert data[A,a] == kernel_count(r,k,matrix_rank(k,A)//2,a)
            checks += 1
    print('Gram and kernel counts', total, 'maps,', checks, 'entries')
    cases = 0
    for k in range(1,38):
        for r in range(1,27):
            maps = 0
            for s in range(min(r,k//2)+1):
                matrices = gauss(k,k-2*s) * prod(2**(2*s)-2**i for i in range(2*s)) // sp_order(s)
                a = max(k-r-s, 0)
                all_maps = sum(kernel_count(r,k,s,j) for j in range(a,k-2*s+1))
                nominal = Q(2)**(2*r*k-m(k)+m(a))
                assert nominal/5 <= kernel_count(r,k,s,a) <= all_maps <= 12*nominal
                maps += matrices*all_maps
                cases += 1
            assert maps == 2**(2*r*k)
    print('Exact total masses and uniform comparison', cases, 'parameters')


def overlaps():
    total = unrestricted = 0
    for r,k,y in [(1,4,3),(2,4,2),(2,4,3),(2,4,4),(3,3,2)]:
        # Project onto the first y positions of a maximal-rank map.
        prefixes = defaultdict(Counter)
        full = defaultdict(Counter)
        for x in product(range(4**r), repeat=k):
            A = gram(x)
            full[A][x[:y]] += 1
            s = matrix_rank(k,A)//2
            if rank(x) == k-max(0,k-r-s):
                prefixes[A][x[:y]] += 1
        # The unrestricted projection bound suffices separately on
        # each side, since their joint ratio is a scalar product.
        b = k-r
        for A, c in full.items():
            joint = Q(4**(r*y)*sum(v*v for v in c.values()),sum(c.values())**2)
            rho = min(2*max(b,0),k-y)
            upper = 2048*2**m(y)*sum(Q(2)**(a*rho-m(a)) for a in range(y+1))
            s = matrix_rank(k,A)//2
            assert sum(c.values()) == sum(kernel_count(r,k,s,a) for a in range(k+1))
            for a in range(k-2*s+1):
                sub = sum(kernel_count(r,k-a,s,h) for h in range(k-a+1))
                ratio = Q(sub, sum(c.values()))
                assert ratio <= 64*Q(2)**(-a*(r-s)-a*max(0,s-b))
            assert 1 <= joint <= upper
            unrestricted += 1
        for A, c in prefixes.items():
            s = matrix_rank(k,A)//2
            a0 = max(0,k-r-s)
            assert sum(c.values()) == kernel_count(r,k,s,a0)
            joint = Q(4**(r*y)*sum(v*v for v in c.values()),sum(c.values())**2)
            # For each possible restricted kernel dimension, use the larger
            # radical dimension min(y, k-2s) in the upper bound.
            d = min(y,k-2*s)
            bound = Q(0)
            for a in range(max(0,a0-k+y), min(d,a0)+1):
                presence = Q(gauss(k-2*s-a, a0-a),gauss(k-2*s,a0))
                defined = y-a
                if defined > 2*r:
                    continue
                # A crude uniform lower bound on fixed-kernel probabilities.
                floor = Q(2)**(-2*r*a-m(y-a))/8
                bound += gauss(d,a)*presence**2/floor
            assert 1 <= joint <= bound
            total += 1
    print('Restricted and unrestricted kernel estimates', total, unrestricted)


def restrictions():
    # The sum of two independent Gram matrices in dimension h is a single
    # Gram matrix in dimension 2h, after forgetting the spanning conditions.
    cases = 0
    for h,k in [(0,4),(2,5),(4,4)]:
        masses = [sum(kernel_count(h//2,k,matrix_rank(k,A)//2,a)
                      for a in range(k+1)) for A in range(2**m(k))]
        assert sum(x*x for x in masses) == sum(kernel_count(h,k,0,a) for a in range(k+1))
        cases += len(masses)
    print('Collision identities', cases)


def entropy():
    # Conditional second moment and sum of excesses at a fixed blue edge.
    n, g, p = 6, 3, Q(2,5)
    masks = []
    edges = list(combinations(range(n),2))
    for clique in combinations(range(n),g):
        masks.append(sum(1 << i for i,(u,v) in enumerate(edges)
                         if u in clique and v in clique))
    z = comb(n,g)*p**m(g)
    d = z*m(g)/(p*m(n))
    free, mean, second, excess = 0, Q(0), Q(0), Q(0)
    for G in range(2**m(n)):
        present = [a for a in masks if a & G == a]
        if not present:
            free += 1
        e = G.bit_count()
        weight = p**e*(1-p)**(m(n)-e)
        mean += weight*len(present)
        deg = [sum((a >> i) & 1 for a in present) for i in range(m(n))]
        second += weight*sum(h*h for h in deg)
        excess += weight*sum(max(0,h-d) for h in deg)
    assert mean == z
    var = second/(m(n)*p*d*d)-1
    exact = sum(Q(comb(g-2,j)*comb(n-g,g-2-j), comb(n-2,g-2)) *
                (p**(1-m(j+2))-1) for j in range(1,g-1))
    bound = sum(Q(g*g,n-g)**j*p**(1-m(j+2)) for j in range(1,g-1))
    assert var == exact <= bound
    assert excess**2 <= (m(n)*p*d)**2*var
    assert free == 5789
    print('Conditional clique counts', free, 'triangle-free graphs, variance ratio', var)
    for n,g in [(2**20,5),(2**32,20),(2**48,57),(2**80,92)]:
        rel = sum(Q(comb(g-2,j)*comb(n-g,g-2-j), comb(n-2,g-2)) *
                  (p**(1-m(j+2))-1) for j in range(1,g-1))
        assert m(g)**2*rel < Q(1,4)


def shift_counts():
    # Two independent calculations. First colour each edge explicitly.
    # Next eliminate shifts using the forbidden patterns on each k-set.
    for M,V,k in [(3,2,4),(3,2,5),(4,1,3)]:
        n = M*V
        Hs = range(2**m(M))
        rows = list(combinations(range(M),2))
        def reading(H,i,j):
            a,b = i//V,j//V
            return 0 if a == b else (H >> rows.index((a,b))) & 1
        sets = list(combinations(range(n),k))
        edges = list(combinations(range(n),2))
        full = (1 << m(k))-1
        coords = [[edges.index(e) for e in combinations(S,2)] for S in sets]
        shifted = [[reading(H,i,j) for i,j in edges] for H in Hs]
        ac = [sum(1 << j for j in c) for c in coords]
        aug = [sum(v << j for j,v in enumerate(row)) for row in shifted]
        patterns = [defaultdict(int) for _ in sets]
        for j,c in enumerate(coords):
            for H in Hs:
                a = sum(shifted[H][e] << l for l,e in enumerate(c))
                patterns[j][a] |= 1 << H
                patterns[j][a^full] |= 1 << H
        hist = Counter()
        pairs = Counter()
        for x in product(range(4), repeat=n):
            base = gram(x)
            good = set()
            for H in Hs:
                colour = base^aug[H]
                if all((colour & mask) not in (0,mask) for mask in ac):
                    good.add(H)
            bad = 0
            for j,S in enumerate(sets):
                bad |= patterns[j].get(gram(tuple(x[v] for v in S)),0)
            assert good == {H for H in Hs if not (bad >> H) & 1}
            hist[len(good)] += 1
            pairs.update(combinations(sorted(good),2))
        assert sum(hist.values()) == 4**n
        assert sum(h*(h-1)*v for h,v in hist.items()) == 2*sum(pairs.values())
        for D in Hs:
            w = Q(sum((aug[D] & mask) in (0,mask) for mask in ac),len(ac))
            p = Q((M-1)*D.bit_count(), M*m(M))
            h = k//2
            assert w <= p**h+(1-p)**h+Q(m(k),n)
            if D:
                assert (w == 1) == (V == 1 and D == len(Hs)-1)
        print('Successful shifts by count', (M,V,k), dict(sorted(hist.items())))


def envelopes():
    points = 0
    for l,g in product(range(1,51),range(1,401)):
        # g/2+l >= sqrt(2*g*l) proves the one-bit comparison.
        assert (g+2*l)**2 - 8*g*l == (g-2*l)**2
        # The envelope for x in [l,2l] has derivative
        # k/(x ln 2) + l - x. Compare integer costs around l.
        assert Q(l*l,2) - (g*l-Q(g*g,2)) == Q((g-l)**2,2)
        points += 1
    print('Envelope identities', points)


if __name__ == '__main__':
    histogram()
    overlaps()
    restrictions()
    entropy()
    shift_counts()
    envelopes()
