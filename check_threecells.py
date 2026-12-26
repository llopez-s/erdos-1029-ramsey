"""Finite tests for threecells.tex. Python 3.10+ and its standard library.

All arithmetic in the checks is integral or rational. The cyclic groups
test products in exponent coordinates. They need no norm realisation.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from random import Random


def split(A,B,n):
    # Components on one side from intersections of lists towards the other.
    blocks = []
    for a in A:
        hit = {(a+b)%n for b in B}
        indices = {a}
        pending = []
        for K,L in blocks:
            if hit & L:
                hit |= L
                indices |= K
            else:
                pending.append((K,L))
        blocks = pending+[(indices,hit)]
    return [K for K,L in blocks]


def check(A,B,n):
    U,V = split(A,B,n),split(B,A,n)
    full = {(a+b)%n for a in A for b in B}
    compatible = not any((t+n//2)%n in full for t in full)
    seen = set()
    for X,Y in product(U,V):
        values = {(x+y)%n for x in X for y in Y}
        assert not seen.intersection(values)
        seen |= values
        if compatible:
            assert len(values)>=len(X)+len(Y)-1
    assert seen==full
    if compatible:
        for m in range(1,len(U)+1):
            assert len(full)>=m*len(B)+len(V)*len(A)-m*len(V)
    return int(compatible),int(compatible and min(len(U),len(V))>1)


def components():
    rng = Random(1029025)
    total = valid = both = 0
    for n in (8,16,32,64,128):
        for _ in range(4000):
            A = rng.sample(range(n),rng.randint(1,min(9,n)))
            B = rng.sample(range(n),rng.randint(1,min(9,n)))
            a,b = check(A,B,n)
            total += 1
            valid += a
            both += b
    print("scale tables",total,"compatible",valid,"both split",both)
    assert total>valid>both>0


def dimensions():
    cases = 0
    for p,z,h,first in product(range(4),range(160),(1,2,3),(0,1)):
        if p>=2 and h>1:
            continue
        d = p+z
        m = max(z,int(p>0 or first))
        coeff = Q(4*m,h)
        assert coeff>=Q(2*d,3)
        if p==0 or h<3:
            assert coeff>=d
            assert coeff>=Q(4*(d-int(p>0)),3)
        cases += 1
    print("cell dimensions",cases)
    sizes = 0
    for A,B,C in combinations_with_replacement(range(1,36),3):
        for move in product((False,True),repeat=3):
            s = (C,B,A)
            l = max(1,sum(move))
            mass = sum(a for i,a in enumerate(s) if i==0 or move[i])
            assert 4*mass>=(0,Q(4,3),2,4)[l]*sum(s)
            sizes += 1
    print("active sizes",sizes)


def weighted():
    alpha = [0,Q(4,3),Q(2),Q(4)]
    expected = [
        [(32,8,20),(54,18,6),(120,72,36)],
        [(28,4,16),(48,0,4),(108,36,32)],
        [(24,72,24),(42,62,12),(96,88,36)]]
    checked = 0
    for l,m in product(range(1,4),repeat=2):
        w = 1+Q(l-m,8)
        def margin(d):
            f = max(d,Q(4*(d-l),3))
            return w*f+(2-w)*(alpha[m]+Q(4*max(0,d-10),3))-Q(5*d,4)
        assert tuple(24*margin(d) for d in (0,4*l,10))==expected[l-1][m-1]
        for d in range(160):
            assert margin(d)>=0
            checked += 1
        assert margin(15)>margin(14)
    for r in range(1,401):
        if r>=135:
            assert Q(4*r,3)>=Q(5*(9+r),4)
        assert Q(8*r,3)>=Q(5*(1+r),4)
    print("orientation entries",checked,"thresholds",400)


def pencils():
    # The fibre over infinity consists of the three poles 0,1,infinity.
    # A split finite fibre at w is
    # Z^3 - w Z^2 + (c+w)Z - A, with all equalities checked modulo p.
    charts = triples = agreements = 0
    for p in (7,11,13,17,19,23,29,31):
        pencils_seen = []
        for c,A in product(range(p),range(1,p)):
            if (1+c-A)%p==0 or (A==p-1 and (1+c-A)%p==p-1):
                continue
            charts += 1
            fib = defaultdict(list)
            # Poles 0,1,infinity give the common point of the pencil.
            fib[None] = [0,1,None]
            for z in range(2,p):
                w = ((z**3+c*z-A)*pow(z*z-z,-1,p))%p
                fib[w].append(z)
            split_points = {(0,1,None)}
            for w,B in fib.items():
                assert len(B)<=3
                if w is None or len(B)!=3:
                    continue
                x,y,z = B
                assert (x+y+z-w)%p==0
                assert (x*y+x*z+y*z-c-w)%p==0
                assert (x*y*z-A)%p==0
                # Multiplying the evaluation at z by 1/(z^2-z)
                # gives w-t for every member, not only the roots at t.
                for t in range(p):
                    vals = {((r**3+c*r-A-t*(r*r-r))*pow(r*r-r,-1,p))%p
                            for r in B}
                    assert vals=={(w-t)%p}
                    agreements += 1
                triples += 1
                split_points.add(tuple(B))
            assert all(len(split_points & P)==1 for P in pencils_seen)
            pencils_seen.append(split_points)
    print("pencils",charts,"finite triples",triples,"evaluations",agreements)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    components()
    dimensions()
    weighted()
    pencils()
