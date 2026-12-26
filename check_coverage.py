"""Exact finite checks for coverage.tex, using Python 3.10+ and its standard library.

The offset model below is more general than a norm table for the
component inequalities. Geometric dimension estimates and asymptotic
implications are separate mathematical arguments in the paper.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial
from random import Random


def local():
    exceptional = {(4,3):1,(4,2):1,(3,2):2,(3,1):1}
    cases = 0
    for A in range(1,5):
        for D in range(1,A):
            # A is the maximum absolute dimension. D is the second
            # increment when an old occurrence was observed.
            pairs = (A,D)
            for x,z in product((1,2),repeat=2):
                if A==4 and x==2 or z>4-D:
                    continue
                excess = max(0,x*A+z*D-6)
                assert excess<=z*exceptional.get(pairs,0)
                assert exceptional.get(pairs,0)**2*(4-D)<=8
                if z==1 and (x==1 or A<=2):
                    for other in range(3):
                        assert A*x+D+other<=8+int(pairs==(4,3))
                cases += 1
    for A,D in exceptional:
        # D+1 bounds the second absolute dimension from below.
        for x,z in product((1,2),repeat=2):
            if (A>=3 and x>1) or (D+1>=3 and z>1):
                continue
            assert A*x+D*z<=7
            cases += 1
    print("leader tests",cases)


def squares():
    # r, S, H are nonnegative integers. H_t = sqrt(2)*H.
    n = 0
    for r,S,H in product(range(41),repeat=3):
        q = 2*r*r+3*S*S+4*H*H-r*S-4*r*H
        assert 12*q==11*r*r+(6*S-r)**2+12*(2*H-r)**2
        assert q>0 or r==S==H==0
        n += 1
    print("positive form",n)


def random_part(rng,pool,n):
    ds = rng.sample(pool,rng.randint(1,2))
    sizes = sorted([rng.randint(1,5) for _ in ds],reverse=True)
    return [(d,x) for d,m in zip(ds,sizes) for x in rng.sample(range(n),m)]


def table(A,B,n,offset):
    # Orient from A to B. Zeros get individual keys even in one rectangle.
    classes = defaultdict(list)
    for i,(d,x) in enumerate(A):
        for j,(e,y) in enumerate(B):
            if d==e:
                key = (i,j)
            else:
                key = (x+y+offset[d,e])%n
            classes[key].append((i,j))
    return classes


def components(B,arrays,n,offset):
    graph = [[] for _ in B]
    rows = []
    for A in arrays:
        cells = table(A,B,n,offset)
        rows.append(cells)
        for key,edges in cells.items():
            if isinstance(key,tuple):
                continue
            i,j = edges[0]
            x = A[i][1]+offset[A[i][0],B[j][0]]
            for a,b in edges[1:]:
                # equality determines the ratio of target scales,
                # in exponents, from the source labels and directions.
                y = A[a][1]+offset[A[a][0],B[b][0]]
                graph[j].append((b,x-y))
                graph[b].append((j,y-x))
    C = [None]*len(B)
    sizes = []
    scale = {}
    for j in range(len(B)):
        if C[j] is not None:
            continue
        C[j] = len(sizes)
        sizes.append(1)
        scale[j] = B[j][1]
        stack = [j]
        while stack:
            a = stack.pop()
            for b,d in graph[a]:
                if C[b] is None:
                    C[b] = C[a]
                    scale[b] = (scale[a]+d)%n
                    sizes[-1] += 1
                    stack.append(b)
                assert C[b]==C[a] and (scale[b]-scale[a]-d)%n==0
    assert [scale[j] for j in range(len(B))]==[x for _,x in B]
    for A,cells in zip(arrays,rows):
        for edges in cells.values():
            assert len({C[j] for _,j in edges})==1
            assert len(edges)<=2*sizes[C[edges[0][1]]]
        assert len(A)*len(sizes)<=2*len(cells)
    return len(sizes)


def scale_trials():
    rng = Random(1029024)
    joined = 0
    trees = 0
    for _ in range(2000):
        n = rng.choice((16,32,64,128))
        pool = tuple(range(5))
        offset = {(i,j):rng.randrange(n) for i in pool for j in pool if i!=j}
        S = [random_part(rng,pool,n) for _ in range(rng.randint(1,4))]
        T = [random_part(rng,pool,n) for _ in range(rng.randint(1,5))]
        h = sum(components(B,S,n,offset) for B in T)
        u = sum(map(len,T))
        W = sum(len(A)**2 for A in T)
        assert len(T)<=h<=u
        joined += h<u
        C = sum(len(table(A,B,n,offset)) for A,B in combinations(T,2))
        B0 = sum(comb(sum(d==e for d,x in A),2) for e in pool for A in T)
        h2 = sum(sum(d==e for A in T for d,x in A)**2 for e in pool)
        costs = []
        for j,B in enumerate(T):
            first = [x for x in B if x[0]==B[0][0]]
            cost = len(B)
            for i,A in enumerate(T):
                if i==j:
                    continue
                # For the star description use the orientation from B to A.
                # Offsets reversed in both tables may differ, but a common
                # additive shift preserves the total number of classes.
                reverse = {(d,e):offset[e,d] for d,e in offset} if i<j else offset
                z = components(A,[first],n,reverse)
                assert 2*len(table(B,A,n,reverse))>=z*len(B)
                cost += z
                trees += 1
            costs.append(cost)
        assert sum(len(A)*c for A,c in zip(T,costs))<=W+4*C
        D = min(h,*costs)
        assert len(T)<=D
        assert 8*(C+B0)+4*u>=max(2*u*D,4*h2)
    print("scale trials",2000,"joined",joined,"star terms",trees)


def ranks():
    n = 0
    for t in range(5,18):
        for d in range(4,t):
            s = e = 0
            for pos in combinations(range(1,t+1),d):
                s += pos[3]
                e += pos[3]-4
                n += 1
            assert s*(d+1)==4*(t+1)*comb(t,d)
            assert e*(d+1)==4*comb(t,d)*(t-d)
    print("orders by neighbour ranks",n)


def thresholds():
    count = 0
    for k in range(4,45):
        M = 1<<(k.bit_length()+6)
        for t in range((k+1)//2,k+1):
            subtotal = 0
            for g in range(1,t+1):
                subtotal += comb(M,g)*g**t
                assert subtotal*k**g<=8**k*M**g*factorial(t)
                count += 1
    print("placement sums",count)

    count = 0
    for i,beta in product(range(12,26),(Q(1,2),Q(2,3),Q(7,8),Q(15,16))):
        k = 4**i
        ell = 4*2**i
        g = int(beta*k)
        c = ell-2*i
        threshold = k-2*(1-beta)*c
        def gap(t):
            return Q(t*(k-t),2)-c*(t-g)
        lower = int(threshold-100)
        upper = -int(-(threshold+100)//1)
        assert g<=lower<=upper<=min(k,2*g)
        assert gap(lower)>20*k and gap(upper)<-20*k
        for h in (lower//7,lower//2,lower-1,lower):
            t = lower
            lam = Q(1,100)
            val = Q(h*(h-k),2)+c*(t-g)+lam*k*(t-h)
            assert val==-gap(t)-(t-h)*(Q(t+h-k,2)-lam*k)
            assert val<=-gap(t)
            count += 1
    print("threshold and overlap identities",count)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    local()
    squares()
    scale_trials()
    ranks()
    thresholds()
