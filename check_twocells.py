"""Finite checks for twocells.tex. Python 3.10+, standard library.

Scale groups are written additively. A nonzero rectangle of readings
has a fixed offset. The checks allow arbitrary offsets on these
rectangles and do not assume further norm identities.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random


def parts(rng,n):
    # The first cell is largest. Directions can agree across parts.
    dirs = rng.sample(range(4),rng.randint(1,2))
    sizes = sorted([rng.randint(1, min(n//4,6)) for _ in dirs],reverse=True)
    return [(d,a) for d,m in zip(dirs,sizes) for a in rng.sample(range(n),m)]


def components(S,T,L,n):
    # Use the first cell of T. An entry None means an individual zero edge.
    graph = defaultdict(list)
    seen = {}
    for (x,y),z in L.items():
        if z is None or y[0]!=T[0][0]:
            continue
        if z in seen:
            u,v = seen[z]
            # With target scale y[1], the source reading is z-y[1].
            graph[u].append((x,v[1]-y[1]))
            graph[x].append((u,y[1]-v[1]))
        else:
            seen[z] = (x,y)
    visited = set()
    sizes = []
    for x in S:
        if x in visited:
            continue
        stack = [x]
        shifts = {x:0}
        visited.add(x)
        while stack:
            u = stack.pop()
            for v,d in graph[u]:
                if v in visited:
                    assert (shifts[v]-shifts[u]-d)%n==0
                else:
                    shifts[v] = (shifts[u]+d)%n
                    stack.append(v)
                    visited.add(v)
        reps = {}
        for (dirn,a),d in shifts.items():
            base = reps.setdefault(dirn,(a-d)%n)
            assert (d+base)%n==a
        sizes.append(max(Counter(u[0] for u in shifts).values()))
    assert visited==set(S)
    return sizes


def check_rectangles(rng,n,counts):
    S,T = parts(rng,n),parts(rng,n)
    u,v = sorted({x[0] for x in S}),sorted({y[0] for y in T})
    offsets = {(i,j):rng.randrange(n) for i in u for j in v if i!=j}
    L = {}
    hits = defaultdict(list)
    zeros = 0
    for x,y in product(S,T):
        if x[0]==y[0]:
            L[x,y] = None
            zeros += 1
        else:
            z = (x[1]+y[1]+offsets[x[0],y[0]])%n
            if (z+n//2)%n in hits:
                counts["incompatible"] += 1
                return
            hits[z].append((x,y))
            L[x,y] = z
    c = len(hits)+zeros
    counts["compatible"] += 1
    counts["coincidence"] += int(zeros>0)
    E = [False,False]
    F = [False,False]
    for edges in hits.values():
        for m,h in combinations(edges,2):
            for i in (0,1):
                if m[i][0]!=h[i][0]:
                    E[i] = True
                    if m[1-i][0]==h[1-i][0]:
                        F[1-i] = True
    if not any(E):
        assert c>=len(u)*len(T)+len(v)*len(S)-len(u)*len(v)
    for i in (0,1):
        if i:
            S,T = T,S
            L = {(y,x):z for (x,y),z in L.items()}
        a = sum(x[0]==S[0][0] for x in S)
        b = sum(y[0]==T[0][0] for y in T)
        U = components(S,T,L,n)
        r = len(U)
        assert c>=r*(b-1)+sum(U)>=r*(b-1)+a
        assert c>=r*b
        if not E[i]:
            assert c>=r*(b-1)+len(S)
        if not F[i]:
            assert c>=len(T)+a-1
            if not E[i] and a<len(S):
                assert c>=2*len(T)+len(S)-2
        counts["E"] += E[i]
        counts["F"] += F[i]


def bounds(A,B,q,r,x,y):
    # All quantities are multiplied by four, including the surplus.
    if q<r:
        return bounds(B,A,r,q,y,x)
    v,w = x*B,y*A
    M = max(q*(A+B)+v,r*(A+B)+w)
    if q==r==2:
        M = max(M,4*(A+B))
    sigma = 4*(M-q*B-r*A)-v-w
    if q==r:
        L = U = v+w if q==1 else 4*(A+B)
    else:
        L,U = 4*A+3*v-w,3*A-B+2*v
    assert min(sigma-L,sigma-U)>=0
    return L,U,sigma


def sums(s,q,x):
    g,t = len(s),sum(s)
    P = [i for i in range(g) if q[i]==2]
    p,a,b = len(P),sum(s[i] for i in P),sum(x[i] for i in P)
    c = sum(x)-b
    rows = (bounds(s[i],s[j],q[i],q[j],x[i],x[j])
            for i,j in combinations(range(g),2))
    L,U,Z = map(sum,zip(*rows))
    diag = 4*a+sum(v*w for v,w,u in zip(x,s,q) if u==1)
    assert L+diag==4*a*g+3*(t-a)*b+(t-2*a)*c
    assert U+diag==3*a*g+p*(2*a-t)+2*(t-a)*b+(t-a)*c
    if a*4>=t:
        assert 4*(U+diag)>=t*g
    else:
        assert 2*(L+diag)>=8*a*g+t*(b+c)
    assert Z>=max(L,U)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(1029023)
    counts = Counter()
    for n in (8,16,32,64,128):
        for _ in range(6000):
            check_rectangles(rng,n,counts)
    print("scale checks",dict(counts))
    assert min(counts[k] for k in ("E","F","compatible","incompatible","coincidence"))>0

    trials = 0
    for A,B,q,r in product(range(1,17),range(1,17),(1,2),(1,2)):
        for x,y in product(range(A-q+1),range(B-r+1)):
            bounds(A,B,q,r,x,y)
            trials += 1
    # Pair lower bounds by themselves need not give nonnegative surplus.
    # This is an algebraic example, not a purported norm configuration.
    assert bounds(2,40,2,1,0,21)[2]==-34
    print("pair inequalities",trials,"negative surplus times four",-34)

    for _ in range(5000):
        g = rng.randrange(2,31)
        q = rng.choices((1,2),k=g)
        s = [a+rng.randrange(1<<rng.randrange(1,18)) for a in q]
        x = [rng.randint(0,b-a) for a,b in zip(q,s)]
        sums(s,q,x)
    print("summation identities and lower bounds",5000)


if __name__=="__main__":
    main()
