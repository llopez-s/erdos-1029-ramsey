"""Finite controls for multipartite.tex. Python 3.10+, standard library."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def charges():
    rng = Random(260926)
    tests = pairs = 0
    for g,s in product(range(2,7),repeat=2):
        N = g*s
        G = [list(range(i*s,(i+1)*s)) for i in range(g)]
        for _ in range(10):
            # Realise a row plus column term separately in each
            # block by giving each pair its own two-element set.
            F = []
            for i,j in combinations(range(g),2):
                U, V = [rng.randrange(10) for x in G[i]], [rng.randrange(10) for x in G[j]]
                for a,u in enumerate(G[i]):
                    for b,v in enumerate(G[j]):
                        F.append(((u,v),U[a]+V[b]+1))
                # All four rectangles together give constant
                # cross entries but different within-part terms.
                a,b = rng.randrange(1,s),rng.randrange(1,s)
                w = rng.randrange(1,6)
                F += [(A+B,w) for A in [G[i][:a],G[i][a:]]
                      for B in [G[j][:b],G[j][b:]]]
            M = [[0]*N for _ in range(N)]
            for S,w in F:
                for u,v in product(S,repeat=2):
                    M[u][v] += w
            block = [[sum(M[u][v] for u,v in product(A,B))
                      for B in G] for A in G]
            # D below is 2s^2 times the number D in Lemma 3.
            D = []
            for u in range(N):
                i = u//s
                terms = [s*sum(M[u][v] for v in A)-block[i][j]
                         for j,A in enumerate(G)]
                D.append(block[i][i]+2*max([0]+terms))
            BT = sum(block[i][i] for i in range(g))
            assert sum(D) <= 4*s*BT
            for u,v in combinations(range(N),2):
                if u//s!=v//s:
                    assert 2*s*s*M[u][v]<=D[u]+D[v]
                    pairs += 1
            tests += 1
    print('charge examples, crossing comparisons',tests,pairs)


def cancellation():
    # r=2, g=s=400. Each family contributes a nonzero error
    # to the projection identity. They cancel in the full sum.
    g = s = 400
    A = [set(range(200)),set(range(200,400))]
    B = [set(range(400,600)),set(range(600,800))]
    Y = A[0]|B[0]
    def total(S):
        return 2*len(S&Y)-len(S)
    families = [[(A[i]|B[i^j],1) for i in (0,1)] for j in (0,1)]
    left = [sum(total(S)**2 for S,w in F) for F in families]
    right = [sum(total(S&set(range(s)))**2+total(S&set(range(s,2*s)))**2
                 for S,w in F) for F in families]
    assert left == [320000,0] and right==[160000,160000]
    D = discrepancy(sum(families,[]),g,s)
    assert D==50688960000
    print('cancellation',left,right,D)


def discrepancy(family,g,s):
    # Returns (N-1) times the signed difference in the proof.
    N = g*s
    L = T = B = 0
    for S,w in family:
        k = [0]*g
        for x in S:
            k[x//s] += 1
        L += w*len(S)**2
        T += w*len(S)
        B += w*sum(t*(t-1) for t in k)
    return (N-1)*B-(s-1)*(L-T)


def identity():
    rng = Random(261226)
    tests = sums = 0
    for g,s in product(range(2,7),repeat=2):
        N = g*s
        # Weights on pairs of entire parts, and an endpoint correction.
        grouped = [frozenset(range(i*s,(i+1)*s)) for i in range(g)]
        for _ in range(12):
            F = [(X,rng.randrange(1,8)) for X in grouped]
            for i,j in combinations(range(g),2):
                F.append((grouped[i]|grouped[j],rng.randrange(1,8)))
            F += [(frozenset(set(range(N))-{i}),rng.randrange(1,4))
                  for i in range(N)]
            # Subtract exact block means from arbitrary test vectors.
            values = [rng.randrange(-5,6) for i in range(N)]
            y = [s*t-sum(values[j] for j in grouped[i//s])
                 for i,t in enumerate(values)]
            left = sum(w*sum(y[i] for i in S)**2 for S,w in F)
            right = sum(w*sum(sum(y[i] for i in S&T)**2 for T in grouped)
                        for S,w in F)
            assert left==right
            tests += 1
            universe = frozenset(range(N))
            for S,w in F:
                assert discrepancy([(S,w)],g,s) == discrepancy([(universe-S,w)],g,s)
                sums += 1
    print('projection and complement identities',tests,sums)

def complete_examples():
    for q in (3,5,7,11,13,17,19,23,29,31):
        F = []
        for a,b in product(range(q),repeat=2):
            F.append((frozenset(x*q+(a*x+b)%q for x in range(q)),1))
        F += [(frozenset(range(i*q,(i+1)*q)),1) for i in range(q)]
        assert discrepancy(F,q,q)==0
        # The affine plane gives threshold-scale equality with r=q+1.
        for u,v in combinations(range(q*q),2):
            x,y = divmod(u,q)
            t,z = divmod(v,q)
            if x==t:
                assert u in F[q*q+x][0] and v in F[q*q+x][0]
            else:
                a = (y-z)*pow(x-t,-1,q)%q
                b = (y-a*x)%q
                assert u in F[a*q+b][0] and v in F[a*q+b][0]
    print('ten affine plane examples')
    for r in range(1,6):
        g = s = 200*r
        # Each of the r laminar families contains two nested
        # unions of parts and the first pair inside the smallest part.
        F = []
        for j in range(r):
            F += [(range((j+2)*s),2),(range(s),j+3),(range(2),5)]
        assert discrepancy(F,g,s)>0
    print('five large structured examples')


def constants():
    # Use 2/pi > 7/11.
    assert Q(987,1000)**2 < Q(975,1000)
    assert Q(361,1000)**2 > Q(13,100)
    assert Q(7,11)*Q(987,1000)-Q(361,1000)>Q(26,100)
    assert 4*Q(125,48*200) < Q(53,1000)
    assert Q(5,48)+Q(1,40)<Q(13,100)
    assert Q(8,200)*Q(125,48) == Q(5,48)
    n = 0
    for t in range(2,1001):
        for k in range(t//2+1,t+1):
            assert 5*k*(k-1)>=t*t and 3*k*(k-1)>=2*t
            n += 1
    print('large-cell inequalities',n)


def rank_one():
    # Ordered 2 by 2 blocks over odd prime fields. The squared
    # entries may have rank one even when the entries do not.
    from itertools import permutations
    blocks = nonsplit = 0
    for p in (5,7,11,13,17,19):
        for a,b,c,d in permutations(range(p),4):
            x,y,z,t = [(a-c)%p,(a-d)%p,(b-c)%p,(b-d)%p]
            if ((x*t)**2-(y*z)**2)%p:
                continue
            blocks += 1
            r = z*pow(x,-1,p)%p
            assert (z-r*x)%p==0
            assert (t-r*y)%p==0 or (t+r*y)%p==0
            if (t-r*y)%p:
                nonsplit += 1
    assert blocks == nonsplit > 0
    # One common source, two targets, different ratios.
    p = 13
    parts = [(0,1),(2,5),(4,8)]
    ratios = []
    for A,B in combinations(parts,2):
        x,y,z,t = [(a-b)**2 % p for a,b in product(A,B)]
        assert (x*t-y*z)%p==0
        ratios.append(x*pow(z,-1,p)%p)
    assert ratios==[4,9,4]
    print('signed splittings, target ratios',blocks,ratios)


def forms():
    count = 0
    for q in (3,5,7,11,13):
        # Choose B(X,Y) = (X^2 - zY^2)^((q+1)/2) with z nonsquare.
        z = next(a for a in range(1,q) if pow(a,(q-1)//2,q)==q-1)
        for u,v in product(range(q),repeat=2):
            if (u,v)==(0,0):
                continue
            B = pow(u*u-z*v*v,(q+1)//2,q)
            assert B
            for t in range(q):
                assert (B+t*(u**q*v-u*v**q))%q==B
                count += 1
    print('nonzero evaluations of the varying forms',count)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    charges()
    cancellation()
    identity()
    complete_examples()
    constants()
    rank_one()
    forms()
