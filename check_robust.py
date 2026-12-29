"""Exact finite controls for robust.tex. Standard library, Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def constants():
    # Normalise the total B to 1. In the upper bound use H >= 1.
    Y = Q(24,8192)
    assert Y <= Q(3,1000)
    assert 2+4*Y <= Q(2012,1000) < 4
    assert Q(1,2)+2+2*Y < 8
    # sqrt(2.012 + 4 d) <= 2 + 2 d by coefficient comparison.
    square_difference = (4-Q(2012,1000),2*2*2-4,2**2)
    assert all(t>=0 for t in square_difference)
    assert Q(114,8192-114) < Q(15,1000)
    assert Q(3,2)/(1-Q(5,32)) < 2
    assert Q(4084,32000)+Q(12,100) < Q(1,4)
    assert Q(123,1000)**2 > Q(15,1000)
    assert Q(7,11)-Q(123,1000) > Q(1,2)  # 2/pi > 7/11
    assert 8192*32*2 == 2**19
    print('energy margin',Q(1,4)-Q(4084,32000)-Q(12,100))


def centre(A):
    # Return s^2 times P A P as an integer matrix.
    s = len(A)
    row = list(map(sum,A))
    col = list(map(sum,zip(*A)))
    return [[s*s*t-s*(row[u]+col[v])+sum(row)
             for v,t in enumerate(line)] for u,line in enumerate(A)]


def bilinear(A,f,h):
    return sum(x*f[u]*h[v] for u,line in enumerate(A)
               for v,x in enumerate(line))


def sparse_and_signs():
    rng = Random(12267)
    count = 0
    for s in range(4,21):
        for d in range(1,(s-1)//3+1):
            for _ in range(10):
                # Holes have degree exactly d on both sides.
                a,b = list(range(s)),list(range(s))
                rng.shuffle(a)
                rng.shuffle(b)
                holes = {(a[i],b[(i+j)%s]) for i in range(s) for j in range(d)}
                E = [[rng.randrange(-9,10) if (u,v) in holes else 0
                      for v in range(s)] for u in range(s)]
                R = centre(E)
                norm = sum(abs(i) for line in E for i in line)
                assert sum(abs(R[i][j]) for i,j in holes)>=s*(s-3*d)*norm
                assert sum(abs(i) for line in R for i in line)<=4*s*s*norm
                # Assignment of either part to one of four indices.
                c1,c2 = [[rng.randrange(4) for i in range(s)] for j in range(2)]
                lhs = sum(R[i][j] for i,j in product(range(s),repeat=2)
                          if c1[i]==c2[j])
                rhs = sum(bilinear(R,[e[u] for u in c1],[e[v] for v in c2])
                          for e in product((-1,1),repeat=4))
                assert 16*lhs==rhs
                count += 1
    print('sparse and sign tests',count)


def max_tests():
    rng = Random(261226)
    tests = 0
    for s in (2,3,4):
        pairs = list(product(range(s),repeat=2))
        signs = list(product((-1,1),repeat=s))
        for dim in (1,2,3):
            for _ in range(10):
                # All matrices lie in the same span of dimension <= dim.
                basis = [centre([[rng.randrange(-2,3) for v in range(s)]
                                 for u in range(s)]) for j in range(dim)]
                a,b = [[rng.randrange(1,9) for j in range(s)] for i in range(2)]
                entries, cuts = [], []
                for i in range(7):
                    c = [rng.randrange(-4,5) for j in range(dim)]
                    M = [[sum(d*A[u][v] for d,A in zip(c,basis))
                          for v in range(s)] for u in range(s)]
                    entries.append([Q(abs(M[u][v]),a[u]+b[v]) for u,v in pairs])
                    cuts.append([abs(bilinear(M,f,h))
                                 for f,h in product(signs,repeat=2)])
                for L in (entries,cuts):
                    assert sum(map(max,L)) <= dim*max(map(sum,zip(*L)))
                    tests += 1
    print('two maximum bounds',tests)


def aggregates():
    tests = 0
    for n in range(5,12):
        # Each k-subset is one place. Weight = sum of label weights.
        z = [1+i*i for i in range(n)]
        for k in range(2,n//2+1):
            M = [[0]*n for u in z]
            for S in combinations(range(n),k):
                w = sum(z[i] for i in S)
                for u,v in product(S,repeat=2):
                    M[u][v] += w
            # Reconstruct 2A_u from three labels.
            a = [M[i][(i+1)%n]+M[i][(i+2)%n]-M[(i+1)%n][(i+2)%n]
                 for i in range(n)]
            assert all(2*M[i][j]==a[i]+a[j] for i,j in combinations(range(n),2))
            assert all((n-2)*(M[i][i]-a[i])>=sum(a) for i in range(n))
            for i,j in combinations(range(n),2):
                f = [int(u==i)-int(u==j) for u in range(n)]
                assert bilinear(M,f,f)==M[i][i]+M[j][j]-a[i]-a[j]
                tests += 1
    print('aggregate contrast identities',tests)


def minors():
    s = 4
    pos = [(i,j) for i,j in product(range(s),repeat=2) if i!=j]
    # Rectangles over F_3 with holes on a perfect matching.
    # Bit 0 means 1 and bit 1 means -1. Every three rows
    # have a common column. Full rank-one completion by enumeration.
    complete = {tuple((x[i]+x[s+j])%2 for i,j in pos)
                for x in product(range(2),repeat=2*s)}
    rectangles = []
    for i,j in combinations(range(s),2):
        a,b = sorted(set(range(s))-{i,j})
        rectangles.append([pos.index((u,v)) for u in (i,j) for v in (a,b)])
    count = 0
    for bits in product(range(2),repeat=len(pos)):
        valid = all(sum(bits[k] for k in q)%2==0 for q in rectangles)
        assert valid == (bits in complete)
        count += valid
    # At s=3 the same mask has no complete 2 by 2 square.
    # Exactly one negative entry contradicts rank one around the six-cycle.
    assert all(sum((x[i]+x[3+j])%2 for i,j in product(range(3),repeat=2)
                   if i!=j)%2==0 for x in product(range(2),repeat=6))
    print('completion tests, completions, small obstruction',2**len(pos),count,1)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    constants()
    sparse_and_signs()
    max_tests()
    aggregates()
    minors()
