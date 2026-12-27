"""Finite controls for ranklemma.tex. Python 3, standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod
from random import Random


def remainder(poly, divisor):
    while poly.bit_length() >= divisor.bit_length():
        poly ^= divisor << (poly.bit_length()-divisor.bit_length())
    return poly


def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            h = x.bit_length()
            if h not in pivots:
                pivots[h] = x
                break
            x ^= pivots[h]
    return len(pivots)


def all_binary_spaces(d):
    # Reduced echelon bases with ordered leading columns.
    yield ()
    for h in range(1,d+1):
        for cols in combinations(range(d),h):
            entries = [(i,j) for i,col in enumerate(cols)
                       for j in range(col) if j not in cols]
            for mask in range(1 << len(entries)):
                vectors = [1 << col for col in cols]
                for bit,(i,j) in enumerate(entries):
                    vectors[i] |= ((mask >> bit) & 1) << j
                yield tuple(vectors)


def cols(r, f):
    return [remainder(1 << j, f) for j in range(r)]


def score(xs, b, Z):
    n = len(xs)
    h = rank(Z)
    assert h == len(Z)
    return sum(h+2-rank(Z+(x,xs[(i+b)%n])) for i,x in enumerate(xs))


def check_planes():
    total = cnt = 0
    for r in (3,5,7,11,13,17,23,31):
        for f in range(4,1 << 7):
            if remainder(1+(1 << r),f):
                continue
            d = f.bit_length()-1
            X = cols(r,f)
            assert rank(X) == d and len(set(X)) == r
            cnt += 1
            for Z in all_binary_spaces(d):
                for b in range(1,1+r//2):
                    s = score(X,b,Z)
                    assert s*d <= 2*r*len(Z)
                    total += 1
    print('cyclic spaces, subspace and step comparisons', cnt,total)
    assert (cnt,total)==(21,297786)
    # Columns in F2^4, with a plane followed by two marker bits.
    X = [([1,2,3][j%3]) | ((j%2) << 2) | 8 for j in range(6)]
    images = [2,3,4,12]
    for j,x in enumerate(X):
        y = 0
        for i,col in enumerate(images):
            if (x >> i) & 1:
                y ^= col
        assert y == X[(j+1)%6]
    assert len(set(X)) == 6 and rank(X)==rank(images)==4
    assert score(X,3,(4,))==6 and score(X,3,(4,))*4 > 2*6
    print('linear six-cycle in dimension four checked')


def law(X):
    """Collapse all draws in the current span into one geometric wait."""
    d = rank(X)
    dist = {(): Fraction(1)}
    for size in range(d):
        new = Counter()
        for S,weight in dist.items():
            vs = [X[j] for j in S]
            ok = [j for j,x in enumerate(X) if rank(vs+[x])>size]
            for j in ok:
                new[tuple(sorted(S+(j,)))] += weight/len(ok)
        assert sum(new.values()) == 1
        dist = new
    return dist


def check_sampling():
    num = 0
    for r in (3,5,7,11):
        for f in range(4,1 << (r+1)):
            if remainder(1+(1 << r),f):
                continue
            X = cols(r,f)
            d = rank(X)
            dist = [(set(B),p) for B,p in law(X).items()]
            for L in range(2,r//2+1):
                for U in combinations(range(r),L):
                    mean = sum(p*max(0,len(B.intersection(U))-1)
                               for B,p in dist)
                    assert mean >= Fraction(L*(L-1),r*(r-1))
                    for a in range(2,min(r//L,d)+1):
                        assert mean >= Fraction(L*(L-1)*(2*a+5)*(2*a+10),150*r*r)
                        num += 1
    print('exact mean comparisons', num)


def scalar():
    cnt = 0
    for a in range(2,180):
        x = Fraction(2*a,5)
        N = (2*a+4)//5
        z = N-x
        S = sum((n+1)*(1-n/x) for n in range(N))
        assert S == (x+1)*(x+2)/6+z*(1-z)*(3*N+2-z)/(6*x)
        for m in range(2,120):
            for v in range(m):
                r = a*m+v
                assert (a-1)*(m-1) <= a*(m-1)-v
                assert (2*a+5)*(2*a+10)*(a*m-v)*(a*m-v-a) >= 2*r*r*a*a
                cnt += 1
    print('scalar parameter checks', cnt)


def det(M):
    A = [list(map(Fraction,row)) for row in M]
    sign = 1
    for j in range(len(A)):
        k = next((i for i in range(j,len(A)) if A[i][j]),None)
        if k is None:
            return 0
        if k != j:
            A[k],A[j] = A[j],A[k]
            sign *= -1
        for i in range(j+1,len(A)):
            c = A[i][j]/A[j][j]
            A[i] = [x-c*y for x,y in zip(A[i],A[j])]
    return sign*prod(row[j] for j,row in enumerate(A))


def check_det():
    rng = Random(260926)
    for rep in range(225):
        h = rng.randrange(1,7)
        s = rng.randrange(1,h+1)
        p = rng.choice([2,3,5,7])
        n = rng.randrange(1,5)
        extra = rep%3
        rows = [[p**(n+extra*int(i==0))*int(i==j) if i<s else int(i==j)
                 for j in range(h)]
                + [p**n*rng.choice([-1,1]) if i<j else int(i==j)
                   for j in range(s)]
                for i in range(h)]
        R = [row[:h] for row in rows[:s]]
        J = [row[h:] for row in rows[:s]]
        # Preserve the row span but change the generating rows.
        for _ in range(5*h):
            i = rng.randrange(h)
            j = rng.randrange(h)
            if i!=j:
                c = rng.choice([-2,-1,1,2])
                rows[i] = [x+c*y for x,y in zip(rows[i],rows[j])]
        A = [row[:h] for row in rows]
        block = rows+[[-x for x in row]+[0]*s for row in R]
        assert det(A)*det(J) == det(block) == p**(n*s+extra)
    print('block determinant tests',rep+1)


def field_examples():
    total = extras = 0
    for r in (5,7,11,13,17,19,23,31):
        def mul(x,y):
            t = 0
            while y:
                t ^= x*(y & 1)
                x <<= 1
                y >>= 1
            return remainder(t,f)

        def power(x,n):
            v = 1
            while n:
                if n & 1:
                    v = mul(v,x)
                x = mul(x,x)
                n >>= 1
            return v

        def inverse(x):
            assert x
            return power(x,(1 << r)-2)

        # Since r is prime it suffices to exclude degree-one factors
        # and test divisibility of X^(2^r) - X by f.
        for f in range((1 << r)+1,1 << (r+1),2):
            if f.bit_count()%2 and power(2,1 << r)==2:
                break
        else:
            raise AssertionError('no irreducible polynomial')

        def matrix_rank(rows):
            pivots = {}
            for row in rows:
                while any(row):
                    j = next(j for j,t in enumerate(row) if t)
                    if j not in pivots:
                        c = inverse(row[j])
                        pivots[j] = [mul(c,t) for t in row]
                        break
                    row = [a^mul(row[j],b) for a,b in zip(row,pivots[j])]
            return len(pivots)

        for m in range(2,r//2+1):
            a,v = divmod(r,m)
            q = a+int(v==m-1)
            h = q*(m-1)
            used = {0}
            rows = []
            for b in [m]*q+[2]*(r-a-h):
                inc = [0]+[1 << (len(rows)+i) for i in range(b-1)]
                u = next(w for w in range(1,1 << r)
                         if all(w^x not in used for x in inc))
                used.update(u^x for x in inc)
                anchors = [inverse(u^x) for x in inc]
                assert all(power(x,(1 << r)-1)==1 for x in anchors)
                for x in anchors[1:]:
                    beta = inverse(anchors[0])^inverse(x)
                    assert beta == 1 << len(rows)
                    rows.append([power(beta,1 << i) for i in range(r)])
            assert matrix_rank(rows) == len(rows) == r-a
            assert matrix_rank(rows[:h]) == h
            total += 1
            extras += q>a
    print('examples in binary extensions, with q>a',total,extras)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are active')
    check_planes()
    check_sampling()
    scalar()
    check_det()
    field_examples()
