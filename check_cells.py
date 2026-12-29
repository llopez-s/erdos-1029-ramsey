"""Finite controls for cells.tex. Python 3.10+, standard library."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, gcd
from random import Random


def rank(rows):
    # Rational rank by integer elimination with primitive rows.
    basis = {}
    for row in rows:
        v = list(row)
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in basis:
                basis[i] = v
                break
            v = [basis[i][i]*x-v[i]*y for x,y in zip(v,basis[i])]
            d = gcd(*v)
            if d > 1:
                v = [x//d for x in v]
    return len(basis)


def path_cost(A,h,n):
    # In additive notation, h represents multiplication by a ratio.
    # Return the denominator of the probability of one prescribed colour.
    remaining = set(A)
    cost = 1
    for start in A:
        if (start-h)%n in A:
            continue
        x = start
        t = 0
        while x in A:
            remaining.remove(x)
            x = (x+h)%n
            t += 1
        cost *= factorial(t)
    return 0 if remaining else cost


def cost(A,n):
    ways = 1
    for h in range(1,n//2):
        ways *= path_cost(A,h,n)
    for a,b in combinations(A,2):
        if (a-b)%n == n//2:
            ways *= 2
    assert ways == 0 or ways >= 2**comb(len(A),2)
    return ways


def differences(sets):
    t = sum(map(len,sets))
    X = []
    offset = 0
    for A in sets:
        E = [tuple(int(i==j) for j in range(t)) for i in range(offset,offset+len(A))]
        X.append([tuple(x-y for x,y in zip(v,E[0])) for v in E])
        offset += len(A)
    return X


def trial(n,sets,directions):
    g = len(sets)
    t = sum(map(len,sets))
    if not all(cost(A,n) for A in sets):
        return None
    s = list(map(len,sets))
    X = differences(sets)
    R = []
    pairs = list(combinations(range(g),2))
    C = {}
    for i,j in pairs:
        if directions[i]==directions[j]:
            C[i,j] = s[i]*s[j]
            continue
        products = {}
        for (u,a),(v,b) in product(enumerate(sets[i]),enumerate(sets[j])):
            p = (a+b)%n
            if (p+n//2)%n in products:
                return None
            line = [x+y for x,y in zip(X[i][u],X[j][v])]
            if p in products:
                R.append([x-y for x,y in zip(line,products[p])])
            products[p] = line
        C[i,j] = len(products)
    r = rank(R)
    h = t-g-r
    H = [rank(R+x)-r for x in X]
    assert rank(R+sum(X,[]))-r == h
    Z = Z0 = 0
    conditional = [0]*g
    rough = all(n%l for l in range(3,min(t*t,n)+1,2))
    for i,j in pairs:
        c = C[i,j]
        z = 2*c-s[i]-s[j]
        assert z >= abs(s[i]-s[j])
        if s[i]==s[j] and s[i]>1:
            assert c>s[i]
        Z += z
        if c<2*min(s[i],s[j]):
            Z0 += z
        joint = rank(R+X[i]+X[j])-r
        for a,b in ((i,j),(j,i)):
            w = joint-H[b]
            conditional[b] += w
            assert c>=(1+w)*s[b]
            if rough:
                assert c>=s[a]+s[b]-1+w*(s[b]-1)
    assert all(v>=h-u for v,u in zip(conditional,H))
    B = sum(comb(a,2) for a in s)
    assert Z>=Z0+t*h-2*B
    assert 2*sum(C.values())==(g-1)*t+Z
    if rough:
        assert 2*(sum(C.values())+B)>=2*t*g-g*g+(t-g)*h-t
    return (rough, r>0, h, Z0)


def ranks():
    rng = Random(260391)
    total = rough = dependent = 0
    for n in (4,6,8,10,12,16,22,30,32,46,64,94):
        for _ in range(700):
            g = rng.randrange(2,7)
            sets = []
            for i in range(g):
                m = rng.randrange(1,min(5,n//2)+1)
                if rng.randrange(2):
                    A = [x for x in range(m)]
                else:
                    A = [0]+rng.sample(range(1,n),m-1)
                sets.append(A)
            ds = [rng.randrange(g) for i in sets]
            v = trial(n,sets,ds)
            if v is not None:
                total += 1
                rough += v[0]
                dependent += v[1]
    # Cosets of an odd prime group with one element deleted.
    for q in (3,5,7,11,13,17,19):
        A = list(range(2,2*q,2))
        w = trial(2*q,[A,A,A],[0,1,2])
        assert w is not None and w[-1]==6
        assert cost(A,2*q)==factorial(q-1)**((q-1)//2)
    print('rank tests, no small odd factor, positive relation rank',total,rough,dependent)


def orders():
    count = cycles = 0
    for n in (4,6,8,10):
        for m in range(1,min(n,5)+1):
            for part in combinations(range(n),m):
                if part[0]:
                    continue
                A = set(part)
                for h in range(1,n//2):
                    edges = [(x,(x+h)%n) for x in A if (x+h)%n in A]
                    good = sum(all(perm.index(u)<perm.index(v) for u,v in edges)
                               for perm in permutations(A))
                    w = path_cost(A,h,n)
                    assert (good*w==factorial(m)) if w else (good==0)
                    count += 1
                    cycles += w==0
    print('path probabilities, cycle obstructions',count,cycles)


def overlap():
    tests = progressions = 0
    for g in range(1,151):
        for t in range(g,2*g+1):
            d = t-g
            for a in range(1,t+1):
                u = max((a+1)//2,a-d)
                assert a*a*(3*g+t)<=t*t*(3*u+a)
                tests += 1
            for a in range(1,g+1):
                # Twice the displayed bound, using t' <= t-(g-a).
                assert (a-1)*(2*(t-g+a)-a) <= a*(2*t-g)
                progressions += 1
    for i in range(1,1000):
        b = Q(i,1000)
        # Compare (1+b)/2 with the positive root of 4x^2-x-3b.
        x = (1+b)/2
        y = 4*x*x-x-3*b
        assert y == (1-b)*(Q(1,2)-b)
    print('pair and progression overlap tests, branch comparisons',tests,progressions,999)


def anchors():
    # F_5[X]/(X^3 + X + 1). The field norm is the determinant
    # of multiplication, evaluated over the prime field.
    assert all((u**3+u+1)%5 for u in range(5))
    def norm(a,b,c):
        # Rows: (a,-c,-b), (b,a-c,-b-c), (c,b,a-c).
        return (a*((a-c)**2+(b+c)*b)+c*(b*(a-c)+(b+c)*c)
                -b*(b*b-c*(a-c)))%5
    F = list(product(range(5),repeat=3))
    assert sum(norm(*x)==0 for x in F)==1
    count = largest = 0
    for y in F[2:]:
        seen = {}
        for x in F:
            if x in (F[0],F[1],y):
                continue
            for scale in range(1,5):
                read = (scale,)+tuple((scale*norm(*(a-b for a,b in zip(x,z))))%5
                                      for z in (F[0],F[1],y))
                assert 0 not in read
                seen[read] = 1+seen.get(read,0)
                count += 1
        largest = max(largest,max(seen.values()))
    assert largest<=6
    print('four-anchor evaluations, largest fibre',count,largest)


def sieve():
    def truncate(n,m):
        return sum((-1)**j*comb(n,j) for j in range(m+1))
    trials = 0
    for limits in ((0,0,0),(0,2,4),(2,4,6),(4,6,8)):
        for ns in product(range(14),repeat=3):
            U = [truncate(n,m) for n,m in zip(ns,limits)]
            B = [comb(n,m+1) for n,m in zip(ns,limits)]
            lhs = U[0]*U[1]*U[2]-sum(B[i]*U[(i+1)%3]*U[(i+2)%3] for i in range(3))
            assert lhs <= int(not any(ns)) <= U[0]*U[1]*U[2]
            trials += 1
    print('sieve comparisons',trials)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    ranks()
    orders()
    overlap()
    anchors()
    sieve()
