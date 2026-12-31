"""Finite checks for projective.tex. Run python -I -B check_projective.py.
No asymptotic conclusion is inferred from these data.
"""
from collections import Counter
from fractions import Fraction
from math import prod
from itertools import product, permutations

class Field:
    """F_p[t] modulo a monic polynomial. Integers code coefficient vectors."""

    def __init__(self, p, r, modulus=None):
        self.p, self.r, self.U = p, r, p**r

        def irreducible(f):
            # For these small degrees, look for every possible monic divisor.
            for d in range(1, r//2+1):
                for a in product(range(p), repeat=d):
                    work = list(f) + [1]
                    for i in range(r, d-1, -1):
                        for j in range(d):
                            work[i-d+j] = (work[i-d+j] - work[i]*a[j]) % p
                    if not any(work[:d]):
                        return False
            return True

        if modulus is None:
            modulus = next(f for f in product(range(p), repeat=r) if f[0] and irreducible(f))
        assert len(modulus) == r and irreducible(modulus)
        self.f = modulus
        self.v = [tuple((x//(p**i)) % p for i in range(r)) for x in range(self.U)]
        self.norm = [self.power(x, (self.U-1)//(p-1)) for x in range(self.U)]
        assert self.norm[0] == 0
        assert Counter(self.norm[1:]) == {t: (self.U-1)//(p-1) for t in range(1, p)}

    def encode(self, v):
        return sum((c % self.p)*self.p**i for i, c in enumerate(v))

    def sub(self, x, y):
        return self.encode(a-b for a, b in zip(self.v[x], self.v[y]))

    def mul(self, x, y):
        w = [0]*(2*self.r-1)
        for i, a in enumerate(self.v[x]):
            for j, b in enumerate(self.v[y]):
                w[i+j] += a*b
        for i in range(len(w)-1, self.r-1, -1):
            t = w[i] % self.p
            if t:
                for j, b in enumerate(self.f):
                    w[i-self.r+j] -= t*b
        return self.encode(w[:self.r])

    def power(self, x, h):
        out = 1
        while h:
            if h & 1:
                out = self.mul(out, x)
            h //= 2
            if h:
                x = self.mul(x, x)
        return out



class Chart(Field):
    def __init__(self, p):
        super().__init__(p, 3)
        self.inf = self.U
        self.labels = [(x, s) for x in range(self.U+1) for s in range(1, p)]
        self.fr = [self.power(x, p) for x in range(self.U)] + [self.inf]

    def inv(self, x):
        assert x
        return self.power(x, self.U-2)

    def form(self, z, w):
        (x, a), (y, b) = z, w
        if x == self.inf:
            n = int(y != self.inf)
        elif y == self.inf:
            n = -1
        else:
            n = self.norm[self.sub(x, y)]
        return (a*b*n) % self.p

    def apply(self, g, z):
        x, t = z
        a, b, c, d = g
        if x == self.inf:
            v, w = a, c
        else:
            v = self.sub(self.mul(a, x), self.sub(0, b))
            w = self.sub(self.mul(c, x), self.sub(0, d))
        if w == 0:
            return (self.inf, t*self.norm[v] % self.p)
        return (self.mul(v, self.inv(w)), t*self.norm[w] % self.p)


def check_sl():
    # Use p=3 just for the group action, independent of the cubic-cover proof.
    f = Chart(3)
    q = f.U
    V = f.labels
    assert len(V) == 56
    triple = [(f.inf, 1), (0, 1), (1, 1)]
    pairs = Counter()
    seen = set()
    for a, b, c in product(range(q), repeat=3):
        bc = f.mul(b, c)
        if a:
            ds = [f.mul(f.inv(a), f.sub(1, f.sub(0, bc)))]
        elif f.sub(0, bc) == 1:
            ds = range(q)
        else:
            ds = ()
        for d in ds:
            assert f.sub(f.mul(a, d), bc) == 1
            X, Y, Z = (f.apply((a,b,c,d), z) for z in triple)
            assert [f.form(x,y) for x,y in permutations((X,Y,Z), 2)] == [
                f.form(x,y) for x,y in permutations(triple, 2)]
            pairs[X,Y] += 1
            assert (X,Y,Z) not in seen
            seen.add((X,Y,Z))
    assert len(seen) == q*(q*q-1)
    assert set(pairs.values()) == {(q-1)//(f.p-1)}
    assert set(pairs) == {(x,y) for x,y in product(V, repeat=2) if f.form(x,y) == 1}
    print('SL2 over F27, triple orbit, pair orbit, pair stabilizer', len(seen),len(pairs),next(iter(pairs.values())))


def collision(p):
    f = Chart(p)
    # Free scalars at infinity versus the affine section with scalar 1.
    for a in range(1,p):
        assert {f.form((f.inf, a), (x,1)) for x in range(f.U)} == {a}

    orbits = []
    for z in range(f.U):
        tri = (z, f.fr[z], f.fr[f.fr[z]])
        if z != min(tri) or z == f.fr[z]:
            continue
        orbits.append(tri)
        cycle = [f.form((tri[i],1), (tri[(i+1)%3],1)) for i in range(3)]
        assert len(set(cycle)) == 1 and cycle[0]
        for x in range(p):
            assert len({f.form((x,1), (u,1)) for u in tri}) == 1
    assert len(orbits) == (p**3-p)//3

    # In a degree-three cover h=X^3+aX, compare a split fibre
    # to an irreducible fibre. The three split points need not
    # form a directed cycle of a single signed reading.
    witness = None
    for a in range(1,p):
        image = [[x for x in range(p) if (x**3+a*x)%p == b] for b in range(p)]
        for b,T in enumerate(image):
            if len(T) != 3:
                continue
            cyc = [f.form((T[i],1), (T[(i+1)%3],1)) for i in range(3)]
            if len(set(cyc)) < 2:
                continue
            C = []
            for tri in orbits:
                z=tri[0]
                u=f.sub(f.power(z,3), f.sub(0,f.mul(a,z)))
                if u>=p:
                    continue
                assert not image[u]
                for zz in tri:
                    assert {f.form((y,1),(zz,1)) for y in T} == {(b-u)%p}
                    C.append(zz)
            if C:
                witness=(p,a,T,cyc,len(C))
                break
        if witness:
            break
    print('Frobenius cycles',len(orbits),'cubic-cover example (p,a,T,cycle,size)',witness)
    return witness


def overlapping_triples():
    # A finite configuration of the two kinds of classes in Section 8.
    # Choose alpha in F_(11^3) with minimal polynomial z^3-6z^2+5z-1.
    f = Chart(11)
    def is_root(z, c2, c1):
        a,b = f.power(z,3), f.mul(f.power(z,2),c2)
        return f.sub(f.sub(a,b), f.sub(1,f.mul(z,c1)))==0
    alpha = next(x for x in range(11,f.U) if is_root(x,6,5))
    beta = f.sub(1, f.mul(2,alpha))
    assert is_root(beta,2,10)
    Y = [(2,1),(5,10),(10,1),(8,2),(9,4)]
    A = [(alpha,1),(f.fr[alpha],1)]
    B = [(beta,1),(f.fr[beta],1)]
    def table(X,W):
        T = [[f.form(x,y) for y in W] for x in X]
        U = {v for row in T for v in row}
        assert not any((-v)%11 in U for v in U)
        return T
    assert table(Y,A)==[[j,j] for j in (4,1,9,4,4)]
    assert table(Y,B)==[[j,j] for j in (8,8,8,2,6)]
    assert table(A,B)==[[10,2],[5,10]]
    for X in (Y,A,B):
        for r in range(1,6):
            assert any(all(f.form(x,y)!=r for i,x in enumerate(order)
                           for y in order[:i]) for order in permutations(X))
    # With the first three Y positions chosen as the initial triple,
    # reading 4 towards A has two distinct companions, 8 towards B none.
    for X,v,n_lifts in ((A,4,2),(B,8,0)):
        T=table(Y,X)
        assert T[0]==[v,v] and sum(row[0]==v for row in T)==3
        assert len({T[1][0],T[2][0]}-{v})==n_lifts
    print('Overlapping cubic triples and both types of evaluations checked')


def complete_pair():
    # A single pair can have redundant rows under a map and its adjoint.
    f = Chart(5)
    X,Y=[(1,1),(4,1)],[(2,1),(3,4)]
    T=[[f.form(x,y) for y in Y] for x in X]
    assert T==[[4,3],[3,4]]
    # The extra scalar -1 forced on a triangle cannot be added here.
    assert f.form((1,4),Y[0])==(-T[0][0])%5
    print('A complete pair without the third part checked')


def reduced(v, basis, p):
    w = list(v)
    for i, row in basis:
        a = w[i]
        if a:
            w = [(x-a*y) % p for x,y in zip(w,row)]
    return tuple(w)


def span(rows, p):
    basis = []
    for v in rows:
        w = reduced(v, basis, p)
        if any(w):
            i = next(i for i,t in enumerate(w) if t)
            basis.append((i,tuple(t*pow(w[i],-1,p) % p for t in w)))
    return basis


def tensor(t, p):
    return tuple(prod(x for j,x in enumerate(t) if (mask>>j)&1)%p
                 for mask in range(8))


def gram(u, v, p):
    return sum((1 if mask.bit_count()%2 else -1)*u[mask]*v[7-mask]
               for mask in range(8)) % p


def check_pencils():
    total, cyclic, rich, tests = 0, 0, 0, 0
    mixed = 0
    for p in (5,7,11,13,17,19,23,29,31,37):
        previous = None
        for c,A in product(range(p),range(1,p)):
            B = (A-1-c)%p
            if not B:
                continue
            total += 1
            # Discriminant of X^3-tX^2+(t+c)X-A in descending powers of t.
            q3 = 2*c-4-4*A
            q2 = c*c-12*c+18*A
            q1 = -12*c*c+18*A*c
            q0 = -4*c**3-27*A*A
            d = q3*pow(2,-1,p) % p
            e = (q2-d*d)*pow(2,-1,p) % p
            is_square = (2*d*e-q1)%p == (e*e-q0)%p == 0
            assert is_square == (A==p-1 and B==1)
            a1,ai = A*pow(B,-1,p)%p, -A%p
            assert (len({-a1%p,-a1*ai%p,ai})==1) == is_square
            if is_square:
                cyclic += 1
                continue
            levels = [[] for _ in range(p)]
            for z in range(2,p):
                t = (z**3+c*z-A)*pow(z*z-z,-1,p) % p
                levels[t].append(z)
            split = [U for U in levels if len(U)==3]
            if len(split)<2:
                continue
            rich += 1
            roots = [t for U in split[:2] for t in permutations(U)]
            vectors = [tensor(t,p) for t in roots]
            assert len(span(vectors,p))==6
            pairing = [[gram(u,v,p) for v in vectors] for u in vectors]
            assert len(span(pairing,p))>=4
            if previous:
                cross = [[gram(u,v,p) for v in previous] for u in vectors]
                assert len(span(cross,p))>=4
                mixed += 1
            previous = vectors
            # Compare the direct products and the alternating tensor pairing.
            for z in split[0]:
                v = tensor((z,z,z),p)
                for t,u in zip(roots, vectors):
                    assert gram(u,v,p)==prod(x-z for x in t)%p
                    tests += 1
            # Three diagonal positions over one level give the same reading.
            # The normalised inhomogeneous scale is 1/(z^2-z).
            u= vectors[-1]
            readings = {gram(u,tensor((z,z,z),p),p)*pow(z*z-z,-1,p)%p
                        for z in split[0]}
            assert len(readings) == 1 and 0 not in readings
    assert cyclic == 10 and rich > 100 and mixed>100
    print('Pairings between different cubic pencils',mixed)
    print('Pencils, cyclic, two split levels, tensor tests',total,cyclic,rich,tests)


def check_flats():
    # A two-column analogue to keep the exhaustive pair count small.
    # Begin with many true orthogonalities that the full spaces cannot see.
    p, N, threshold = 5, 5, 10
    points = [tensor(t,p)[:4] for t in product(range(p),repeat=2)]
    def skew(u,v):
        return sum((1 if i<4 else -1)*(u[i]*v[i+1]-u[i+1]*v[i])
                   for i in range(0,8,2))%p
    entries=[points[(h+i)%25]+points[(2*h+j)%25]
             for h,i,j in product(range(8),range(N),range(N))]
    identity = [tuple(int(i==j) for j in range(8)) for i in range(8)]
    L = [identity[:] for _ in entries]
    def orthogonal(u,V):
        return all(not skew(u,v) for v in V)
    def refine(V):
        ids=[i for i,w in enumerate(entries)
             if orthogonal(w,V) and not all(orthogonal(u,V) for u in L[i])]
        if len(ids)<=threshold:
            return False
        # The true construction may intersect with the span of the witnesses.
        # Here intersect with the tested orthogonal complement itself.
        for i in ids:
            for v in V:
                row=next((x for x in L[i] if skew(x,v)),None)
                if row is None:
                    continue
                L[i].remove(row)
                L[i]=[tuple((a-b*skew(x,v)*pow(skew(row,v),-1,p))%p
                            for a,b in zip(x,row)) for x in L[i]]
            assert not any(reduced(entries[i],span(L[i],p),p))
        return True
    rounds=0
    while True:
        candidates=[[u] for u in set(entries)]
        candidates.extend(sorted(set(map(tuple,L))))
        if not any(refine(V) for V in candidates):
            break
        rounds+=1
    assert 0<rounds<=8*len(L)//(threshold+1)
    true,bad=0,0
    for i,u in enumerate(entries):
        for j,v in enumerate(entries):
            if not skew(u,v):
                true+=1
                if any(not orthogonal(x,L[j]) for x in L[i]):
                    bad+=1
    assert bad<=2*len(L)*threshold<true
    print('Subspace refinements, orthogonal pairs, exceptions',rounds,true,bad)


def check_exponents():
    r=Fraction
    # Verify both credits, including the case when both orientations
    # exchange roots at the same class.
    for a,b in product((0,1,2,3,4,6),repeat=2):
        if a+b>8:
            continue
        if not a or not b:
            assert 8-a-b>=2*(int(a==0)+int(b==0))
        payments = int(a==0)+int(b==0)+int(a==2 and b<=4)+int(b==2 and a<=4)
        assert 8-a-b>=2*payments
    for X,Y,P,Q in product(range(10),repeat=4):
        if P<X or Q<3*Y:
            continue
        UB=2*X*P+2*Y*Q
        N=min(X*Q//3,Y*P//2)
        assert 8*N<=UB
    eta = r(1,1000)
    for u,v in product((r(0),r(29,100)),(r(0),r(15,100))):
        assert 3*u*u + 2*u*v + v*v <= (1-2*eta)*(u+v/2)
    assert 3*r(29,100)+r(15,100)==r(102,100)
    assert r(1,2)+r(5,8)==r(9,8)
    assert r(1,2)+r(3,4)==r(9,8)+r(1,8)
    print('Charges, rectangle and threshold constants checked')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    check_sl()
    assert collision(11) == (11,1,[1,4,6],[6,3,4],12)
    overlapping_triples()
    complete_pair()
    check_pencils()
    check_flats()
    check_exponents()
