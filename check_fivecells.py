"""Finite checks for fivecells.tex, Python 3.10+ and standard library.

The mock tables use a power-of-two cyclic group in exponent notation,
with arbitrary cell-pair offsets. They test the algebra and counting
arguments, not the four-anchor geometry or the asymptotic sampling.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def constants():
    dims = pairs = 0
    for d,lam in [(3,Q(4,3)),(4,Q(7,6)),(5,Q(16,15))]:
        for p,z,first in product(range(4),range(166),(0,1)):
            m = max(z,int(first or p>0))
            h = d if p==0 else (3 if p==1 else 1)
            assert Q(4*m,h)>=Q(2*(p+z),3)
            assert Q(4*m,h)+Q(4*m,d)>=lam*(p+z)
            dims += 1
        for r in range(151,401):
            for q in range(1,r+1):
                for val in (8*r,2*r+4*q):
                    assert val*lam.denominator>=d*lam.numerator*(3*d+q)
                pairs += 1
    print("conditional dimensions",dims,"high rank pairs",pairs)
    for d,alpha,A,gamma,w in [(4,Q(22,25),Q(8,7),Q(4),Q(1,28)),
                               (5,Q(24,25),Q(16,15),Q(18,5),Q(4,75))]:
        def b(f):
            return Q(4,f)+Q(4*f-4,f*d)
        assert alpha*b(2*(d-1))>1
        assert Q(8,d)>b(d)>1/alpha
        h = (Q(8,d)-1/alpha-(Q(8,d)-b(d))/(alpha*b(d)))/4
        gap = (A-1/alpha)*h-3*w*w/gamma
        assert A>1/alpha and h>0 and gap>Q(1,10000)
        assert 4-Q(4,d)-gamma/2>=0
        assert b(d)-gamma/(2*d)>=A
        assert 8>=d*A and 16>=3*d*A
        assert 2*A+gamma<=8
        assert 8>=(d-1)*A and 16>=3*(d-1)*A
        assert 16>=2*d*A+gamma
        bad = []
        for u,v in product(range(1,d+1),repeat=2):
            loss = max(0,A*(u+v)-8)
            assert loss<=w*u*v*((u>=4)+(v>=4))
            if loss and u<=v:
                bad.append((u,v))
        print("directions",d,"h*",h,"margin",gap,"exceptions",bad)


class Space:
    """Rational elimination with sparse normal forms."""
    def __init__(self,other=None):
        self.basis = {} if other is None else other.basis.copy()

    def reduce(self,seq):
        row = Counter()
        for x,a in seq:
            row[x] += a
        for i in sorted(self.basis):
            a = row[i]
            if a:
                for x,b in self.basis[i]:
                    row[x] -= a*b
        return tuple(sorted((x,a) for x,a in row.items() if a))

    def insert(self,seq):
        row = self.reduce(seq)
        if row:
            i,a = row[0]
            self.basis[i] = tuple((x,Q(b,a)) for x,b in row)
        return int(bool(row))

    def add_part(self,part):
        return sum(self.insert([(x,1)]) for x in part)

    def partition(self,part):
        groups = defaultdict(list)
        for x in part:
            groups[self.reduce([(x,1)])].append(x)
        return list(groups.values())


def components(X,Y,values):
    groups = []
    for x in X:
        hit = {values[x,y] for y in Y}-{None}
        merged = [x]
        keep = []
        for positions,S in groups:
            if hit & S:
                merged.extend(positions)
                hit |= S
            else:
                keep.append((positions,S))
        groups = keep+[(merged,hit)]
    return [P for P,S in groups]


def trials():
    rng = Random(102926)
    counts = Counter()
    for trial in range(900):
        d = rng.choice((3,4,5))
        n = 256
        g = rng.randint(2,5)
        cells = []
        direct = []
        scale = []
        for i in range(g):
            occupied = []
            for direction in rng.sample(range(11),rng.randint(1,d)):
                U = []
                for a in rng.sample(range(7),1 if trial%4==0 else rng.randint(1,3)):
                    U.append(len(scale))
                    direct.append(direction)
                    scale.append(a if trial%4 else 0)
                occupied.append(U)
            cells.append(sorted(occupied,key=len,reverse=True))
        parts = [sum(row,[]) for row in cells]
        sizes = list(map(len,parts))
        t = sum(sizes)
        space = Space()
        values = {}
        pairs = list(combinations(range(g),2))
        shifts = {(a,b):0 if trial%4==0 else rng.randint(0,12)
                  for a,b in product(range(11),repeat=2)}
        for i,j in pairs:
            first = {}
            for x,y in product(parts[i],parts[j]):
                a,b = direct[x],direct[y]
                if a==b:
                    values[x,y] = values[y,x] = None
                else:
                    z = (scale[x]+scale[y]+shifts[a,b])%n
                    values[x,y] = values[y,x] = z
                    if z in first:
                        u,v = first[z]
                        space.insert([(x,1),(y,1),(u,-1),(v,-1)])
                    first[z] = x,y
            assert not ({(v+n//2)%n for v in first} & set(first))
        H = t-len(space.basis)
        known = Space(space)
        D = [known.add_part(P) for P in parts]
        assert sum(D)==H
        groups = {}
        local = [space.partition(P) for P in parts]
        inc = {}
        bound = 0
        for j in range(g):
            near = Space(space)
            h = near.add_part(parts[j])
            bound += sizes[j]*(H-h)
            ordered = Space(near)
            for i in range(g):
                if i!=j:
                    groups[i,j] = near.partition(parts[i])
                    inc[i,j] = ordered.add_part(parts[i])
                    assert inc[i,j]<=min(D[i],len(groups[i,j]))
            assert sum(inc[i,j] for i in range(g) if i!=j)==H-h
        perimeter = C = 0
        for i,j in pairs:
            counts["tables"] += 1
            X,Y = parts[i],parts[j]
            def distinct(U,V):
                return Counter(values[x,y] for x,y in product(U,V))
            table = distinct(X,Y)
            c = table[None]+len(set(table)-{None})
            C += c
            assert d*(c+inc[i,j]*inc[j,i])>=inc[i,j]*len(Y)+inc[j,i]*len(X)
            q,r = {},{}
            for a,b in ((i,j),(j,i)):
                q[a] = components(parts[a],parts[b],values)
                r[a] = components(parts[a],cells[b][0],values)
                assert c>=len(r[a])*len(cells[b][0])
                # With target and all directions fixed, every full-target
                # component contributes one scale at the first cell it meets.
                # Compare to actual ranks after adding preceding cells.
                eq = Space()
                seen = {}
                for x,y in product(parts[a],parts[b]):
                    v = values[x,y]
                    if v is not None:
                        if v in seen:
                            eq.insert([(x,1),(seen[v],-1)])
                        seen[v] = x
                index = {x:l for l,U in enumerate(cells[a]) for x in U}
                assigned = Counter(min(index[x] for x in U) for U in r[a])
                z = [eq.add_part(U) for U in cells[a]]
                assert sum(z)==len(q[a])
                for l,f in enumerate(z):
                    assert f<=assigned[l]
                    counts["assignments"] += 1
            for kind,(S,T) in enumerate(((groups[i,j],groups[j,i]),(q[i],q[j]))):
                covered = set()
                for U,V in product(S,T):
                    hit = distinct(U,V)
                    nz = set(hit)-{None}
                    assert not (nz & covered)
                    covered |= nz
                    cost = len(nz)+hit[None]
                    u,v = len(U),len(V)
                    assert d*(cost+1)>=u+v
                    counts["rectangles"] += 1
                    if not kind:
                        perimeter += u+v
                        if cost==1 and nz:
                            assert U in local[i] and V in local[j]
                            assert len({direct[x] for x in U})==u
                            assert len({direct[y] for y in V})==v
                            counts["constant"] += 1
                            counts["wide"] += int(u+v>=8)
                assert covered==set(table)-{None}
        assert perimeter>=bound>=t*H-sum(s*s for s in sizes)
        assert d*(8*C+4*H*H)>=8*bound
    assert min(counts.values())>0 and counts["wide"]
    print("synthetic tables",dict(counts))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    constants()
    trials()
