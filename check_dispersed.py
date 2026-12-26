"""Exact finite tests for dispersed.tex. Run python -I -B check_dispersed.py.

The finite examples and the small incidence systems do not prove the
asymptotic statement. Python 3.10+ and its standard library suffice.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb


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

    def table(self):
        return [[self.norm[self.sub(x, y)] for y in range(self.U)] for x in range(self.U)]


def gram_and_moment():
    field = Field(3, 3)
    q = field.U
    norm = field.table()
    # In this field every nonzero signed table is, up to global reversal,
    # the quadratic character with either sign at zero.
    for sign in (-1, 1):
        col = [sign, 1, -1]
        rows = [[col[t] for t in row] for row in norm]
        assert all(sum(row) == sign for row in rows)
        for i, a in enumerate(rows):
            for j, b in enumerate(rows):
                assert sum(x*y for x, y in zip(a, b)) == (q if i == j else -1)
    print("Signed Gram identities:", 2*q*q)

    def loss(parts):
        total = 0
        for a, b in combinations(parts, 2):
            data = [norm[x][y] for x in a for y in b]
            total += len(data) - len(set(data))
        return total

    def row_charge(x, previous, done, T):
        z, tests = 0, []
        for target in done:
            old = {norm[v][y] for v in previous for y in target}
            classes = defaultdict(list)
            for y in target:
                if norm[x][y] in old:
                    z += 1
                    tests.append((y,))
                else:
                    classes[norm[x][y]].append(y)
            for c in classes.values():
                z += len(c)-1
                tests.extend(tuple(c[i:i+2]) for i in range(0, len(c)-1, 2))
        used, chosen = set(), 0
        for test in tests:
            assert len(test) == len(set(test))
            if used.isdisjoint(test):
                used.update(test)
                chosen += 1
        assert 2*len(tests) >= z and 4*T*chosen >= z
        return z

    # An affine change normalises the first two positions to 0 and 1
    # without changing any equality pattern. Enforce multiplicity at most two.
    hist = Counter()
    for a, b in permutations(range(q), 2):
        for c in range(q):
            parts = [(0, 1), (a, b), (c,)]
            if max(Counter([0, 1, a, b, c]).values()) > 2:
                continue
            charged = sum(row_charge(x, part[:h], parts[:i], 2)
                          for i, part in enumerate(parts) for h, x in enumerate(part))
            assert charged == loss(parts)
            hist[charged] += 1
    denominator = q*q*(q-1)
    moment = Fraction(sum(n*4**z for z, n in hist.items()), denominator)
    print("Normalised 2+2+1:", sum(hist.values()), "of", denominator,
          "losses", sorted(hist.items()), "truncated second moment", moment)


def disjoint_equations():
    # Retain two disjoint tests in degree five, the first nontrivial
    # odd prime degree where the cap allows this many.
    f = Field(7, 5)
    tab = [[f.norm[f.sub(x, y)] for x in range(f.U)] for y in (0, 1, 7, 8, 49, 50)]
    cases, maxima = [0]*3, [0]*3
    for a, b in combinations(range(6), 2):
        sizes = Counter(zip(tab[a], tab[b]))
        cases[0] += 1
        maxima[0] = max(maxima[0], max(sizes.values()))
        rest = sorted(set(range(6)) - {a, b})
        eq = [x for x in range(f.U) if tab[a][x] == tab[b][x]]
        for c in rest:
            sizes = Counter(tab[c][x] for x in eq)
            cases[1] += 1
            maxima[1] = max(maxima[1], max(sizes.values(), default=0))
        for c, d in combinations(rest, 2):
            if (a, b) < (c, d):
                cases[2] += 1
                num = sum(tab[c][x] == tab[d][x] for x in eq)
                maxima[2] = max(maxima[2], num)
    assert cases == [15, 60, 45]
    bound = f.r**2*f.p**(f.r-2)
    assert max(maxima) <= bound < f.U
    print("Pairs of disjoint tests:", cases, "maxima", maxima, "bound", bound)

def forest_cases():
    tested, full = 0, 0
    for n in range(2, 7):
        edges = list(combinations(range(n), 2))
        for mask in range(1, 1 << len(edges)):
            vertices = set()
            lab = list(range(n))
            f, t = 0, mask.bit_count()
            for h, (a, b) in enumerate(edges):
                if mask >> h & 1:
                    vertices.update([a, b])
                    if lab[a] != lab[b]:
                        x, y = lab[a], lab[b]
                        lab = [x if v == y else v for v in lab]
                        f += 1
            assert len(vertices) <= 2*f and t <= comb(f+1, 2)
            assert t == 1 or f >= 2
            full += len(vertices) == 2*f
            tested += 1
    print("Nonempty forests and graphs:", tested, "sharp active counts", full)


def rounding():
    # c is the size of one new class, a the local dimension.
    seen, sharp = 0, 0
    for r in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        for size in range(1, r):
            # Each mask records cuts between successive positions of a
            # class partition. Only the small instances need enumeration.
            if size > 9:
                for a in range(1, r):
                    assert abs(r-a*size) >= 1
                continue
            for old in range(size+1):
                rest = size-old
                for mask in range(1 << max(rest-1, 0)):
                    cuts = [0] + [i for i in range(1, rest) if mask >> (i-1) & 1]
                    if rest:
                        cuts.append(rest)
                    classes = [y-x for x, y in zip(cuts, cuts[1:])]
                    for a in range(1, r):
                        scores = [-a]*old + [r-a*c for c in classes]
                        absolute = sum(abs(v) for v in scores)
                        assert absolute >= len(scores) >= 1
                        assert sum(scores) == r*len(classes) - a*size
                        seen += 1
                        sharp += absolute == 1
    # Degree four with class size two and dimension two shows why
    # the prime-degree hypothesis matters for intermediate dimensions.
    assert 4-2*2 == 0
    print("Intermediate dimensions:", seen, "at minimum", sharp)


def group_obstruction():
    f = Field(7, 3)
    table = f.table()
    conj = [f.power(x, 7) for x in range(f.U)]
    assert all(conj[conj[conj[x]]] == x for x in range(f.U))
    orbits = sorted({tuple(sorted({x, conj[x], conj[conj[x]]}))
                     for x in range(f.U) if conj[x] != x})
    regular = compatible = 0
    for A, B in combinations(orbits, 2):
        data = [[table[x][y] for y in B] for x in A]
        assert all(sorted(row) == sorted(data[0]) for row in data)
        if len(set(data[0])) != 3:
            continue
        assert all(len(set(col)) == 3 for col in zip(*data))
        regular += 1
        compatible += len({min(t, 7-t) for t in data[0]}) == 3
    assert compatible > 0
    # A two-element subgroup would have a nonidentity involution.
    # Enumerate x -> a*x^(p^v) - c with N(a)=1. Check the square on
    # the affine basis 0, 1, t, t^2, which determines these affine maps.
    powers = [list(range(f.U)), conj, [conj[x] for x in conj]]
    tested = squares = 0
    for a in range(f.U):
        if f.norm[a] != 1:
            continue
        mult = [f.mul(a, x) for x in range(f.U)]
        for frob in powers:
            for c in range(f.U):
                def act(x):
                    return f.sub(mult[frob[x]], c)
                tested += 1
                if all(act(act(x)) == x for x in (0, 1, 7, 49)):
                    squares += 1
                    assert all(act(x) == x for x in range(f.U))
    assert squares == 1 and tested == 3*f.U*(f.U-1)//6
    print("Semilinear maps:", tested, "squaring to the identity", squares)
    print("Size-three Frobenius orbits:", len(orbits), "regular pairs", regular,
          "compatible regular pairs", compatible)


def order_identities():
    # Exhaust all priority orders for three heterogeneous systems of
    # artificial nonincreasing local dimensions. Test (av) separately
    # from any geometric realisation of those dimensions.
    counts = 0
    for r, sizes in [(3, [1, 2, 3]), (5, [3, 1, 3, 2]), (7, [1, 1, 4, 2, 5])]:
        total = sum(sizes)
        for weights in product((0, 1, 2, r), repeat=len(sizes)):
            p, sum_z = 0, 0
            drops = [0]*len(sizes)
            orders = 0
            for order in permutations(range(len(sizes)+1)):
                orders += 1
                earlier = order[:order.index(len(sizes))]
                a = max(r-sum(weights[j] for j in earlier), 0)
                p += a < r
                for j, w in enumerate(weights):
                    b = a if j in earlier else max(0, a-w)
                    sum_z += a-b
                    drops[j] += b < r
            assert sum_z <= r*orders and max(drops) <= 2*p
            assert sum(Fraction(sz*d, total) for sz, d in zip(sizes, drops)) <= 2*p
            counts += 1
    print("Priority systems:", counts)


def detection_regressions():
    """Local anchor examples from the adversarial reviews of Section 9."""
    def check(field, source, anchor, partners, h, expected):
        p = field.p
        targets = [(anchor, b) for b in partners]
        for a, b in combinations([source, *targets], 2):
            values = {field.norm[field.sub(x, y)] for x in a for y in b}
            assert all(t == 0 or (-t) % p not in values for t in values)
        # In row zero the partner is the other position of the target.
        # Row one, when present, reads the old value at the same anchor.
        for x in source:
            assert field.norm[field.sub(x, anchor)] == field.norm[field.sub(source[0], anchor)]
        for b in partners:
            val = field.norm[field.sub(source[0], b)]
            assert val == field.norm[field.sub(source[0], anchor)]
            if len(source) > 1:
                assert field.norm[field.sub(source[1], b)] != val
        assert h <= len(partners) < 2*h
        # The deterministic representative of anchor may be used for any
        # target. The partner sample is over ALL positions, independently.
        w = 2*len(partners)
        hits = [0]*len(source)
        for mask in range(1 << w):
            weight = (h-1)**(w-mask.bit_count())
            for i in range(len(source)):
                if any(mask >> (2*j+1-i) & 1 for j in range(len(partners))):
                    hits[i] += weight
        assert all(Fraction(hit, h**w) == expected for hit in hits)
        assert expected == 1-Fraction(h-1, h)**len(partners)
        print("Partner sampling:", p, field.r, "masks", 1 << w, "detection", expected)

    check(Field(5, 3, (1, 1, 0)), (0,), 1, (3+4*5+4*25, 1+5), 2, Fraction(3, 4))
    check(Field(7, 5, (3, 1, 0, 0, 0)), (1, 19), 0,
          (9, 22, 30, 71, 112, 497), 4, Fraction(3367, 4096))


def few_parts():
    # A shared coordinate on a subset of the parts uses every pair there.
    # Enumerate all families on five parts with those pairs disjoint,
    # ignoring private coordinates (they only add one per selected label).
    g = 5
    blocks = []
    for h in range(2, g+1):
        for chosen in combinations(range(g), h):
            blocks.append((h, set(combinations(chosen, 2))))

    def pack(start, used, degrees):
        yield degrees
        for i in range(start, len(blocks)):
            h, pairs = blocks[i]
            if used.isdisjoint(pairs):
                yield from pack(i+1, used | pairs, degrees + [h])

    systems = 0
    for degrees in pack(0, set(), []):
        assert sum(d*(d-1) for d in degrees) <= g*(g-1)
        ranked = sorted(degrees, reverse=True)
        for h in range(1, g+1):
            assert h*sum(d for d in ranked if d > h) <= g*g
        for l in range(1, len(ranked)+1):
            assert (sum(ranked[:l])-l)**2 <= l*g*g
        systems += 1
    # The harmonic sum over the moderate increments is bounded by
    # twice the harmonic series of all individual positions.
    orders = 0
    for n in range(1, 7):
        for sizes in product(range(1, 7), repeat=n):
            t, v, early, jumps = 2, 0, 0, 0
            for s in sizes:
                if s > max(t, v):
                    jumps += 1
                    assert v+s > t*2**(jumps-1)
                elif v < t:
                    early += s
                else:
                    # For i=v+1,...,v+s, 1/i >= 1/(2v).
                    assert v+s <= 2*v
                v += s
            assert early <= 2*t
            orders += 1
    for h in (1, 2, 4, 8, 16, 32, 64):
        assert Fraction(h-1, h)**h < Fraction(3, 8)
    print("Pairwise intersection systems:", systems, "arrival orders", orders)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep the checks")
    forest_cases()
    gram_and_moment()
    disjoint_equations()
    order_identities()
    rounding()
    group_obstruction()
    few_parts()
    detection_regressions()
    print("All checks passed.")
