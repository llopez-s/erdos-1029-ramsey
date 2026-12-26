"""Small exact checks for symplectic.tex, using only the standard library."""
from collections import Counter
from itertools import combinations, product
from math import comb
from random import Random


def vectors(p, d):
    return list(product(range(p), repeat=d))


def form(x, y, p):
    return sum(x[i]*y[i+1] - x[i+1]*y[i]
               for i in range(0, len(x), 2)) % p


def add(x, y, p):
    return tuple((a+b) % p for a, b in zip(x, y))


def scale(a, x, p):
    return tuple(a*b % p for b in x)


def action(x, basis, p):
    return tuple(sum(a*b for a, b in zip(x, row)) % p for row in zip(*basis))


def gram(xs, p):
    return tuple(form(x, y, p) for x, y in combinations(xs, 2))


def projected_checks(rng):
    tests = lines_checked = 0
    for p, dim in [(3, 4), (5, 2), (7, 2)]:
        space = vectors(p, dim)
        zero = space[0]
        for it in range(80):
            groups = [rng.sample(space, rng.randint(2, 5))
                      for _ in range(rng.randint(1, 3))]
            if it == 0:
                u, v = space[1], space[p]
                groups = [[zero, u, v, add(u, v, p)], [zero, u]]
            d = sum(len(A)-1 for A in groups)
            diffs = {add(x, scale(-1, y, p), p)
                     for A in groups for x, y in combinations(A, 2)}
            lines = {frozenset(scale(a, x, p) for a in range(p))
                     for x in diffs}
            planes = {frozenset(add(x, y, p) for x in W for y in U)
                      for W, U in combinations(lines, 2)}

            def loss(W):
                return sum(sum(any(add(x, scale(-1, y, p), p) in W
                                   for y in A[:i]) for i, x in enumerate(A))
                           for A in groups)

            losses = [loss(W) for W in lines]
            for a, b in combinations(losses, 2):
                assert d <= (1+d-a)*(1+d-b)-1
                lines_checked += 1
            b2 = max(losses + [loss(W) for W in planes])
            total = 0
            counts = Counter()
            for y in space:
                b = sum(len(A) - len({form(x, y, p) for x in A}) for A in groups)
                perp = [x for x in diffs if form(x, y, p) == 0]
                W = {zero}
                for x in perp:
                    if x not in W:
                        W = {add(z, scale(a, x, p), p) for z in W for a in range(p)}
                assert b == loss(W)
                counts[len(W)] += 2**b
                total += 2**b
            assert p*counts[p] <= len(space)*sum(2**b for b in losses)
            assert p**2*counts[p**2] <= len(space)*(4*d*d)**2*2**b2
            assert total*p**3 <= len(space)*(
                p**3 + p*p*sum(2**b for b in losses)
                + p*(4*d*d)**2*2**b2 + (4*d*d)**3*2**d)
            tests += 1
    print("projection tests and two-line comparisons", tests, lines_checked)


def orbit_checks():
    p = 3
    space = vectors(p, 2)
    bases = [B for B in product(space, repeat=2) if form(*B, p) == 1]
    assert len(bases) == (p*p-1)*p
    count = near = 0
    for l in (3, 4):
        fibres = {}
        for xs in product(space, repeat=l):
            key = gram(xs, p)
            if any(key):
                fibres.setdefault(key, set()).add(xs)
        for key, group in fibres.items():
            xs = next(iter(group))
            orbit = {tuple(action(x, B, p) for x in xs) for B in bases}
            assert len(orbit) == len(bases) and orbit == group
            count += 1
        first = tuple(space[i] for i in (1, 3, 4, 5)[:l])
        target = gram(first, p)
        m = comb(l, 2)
        for ys in product(space, repeat=l):
            graph = gram(ys, p)
            z = sum(x == y for x, y in zip(target, graph))
            hits = [i for i in range(m) if target[i] == graph[i]]
            # Expansion in retained edges, multiplied by 3^m.
            assert sum(3**(m-j) * len(list(combinations(hits, j)))
                       for j in range(z+1)) == 4**z*3**(m-z)
            if z == m-1:
                near += 1
            if z == m:
                assert ys in fibres[target]
    print("spanning fibres and near agreements", count, near)


def arrangement_checks(rng):
    tests = 0
    for p in (3, 5, 7):
        tail = vectors(p, 2)
        w = (0, 1, 0, 0)
        for _ in range(500):
            u, h, z, zz = rng.choices(tail, k=4)
            a, aa, b, bb = rng.choices(range(p), k=4)
            x, xx, y, yy = (1, a)+u, (1, aa)+h, (0, b)+z, (0, bb)+zz
            pair = (x, add(x, w, p))
            second = (xx, add(xx, w, p))
            assert form(*pair, p) == 1
            assert form(y, yy, p) == form(z, zz, p)
            assert {form(v, y, p) for v in pair} == {(form(u, z, p)+b) % p}
            marks = {form(v, t, p) for v in pair for t in second}
            base = form(x, xx, p)
            assert marks == {(base+c) % p for c in (-1, 0, 1)}
            overlaps = {c for c in range(p) if marks & {(c+j) % p for j in (-1, 0, 1)}}
            assert overlaps == {(base+c) % p for c in range(-2, 3)}
            tests += 1
    print("marked pairs and singleton tests", tests)


def averaging_check(rng):
    p = 3
    space = vectors(p, 4)
    one = [(x, y) for x in space for y in space if form(x, y, p) == 1]
    colours = [{pair: rng.randrange(2) for pair in one} for _ in range(4)]
    w = (0, 1, 0, 0)
    witnesses = []
    for _ in range(2):
        xs = rng.sample([x for x in space if x[0] == 1], len(colours))
        witnesses.append([(x, add(x, w, p)) for x in xs])
    hist = [Counter(), Counter()]
    seen = Counter()
    for x, y in one:
        perp = [u for u in space if not form(x, u, p) and not form(y, u, p)]
        assert len(perp) == p**2
        for u, v in product(perp, repeat=2):
            if form(u, v, p) != 1:
                continue
            B = (x, y, u, v)
            for c, pairs in enumerate(witnesses):
                images = [(action(a, B, p), action(b, B, p)) for a, b in pairs]
                hist[c][sum(C[edge] == c for C, edge in zip(colours, images))] += 1
                seen[c, images[0]] += 1
    order = (p**4-1)*p**3*(p**2-1)*p
    assert len(seen) == 2*len(one) and set(seen.values()) == {order//len(one)}
    numerators = []
    for c, h in enumerate(hist):
        assert sum(h.values()) == order
        numerator = sum(i*val for i, val in h.items())
        numerators.append(numerator)
        assert numerator*len(one) == order*sum(
            sum(v == c for v in C.values()) for C in colours)
    assert sum(numerators) == order*len(colours)
    assert max(max(h) for h in hist) >= len(colours)//2
    print("group order, ordered pairs and combined colour sum", order, len(one), sum(numerators))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    random_source = Random(1029027)
    projected_checks(random_source)
    orbit_checks()
    arrangement_checks(random_source)
    averaging_check(random_source)
