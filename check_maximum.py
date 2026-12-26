"""Small exact checks for maximum.tex. Standard library only."""
from collections import Counter
from itertools import combinations, product
from random import Random


def form(x, y, p):
    return sum(x[j]*y[j+1] - x[j+1]*y[j]
               for j in range(0, len(x), 2)) % p


def add(x, y, p, a=1):
    return tuple((u+a*v) % p for u, v in zip(x, y))


def span(vectors, p, n):
    S = {n*(0,)}
    basis = []
    for v in vectors:
        if v not in S:
            S = {add(w, v, p, a) for w in S for a in range(p)}
            basis.append(v)
    return S, basis


def perp(S, space, p):
    return {x for x in space if all(form(x, v, p) == 0 for v in S)}


def products(A, B, p):
    return sorted({form(v, w, p) for v in A for w in B})


def unpack(payload, count):
    width = (count-1).bit_length()
    if not width:
        return 0, payload
    assert len(payload) >= width
    value = int(payload[:width], 2)
    assert value < count
    return value, payload[width:]


def pack(value, count):
    width = (count-1).bit_length()
    assert 0 <= value < count
    return format(value, "0%db" % width) if width else ""


def decode(payload, p, n, reps, prior, basis, table, Wi):
    constraints = []
    for x in basis:
        a, payload = unpack(payload, len(table))
        constraints.append((x, table[a]))
    size, payload = unpack(payload, n+1)
    for _ in range(size):
        j, payload = unpack(payload, len(reps))
        t, payload = unpack(payload, len(prior))
        constraints.append((reps[j], form(prior[t], reps[j], p)))
    candidates = [u for u in sorted(Wi)
                  if all(form(u, x, p) == a for x, a in constraints)]
    index, rest = unpack(payload, len(candidates))
    assert not rest
    return candidates[index]


def check_encoding(rng):
    tests = recovered = freedom = old = fresh = 0
    for p, n in [(2, 6), (3, 4), (5, 4)]:
        space = list(product(range(p), repeat=n))
        units = [tuple(int(i == j) for j in range(n)) for i in range(n)]
        for rep in range(36):
            h = rep % (n//2+1)
            anchors = [units[:2*h:2] + [space[0]]]
            W, basis = span(anchors[0], p, n)
            ordinary = [rng.sample(space, rng.randint(2, 6)) for _ in range(6)]
            if h == n//2 and rep % 2:
                ordinary = [rng.sample(sorted(W), min(len(W), 4)) for _ in ordinary]
            parts = anchors+ordinary
            reps = [A[0] for A in parts]
            N = sum(len(products(A, B, p)) for A, B in combinations(parts, 2))
            total = 0
            for i, A in enumerate(parts[1:], 1):
                Wi, bi = span(basis+A, p, n)
                table = products(A, anchors[0], p)
                decoded = [reps[i]]
                for pos, v in enumerate(A[1:], 1):
                    witnesses = {}
                    for j, x in enumerate(reps):
                        if j == i:
                            continue
                        earlier = [t for t in range(pos)
                                   if form(A[t], x, p) == form(v, x, p)]
                        if earlier:
                            witnesses[j] = earlier[0]
                    _, U = span([reps[j] for j in witnesses], p, n)
                    indices = [(next(j for j in witnesses if reps[j] == x), x)
                               for x in U]
                    certificate = [(j, witnesses[j]) for j, _ in indices]
                    values = [table.index(form(v, x, p)) for x in basis]
                    equations = [(x, table[a]) for x, a in zip(basis, values)]
                    equations += [(reps[j], form(decoded[t], reps[j], p))
                                  for j, t in certificate]
                    fibre = sorted(y for y in Wi if all(form(y, x, p) == a
                                                         for x, a in equations))
                    payload = "".join(pack(a, len(table)) for a in values)
                    payload += pack(len(certificate), n+1)
                    payload += "".join(pack(j, len(reps))+pack(t, pos)
                                       for j, t in certificate)
                    payload += pack(fibre.index(v), len(fibre))
                    decoded.append(decode(payload, p, n, reps, decoded, basis, table, Wi))
                    B = W & perp(basis+U, space, p)
                    orth = perp(B, space, p)
                    assert len(fibre) <= len(B)*p**(len(bi)-len(basis))
                    assert all(reps[j] in orth for j in witnesses)
                    assert B <= orth and perp(orth, space, p) == B
                    assert len(orth)*len(B) == len(space)
                    assert len(B)**2 <= len(space)
                    b = len(span(B, p, n)[1])
                    assert len(orth)//len(B) == p**(n-2*b)
                    freedom += int(len(fibre) > 1)
                    total += len(parts)-1-len(witnesses)
                    old += len(witnesses)
                    recovered += 1
                assert decoded == A
            assert total <= 2*N
            fresh += total
            tests += 1
    print("configurations, decoded and nonsingleton fibres", tests, recovered, freedom)
    print("old and fresh products", old, fresh)


def spread_check():
    # Q = F_2^2, three occupied parts among four. All regular tuples.
    parts = range(4)
    labels = [(0, 1), (1, 0), (1, 1)]
    blocks = list(combinations(parts, 2))
    samples = []
    for I in combinations(parts, 3):
        for labels_here in product(labels, repeat=3):
            xs = dict(zip(I, labels_here))
            mask = sum(1 << (2*blocks.index((i, j))+form(xs[i], xs[j], 2))
                       for i, j in combinations(I, 2))
            samples.append((xs, mask))
    assert len(samples) == 108
    squares = Counter()
    draws = 1 << (2*len(blocks))
    positive = 0
    for bits in range(draws):
        counts = Counter()
        for xs, mask in samples:
            if bits & mask == mask:
                counts.update(xs.items())
        if counts:
            positive += 1
        for i in parts:
            terms = [counts[i, z] for z in labels]
            assert len(set(terms)) == 1
            squares[i] += sum(terms)**2
    for i in parts:
        masks = [mask for xs, mask in samples if i in xs]
        assert squares[i]*64 == draws*sum(1 << (u & v).bit_count()
                                           for u in masks for v in masks)
    print("colourings, successful draws and squared count", draws, positive, squares[0])


def profile_check():
    cases = 0
    # Denominators are cleared using K. The kink and maximiser are integral here.
    for K in (40, 100, 256):
        for ell in range(0, 2*K+1):
            weights = []
            for g in range(0, K+2*ell+1):
                fourH = min(K, K+2*ell-g)
                maxim = max(4*b-max(0, g-2*ell-K+4*b) for b in range(K//4+1))
                assert maxim <= fourH
                assert fourH-maxim <= 3
                weights.append(g*fourH)
                cases += 1
            at = max(range(len(weights)), key=weights.__getitem__)
            assert at == max(K//2+ell, 2*ell)
            assert weights.count(weights[at]) == 1
            assert weights[at] == ((K+2*ell)**2//4 if 2*ell <= K else 2*ell*K)
    print("profile checks", cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    check_encoding(Random(1029028))
    spread_check()
    profile_check()
