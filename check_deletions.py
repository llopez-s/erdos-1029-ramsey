"""Exact finite tests for deletions.tex. Standard library only."""
from collections import Counter
from itertools import combinations, product
from math import ceil, log2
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



def coset_check(rng):
    for p in (2, 3, 5):
        E = list(product(range(p), repeat=4))
        V = len(E)
        lines = set()
        for x in E[1:]:
            multiples = {add(E[0], x, p, a) for a in range(p)}
            for y in E[1:]:
                if form(x, y, p) or y in multiples:
                    continue
                lines.add(tuple(sorted(add(x, y, p, a) for a in range(p))))
        singles = Counter(x for line in lines for x in line)
        pairs = Counter((x, y) for line in lines for x in line for y in line if x != y)
        assert len(singles) == V-1 and len(set(singles.values())) == 1
        assert len(pairs) == (V-1)*(V//p-p) and set(pairs.values()) == {1}
        for size in (1, p*p, p**3, V//2, V-1, V):
            B = set(rng.sample(E, size))
            dist = Counter(sum(x in B for x in line) for line in lines)
            expected = sum(a*count for a, count in dist.items())
            second = sum(a*(a-1)*count for a, count in dist.items())
            assert expected*(V-1) == len(lines)*p*len(B-{E[0]})
            assert second == sum(x in B and y in B for x, y in pairs)
            orth = sum(form(x, y, p) == 0 for x in B for y in B)
            assert p*orth <= size*size+p**3*size
        print("field, nonzero cosets, independent ordered pairs", p, len(lines), len(pairs))


def equation(eq, known, p):
    w, u, other = eq
    if u is None:
        return add(known[w], known[other], p, -1), 0
    return known[w], form(known[u], known[other], p)


def analyse(parts, p, n):
    flat, classes = [], []
    old = {}
    records = []
    for i, A in enumerate(parts):
        for v in A:
            rep, equations = {}, []
            for t, w in enumerate(flat):
                j = classes[t]
                if j == i:
                    continue
                key = (i, j, form(v, w, p))
                if key in old:
                    u, other = old[key]
                    equations.append((t, u, other))
                elif key in rep:
                    equations.append((t, None, rep[key]))
                else:
                    rep[key] = t
            by_test = {}
            for eq in equations:
                test, value = equation(eq, flat, p)
                assert form(v, test, p) == value
                by_test[test] = eq
            U, basis = span(by_test, p, n)
            reps = [flat[t] for t in rep.values()]
            for t, w in enumerate(flat):
                if classes[t] != i and w not in U:
                    assert any(add(w, r, p, -1) in U for r in reps)
            records.append((basis, [by_test[u] for u in basis], reps))
            old.update({key: (len(flat), t) for key, t in rep.items()})
            flat.append(v)
            classes.append(i)
    N = sum(len({form(x, y, p) for x in A for y in B})
            for A, B in combinations(parts, 2))
    assert sum(len(R) for _, _, R in records) == len(old) == N
    return flat, classes, records, N


def encode(parts, p, n, E):
    flat, classes, records, N = analyse(parts, p, n)
    cut = ceil(2*n*log2(p))
    low = [i for i, (basis, _, _) in enumerate(records) if 2*len(basis) < n]
    at = None
    if len(low) > cut:
        at = min(low[-cut:], key=lambda j: len(records[j][2]))
        assert cut*len(records[at][2]) <= N
    message = []
    if at is not None:
        basis, _, reps = records[at]
        S = sorted(span(basis, p, n)[0])
        assert len(S)**2 < len(E)
        shifts = [E[0]]+reps
        message.append(("basis", basis, shifts))
    for j, v in enumerate(flat):
        if at is not None and j <= at and classes[j] != classes[at]:
            h, t = next((h, t) for h, r in enumerate(shifts)
                        for t, x in enumerate(S) if add(x, r, p) == v)
            message.append(("coset", h, t))
        elif j in low or (at is not None and j <= at):
            message.append(("full", v))
        else:
            eqs = records[j][1]
            constraints = [equation(eq, flat[:j], p) for eq in eqs]
            solutions = [x for x in E if all(form(x, u, p) == a for u, a in constraints)]
            assert len(solutions)**2 <= len(E)
            message.append(("linear", eqs, solutions.index(v)))
    assert sum(entry[0] == "full" for entry in message) <= cut+max(map(len, parts))
    return message


def decode(message, p, n, E):
    known = []
    for tag, *data in message:
        if tag == "basis":
            basis, shifts = data
            S = sorted(span(basis, p, n)[0])
        elif tag == "coset":
            h, t = data
            known.append(add(S[t], shifts[h], p))
        elif tag == "full":
            known.append(data[0])
        else:
            assert tag == "linear"
            eqs, index = data
            constraints = [equation(eq, known, p) for eq in eqs]
            options = [v for v in E if all(form(v, x, p) == a for x, a in constraints)]
            known.append(options[index])
    return known


def sparse_check(rng):
    tags = Counter()
    tests = 0
    for p, n in [(2, 4), (2, 6), (3, 4), (5, 4)]:
        E = list(product(range(p), repeat=n))
        for rep in range(50):
            g = rng.randrange(3, 11)
            if rep % 4 == 0:
                # Singletons give no old readings.
                parts = [[rng.choice(E)] for _ in range(ceil(2*n*log2(p))+6)]
            elif rep % 4 == 1:
                P = [x for x in E if not any(x[1::2])]
                parts = [rng.sample(P, rng.randrange(1, min(len(P), 6)+1)) for _ in range(g)]
            else:
                parts = [rng.sample(E, rng.randrange(1, 8)) for _ in range(g)]
            message = encode(parts, p, n, E)
            assert decode(message, p, n, E) == [v for A in parts for v in A]
            tags.update(row[0] for row in message)
            tests += 1
    assert 0 < tags["basis"] < tests and tags["coset"] and tags["linear"]
    # Extra prefixes with nonzero basis followed by linear recovery.
    mixed = 0
    E = list(product(range(2), repeat=4))
    z = E[0]
    for e1, e2, e3 in [(E[8], E[4], E[2]), (E[4], E[8], E[1]),
                       (E[2], E[1], E[8]), (E[1], E[2], E[4])]:
        for parts in ([[z, e1]]+[[e3]]*8+[[e3, e1]],
                      [[e3]]*10+[[e1], [z, e2], [z, e1]]):
            message = encode(parts, 2, 4, E)
            assert message[0][0] == "basis" and len(message[0][1]) == 1
            assert any(row[0] == "linear" for row in message)
            assert any(row[0] == "coset" for row in message)
            assert decode(message, 2, 4, E) == [v for A in parts for v in A]
            mixed += 1
    print("extra mixed cases", mixed)
    print("tests, selected prefixes, coset indices, full labels, equations",
          tests, tags["basis"], tags["coset"], tags["full"], tags["linear"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    random_source = Random(1029029)
    coset_check(random_source)
    sparse_check(random_source)
