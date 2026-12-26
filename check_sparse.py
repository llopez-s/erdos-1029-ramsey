"""Exact local checks for Counting colourings with sparse intersections.

The probabilities here are rational toy parameters. The tests verify finite
identities independently of any asymptotic threshold. Run with Python 3.10+.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod
from random import Random


# One soft and one hard round. Zero is the time for no offer.
U = Q(1, 5)
S = Q(1, 80)
XI = Q(1, 1000)
X = (None, Q(2, 5), Q(0))


def transitions(clauses):
    vertices = sorted(set().union(*clauses))
    assert vertices == list(range(len(vertices)))
    containing = [[i for i, e in enumerate(clauses) if v in e] for v in vertices]

    @cache
    def rate(v, c, t):
        factor = (1-U if t == 1 else 1+U) / 2
        value = S / prod(1-(1-X[t])*factor**(len(clauses[i])-1)
                         for i in containing[v] if clauses[i][v] != c)
        assert 0 < value < 1
        return value

    # Reference probabilities use tree recursion on successively smaller
    # subtrees. Rates always refer to the uncut tree.
    @cache
    def response(v, c, t, cut):
        def marginal(y, b, parent):
            return (1 + sum(U * (response(y, 1-b, j, parent)
                                - response(y, b, j, parent))
                            for j in range(1, t))) / Q(2)
        factors = []
        for i in containing[v]:
            e = clauses[i]
            if i == cut or e[v] == c:
                continue
            block = prod(marginal(y, e[y], i) + (-U if t == 1 else U)/2
                         for y in e if y != v)
            factors.append(1 - (1-X[t])*block)
        return rate(v, c, t) * prod(factors)

    # The joint kernel below uses the actual bits, never the messages.
    @cache
    def blocks(v, bits, offered, t, cut=None):
        def prevents(e):
            others = e.keys() - {v}
            stationary = others - offered
            if t == 1 and others != stationary:
                return False
            return bits[v] != e[v] and all(bits[y] == e[y] for y in stationary)
        return sum(prevents(clauses[i]) for i in containing[v] if i != cut)

    def flip(v, bits, offered, t, cut=None):
        return rate(v, bits[v], t) * X[t]**blocks(v, bits, offered, t, cut)

    def failed(e, bits):
        return all(bits[v] == bit for v, bit in e.items())

    def change(bits, changed):
        return tuple(b ^ (i in changed) for i, b in enumerate(bits))

    @cache
    def next_states(bits, offered, t):
        rate_f = {v: flip(v, bits, offered, t) for v in offered}
        outcomes = []
        for flags in product((0, 1), repeat=len(offered)):
            changed = frozenset(v for v, flag in zip(offered, flags) if flag)
            move = prod(f if v in changed else 1-f for v, f in rate_f.items())
            if not move:
                continue
            after = change(bits, changed)
            back, correction = Q(1), Q(1)
            for v in offered:
                r = blocks(v, after, offered, t)
                prob = XI if t == 2 and r else rate(v, after[v], t)*X[t]**r
                back *= prob if v in changed else 1-prob
                if v in changed:
                    correction *= rate(v, bits[v], t) / rate(v, after[v], t)
                    if t == 2 and r:
                        correction *= rate(v, after[v], t) / XI
                        # Every blocked reverse flip must have a witness.
                        witnesses = [e for e in clauses if v in e and e[v] != after[v]
                                     and all(after[y] == e[y] for y in e.keys()-offered)]
                        assert witnesses
                        for e in witnesses:
                            assert bits[v] == e[v]
                            if len(e.keys() & offered) == 1:
                                assert failed(e, bits)
                elif t == 2 and r:
                    assert r == blocks(v, bits, offered, t)
                    correction /= (1-XI)
            if t == 1:
                correction *= X[t]**sum(int(failed(e, after))-int(failed(e, bits))
                                        for e in clauses if len(e.keys() & offered) <= 1)
            else:
                assert all(not failed(e, after) or failed(e, bits) for e in clauses)
            assert move == back * correction
            outcomes.append((after, move, changed))
        assert sum(p for _, p, _ in outcomes) == 1
        return outcomes

    # Enumerate support of the coupling for a common uniform number at each
    # variable, comparing a full history with the same history minus one edge.
    @cache
    def coupled(bits, other, offered, t, cut):
        options = []
        for v in offered:
            f, h = flip(v, bits, offered, t), flip(v, other, offered, t, cut)
            opts = [(0, 0)]
            if min(f, h):
                opts.append((1, 1))
            if f != h:
                opts.append((int(f > h), int(h > f)))
            options.append(opts)
        pairs = set()
        for flags in product(*options):
            b1 = change(bits, {v for v, f in zip(offered, flags) if f[0]})
            b2 = change(other, {v for v, f in zip(offered, flags) if f[1]})
            for v, c in clauses[cut].items():
                assert b1[v] != c or b2[v] == c
            pairs.add((b1, b2))
        return pairs

    counts = Counter()
    masses = Counter()
    for times in product((0, 1, 2), repeat=len(vertices)):
        p0 = prod((1-2*U if t == 0 else U)/2 for t in times)
        for initial in product((0, 1), repeat=len(vertices)):
            counts['starts'] += 1
            dist = {initial: p0}
            pairs = [{(initial, initial)} for _ in clauses]
            for t in (1, 2):
                offered = frozenset(i for i, j in enumerate(times) if j == t)
                forward = Counter()
                for bits, p in dist.items():
                    for new, prob, changed in next_states(bits, offered, t):
                        counts['moves'] += 1
                        forward[new] += p*prob
                        for v in changed:
                            masses[v, initial[v], t] += p*prob
                dist = forward
                for cut, histories in enumerate(pairs):
                    seen = set()
                    for first, second in histories:
                        seen.update(coupled(first, second, offered, t, cut))
                    counts['coupled'] += len(seen)
                    pairs[cut] = seen
            assert sum(dist.values()) == p0
    for v, c, t in product(vertices, (0, 1), (1, 2)):
        actual = masses[v, c, t]*2/U
        predicted = response(v, c, t, None)
        assert actual == predicted, (v, c, t, actual, predicted)
        if t == 1:
            assert actual == S
        counts['messages'] += 1
        counts['finite_errors'] += int(actual != S)
    return counts


# Adapted from check_repair.py. One cycle is allowed per component and
# the threshold for safe variables is now three. By complementing each
# variable, the starting assignment is zero without loss of generality.
def groups(keys, sets):
    """Components under nonempty intersection."""
    pool = set(keys)
    while pool:
        seed = min(pool)
        pool.remove(seed)
        group, queue = {seed}, [seed]
        while queue:
            i = queue.pop()
            for j in sorted(pool):
                if sets[i] & sets[j]:
                    pool.remove(j)
                    queue.append(j)
                    group.add(j)
        yield group


def certify(component, sets, js, marked, rank, witnesses, owner):
    """Recover the small connected collection used at a first crossing."""
    centres = component - owner.keys()
    b = len(centres)
    assert b > 0
    selected = centres.copy()
    for i in centres:
        selected.update(witnesses[i].values())
    blocks = {c: {c} for c in centres}
    for i in component - centres:
        blocks[owner[i]].add(i)
    reached = {min(centres)}
    while reached != centres:
        # A link in the contracted tree can use leaves on both ends.
        link = next((d, i, j) for c in sorted(reached)
                    for d in sorted(centres-reached)
                    for i in sorted(blocks[c]) for j in sorted(blocks[d])
                    if sets[i] & sets[j])
        d, i, j = link
        selected.update((i, j))
        reached.add(d)
    assert list(groups(selected, sets)) == [selected]
    seen = set()
    total = 0
    for i in sorted(selected, key=rank.get):
        assert set(witnesses[i].values()) <= selected
        assert js[i] <= seen
        total += len(sets[i] & seen)
        seen.update(sets[i])
    t = len(selected)
    assert total in (t-1, t)
    assert sum(len(js[i]) for i in selected) <= t
    assert sum(len(js[i]) for i in centres) <= b
    assert t <= 5*b and 12*len(selected & marked) >= t
    assert any(not js[i] for i in component)
    assert len(component) <= b * (1 + max(map(len, sets)) *
                                max(Counter(next(iter(j)) for j in js
                                            if len(j) == 1).values(), default=0))
    return t


def test(sets, js, backwards=False):
    """js holds the original satisfying sets. These are never updated."""
    variables = set().union(*sets)
    ids = set(range(len(sets)))
    unique = Counter(next(iter(j)) for j in js if len(j) == 1)
    safe = variables - unique.keys()
    scarce = {i for i in ids if len(sets[i] & safe) < 3}
    marked = scarce | {i for i in ids if not js[i]}
    allowed = [e if i in scarce else e & safe for i, e in enumerate(sets)]
    active, order, owner, witnesses = set(), [], {}, {}
    pool = set()
    while eligible := [i for i in ids - active if js[i] <= pool]:
        i = max(eligible) if backwards else min(eligible)
        witnesses[i] = {v: next(j for j in order if v in allowed[j])
                        for v in js[i]}
        if i not in marked and len(js[i]) == 1:
            owner[i] = next(iter(witnesses[i].values()))
            assert owner[i] in scarce
        order.append(i)
        active.add(i)
        pool.update(allowed[i])

    rank = {i: k for k, i in enumerate(order)}
    max_t = max((certify(g, sets, js, marked, rank, witnesses, owner)
                 for g in groups(active, sets)), default=0)
    # Standard alternating paths give distinct representatives.
    matching = {}

    def augment(i, tried):
        for v in sorted(allowed[i] - tried):
            if v in tried:
                continue
            tried.add(v)
            if v not in matching or augment(matching[v], tried):
                matching[v] = i
                return True
        return False

    for i in order:
        assert augment(i, set())
    assert len(matching) == len(active)
    changed = {v for v, i in matching.items() if v not in js[i]}
    for i in ids:
        assert (js[i] - changed) or ((sets[i] - js[i]) & changed)
    return len(active), max_t


def check_repairs():
    shapes = [
        [(0, 1, 2), (2, 3, 4), (4, 5, 0), (1, 6, 7)],
        [(0, 1, 2), (2, 3, 4), (4, 5, 6), (6, 7, 0)],
        [(0, 1, 2, 3), (0, 4, 5), (1, 4, 6), (0, 7, 8)],
    ]
    n = largest = 0

    def audit(sets, js):
        nonlocal largest
        a, t = test(sets, js)
        b, r = test(sets, js, True)
        assert a == b
        largest = max(largest, t, r)

    for shape in shapes:
        sets = list(map(set, shape))
        for pattern in product((0, 1), repeat=sum(map(len, shape))):
            bits = iter(pattern)
            audit(sets, [{v for v in vs if next(bits)} for vs in shape])
            n += 1
    rng = Random(102926)
    for _ in range(500):
        cycle = rng.randint(8, 24)
        sets = [{i, (i+1) % cycle, cycle+i} for i in range(cycle)]
        fresh = 2*cycle
        for i in range(50):
            stop = fresh + rng.randint(2, 4)
            sets.append({rng.randrange(fresh), *range(fresh, stop)})
            fresh = stop
        js = [{v for v in sorted(e) if rng.random() < 0.18} for e in sets]
        audit(sets, js)
    print(f"Repair on unicyclic systems: {n:,} exhaustive patterns and 500 seeded "
          f"samples, two orders, largest witness collection {largest}.")


def check():
    systems = [
        ({0: 0, 1: 1}, {1: 0, 2: 1, 3: 0}, {3: 0, 4: 1}),
        ({0: 0, 1: 0}, {0: 1, 2: 1}, {0: 1, 3: 0}, {0: 1, 4: 1}),
        ({0: 1, 1: 0}, {1: 0, 2: 0}, {2: 1, 3: 0}, {3: 1, 4: 0}),
    ]
    totals = sum((transitions(tree) for tree in systems), Counter())
    assert totals['finite_errors'] > 0
    print(f"Trees: {totals['starts']:,} initial states, {totals['moves']:,} "
          f"forward transitions, {totals['coupled']:,} paired states.")
    print(f"All {totals['messages']} branch probabilities matched exactly, "
          f"{totals['finite_errors']} differ from their asymptotic target.")
    check_repairs()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    check()
