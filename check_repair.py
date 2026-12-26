"""Exhaustive tests of the deterministic forest calculation, Section 5.

Use the all-zero assignment and every incidence pattern on each forest.
This loses no cases under independent bit complementation at each variable.
In addition test larger forests using a fixed pseudorandom seed.
"""
from collections import Counter
from itertools import product
from random import Random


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
    assert total == t-1
    assert sum(len(js[i]) for i in selected) <= t-1
    assert sum(len(js[i]) for i in centres) <= b-1
    assert t <= 4*b-3 and 8*len(selected & marked) >= t
    return t


def test(sets, js, backwards=False):
    """js holds the original satisfying sets. These are never updated."""
    variables = set().union(*sets)
    ids = set(range(len(sets)))
    unique = Counter(next(iter(j)) for j in js if len(j) == 1)
    safe = variables - unique.keys()
    scarce = {i for i in ids if len(sets[i] & safe) < 2}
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
    m_star = sum(len(js[i]) <= 1 for i in marked)
    assert len(active - owner.keys()) <= 2*m_star
    assert len(active) <= 2*m_star*(1 + max(map(len, sets)) *
                                   max(unique.values(), default=0))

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


def check():
    shapes = [
        [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)],
        [(0, 1, 2), (0, 3), (0, 4), (1, 5, 6), (4, 7)],
        [(0, 1), (2, 3), (1, 4), (3, 5), (4, 5, 6)],
        [(0, 1, 2), (0, 3, 4), (3, 5), (5, 6), (7, 8)],
    ]
    n = largest = 0
    for shape in shapes:
        sets = list(map(set, shape))
        for pattern in product((0, 1), repeat=sum(map(len, shape))):
            bits = iter(pattern)
            js = [{v for v in vs if next(bits)} for vs in shape]
            a, t = test(sets, js)
            b, r = test(sets, js, True)
            assert a == b
            largest = max(largest, t, r)
            n += 1
    rng = Random(1029)
    for _ in range(500):
        sets = []
        fresh = 1
        for i in range(35):
            stop = fresh + rng.randint(1, 4)
            sets.append({rng.randrange(fresh), *range(fresh, stop)})
            fresh = stop
        js = [{v for v in sorted(e) if rng.random() < 0.3} for e in sets]
        a, t = test(sets, js)
        b, r = test(sets, js, True)
        assert a == b
        largest = max(largest, t, r)
    print(f"Repair: {n:,} exhaustive patterns and 500 seeded forests, "
          f"two activation orders, largest witness collection {largest}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    check()
