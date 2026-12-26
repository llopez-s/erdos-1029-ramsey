"""Exact finite checks for blocks.tex. Python 3.10+, no third-party packages.

The small examples test identities in the proof, not the asymptotic thresholds.
Run without -O. A row is encoded as an integer, least significant column first.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, prod


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            p = x.bit_length()
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    return len(pivots)


def difference(rows, width):
    """Four-corner sums, deleting row and column zero."""
    mask = (1 << width) - 1
    return tuple((d ^ ((d & 1) * mask)) >> 1
                 for d in (row ^ rows[0] for row in rows[1:]))


@cache
def rank_counts(u, b):
    # Expose uniform independent rows. The next row has 2^d options
    # inside the previous span and 2^b - 2^d options outside it.
    distrib = [1]
    for _ in range(u):
        out = [0] * (len(distrib) + 1)
        for d, n in enumerate(distrib):
            if n:
                out[d] += n << d
                out[d+1] += n * ((1 << b) - (1 << d))
        distrib = out
    assert sum(distrib) == 1 << (u * b)
    return tuple(distrib[:min(u, b) + 1])


@cache
def orthogonal(u, v, b):
    return sum(Fraction(n, 1 << (u*b + d*v))
               for d, n in enumerate(rank_counts(u, b)))


def check_ranks():
    tested = 0
    for b in range(1, 13):
        for u in range(21):
            if b * u <= 13:
                hist = Counter(rank(rows) for rows in product(range(1 << b), repeat=u))
                assert tuple(hist[i] for i in range(min(u, b) + 1)) == rank_counts(u, b)
            for v in range(u, 21):
                p = orthogonal(u, v, b)
                assert p == orthogonal(v, u, b)
                assert p**40 * (1 << (u * min(v, b))) <= 1
                tested += 1
    print(f"orthogonality bound and symmetry: {tested} parameter triples")


def block_hist(s, t, b):
    """Enumerate all vector and shift assignments, retaining multiplicities."""
    shifts = range(1 << (b+1))
    table = [[(i ^ j ^ ((i >> 1) & (j >> 1)).bit_count()) & 1
              for j in shifts] for i in shifts]
    counts = Counter()
    for col in product(shifts, repeat=t):
        choices = [sum(table[i][j] << bit for bit, j in enumerate(col)) for i in shifts]
        counts.update(product(choices, repeat=s))
    return counts


def check_rectangles():
    examples = matrices = full = 0
    for b in (1, 2, 3):
        for s in range(1, 5):
            for t in range(s, 8):
                size = (s + t) * (b + 1)
                if size > 17:
                    continue
                hist = block_hist(s, t, b)
                assert sum(hist.values()) == 1 << size
                examples += 1 << size
                matrices += len(hist)
                expected = orthogonal(s-1, t-1, b) / (1 << (s+t-1))
                for colour in (0, 1):
                    assert Fraction(hist[(((1 << t)-1)*colour,)*s], 1 << size) == expected
                for rows, multiplicity in hist.items():
                    assert rank(rows) <= b + 2
                    d = rank(difference(rows, t))
                    assert d <= b
                    if d == b:
                        # With full rank, every ordered basis gives exactly one
                        # factorisation, up to 2b vector bits and one shift bit.
                        bases = prod((1 << b) - (1 << j) for j in range(b))
                        assert multiplicity == bases * (1 << (2*b+1))
                        assert multiplicity <= 1 << ((b+1)**2)
                        full += 1
    print(f"blocks: {examples} inputs, {matrices} outputs, {full} full-rank outputs")


def edge(block, i, j):
    return (block[i] >> j) & 1


@cache
def rectangles(block, colour):
    cell_sets = ((0,), (1,), (0, 1))
    choices = [(s, t) for s, t in product(cell_sets, repeat=2)
               if all(edge(block, i, j) == colour for i, j in product(s, t))]
    return [(s, t) for s, t in choices
            if not any((s, t) != (a, b) and set(s) <= set(a) and set(t) <= set(b)
                       for a, b in choices)]


def check_products_and_mass():
    """Three two-vertex parts and one-bit vectors. Both shifts are present."""
    hist = block_hist(2, 2, 1)
    pairs = ((0, 1), (0, 2), (1, 2))
    hits = Counter()
    overlaps = 0
    subsets = []
    for k in range(3, 7):
        for chosen in combinations(range(6), k):
            reads = [(idx, x % 2, y % 2) for idx, (p, q) in enumerate(pairs)
                     for x in chosen if x // 2 == p for y in chosen if y // 2 == q]
            t = len({v // 2 for v in chosen})
            subsets.append((k, t, reads))

    for blocks in product(hist, repeat=3):
        # The maximal rectangles need not be disjoint or form a minimum cover.
        for colour in (0, 1):
            direct = {xyz for xyz in product(range(2), repeat=3)
                      if all(edge(m, xyz[i], xyz[j]) == colour
                             for m, (i, j) in zip(blocks, pairs))}
            expanded = Counter()
            for rect in product(*(rectangles(m, colour) for m in blocks)):
                allowed = [{0, 1} for _ in range(3)]
                for (i, j), (left, right) in zip(pairs, rect):
                    allowed[i].intersection_update(left)
                    allowed[j].intersection_update(right)
                expanded.update(product(*allowed))
            assert set(expanded) == direct
            overlaps += sum(c > 1 for c in expanded.values())

        weight = prod(hist[m] for m in blocks)
        for k, t, reads in subsets:
            if len({edge(blocks[idx], i, j) for idx, i, j in reads}) == 1:
                hits[k, t] += weight
    assert overlaps > 0

    # Compare independent direct enumeration above against the exact
    # product formula grouped by occupancies. Internal edges are ignored.
    predicted = Counter()
    for sizes in product(range(3), repeat=3):
        k = sum(sizes)
        if k < 3:
            continue
        occ = [s for s in sizes if s]
        t, h = len(occ), k - len(occ)
        power = sum(s + a - 1 for s, a in combinations(occ, 2))
        assert power == comb(k, 2) - comb(h+1, 2)
        q = prod(orthogonal(s-1, a-1, 1) for s, a in combinations(occ, 2))
        prob = Fraction(2, 1 << power) * q
        if h == 1:
            # Regression check for the off-by-one in a previous proof draft.
            assert prob == Fraction(2, 1 << (comb(k, 2)-1))
        predicted[k, t] += prob * prod(comb(2, s) for s in sizes)
    actual = {key: Fraction(n, sum(hist.values())**3) for key, n in hits.items()}
    assert actual == predicted
    print(f"three parts: {len(hist)**3} matrix triples, {sum(hist.values())**3} inputs")
    print(f"covered transversals with overlaps: {overlaps}")
    print("summed probabilities by (k, t):", {k: str(v) for k, v in sorted(actual.items())})


def check_shift_only():
    """Check the input sums after internal filtering on identical stars."""
    a, parts = 4, 3
    # In each part, the edges incident with vertex zero are red.
    def retained(vertices):
        return len(vertices) < 3 or 0 not in vertices

    # Count arrangements in which every between-part entry is zero.
    prescribed = {}
    for s, t in product(range(1, a+1), repeat=2):
        hits = 0
        for z in product((0, 1), repeat=s+t):
            if all(x == y for x, y in product(z[:s], z[s:])):
                hits += 1
        prescribed[s, t] = Fraction(hits, 1 << (s+t))
        assert prescribed[s, t] == Fraction(1, 1 << (s+t-1))

    nonuniform = 0
    systems = 0
    for k in range(3, 10):
        loads = Counter()
        weighted_mass = Fraction()
        for subset in combinations(range(a*parts), k):
            occ = {i: [x % a for x in subset if x // a == i] for i in range(parts)}
            occ = {i: v for i, v in occ.items() if v}
            if len(occ) < 2 or not all(retained(v) for v in occ.values()):
                continue
            sizes = list(map(len, occ.values()))
            prob = 2 * prod(prescribed[s, t] for s, t in combinations(sizes, 2))
            assert prob == Fraction(2, 1 << (comb(k, 2) - comb(k-len(occ)+1, 2)))
            for i, vv in occ.items():
                for v in vv:
                    for j in occ:
                        if i != j:
                            loads[i, v, j] += prob
            weighted_mass += k * (len(occ)-1) * prob
            systems += 1
        for i, j in product(range(parts), repeat=2):
            if i == j:
                continue
            one_pair = [loads[i, v, j] for v in range(a)]
            assert sum(one_pair) * parts * (parts-1) == weighted_mass
            nonuniform += len(set(one_pair)) > 1
    assert nonuniform > 0
    print(f"shift-only supports: {systems} retained sets, {nonuniform} unequal load vectors")


def check_compositions():
    total = 0
    for k in range(3, 17):
        for mask in range(1, 1 << (k-1)):
            ends = [0] + [i for i in range(1, k) if mask & (1 << (i-1))] + [k]
            sizes = [j - i for i, j in zip(ends, ends[1:])]
            h = k - len(sizes)
            r = max(1, max(sizes) // 2)
            extras = [s-1 for s in sizes]
            pairs = list(combinations(extras, 2))
            assert sum(u+v+1 for u, v in pairs) == comb(k, 2) - comb(h+1, 2)
            assert 2 * sum(u*v for u, v in pairs) >= h*h - 2*r*h
            for b in {1, r, 2*r}:
                gain = sum(min(u, v) * min(max(u, v), b) for u, v in pairs)
                assert 2*r*gain >= b*sum(u*v for u, v in pairs)
            total += 1
    print(f"ordered occupancies of at least two parts: {total}")


def check_interior_variance():
    """Enumerate all internal colourings and compare the second moment."""
    graphs = 0
    for a in range(2, 7):
        pair_index = {e: i for i, e in enumerate(combinations(range(a), 2))}
        space = 1 << len(pair_index)
        graphs += space
        for s in range(2, a + 1):
            cliques = [sum(1 << pair_index[e] for e in combinations(c, 2))
                       for c in combinations(range(a), s)]
            counts = [sum((g & mask) == mask for mask in cliques) for g in range(space)]
            mean = Fraction(sum(counts), space)
            assert mean == Fraction(comb(a, s), 1 << comb(s, 2))
            rel_var = Fraction(sum(z*z for z in counts), space) / mean**2 - 1
            by_overlap = sum(Fraction(comb(s, j)*comb(a-s, s-j), comb(a, s))
                             * ((1 << comb(j, 2))-1) for j in range(2, s+1))
            upper = sum(Fraction(s*s, a)**j * (1 << comb(j, 2))
                        for j in range(2, s+1))
            assert rel_var == by_overlap <= upper
    print(f"internal graphs for the second moment: {graphs}")


def illustrate_comparison():
    """Illustration only. Use continuous M before flooring, evaluated in logs."""
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec = 48
        ln2 = D(2).ln()
        print("pre-floor F(sqrt(k))/k, at the two integers around r*")
        for u in map(D, (64, 128, 512, 2048, 8192)):
            k = u*u
            root = u + (u.ln()-1)/ln2
            estimates = []
            for r in map(D, (int(root), int(root)+1)):
                d = r*ln2 + D("1.5")*k.ln() + 5
                log_m = k/2 + D("0.5") - r + ((k-d).ln()-1)/ln2
                t, h = u, k-u
                f = -h*log_m + h*(h+1)/2 + k*t.ln()/ln2 - k*k/(2*t) + k/2
                estimates.append(f"{f/k:.7f}")
            print(f"k={k}: {estimates[0]}, {estimates[1]}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The checks require Python without -O.")
    check_ranks()
    check_rectangles()
    check_products_and_mass()
    check_compositions()
    check_shift_only()
    check_interior_variance()
    illustrate_comparison()
