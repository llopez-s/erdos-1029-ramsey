"""Small independent checks for Mixed cliques in two norm factors.

Run python -B check_mixtures.py. The only other local module is
check_endpoint.py, for arithmetic in a cubic extension.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, isqrt
from random import Random

from check_endpoint import Cubic


def unsigned(a, p):
    return min(a, (-a) % p)


def sign(a, p):
    return int(a != unsigned(a, p))


def internal_order_check():
    """Enumerate tournaments and transitive subsets in small prime cycles."""
    tournaments = accepted = pairs = 0
    for r in (3, 5, 7, 11):
        choices = range(1, (r + 1) // 2)
        transitive = set()
        for pattern in product((-1, 1), repeat=(r - 1) // 2):
            steps = {a*b % r for a, b in zip(pattern, choices)}
            tournaments += 1
            for mask in range(1, 1 << (r-1)):
                subset = (0,) + tuple(i for i in range(1, r) if mask >> (i-1) & 1)
                # A tournament is transitive iff the score sequence is 0,...,s-1.
                scores = sorted(sum((j-i) % r in steps for j in subset) for i in subset)
                if scores == list(range(len(subset))):
                    assert len(subset) <= (r+1)//2
                    transitive.add(subset)
                    accepted += 1
        assert max(map(len, transitive)) == (r+1)//2
        for a in transitive:
            for b in transitive:
                assert len({(i-j) % r for i in a for j in b}) >= len(a)+len(b)-1
                pairs += 1
    print("cyclic tournaments, transitive sets, set pairs:", tournaments, accepted, pairs)


def norm_packets(f):
    """Check all moving packet pairs and extract a separated example."""
    p = f.p
    result = Counter()
    witnesses = []
    packets = [packet for x in range(p, f.n) if min(f.orbit(x)) == x
               for packet in combinations(f.orbit(x), 2)]
    for left, right in product(packets, repeat=2):
        actual = {f.read(x, y) for x in left for y in right}
        steps = [f.read(left[0], y) for y in f.orbit(right[0])]
        assert actual == set(steps)
        allowed = all(not v or (-v) % p not in actual for v in actual)
        if not allowed:
            result["opposite"] += 1
            continue
        assert len(set(left) & set(right)) <= 1
        loss = 3 - len({unsigned(x, p) for x in actual})
        assert loss == 3 - len(actual)
        result[loss] += 1
        if not loss and not witnesses and left[0] < right[0]:
            negate = lambda packet: tuple(f.diff(0, x) for x in packet)
            if set(left).isdisjoint(negate(left)) and set(right).isdisjoint(negate(right)):
                witnesses = [(left, right, (0,)), (negate(left), negate(right), (0,))]
    assert result[0] and result[1] and result[2] and result["opposite"]
    assert sum(result.values()) == (f.n-p)**2
    print("moving pairs, opposite, losses 0/1/2:", sum(result.values()),
          result["opposite"], result[0], result[1], result[2])
    return witnesses


def support(f, packets):
    return frozenset((i, j, f.read(x, y)) for i, j in combinations(range(len(packets)), 2)
                     for x in packets[i] for y in packets[j])


def measure_check(f, witnesses):
    """The two-point optimum is attained at equal weights by symmetry."""
    supports = [support(f, X) for X in witnesses]
    assert all(len(s) == 5 for s in supports) and not supports[0] & supports[1]
    absolute = [frozenset((i, j, unsigned(x, f.p)) for i, j, x in s) for s in supports]
    assert absolute[0] == absolute[1]
    # At least one of the two full signed supports has weight >=1/2, so the
    # objective is >=4/3. Check every nonempty subset at equal weights.
    def score(pool):
        choices = sorted(set.union(*map(set, pool)))
        best, count = Fraction(), 0
        for m in range(1, 1 << len(choices)):
            D = frozenset(c for h, c in enumerate(choices) if m >> h & 1)
            t = len({v for i, j, _ in D for v in (i, j)})
            mass = sum(D <= s for s in pool)
            if mass:
                best = max(best, Fraction(len(D) - int(mass == 1), t))
            count += 1
        return best, count
    exact, n = score(supports)
    forget, m = score(absolute)
    assert (exact, forget) == (Fraction(4, 3), Fraction(5, 3))
    print("measure tests, signed optimum, unsigned value:", n+m, exact, forget)


def moment_check(f, witnesses):
    """Direct count and independent shared-bit calculation for a tiny family."""
    pool = list(witnesses)
    # This third configuration has a different support size.
    pool.append(((0,), (0,), (0,)))
    candidates = []
    indices = {}

    def add(assignment, key, required):
        index = indices.setdefault(key, len(indices))
        assert assignment.setdefault(index, required) == required

    for h, X in enumerate(pool):
        for Y in permutations(range(3)):  # E is the prime field F_3.
            assignment = {}
            for i, packet in enumerate(X):
                if len(packet) == 2:
                    # For a fixed slot and y the two possible moving packets
                    # are disjoint. Their two relative orders are independent,
                    # so even if a sign is shared their edge bits are fair
                    # and independent. Each packet edge is used as one bit.
                    add(assignment, ("in", i, Y[i], h), 0)
            for i, j, u in support(f, X):
                v = (Y[i] - Y[j]) % 3
                add(assignment, (i, j, unsigned(u, f.p), unsigned(v, 3)),
                    sign(u, f.p) ^ sign(v, 3))
            candidates.append(assignment)
    n = len(indices)
    assert n <= 22
    patterns = [(sum(1 << i for i in a), sum(b << i for i, b in a.items()),
                 1 << len(a)) for a in candidates]
    assert len({w for _, _, w in patterns}) == 2
    first = second = successful = 0
    for colouring in range(1 << n):
        value = sum(weight for mask, desired, weight in patterns if colouring & mask == desired)
        first += value
        second += value**2
        successful += int(value > 0)
    count = len(candidates)
    assert first == count * (1 << n)
    shared = conflicts = 0
    for u, v in product(candidates, repeat=2):
        common = set(u) & set(v)
        if any(u[i] != v[i] for i in common):
            conflicts += 1
        else:
            shared += 1 << len(common)
    assert second == shared * (1 << n)
    assert 0 < conflicts < count**2 and successful * shared >= (1 << n)*count**2
    print("assignments, successful, conflicts, second moment:",
          1 << n, successful, conflicts, Fraction(shared, count**2))


def forest_check():
    """Random disjoint paths and repeated anchors; count by enumeration."""
    rng = Random(260926)
    tests = steps = tight = 0
    for r in (3, 5, 7, 11, 17):
        overcount = r
        P = overcount + 1
        for _ in range(5000):
            graphs = []
            for _ in range(rng.randint(1, 5)):
                copies = rng.randint(1, overcount)
                per_copy = [rng.randrange(r) for _ in range(copies)]
                graphs.append(per_copy)
            loss = sum(map(sum, graphs))
            if loss > (r//2)*P:
                continue
            h = min(r//2, (loss + overcount - 1)//overcount)
            assert h <= sum(map(max, graphs)) and h*P >= loss
            tests += 1
            if r > 7 or not h:
                continue
            # A random signed forest on r anchors over the three-element field.
            indices = rng.sample(range(r), r)
            edges = [(indices[j], indices[rng.randrange(j)], rng.choice((1, -1)))
                     for j in range(1, h+1)]
            solutions = sum(all((v[a]-s*v[b]) % 3 == 0 for a, b, s in edges)
                            for v in product(range(3), repeat=r))
            assert solutions == 3**(r-h)
            steps += 1
            tight += h == r//2
    print("loss sums, signed forests, capped cases:", tests, steps, tight)


def threshold_check():
    """Independent enumeration of the three exact zero-error inequalities."""
    tests = 0
    for r in (5, 7, 11, 23):
        k = 6*r**3
        for f in (2, 3, 4):
            beta = Fraction(f, 6)
            Q = k//r
            B = int(beta*k + (1-beta)*Q)
            # Ignore all lower-order errors and the diagonal pair corrections.
            # 2v <= k+a, b<=B, a(2w-a-k)+b(b-B)<=0, 2a<=v<=a(r+1)/2.
            best = B
            for a in range(1, k//3+1):
                # Optimise b near the intersection where the combined
                # first moment and the maximal moving size are equal.
                maximum_v = min((k+a)//2, a*((r+1)//2))
                # Both functions are monotone in opposite directions above
                # B/2. For b below B/2 the maximum feasible w is increasing.
                def bound(b):
                    return min(maximum_v + b, ((k+a)*a + b*(B-b))//(2*a))
                # 2a+b<=bound(b) is equivalent to b^2-(B-2a)b<=a(k-3a).
                max_b = min(B, (B-2*a+isqrt((B-2*a)**2 + 4*a*(k-3*a)))//2)
                lo, hi = min(B//2, max_b), max_b
                while hi - lo > 4:
                    mid = (lo + hi)//2
                    if 2*a*(maximum_v + mid) <= (k+a)*a + mid*(B-mid):
                        lo = mid
                    else:
                        hi = mid
                optimum = max(bound(b) for b in range(lo, hi+1))
                if r <= 7:
                    brute = max(bound(b) for b in range(B+1) if 2*a+b <= bound(b))
                    assert optimum == brute
                best = max(best, optimum)
                tests += 1
            construction = ((r+1)//2)*Q + B - 2*Q
            predicted = (Fraction(1, 2)+beta)*(k-Q)
            assert construction == predicted
            assert predicted <= best <= predicted + 3*Q//r
            if (r, f) == (5, 2):
                # If v>=2a is dropped, (a,b,v)=(450,175,459)
                # would give 634 in place of this maximum.
                assert best == 560
    print("direction and size optimisation checks:", tests)


def packing_check():
    """An opposite pair of differences precludes reusing an exponent sum."""
    checked = 0
    for r in (3, 5, 7, 11, 13, 17, 19, 23):
        groups = [[] for _ in range(r)]
        for a, b in combinations(range(r), 2):
            groups[(a+b) % r].append((a, b))
        for group in groups:
            for x, y in product(group, repeat=2):
                steps = {(u-v) % r for u in x for v in y}
                assert any(j and -j % r in steps for j in steps)
                checked += 1
    print("reused exponent sums:", checked)


def weighted_order_check():
    """Exact averaging over earlier subsets instead of a concentration bound."""
    n = 0
    for r in (3, 5, 7):
        for size in range(1, 8):
            for weights in combinations_with_replacement(range(1, r+1), size):
                # Every position for this vertex in its neighbourhood is uniform.
                p = sum(Fraction(sum(sum(z) < r for z in combinations(weights, i)),
                                 comb(size, i)) for i in range(size+1))/(size+1)
                # 5 > e/(1-exp(-1)).
                assert p*sum(weights) <= 5*r
                n += 1
    print("weighted exposure laws:", n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    internal_order_check()
    field = Cubic(7)
    examples = norm_packets(field)
    measure_check(field, examples)
    moment_check(field, examples)
    forest_check()
    threshold_check()
    packing_check()
    weighted_order_check()
