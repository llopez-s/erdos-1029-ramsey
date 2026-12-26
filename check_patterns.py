"""Small exact checks of the pattern model and the restriction step.

The final table evaluates finite-size normalisation. Its decimal
approximations are illustrations, not estimates used in the proof.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial

PI = D("3.141592653589793238462643383279502884197169399375105820974944592")


def hypergraph(n, k):
    edges = list(combinations(range(n), 2))
    cliques = [tuple(edges.index(e) for e in combinations(vs, 2))
               for vs in combinations(range(n), k)]
    return len(edges), cliques


def pattern_check(n=5):
    """Enumerate all complementary pairs at all triangles by bit masks."""
    size, cliques = hypergraph(n, 3)
    all_states = (1 << (1 << size))-1
    choices = []
    for e in cliques:
        masks = [all_states] * 4
        for bits in range(1 << size):
            a, b, c = ((bits >> v) & 1 for v in e)
            key = 2*(a ^ b) + (a ^ c)
            masks[key] ^= 1 << bits
        choices.append(masks)
    counts = Counter()

    def visit(i, survivors):
        if i == len(choices):
            counts[survivors.bit_count()] += 1
        else:
            for mask in choices[i]:
                visit(i+1, mask & survivors)
    visit(0, all_states)
    trials = sum(counts.values())
    assert trials == 4**len(cliques)
    mean = Q(sum(k*v for k, v in counts.items()), trials)
    assert mean == (1 << size) * Q(3, 4)**len(cliques)
    ordinary = all_states
    for masks in choices:
        ordinary &= masks[0]
    print(f"K_{n}, triangles: {trials:,} systems, mean {mean}, "
          f"range [{min(counts)}, {max(counts)}], ordinary {ordinary.bit_count()}.")


def acyclic(family):
    """Build the original bipartite incidence forest edge by edge."""
    parent = {}

    def root(x):
        while x != parent.setdefault(x, x):
            x = parent[x]
        return x
    for i, e in enumerate(family):
        for v in e:
            a, b = root(-i-1), root(v)
            if a == b:
                return False
            parent[a] = b
    return True


def restriction_check(n, k):
    """Fix edge zero free, p=1/3 and the remaining inputs uniform ternary.

    Forbid dangerous residual sizes outside [1,m-1] and any incidence
    cycle. Exactly test the unconditioned first moment, and the two
    conditional generating functions using independent counting methods.
    """
    size, cliques = hypergraph(n, k)
    m = comb(k, 2)
    signs = [tuple((i*j + i//2 + j//2) % 2 for j in range(m))
             for i in range(len(cliques))]
    through = [i for i, e in enumerate(cliques) if 0 in e]
    s = 2
    total = valid = raw = 0
    histogram = Counter()
    joint = Counter()
    survival = [0] * (len(through)+1)
    for rest in product((0, 1, 2), repeat=size-1):
        values = (2,) + rest  # 2 denotes free
        family, members = [], []
        good = True
        for i, e in enumerate(cliques):
            colours = {values[v] ^ sign for v, sign in zip(e, signs[i])
                       if values[v] != 2}
            if len(colours) > 1:
                continue
            family.append(e)
            free = sum(values[v] == 2 for v in e)
            good &= 1 <= free < m
            if (0 in e and free == s and colours == {signs[i][e.index(0)]}):
                members.append(i)
        raw += len(members)
        total += 1
        if not good or not acyclic(family):
            continue
        valid += 1
        histogram[len(members)] += 1
        for i in range(len(members)+1):
            for subset in combinations(members, i):
                joint[subset] += 1
                residual = [v for j in subset for v in cliques[j] if v != 0]
                assert len(set(residual)) == len(residual)
        live = 1 << len(through)
        survival[0] += live
        for j, i in enumerate(through, 1):
            if i in members:
                live //= 2
            survival[j] += live

    assert valid
    a = len(through) * Q(2)**(1-m) * comb(m-1, s-1) * Q(1, 3)**(s-1) * Q(2, 3)**(m-s)
    assert Q(raw, total)*Q(2)**(1-s) == a
    assert sum(2**j*v for j, v in histogram.items()) == sum(joint.values())
    thinned = Q(1)
    for j in range(1, len(survival)):
        thinned *= Q(survival[j], survival[j-1])
    assert thinned == sum(Q(1, 2)**j * v for j, v in histogram.items())/valid
    print(f"Restriction n={n}, k={k}: {valid:,}/{total:,} admissible, "
          f"thinned survival {thinned}, histogram {sorted(histogram.items())}.")


def finite_ratios():
    with localcontext() as ctx:
        ctx.prec = 70
        two = D(2)
        e = D(1).exp()
        limit = D(10)*D(-6).exp()/(two*PI).sqrt()
        print(f"Asymptotic lambda/log(w): {limit:.12f} (decimal).")
        assert limit < D('0.01')
        for k in (64, 128, 512, 2048, 8192):
            K = D(k)
            value = (two.sqrt()/e) * two**(k//2) * (
                K + K.ln()/2 + K.ln().ln() - 8)
            # At large k, approximate n before flooring. Never interpret
            # this as a certified integer evaluation of n.
            n = int(value)
            m = comb(k, 2)
            # Work with a scaled product, avoiding a binomial of ~k^2 bits.
            log_load = (K-2)*D(n).ln() - D(factorial(k-2)).ln() + (1-m)*two.ln()
            for j in range(2, k):
                log_load += (1-D(j)/n).ln()
            load = log_load.exp()
            approx = D(-6).exp()*K.ln()/(two*PI).sqrt()
            if k <= 512:
                exact_at_n = D(comb(n-2, k-2))/two**(m-1)
                assert abs(load/exact_at_n - 1) < D("1e-56")
            print(f"k={k:4d}, load / asymptotic equivalent = {load/approx:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    pattern_check()
    restriction_check(5, 3)
    restriction_check(5, 4)
    finite_ratios()
