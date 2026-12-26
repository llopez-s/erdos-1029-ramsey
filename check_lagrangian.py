"""Exact finite tests for lagrangian.tex. Standard library only."""
from collections import Counter
from itertools import combinations, product
from math import comb, prod, isqrt
from fractions import Fraction as F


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


def all_subspaces(E, p):
    levels = [{frozenset(E[:1])}]
    for _ in range(4):
        next_level = set()
        for S in levels[-1]:
            for x in E:
                if x not in S:
                    next_level.add(frozenset(add(w, x, p, a) for w in S for a in range(p)))
        levels.append(next_level)
    return levels


def perpendicular(A, E, p):
    return frozenset(x for x in E if all(form(x, v, p) == 0 for v in A))


def survival(V, m, size):
    return F(comb(m, size), comb(V, size)) if size <= m else F(0)


def geometry(p):
    E = list(product(range(p), repeat=4))
    levels = all_subspaces(E, p)
    H, V = p**2, p**4
    L = [P for P in levels[2] if perpendicular(P, E, p) == P]
    assert len(L) == (p+1)*(p*p+1)
    for r in range(3):
        for S in levels[r]:
            if S <= perpendicular(S, E, p):
                assert sum(S <= P for P in L) == prod(p**i+1 for i in range(1, 3-r))
    counts = Counter(len(P & Q) for P in L for Q in L)
    assert counts == {1: len(L)*p**3, p: len(L)*p*(p+1), p*p: len(L)}
    print("field, Lagrangians, ordered intersection counts", p, len(L),
          *[counts[p**j] for j in range(3)])

    checks = 0
    P = L[0]
    for r in range(3):
        Q = next(T for T in L if len(T & P) == p**r)
        for t in (1, 2, 3):
            hist = Counter(len(set(X) & set(Y)) for X in combinations(P, t)
                           for Y in combinations(Q, t))
            pairs = comb(H, t)**2
            assert sum(hist.values()) == pairs
            for u in range(1, t+1):
                moment = sum(comb(j, u)*count for j, count in hist.items())
                assert moment == comb(p**r, u)*comb(H-u, t-u)**2
                assert F(moment, pairs) <= comb(p**r, u)*F(t, H)**(2*u)
            for m in (H-1, H, 2*H):
                base = survival(V, m, t)
                exact = F(0)
                bound = F(1)
                for u, count in hist.items():
                    ratio = survival(V, m, 2*t-u)/(base*base)
                    assert ratio*survival(V, m, u) <= 1
                    exact += F(count, pairs)*2**comb(u, 2)*ratio
                    if u:
                        bound += comb(p**r, u)*F(t, H)**(2*u)*2**comb(u, 2)/survival(V, m, u)
                assert exact <= bound
                checks += 1
    print("exact overlap checks", checks)
    return E, set().union(*levels)


def decomposition(E, spaces):
    p = 2
    perp = {A: perpendicular(A, E, p) for A in spaces}
    dim = {A: len(A).bit_length()-1 for A in spaces}
    tests = nonzero = 0
    for A, B, C in product(spaces, repeat=3):
        if not (A <= perp[B] and A <= perp[C] and B <= perp[C]):
            continue
        U = frozenset(span(A | B | C, p, 4)[0])
        P = U & perp[U]
        b = 2-dim[P]
        ranks = [dim[S]-dim[P & S] for S in (A, B, C)]
        assert all(S & perp[S] == P & S for S in (A, B, C))
        assert sum(ranks) == dim[U]-dim[P] <= 2*b
        assert all(r % 2 == 0 for r in ranks)
        assert sum(r > b for r in ranks) <= 1
        assert all(dim[S] <= dim[P]+r for S, r in zip((A, B, C), ranks))
        nonzero += int(any(ranks))
        tests += 1
    print("orthogonal triples and triples with nonzero rank", tests, nonzero)


def optimisation():
    tests = 0
    for ell in range(1, 81):
        for A in list(range(1, 5*ell+1)) + [2*ell*ell-1, 2*ell*ell, 2*ell*ell+1]:
            # For Delta = 0 the objective squared is an integral cubic at integers.
            def square(g):
                return g*(2*A+2*ell*g-g*g)
            q = min(2*ell, (2*ell+isqrt(4*ell*ell+6*A))//3)
            assert max(map(square, range(1, 2*ell+1))) == max(square(q), square(min(q+1, 2*ell)))
            if A >= 2*ell*ell:
                assert q == 2*ell and square(q) == 4*A*ell
            tests += 1
    print("integer optimisation cases", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    decomposition(*geometry(2))
    geometry(3)
    optimisation()
