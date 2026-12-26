"""Exact finite tests for phases.tex. Standard library only."""
from collections import Counter
from itertools import combinations, product
from math import comb
from fractions import Fraction as F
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



def equation(eq, known, p):
    w, u, other = eq
    if u is None:
        return add(known[w], known[other], p, -1), 0
    return known[w], form(known[u], known[other], p)



def label_tests(rng):
    cases = repeated = via_reference = half = exceptions = switches = 0
    for p, d in ((2, 4), (3, 4), (2, 6), (5, 2)):
        space = list(product(range(p), repeat=d))
        for rep in range(60):
            parts = [rng.sample(space, rng.randint(1, 5))
                     for _ in range(rng.randint(2, 7))]
            if rep % 6 == 0:
                P = [x for x in space if not any(x[1::2])]
                parts = [rng.sample(P, min(3, len(P))) for _ in range(6)]
            X = [x for A in parts for x in A]
            s = len(X)
            parts_at = [i for i, A in enumerate(parts) for _ in A]
            old = {}
            lost, bases, tests = [], [], []
            E = total_loss = 0
            for j, v in enumerate(X):
                row, by_vector = {}, {}
                for i in range(j):
                    if parts_at[i] == parts_at[j]:
                        continue
                    key = (parts_at[i], parts_at[j], form(X[i], v, p))
                    if key not in old:
                        old[key] = i, j
                        continue
                    a, b = old[key]
                    if b == j:
                        eq = (i, None, a)
                    else:
                        eq = (i, a, b)
                    u, value = equation(eq, X[:j], p)
                    assert form(u, v, p) == value
                    row[i] = eq
                    by_vector[u] = eq
                U, basis = span(by_vector, p, d)
                for i, (w, u, a) in row.items():
                    assert X[i] in U if u is not None else add(X[i], X[a], p, -1) in U
                bases.append(basis)
                lost.append(row)
                tests.append([by_vector[u] for u in basis])
                r = len(basis)
                alternative = len(row)*(d-r)
                switches += int(alternative > E+r)
                E = max(E+r, alternative)
                total_loss += len(row)
                assert E*(j+1) >= d*total_loss
            S = len(old)+sum(comb(len(A), 2) for A in parts)
            assert total_loss == comb(s, 2)-S
            repeated += total_loss


            eps = F(1, 10) if rep % 2 else F(1, 100)
            a = [F(len(B), d) for B in bases]
            b = a[:]
            refs = {}
            assigned = {}
            for j in range(s):
                bad = [i for i in lost[j] if b[i]+a[j] < 1-eps]
                if len(bad) >= eps*s:
                    refs[j] = span(bases[j], p, d)[0]
                    for i in bad:
                        assigned[i] = j
                        b[i] = 1-a[j]
            assert len(refs)*eps**2 <= 1

            def possible(i, prefix):
                if i in assigned:
                    j = assigned[i]
                    _, u, t = lost[j][i]
                    shift = space[0] if u is not None else prefix[t]
                    return sorted(add(x, shift, p) for x in refs[j])
                eqs = [equation(eq, prefix, p) for eq in tests[i]]
                return [x for x in space if all(form(u, x, p) == v for u, v in eqs)]

            message = [possible(i, X[:i]).index(x) for i, x in enumerate(X)]
            decoded = []
            for i, idx in enumerate(message):
                options = possible(i, decoded)
                assert len(options) == p**int(d*(1-b[i]))
                decoded.append(options[idx])
            assert decoded == X
            via_reference += len(assigned)
            c = [min(F(1), z/(1-eps)) for z in b]
            cuts = sorted({F(0), F(1, 2)} | {min(v, 1-v) for v in c})
            avg, best = F(0), None
            for left, right in zip(cuts, cuts[1:]):
                t = (left+right)/2
                choices = [0 if u < t else 2 if u > 1-t else 1 for u in c]
                avg += (right-left)*sum(choices)
                if best is None or sum(choices) < sum(best):
                    best = choices
            assert avg == sum(c) and sum(best) <= 2*avg
            exc = sum(best[i]+best[j] < 2 for j in range(s) for i in lost[j])
            assert exc <= eps*s*s
            exceptions += exc
            half += best.count(1)
            lowest = [min(best[i] for i in range(s) if parts_at[i] == j)
                      for j in range(len(parts))]
            z, h = best.count(0), best.count(1)
            w, f = lowest.count(0), lowest.count(2)
            assert S+exc >= comb(z, 2)+z*h+comb(len(parts)-w, 2)+w*f
            cases += 1
    print("tuples, lost pairs, reference uses, half weights, exceptions, switches",
          cases, repeated, via_reference, half, exceptions, switches)
    assert via_reference and switches and half


def optimisation():
    # z,b,c,w,t,f in units of 1/8; gamma, delta and rho also in eighths.
    tested = feasible = beyond = isotropic = 0
    for de in (1, 2, 3):
        ga = de+4
        for rho in range(0, 25, 2):
            R = 8+rho-ga
            q = min(F(R), F(8+rho, 2))
            C1 = q*(8+rho-q)/ga
            C2 = F(rho*rho, 4*de)
            C = max(C1, C2)
            for z in range(17):
                for b in range(17-z):
                    for c in range(17-z-b):
                        y = z+b+c
                        for f in range(c+1):
                            for t in range(f, f+b+1):
                                w = z if rho >= 2*f else 0
                                phi = (rho*(w+t)+(8-ga)*z-de*b-ga*c
                                       -z*z-2*z*b-t*t-2*w*f)
                                tested += 1
                                if phi >= 0:
                                    feasible += 1
                                    assert y <= C
            # Try the smallest grid size strictly larger than the claimed optimum.
            # For given f the coefficient of w is rho-2f, so test its best endpoint.
            y = int(C)+1
            for z in range(y+1):
                for b in range(y+1-z):
                    c = y-z-b
                    base = (8-ga)*z-de*b-ga*c-z*z-2*z*b
                    for f in range(c+1):
                        best = base+max(0, rho-2*f)*z
                        for t in range(f, f+b+1):
                            assert best+t*(rho-t) < 0
                        beyond += b+1
                        if C2 > C1:
                            isotropic += b+1
    print("parameter tuples and feasible bounds", tested, feasible)
    print("strictly above optimum, including final regime", beyond, isotropic)


def overlap():
    profiles = 0
    for B in (1, 2, 3, 5, 6, 7):
        for A in range(B+1, 42):
            q = min(F(A-B), F(A, 2))
            tau = (A-q)/B
            a = int(tau)
            theta = tau-a
            if theta:
                assert A-B*(a+1) > q*theta
            else:
                assert A-B*a == q
            for scale in (20, 40):
                g = int(scale*F(9, 10)*q)
                n = int(g*theta)
                assert g > 0
                for h in range(1, g+1):
                    assert scale*(h*(A-B*a)-B*min(h, n)) > h*h
                profiles += 1
    # Verify the hypergeometric probability by enumeration.
    cases = 0
    for H in (2, 3, 4):
        V = H**2
        for m in range(1, H+1):
            hits = Counter(sum(x < H for x in A) for A in combinations(range(V), m))
            for j in range(m+1):
                assert hits[j] == comb(H, j)*comb(V-H, m-j)
                probability = F(comb(H, j)*comb(m, j), comb(V, j))
                probability *= F(comb(V-H, m-j), comb(V-j, m-j))
                assert probability == F(hits[j], comb(V, m))
                cases += 1
    print("two-level profiles and hit counts", profiles, cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    label_tests(Random(1029030))
    optimisation()
    overlap()
