"""Which extra constraints force a single repair? Python 3.10+.

All assertions use exact integers. The two data tables supply labels only.
Pass --quick to verify the two highlighted single triples without scanning
the others or checking the full third-order optima and error thresholds.
"""
from fractions import Fraction
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import sys

from check_additions import B, P, V, PRIMES, LABELS, classify, matrix, dot, inverse

TRIPLES = list(combinations(range(B), 3))
BEST = {
    "prime": (Fraction(122011659786315, 74164846549748384), (3, 7, 11)),
    "cube": (Fraction(54525537430283, 127669129145690704), (1, 3, 10)),
}


def general_test():
    D, cols = inverse(matrix(PRIMES))
    C = [sum(c) for c in cols]
    M = abs(C[1])
    assert C[1] == -776191542300 and M == max(map(abs, C[:B]))
    L = sum(map(abs, C))
    delta = 0
    for r in zip(*cols):
        h = sum(map(abs, r))
        error = sum(abs(c*h-L*x) for c, x in zip(C, r))
        delta = max(delta, Fraction(error, h))
    assert delta == Fraction(9390794004824910177, 24166861) < M
    assert Fraction(D, D+M) == Fraction(431716, 21561307891)
    assert Fraction(6, 1000) < (M-delta)/(2*L-M+delta)
    print("inverse test", delta, "<", M, "mass guarantee", (M-delta)/(2*(L-delta)))
    return C, M


def solve(A, b):
    # Fraction-free elimination. The final integer identity is the proof.
    n = len(b)
    a = [list(row)+[v] for row, v in zip(A, b)]
    assert len(a) == n and all(len(row) == n+1 for row in a)
    d = 1
    for k in range(n-1):
        t = next(i for i in range(k, n) if a[i][k])
        a[t], a[k] = a[k], a[t]
        row = a[k]
        pivot = row[k]
        for i in range(k+1, n):
            v = a[i]
            u = v[k]
            v[k+1:] = [(x*pivot-u*y)//d for x, y in zip(v[k+1:], row[k+1:])]
        d = pivot
    D = abs(a[-1][n-1])
    assert D > 0
    w = [0]*n
    for i in range(n-1, -1, -1):
        w[i] = (D*a[i][n]-dot(a[i][i+1:n], w[i+1:]))//a[i][i]
    g = gcd(D, *w)
    w = [x//g for x in w]
    D //= g
    assert all(dot(row, w) == v*D for row, v in zip(A, b))
    return D, w


def optimum(ps, allowed, singles, probes):
    def col(p):
        v = V[p]
        return [1]+v+[v[i]*v[j]*v[k] for i, j, k in probes]

    n = 79+len(probes)
    assert len(ps) == len(set(ps)) == n and set(ps) <= set(allowed)
    A = [col(p) for p in ps]
    c = [int(p in singles) for p in ps]
    D, w = solve(list(zip(*A)), [1]+[0]*(n-1))
    E, y = solve(A, c)
    assert min(w) >= 0 and sum(w) == D
    assert all(dot(col(p), y) <= E*int(p in singles) for p in allowed)
    value = Fraction(y[0], E)
    assert value == Fraction(dot(c, w), D)
    return value


def radius(allowed, singles, raw):
    # Minimize the largest absolute moment while avoiding every single.
    ps, rows = raw
    q = len(ps)
    pool = set(allowed)-singles
    assert q == len(rows) == len(set(ps)) and set(ps) <= pool
    assert all(1 <= abs(t) <= 298 for t in rows)
    assert len(set(map(abs, rows))) == q

    def col(p):
        v = V[p]
        return v+[v[i]*v[j]*v[k] for i, j, k in TRIPLES]

    def chosen(p):
        v = col(p)
        return [v[t-1] if t > 0 else -v[-t-1] for t in rows]

    A = [chosen(p) for p in ps]
    D, w = solve(list(zip(*A)), [1]*q)
    E, y = solve(A, [1]*q)
    assert min(w) >= 0 and min(y) >= 0
    assert all(abs(dot(row, w)) <= D for row in zip(*(col(p) for p in ps)))
    assert all(dot(chosen(p), y) >= E for p in pool)
    assert Fraction(D, sum(w)) == Fraction(E, sum(y))
    return Fraction(D, sum(w))


def table(name):
    return json.loads(Path(__file__).with_name(name).read_bytes())


def main(quick):
    C, M = general_test()
    costs, _, _ = classify()
    singles = set(costs)
    cases = table("triples.json")
    for mode, tab in [("prime", sorted(P)), ("cube", LABELS)]:
        deep = {p for p in tab if dot(C, V[p]) <= -M}
        assert deep <= singles and len(deep) == (373 if mode == "prime" else 1666)
        assert min(dot(C, V[p]) for p in tab if p not in singles) == -73202098752
        assert len(cases[mode]) == len(TRIPLES) == 220
        results = []
        for t, ps in zip(TRIPLES, cases[mode]):
            if quick and t != BEST[mode][1]:
                continue
            results.append((optimum(ps, tab, singles, [t]), t))
        assert max(results) == BEST[mode]
        print(mode, "best", max(results))
        if quick:
            continue
        count = sum(value > 0 for value, t in results)
        assert count == (195 if mode == "prime" else 88)
        assert sum(value == BEST[mode][0] for value, t in results) == 1
        ps = table("order3.json")[mode]
        value = optimum(ps, tab, singles, TRIPLES)
        scale = 10**12
        assert int(value*scale) == (153097749986 if mode == "prime" else 62632506968)
        print(mode, "positive triples", count, "all triples", value, float(value))
        eps = radius(tab, singles, table("robust3.json")[mode])
        assert int(eps*scale) == (35837025844 if mode == "prime" else 22009790418)
        print(mode, "sharp error", eps, float(eps))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main("--quick" in sys.argv)
