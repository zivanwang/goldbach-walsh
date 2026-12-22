"""Complete addition rule for 24,866. Python 3.10+, no packages.

Keep check_facet.py beside this file. Odd labels p stand for x=(p-1)/2.
The unrestricted experiment includes nonprime odd labels, even 1.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from check_facet import N, B, PRIMES, prime, column, dot, inverse

LABELS = tuple(range(1, 2 << B, 2))
P = frozenset(p for p in LABELS if prime(p))
OLD = frozenset(p for p in P if prime(N-p))
TIGHT = set(PRIMES)
V = {p: column(p) for p in LABELS}
EXTRA = {201, 1681, 2675, 3241, 6693}
SWAPS = [
    ({397, 4423}, {1453, 5349}, {5521, 6203}),
    ({397, 4273, 5419}, {297, 5475, 6203}, {5349, 5521, 6329}),
    ({397, 3217}, {157, 5521}, {297, 5349, 5475, 6329}),
]
PAIRS = {(297, 5521), (5349, 5521), (5349, 6203),
         (5475, 5521), (5521, 6329), (6203, 6329)}


def matrix(ps):
    return list(zip(*(V[p] for p in ps)))


def minimum(extra, remove, add):
    # Positive weights and a matching linear lower bound on the total added mass.
    extra = set(extra)
    A = (TIGHT-remove) | add | extra
    assert len(A) == 79 and A-extra <= OLD and extra.isdisjoint(OLD)
    ps = sorted(A)
    D, cols = inverse([[1]*79]+matrix(ps))
    w = cols[0]
    assert min(w) > 0 and sum(w) == D
    y = [sum(c for p, c in zip(ps, v) if p in extra) for v in cols]
    assert 0 < y[0] < D
    for p in OLD | extra:
        value = y[0]+dot(y[1:], V[p])
        assert value <= D*int(p in extra)
        assert (value == D*int(p in extra)) == (p in A)
    return Fraction(y[0], D)


def classify():
    assert N == 24866 and len(P) == 1027 and len(OLD) == 136 and TIGHT <= OLD
    D, cols = inverse(matrix(PRIMES))
    R = list(zip(*cols))
    C = [sum(c) for c in cols]
    assert all(dot(C, V[p]) >= D for p in OLD)
    assert all((dot(C, V[p]) == D) == (p in TIGHT) for p in OLD)
    # For these points positive weights on the original face and one new
    # column meet the lower bound from C.
    costs = {}
    for p in LABELS:
        if dot(C, V[p]) >= 0:
            continue
        w = [-dot(row, V[p]) for row in R]
        if min(w) > 0:
            costs[p] = Fraction(D, D+sum(w))
    assert len(costs) == 1962 and not (EXTRA & P)
    for p in EXTRA:
        omit = 4423 if p == 3241 else 397
        costs[p] = minimum([p], {omit}, {157})
    S = set(costs)
    assert len(S) == 1967 and len(S & P) == 435 and S.isdisjoint(OLD)

    cuts = []
    for remove, add, other in SWAPS:
        ps = sorted((TIGHT-remove) | add)
        assert len(ps) == 78
        d, columns = inverse(matrix(ps))
        y = [sum(c) for c in columns]
        values = {p: dot(y, V[p]) for p in LABELS}
        assert all(values[p] >= d for p in OLD) and 0 not in values.values()
        negative = {p for p in LABELS if values[p] < 0}
        assert negative == S | other
        cuts.append(negative)
    active = sorted(set.union(*cuts)-S)
    assert active == [297, 5349, 5475, 5521, 6203, 6329]
    # Each set hitting the three tests must contain a singleton or a
    # listed pair. The rest of the cube is invisible to all three tests.
    for k in range(len(active)+1):
        for u in combinations(active, k):
            seen = all(set(u) & c for c in cuts)
            assert seen == any(a in u and b in u for a, b in PAIRS)
    combined = {}
    for a, b in sorted(PAIRS):
        if a == 5349:
            drop, use = {397}, set()
        elif a == 6203:
            drop, use = {397, 4423}, {157}
        else:
            drop, use = {397, 3217}, {157}
        combined[a, b] = minimum([a, b], drop, use)
    assert set.intersection(*cuts) == S
    assert {x for x in PAIRS if set(x) <= P} == {(5521, 6329), (6203, 6329)}
    assert all((not (p in cuts[0] and p in cuts[2])) or p in S for p in P)
    assert min(LABELS, key=lambda p: dot(C, V[p])) == 4001
    assert sum(dot(C, v) == dot(C, V[4001]) for v in V.values()) == 1
    assert costs[4001] == Fraction(323787, 309531377369)
    assert dot(C, V[5689]) == -6718776160464
    assert min(dot(C, V[p]) for p in P-S) == -73202098752
    assert all(costs[p] == Fraction(D, D-dot(C, V[p])) for p in S & P)
    assert {p for p in P-S if dot(C, V[p]) < 0} == {1453, 5521, 6203}
    return costs, combined, cuts


def nearby(costs):
    U = set(costs) & P
    def on(n):
        return {p for p in U if prime(n-p)}
    left, right = on(N-2), on(N+2)
    assert (len(left), len(right), len(left & right)) == (120, 64, 15)
    assert min(left & right, key=costs.get) == 7937
    assert 4001 in on(N-8) & on(N+8)

    def omega(n):
        k = 0
        d = 2
        while d*d <= n:
            while n % d == 0:
                n //= d
                k += 1
            d += 1
        return k+int(n > 1)

    hist = Counter(omega(N-p) for p in U)
    assert hist == {2: 155, 3: 163, 4: 77, 5: 29, 6: 7, 7: 3, 8: 1}
    assert [min((p for p in U if omega(N-p) == j), key=costs.get)
            for j in (2, 3)] == [4003, 8101]
    assert N-4001 == 3*5*13*107 and N-4003 == 31*673 and N-8101 == 5*7*479
    fast = {p for p in left & right if omega(N-p) <= 4}
    assert len(fast) == 12 and min(fast, key=costs.get) == 3347
    assert N-3347 == 27*797 and costs[3347] == Fraction(323787, 134078465777)
    gaps = {}
    for h in range(2, 28, 2):
        for p in on(N-h) | on(N+h):
            gaps.setdefault(p, h)
    assert set(gaps) == U and {p for p in U if gaps[p] == 26} == {5231}
    print("nearest shift histogram", sorted(Counter(gaps.values()).items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    costs, combo, cuts = classify()
    print("singles, pairs, prime singles", len(costs), len(combo), len(P & set(costs)))
    print("best", min(costs, key=costs.get), min(costs.values()))
    for pair, v in combo.items():
        print(pair, v, float(v))
    nearby(costs)
