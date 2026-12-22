"""Independent exact test of the symmetric order-two classification in critical.md."""
from fractions import Fraction
from itertools import combinations


def simplex(cols):
    """Are these points affinely independent with the origin in their hull?"""
    k = len(cols)
    rows = [[Fraction(x) for x in row]+[Fraction(0)] for row in zip(*cols)]
    rows.append([Fraction(1)]*(k+1))
    for i in range(k):
        p = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if p is None:
            return False
        rows[p], rows[i] = rows[i], rows[p]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(len(rows)):
            if j != i and rows[j][i]:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return all(not row[-1] for row in rows[k:]) and all(row[-1] >= 0 for row in rows[:k])


def possible(b, j):
    """All feasible layer sets when the j-block moment is omitted (0 = none).

    Average over permutations within the block and its complement. The sums
    U and R determine all required moments after this averaging.
    """
    m = b-j
    points = []
    for U in range(-j, j+1, 2):
        for R in range(-m, m+1, 2):
            vec = (R, R*R-m)
            if j:
                vec += (U*R,)
            if j == 2:
                vec += (U,)
            points.append((1 << ((U+R+b)//2), vec))
    minimal = set()
    for k in range(1, len(points[0][1])+2):
        for group in combinations(points, k):
            mask = 0
            for idx, _ in group:
                mask |= idx
            if any(s & mask == s for s in minimal):
                continue
            if simplex([v for _, v in group]):
                minimal.add(mask)
    return {mask for mask in range(1 << (b+1))
            if any(mask & s == s for s in minimal)}


def rule(b, mask):
    layers = [2*j-b for j in range(b+1) if mask >> j & 1]
    lo, hi = [-s for s in layers if s < 0], [s for s in layers if s > 0]
    if not lo or not hi:
        return False
    u, v, U, V = min(lo), min(hi), max(lo), max(hi)
    gap = 0 not in layers and u*v == b+2 and u != v and min(u, v) >= 2
    outer = U*V == b-2 and U != V
    return gap or outer


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for b in range(3, 10):
        full, one, two = [possible(b, j) for j in range(3)]
        observed = (one & two) - full
        predicted = {a for a in range(1 << (b+1)) if rule(b, a)}
        assert observed == predicted, (b, observed ^ predicted)
        print("bits", b, "of", 1 << (b+1), "symmetric supports,", len(observed),
              "need every equation")
