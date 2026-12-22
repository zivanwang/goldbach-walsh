"""Finite cross-checks for the two infinite families proved in critical.md.

No external dependencies. Use Python 3.10+ with assertions enabled.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def layer_mean(m, s, h):
    """Mean product at h specified positions, given the sum of m signs."""
    assert abs(s) <= m and (m-s) % 2 == 0 and 0 <= h <= m
    neg = (m-s)//2
    return F(sum((-1)**j * comb(neg, j) * comb(m-neg, h-j)
                 for j in range(h+1)), comb(m, h))


def axis_law(t, param, size):
    """Enumerate a distinguished block, then the layer of its complement."""
    if t == 2:
        b = param**2+1
        delta = [0, 1, -1][size]
    else:
        b = 12*param**2+1
        delta = [0, 1, F(-2, 3), F(2, 3)][size]
    m = b-size
    for block in product([-1, 1], repeat=size):
        mass = F(1+delta*prod(block), 2**size)
        if not mass:
            continue
        c = 1-sum(block)
        if t == 2:
            r = param
            weights = [(c-r, F(r+c, 2*r)), (c+r, F(r-c, 2*r))]
        else:
            r = 6*param
            v = m+c*c
            weights = [(c-r, F(v+c*r, 2*r*r)),
                       (c, 1-F(v, r*r)),
                       (c+r, F(v-c*r, 2*r*r))]
        assert sum(w for _, w in weights) == 1
        for R, w in weights:
            assert w >= 0 and mass > 0
            assert abs(R) <= m and (m-R) % 2 == 0
            assert (R+sum(block)-1)**2 == r*r or (t == 3 and R == c)
            yield block, R, w*mass


def check(t, param):
    if t == 2:
        b, h, u = param**2+1, 1, [0, 1, -1]
        optimum = F(2, b*(b+1))
    else:
        b, h, u = 12*param**2+1, 2, [0, 2, -3, 3]
        optimum = F(4, b*(b*b+3))
    assert optimum == F(h, sum(abs(u[j])*comb(b, j) for j in range(1, t+1)))
    for j in range(1, t+1):
        law = list(axis_law(t, param, j))
        assert sum(w for _, _, w in law) == 1
        # The identity is checked independently using the hypergeometric law.
        for block, R, _ in law:
            S = sum(block)+R
            assert sum(u[l]*comb(b, l)*layer_mean(b, S, l)
                       for l in range(1, t+1)) == h
        # Permuting positions within either block does not change the law.
        for inside in range(j+1):
            for outside in range(t-inside+1):
                if not inside+outside:
                    continue
                moment = sum(w*prod(block[:inside])*layer_mean(b-j, R, outside)
                             for block, R, w in law)
                target = F(h, u[j]) if (inside, outside) == (j, 0) else 0
                assert moment == target, (b, j, inside, outside, moment)
    if t == 3:
        s = 6*param**2 + 3*param
        plus = [(b+1)//2 + a*3*param for a in (-1, 0, 1)]
        assert plus[0] == b-s and plus[-1] >= s
        assert max(y-x for x, y in zip(plus, plus[1:])) <= b-s+1
    return b, sum(comb(b, j) for j in range(1, t+1)), optimum


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for t, start in [(2, 2), (3, 1)]:
        for a in range(start, start+40):
            b, count, delta = check(t, a)
            if a == start:
                print("order", t, "bits", b, "indispensable equations", count,
                      "sharp bias", delta)
        print("verified 40 parameters for order", t)
