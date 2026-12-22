"""Adaptive bit moves on three-factor Goldbach layers. Python 3.10+, NumPy.

    python -B check_adaptive.py
    python -B check_adaptive.py --small
    python -B check_adaptive.py --small --integer

--integer uses an additional all-int64 check of the large matrix products.
Floating point search proposes weights. It never certifies infeasibility.
"""
import os
from argparse import ArgumentParser
from itertools import combinations
from math import isqrt

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def dual_certificates():
    # radius, least allowed absolute step, width, linear, quadratic,
    # number of ordinary moves, exceptional lower bounds at residue sign +1
    rows = [
        (4, 2, 3, [-1, 1, 2], [-3, 0, 0], 12, (2, -2)),
        (8, 4, 4, [-2, 2, -2, -4], [1, -1, 0, -6, 0, 0], 40, (-6, -2)),
        (10, 2, 4, [2, -2, 2, 0], [1, -2, 0, 2, 0, 0], 32, (-10, 4)),
    ]
    for radius, lo, r, lin, quad, count, exception in rows:
        def evaluate(u, direction):
            eps = [1-2*(u >> i & 1) for i in range(r)]
            linear = sum(a*b for a, b in zip(lin, eps))
            quadratic = sum(a*x*y for a, (x, y) in zip(quad, combinations(eps, 2)))
            return direction*linear + quadratic

        edges = [(u, v, evaluate(u, 1)+evaluate(v, -1))
                 for u in range(1 << r) for v in range(1 << r)
                 if lo <= abs(2*(v-u)) <= radius
                 and ((u ^ v).bit_count() == 2 if radius == 10
                      else (u ^ v).bit_count() <= 2)]
        ordinary = [f for u, v, f in edges if 2*(v-u) % 3 != 2]
        assert len(ordinary) == count and min(ordinary) == 2
        for code, bounds in ((1, exception), ((1 << r)-2, exception[::-1])):
            assert min(f for u, v, f in edges if u == code) == bounds[0]
            assert min(f for u, v, f in edges if v == code) == bounds[1]
            assert 2*9 > sum(max(0, 2-b) for b in bounds)
        print("excluded radius", radius, "ordinary moves", count, flush=True)


def odd_primes(n):
    # S[i] tests 2*i+1. All summands below are odd and at most n-1.
    S = np.ones(n//2, dtype=np.bool_)
    S[0] = False
    for d in range(3, isqrt(n)+1, 2):
        if S[d//2]:
            S[d*d//2::d] = False
    return S


def exactly_three(q, S):
    v = q.copy()
    hits = np.zeros(len(v), dtype=np.int8)
    for d in range(3, isqrt(int(v.max()))+1, 2):
        if not S[d//2]:
            continue
        k = np.flatnonzero((v >= d*d) & (hits < 3))
        if not len(k):
            break
        k = k[v[k] % d == 0]
        while len(k):
            v[k] //= d
            hits[k] += 1
            k = k[(v[k] >= d*d) & (hits[k] < 3) & (v[k] % d == 0)]
    return (hits == 2) & S[v//2]


def mapping(n, rule):
    assert n % 3 in (1, 2)
    if rule == 12:
        # Equal-size two-bit blocks exchange places.
        return {v: 4*(v % 4)+v//4 for v in range(16) if v.bit_count() % 2}, 16
    i, j = (0, 1) if rule == 6 else (2, 0)
    s = 1 if n % 3 == 1 else -1
    width = 2 << max(i, j)
    return {v: v ^ (1 << i) ^ ((1 << j) if s*(1-2*(v >> i & 1)) == 1 else 0)
            for v in range(width)}, width


def sample(n, S, rule):
    mapping_low, width = mapping(n, rule)
    size = 1 << (n.bit_length()-3)
    end = n//2-1
    blocks = []
    for i, j in mapping_low.items():
        # Prime p, prime p', prime n-p'. Only the low block changes.
        mask = (S[i:size:width] & S[j:size:width] &
                S[end-j:end-size:-width][:size//width])
        blocks.append(width*np.flatnonzero(mask)+i)
    x = np.sort(np.concatenate(blocks))
    x = x[exactly_three(n-2*x-1, S)]
    y = np.array([int(a)//width*width+mapping_low[int(a) % width] for a in x])
    assert S[x].all() and S[y].all() and S[end-y].all()
    assert len(np.unique(y)) == len(x) and not np.intersect1d(x, y).size
    assert max(int(d).bit_count() for d in x ^ y) == 2
    if rule == 12:
        assert all(int(d).bit_count() == 2 for d in x ^ y)
    steps = 2*(y-x)
    assert int(max(abs(steps))) == rule and (rule == 6 or min(abs(steps)) > 2)
    return x, y


def equations(b, t, rule):
    base = [u for k in range(t+1) for u in combinations(range(b), k)]
    if rule == 12:
        # On this support the low four character equals -1.
        return [u for u in base if len(set(u) & set(range(4))) < 2
                or (len(set(u) & set(range(4))) == 2 and 0 in u)]
    i, j = (0, 1) if rule == 6 else (2, 0)
    other = [u for u in range(b) if u not in (i, j)]
    return base+[tuple(sorted((i, j)+tail)) for tail in combinations(other, t-1)]


def matrix(x, b, rows):
    bits = (1-2*((x[None, :] >> np.arange(b)[:, None]) & 1)).astype(np.int8)
    V = np.ones((len(rows), len(x)), dtype=np.int8)
    for i, row in enumerate(rows):
        for j in row:
            V[i] *= bits[j]
    return V

def check_pullbacks(n, b, t, rule, rows):
    # Compare characters on every low state in the rule. The high part is unchanged.
    low, width = mapping(n, rule)
    k = width.bit_length()-1
    def pattern(words, digits):
        return tuple((-1)**sum(v >> i & 1 for i in digits) for v in words)
    available = set()
    for row in rows[1:]:
        u = tuple(i for i in row if i < k)
        v = tuple(i for i in row if i >= k)
        p = pattern(low, u)
        available.add((p, v))
        available.add((tuple(-j for j in p), v))
    for h in range(1, t+1):
        for row in combinations(range(b), h):
            u = tuple(i for i in row if i < k)
            v = tuple(i for i in row if i >= k)
            assert (pattern(low, u), v) in available
            assert (pattern(low.values(), u), v) in available


def proposal(V):
    d, m = V.shape
    A = V.astype(np.float64)
    G = A @ A.T
    inv = np.linalg.inv(G)
    z = (A.T @ inv[:, 0])*m
    for iteration in range(1500):
        u = np.maximum(z, 0.002)
        v = 2*u-z
        r = A @ v
        r[0] -= m
        w = v-A.T @ (inv @ r)
        if w.min() > 2e-7:
            return w, inv
        z += w-u
    raise ArithmeticError("inconclusive floating proposal")


def positive(V, integer):
    d, m = V.shape
    assert d <= 3000 and m <= 15000 and V.dtype == np.int8
    assert int(abs(V).max()) == 1 and (V[0] == 1).all()
    w, inv = proposal(V)
    H, scale = 1 << 31, 1 << 32
    assert np.isfinite(inv).all() and np.max(np.abs(inv)) < 1
    assert np.isfinite(w).all() and 0 < min(w) <= max(w) < 1000
    T = np.rint(inv*H)
    W = np.rint(w*scale).astype(np.int64)
    K = int(np.abs(T).astype(np.int64).sum(axis=0).max())
    assert m*K+H < 2**53
    A = V.astype(np.float64)
    G = A @ A.T
    del A
    R = G @ T
    if integer:
        B = V.astype(np.int64)
        exact = B @ B.T
        assert np.array_equal(exact, G)
        del B
        assert np.array_equal(exact @ np.asfortranarray(T.astype(np.int64)), R)
    R[np.diag_indices(d)] -= H
    assert np.array_equal(R, np.rint(R))
    assert int(np.max(abs(R)))*d < 2**63
    rho = int(np.abs(R).astype(np.int64).sum(axis=0).max())
    assert d*m*(int(max(abs(W)))+scale) < 2**63
    error = V.astype(np.int64) @ W
    error[0] -= m*scale
    E, low = int(abs(error).sum()), int(min(W))
    assert rho < H and low*(H-rho) > K*E
    return rho, K, E, low


def run(n, order, expected, integer):
    S = odd_primes(n)
    b = n.bit_length()-3
    for rule, target in zip((6, 10, 12), expected):
        x, y = sample(n, S, rule)
        assert len(x) == target
        rows = equations(b, order, rule)
        check_pullbacks(n, b, order, rule, rows)
        bound = positive(matrix(x, b, rows), integer)
        print(n, order, rule, len(x), len(rows), bound, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--small", action="store_true")
    p.add_argument("--integer", action="store_true")
    args = p.parse_args()
    dual_certificates()
    run(4194310, 2, (1047, 1349, 505), args.integer)
    if not args.small:
        run(67108870, 3, (9493, 11774, 4678), args.integer)
