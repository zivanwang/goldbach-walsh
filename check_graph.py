"""Prime-pair graph certificates. Python 3.10+, NumPy, assertions on.

check_graph.py verifies the star and the 12-bit complete multipartite tests.
No optimization library is required. graph.json contains only the negative
certificates. Positive tests use integer residuals after a numerical proposal.
"""
import os
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def prime(p):
    return p >= 2 and all(p % k for k in range(2, isqrt(p)+1))


def data(n):
    b = n.bit_length()-3
    p = np.array([v for v in range(3, 2 << b, 2) if prime(v) and prime(n-v)],
                 dtype=np.int64)
    signs = 1-2*((p[None, :] >> (np.arange(b)[:, None]+1)) & 1)
    pairs = list(combinations(range(b), 2))
    return p, pairs, np.vstack([np.ones(len(p), dtype=np.int64), signs,
                                np.stack([signs[i]*signs[j] for i, j in pairs])])


def star():
    p, pairs, V = data(460)
    assert p.tolist() == [3, 11, 17, 29, 41, 59, 71, 101, 107, 113]
    w = np.array([1, 1, 1, 5, 1, 4, 5, 3, 2, 3])
    assert (V[1:7] @ w == 0).all()
    for i, j in pairs:
        assert len(set(zip(V[i+1], V[j+1]))) == 4
    F = V[[7+k for k, e in enumerate(pairs) if 5 in e]]
    c = np.array([1, 2, -2, -1, 3])
    assert min(c @ F) == 1
    for i, (u, v) in enumerate(((41, 107), (3, 71), (71, 113), (59, 107), (3, 29))):
        a, b = p.tolist().index(u), p.tolist().index(v)
        assert (np.delete(F[:, a]+F[:, b], i) == 0).all()
    print("460: every four star products can vanish, all five cannot")


def above_identity(G):
    # Sylvester criterion on G-I. Fraction-free symmetric elimination.
    A = G.tolist()
    n = len(A)
    for j in range(n):
        A[j][j] -= 1
    prev = 1
    for j in range(n):
        u = A[j][j]
        assert u > 0
        for i in range(j+1, n):
            for k in range(i, n):
                v, r = divmod(u*A[i][k]-A[j][i]*A[j][k], prev)
                assert not r
                A[i][k] = v
        prev = u


def positive(V, G, drop):
    # G is the full Gram matrix and G-I was checked positive definite.
    ids = np.ones(len(V), dtype=bool)
    ids[list(drop)] = False
    A = V[ids]
    X = A.astype(float)
    m = A.shape[1]
    H = X.T @ np.linalg.inv(G[np.ix_(ids, ids)].astype(float))
    z = H[:, 0]*m
    for j in range(6000):
        y = np.maximum(z, 0.003)
        u = 2*y-z
        r = X @ u
        r[0] -= m
        d = H @ r
        w = u-d
        if w.min() > 2e-6:
            break
        z = y-d
    else:
        raise ArithmeticError(("inconclusive positive proposal", drop))
    scale = 1 << 32
    assert np.isfinite(w).all() and w.max() < 1000
    W = np.rint(w*scale).astype(np.int64)
    assert int(abs(W).max())*m+m*scale < 2**63
    residual = A @ W
    residual[0] -= m*scale
    assert sum(int(v)**2 for v in residual) < int(W.min())**2 and W.min() > 0


def partitions(m, k):
    # First block contains the least unassigned bit.
    if k == 1:
        yield (m,)
        return
    if m.bit_count() < k:
        return
    first = m & -m
    rest = m ^ first
    a = rest
    while True:
        if (rest ^ a).bit_count() >= k-1:
            for tail in partitions(rest ^ a, k-1):
                yield (first | a,)+tail
        if not a:
            break
        a = (a-1) & rest

def main():
    star()
    p, edges, V = data(24476)
    assert len(p) == 140 and V.shape == (79, 140)
    G = V @ V.T
    above_identity(G)
    full = (1 << 12)-1
    fp = Path(__file__).with_name("graph.json")
    obj = json.loads(fp.read_bytes())

    def inside(m):
        return tuple(j for j, (r, s) in enumerate(edges, 13)
                     if (m >> r) & (m >> s) & 1)

    def negative(coeff, forbidden):
        assert len(coeff) == 78 and all(type(c) is int for c in coeff)
        assert not any(coeff[i-1] for i in forbidden)
        assert sum(map(abs, coeff)) < 2**63
        assert min(np.array(coeff, dtype=np.int64) @ V[1:]) > 0

    def bits(t):
        assert len(set(t)) == len(t) and all(0 <= i < 12 for i in t)
        return sum(1 << i for i in t)

    # All terms remain available except products within an independent set.
    D = {m: inside(m) for m in range(4096)}
    critical = {full ^ bits(c): a for c, a in obj["covers"]}
    assert len(critical) == 3 and all(m.bit_count() == 6 for m in critical)
    for m in range(4096):
        if m.bit_count() in (6, 7):
            if m in critical:
                negative(critical[m], D[m])
            else:
                positive(V, G, D[m])
    print("24476: minimum vertex cover 6, exactly three possible covers of size 6",
          flush=True)

    # Completing a graph can only add moment equations.
    # Simple degree <=1 at two vertices means either one mutual edge
    # or at most one neighbor outside those two for each vertex.
    incident = [{k for k, e in enumerate(edges, 13) if i in e} for i in range(12)]
    negative(obj["isolate"], incident[7] | {8})
    count = 0
    for i, j in edges:
        both = incident[i] & incident[j]
        assert len(both) == 1
        union = incident[i] | incident[j]
        positive(V, G, union-both)
        count += 1
        for a in incident[i]-both:
            for b in incident[j]-both:
                positive(V, G, union-{a, b})
                count += 1
    assert count == 6666
    print("24476: at least 11 vertices of degree >=2, attained", flush=True)

    groups = obj["colors"]
    assert len(groups) == 4 and sorted(sum(groups, [])) == list(range(12))
    # Put the anchor in the first group, so even some linear terms vanish.
    forbidden = [r+1 for r in groups[0]]+[i for g in groups for i in D[bits(g)]]
    negative(obj["cut"], forbidden)
    count = tested = 0
    for cells in partitions(full, 3):
        count += 1
        if any(c.bit_count() >= 7 or (c.bit_count() == 6 and c not in critical)
               for c in cells):
            continue  # already covered by a positive independent-set test
        positive(V, G, tuple(j for c in cells for j in D[c]))
        tested += 1
    assert count == 86526
    print("24476: all", count, "three-partitions verified,", tested,
          "directly. Four colors suffice for failure.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
