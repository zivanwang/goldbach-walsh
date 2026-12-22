"""Which groups of Walsh equations can be satisfied simultaneously?

Run python -B check_subsets.py. The exact residual bound is given in isolation.md.
"""
from itertools import combinations
from pathlib import Path
import json

from check_isolation import data, mag, np


def gram(p, b, masks):
    # Fourier sums of the support, indexed by symmetric differences.
    x = (p-1)//2
    assert len(np.unique(x)) == len(x) and min(x) >= 0 and max(x) < 1 << b
    v = np.zeros(1 << b, dtype=np.int64)
    v[x] = 1
    gap = 1
    while gap < len(v):
        y = v.reshape(-1, gap*2)
        old = y[:, :gap].copy()
        y[:, :gap] += y[:, gap:]
        y[:, gap:] = old - y[:, gap:]
        gap *= 2
    ids = np.array([sum(1 << i for i in S) for S in masks])
    return v[np.bitwise_xor.outer(ids, ids)]


def proposal(V, G):
    A = V.astype(float)
    m = A.shape[1]
    inv = np.linalg.inv(G.astype(float))
    H = A.T @ inv
    z = H[:, 0]*m
    for _ in range(1500):
        y = np.maximum(z, 0.00006)
        a = 2*y-z
        r = A @ a
        r[0] -= m
        c = H @ r
        w = a-c
        if w.min() > 1e-7:
            return inv, w
        z = y-c
    raise ArithmeticError("proposal failed")


def positive(V, G):
    d, m = V.shape
    assert G.shape == (d, d) and V.dtype == G.dtype == np.int64
    assert np.all(np.abs(V) == 1) and np.all(V[0] == 1) and mag(G) == m
    inv, w = proposal(V, G)
    assert np.isfinite(inv).all() and np.max(np.abs(inv)) < 100
    assert np.isfinite(w).all() and np.max(np.abs(w)) < 10000
    H = 1 << 35
    T = np.rint(inv*H).astype(np.int64)
    W = np.rint(w*H).astype(np.int64)
    assert d*(d*m*mag(T)+H) < 2**63 and d*m*(mag(W)+H) < 2**63
    R = G @ np.asfortranarray(T)
    R[np.diag_indices(d)] -= H
    rho = int(np.abs(R).sum(axis=0).max())
    K = int(np.abs(T).sum(axis=0).max())
    r = V @ W
    r[0] -= m*H
    E = int(np.abs(r).sum())
    low = int(W.min())
    assert rho < H and low*(H-rho) > K*E, (d, m, low, rho, K, E)


def verify(row):
    n, t = row["n"], row["t"]
    p, V = data(n, t)
    b = n.bit_length()-3
    masks = [S for r in range(t+1) for S in combinations(range(b), r)]
    assert len(masks) == len(V) and masks[0] == ()
    G = gram(p, b, masks)
    if t == 2:
        bad = [i for i, S in enumerate(masks) if S and 7 not in S]
    else:
        bad = [i for i, S in enumerate(masks) if len(S) >= 2]
    c = row["coeff"]
    assert len(c) == len(bad) and all(type(v) is int for v in c)
    assert sum(map(abs, c)) < 2**63 and mag(V) == 1
    values = np.array(c, dtype=np.int64) @ V[bad]
    assert int(values.min()) >= 1

    count = 0

    def test(condition):
        nonlocal count
        ids = [j for j, S in enumerate(masks) if not S or condition(S)]
        positive(V[ids], G[np.ix_(ids, ids)])
        count += 1

    if t == 2:
        for i in range(b):
            if i != 7:
                test(lambda S: i not in S)
        assert count == 11
    else:
        test(lambda S: len(S) != 2)
        for i in range(b):
            test(lambda S: len(S) < 3 or i not in S)
            test(lambda S: len(S) < 3 or i in S)
        assert count == 33
    print(n, len(p), "words,", count, "positive systems, separator minimum",
          int(values.min()), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = json.loads(Path(__file__).with_name("subsets.json").read_bytes())
    assert [(x["n"], x["t"]) for x in cases] == [(24476, 2)] + [
        (n, 3) for n in [262144, 263372, 263374, 268882, 268904, 268934]]
    for case in cases:
        verify(case)
