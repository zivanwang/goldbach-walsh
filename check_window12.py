"""Check every even center at width 12 with integer acceptance tests.

Python 3.10+ and NumPy. Keep extra12.json, check_facet.py and
check_additions.py beside this script. Do not use -O.
"""
import json
import os
from collections import Counter
from fractions import Fraction
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
import check_facet
from check_additions import N, P, V, classify

SCALE = 1 << 32
LIMIT = 1 << 63


def omega():
    # Number of prime factors including multiplicities.
    a = np.zeros(32796, dtype=np.int16)
    for i in range(2, len(a)):
        if not a[i]:
            j = i
            while j < len(a):
                a[j::j] += 1
                j *= i
    return a


# Numerical search only. No floating-point decision is accepted as proof.
def decide(V, allow_short, limit=230):
    m = V.shape[1]
    A = V.astype(float)
    G = A @ A.T
    inv = np.linalg.inv(G)
    H = A.T @ inv
    w = H[:, 0]*m
    z = w.copy()
    for step in range(limit):
        if w.min() > 1e-5:
            return True, np.rint(w*(1 << 32)).astype(np.int64), inv
        u = np.maximum(z, 0.003)
        y = 2*u-z
        r = A @ y
        r[0] -= m
        c = H @ r
        if step % 5 == 4:
            a = inv @ r
            if c.min() > a[0]+1e-9:
                t = a[1:].copy()
                if allow_short:
                    t[12+int(np.argmin(abs(t[12:])))] = 0
                if min(t @ A[1:]) > 1e-9:
                    coeff = np.rint(t*(1e10/max(abs(t)))).astype(np.int64)
                    if min(coeff @ V[1:]) > 0:
                        return False, coeff, None
        w = y-c
        z = u-c
    return None


def maximum(a):
    return max(abs(int(a.min())), abs(int(a.max())))


def positive(V, W, inv):
    # The integer bounds are checked before matrix products or reductions.
    d, m = V.shape
    assert d == 79 and 79 < m <= 1027 and V.dtype == np.int64
    assert W.shape == (m,) and W.dtype == np.int64 and W.min() > 0
    assert maximum(V) == 1 and np.all(V[0] == 1)
    G = V @ np.asfortranarray(V.T)
    if inv is None:
        inv = np.linalg.inv(G.astype(float))
    assert np.isfinite(inv).all() and np.max(np.abs(inv)) < 1e6
    T = np.rint(inv*SCALE).astype(np.int64)
    assert m*d*maximum(T)+SCALE < LIMIT
    assert m*(maximum(W)+SCALE) < LIMIT
    r = V @ W
    r[0] -= m*SCALE
    R = G @ np.asfortranarray(T)
    R[np.diag_indices(d)] -= SCALE
    assert max(maximum(R), maximum(T))*d < LIMIT
    rho = int(np.abs(R).sum(axis=0).max())
    K = int(np.abs(T).sum(axis=0).max())
    assert rho < SCALE
    assert int(W.min())*(SCALE-rho) > K*sum(abs(int(x)) for x in r)


def negative(Y, c, short):
    assert c.shape == (78,) and c.dtype == np.int64
    assert maximum(Y) == 1 and sum(abs(int(x)) for x in c) < LIMIT
    assert int((c @ Y[1:]).min()) > 0
    if short:
        assert np.any(c[12:] == 0)


def verify(Y, n, r, store):
    if (n, r) == (N, 0):
        check_facet.check()
        return False
    key = str(n) if r == 0 else f"{n}-{r}"
    if key in store:
        raw = store.pop(key)
        assert all(type(x) is int for x in raw)
        data = len(raw) != 78, np.array(raw, np.int64), None
    else:
        data = decide(Y, r == 0)
        if data is None:
            data = decide(Y, r == 0, 5000)
        assert data is not None, ("search inconclusive", key)
    ok, v, inv = data
    if ok:
        positive(Y, v, inv)
    else:
        negative(Y, v, r == 0)
    return ok


def main():
    store = json.loads(Path(__file__).with_name("extra12.json").read_bytes())
    costs, combo, _ = classify()
    U = P & set(costs)
    pairs = [set(pair) for pair in combo if set(pair) <= P]
    primes = np.array(sorted(P), dtype=np.int64)
    words = np.array([[1]+V[p] for p in sorted(P)], dtype=np.int64).T
    O = omega()
    assert np.all(O[primes] == 1)
    hits, radius = {}, {}
    cheapest = {}
    double = total = 0
    for n in range(16384, 32768, 2):
        q = n-primes
        keep = O[q] == 1
        if n != N:
            row = set(primes[keep].tolist())
            hits[n] = len(row & U)
            cheapest[n] = min(costs[p] for p in row & U)
            double += int(any(pair <= row for pair in pairs))
            total += len(row)
        allowed = (2 <= O[q]) & (O[q] <= 4)
        for r in (0, 2, 4, 6):
            if r:
                keep |= allowed & (O[q-r] == 1) & (O[q+r] == 1)
            if verify(words[:, keep], n, r, store):
                radius[n] = r
                break
        assert n in radius, n
    assert not store and len(hits) == 8191
    assert (min(hits.values()), max(hits.values())) == (31, 220)
    assert [n for n in hits if hits[n] == 31] == [17012, 26966, 29156, 29696]
    assert (sum(hits.values()), total, double) == (718414, 1690776, 692)
    cap = Fraction(107929, 46658275710)
    assert max(cheapest.values()) == cap == costs[5689]
    assert [m for m in cheapest if cheapest[m] == cap] == [19256]
    assert O[19256-5689] == 1 and sum(costs[p] <= cap for p in U) == 52
    assert Counter(radius.values()) == {0: 5600, 2: 2175, 4: 407, 6: 10}
    assert [n for n in radius if radius[n] == 6] == [
        26522, 27908, 28324, 29608, 29732, 30878, 31028, 31168, 31384, 32192]
    fail = [n for n in radius if radius[n] > 0]
    assert not any(n % 3 == 0 for n in fail)
    assert sum(n % 5 == 0 for n in fail) == 11
    assert radius[N-2] == 0 and radius[N] == 2 and radius[N+2] == 2
    print("hits", min(hits.values()), max(hits.values()), sum(hits.values()), total)
    print("radii", sorted(Counter(radius.values()).items()))
    print("local", [(m, radius[m]) for m in range(N-2, N+3, 2)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
