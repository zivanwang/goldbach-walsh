"""Check the full 10-bit window and the exact simplex at 7840.

Python 3.10+, NumPy. Assertions required. No LP solver needed.
"""
import os
from collections import Counter
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import json

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

DS = (1, 3, 5, 7, 15, 21, 35, 105)
X = np.arange(1024, dtype=np.int64)
P = 2*X+1
Z = 1-2*((X[None, :] >> np.arange(10)[:, None]) & 1)
V = np.vstack([np.ones(1024, np.int64), Z]
              + [Z[i]*Z[j] for i, j in combinations(range(10), 2)])
LEVEL = abs(1+Z.sum(axis=0))


def read(name):
    return json.loads(Path(__file__).with_name(name).read_bytes())


def prime(p):
    return p >= 2 and all(p % t for t in range(2, isqrt(p)+1))


def proper_masks():
    # Bits 1, 2, 4 represent the primes 3, 5, 7. Bit 8 represents
    # all remaining odd primes up to sqrt(8191). Only odd inputs are used.
    flags = np.zeros(8192, np.uint8)
    flags[:2] = 8
    for j in range(3, 91, 2):
        if prime(j):
            flags[2*j::j] |= {3: 1, 5: 2, 7: 4}.get(j, 8)
    for j in range(1, 8192, 2):
        assert (flags[j] == 0) == prime(j)
    return flags


def active(d):
    return 8 + sum(bit for q, bit in [(3, 1), (5, 2), (7, 4)] if d % q == 0)


def frontier(blockers):
    # Smallest failures and largest successes suffice by nesting.
    assert all(d in DS for d in blockers)
    assert all(a == b or a % b for a in blockers for b in blockers)
    live = [d for d in DS if all(d % q for q in blockers)]
    for d in blockers:
        yield d, False
    for d in live:
        if all(v == d or v % d for v in live):
            yield d, True


def integer_law(A, weights):
    assert len(weights) == A.shape[1] and min(weights) > 0
    assert all(type(t) is int for t in weights)
    assert all(sum(x*y for x, y in zip(row, weights)) == 0
               for row in A[1:].tolist())


def check_data(A, item, ok):
    if ok:
        cols, w = item
        assert len(cols) == len(set(cols)) and min(cols) >= 0 and max(cols) < A.shape[1]
        integer_law(A[:, cols], w)
    else:
        assert len(item) == 55 and all(type(t) is int for t in item)
        assert sum(abs(t) for t in item) < 2**63
        assert int((np.array(item, dtype=np.int64) @ A[1:]).min()) > 0


# Only used to propose candidates. All acceptances below use integers.
def propose(V,limit=200):
    d, m = V.shape
    if m < d+1:
        return None
    A = V.astype(float)
    try:
        inv = np.linalg.inv(A@A.T)
    except np.linalg.LinAlgError:
        return None
    if np.max(abs(inv)) >= 50:
        return None
    H = A.T @ inv
    z = m*H[:, 0]
    for j in range(limit):
        u = np.maximum(z, .002)
        y = 2*u-z
        r = A@y
        r[0] -= m
        v = H@r
        if j % 4 == 3:
            a = inv@r
            if v.min() > a[0]+1e-10:
                f = a[1:]
                c = np.rint(f*(10**9/max(abs(f)))).astype(np.int64)
                if (c@V[1:]).min() > 0:
                    return False, c, None
        w = y-v
        if w.min() > 1e-5:
            return True, np.rint(w*(1 << 32)).astype(np.int64), inv
        z += w-u
    return None


def maximum(A):
    return max(abs(int(A.min())), abs(int(A.max())))


def verify(A, item, ok):
    if item is not None:
        check_data(A, item, ok)
        return
    proposal = propose(A)
    if proposal is None:
        proposal = propose(A, 2000)
    assert proposal is not None, "inconclusive numerical search"
    result, w, inv = proposal
    assert result == ok
    if not ok:
        check_data(A, w.tolist(), False)
        return
    d, m = A.shape
    H, limit = 1 << 32, 1 << 63
    assert maximum(A) == 1 and A.dtype == np.int64 and m <= 1024 and d == 56
    G = A @ np.asfortranarray(A.T)
    assert np.isfinite(inv).all() and np.max(abs(inv)) < 50
    T = np.rint(inv*H).astype(np.int64)
    assert m*d*maximum(T)+H < limit
    assert m*(maximum(w)+H) < limit
    r = A @ w
    r[0] -= m*H
    R = G @ np.asfortranarray(T)
    R[np.diag_indices(d)] -= H
    assert d*max(maximum(R), maximum(T)) < limit
    rho = int(abs(R).sum(axis=0).max())
    K = int(abs(T).sum(axis=0).max())
    assert rho < H and int(w.min())*(H-rho) > K*sum(abs(int(i)) for i in r)


def full_rank(A):
    # Nonzero rank minor modulo 1009 certifies rank over the rationals.
    q = 1009
    A = A.copy()
    i = 0
    for j in range(A.shape[1]):
        if i == A.shape[0]:
            break
        pivot = next((k for k in range(i, len(A)) if A[k, j] % q), None)
        if pivot is None:
            continue
        A[[i, pivot]] = A[[pivot, i]]
        A[i] = (A[i]*pow(int(A[i, j]), -1, q)) % q
        A[i+1:] = (A[i+1:]-A[i+1:, j:j+1]*A[i]) % q
        i += 1
    assert i == A.shape[0]


def simplex():
    ps = [p for p in P.tolist() if prime(p) and prime(7840-p)]
    free = [17, 23, 83, 137, 293, 317, 509, 593, 653, 821, 839, 857,
            881, 1013, 1061, 1103, 1259, 1511, 1709, 1913, 2027, 2039]
    core = sorted(set(ps)-set(free)-{1571, 1787})
    assert len(ps) == 78 and len(core) == 54 and 1367 in core
    full_rank(V[:, np.array(ps)//2])
    laws = read("pivot7840.json")
    assert len(laws) == 23
    for extra, weights in zip([[1571]]+[[1787, p] for p in free], laws):
        integer_law(V[:, np.array(core+extra)//2], weights)
        assert 36*weights[core.index(1367)] == sum(weights)
    alt = np.array([(-1)**i for i in range(10)]) @ Z
    assert all(alt[p//2] in {-4, 2} if p != 1367 else alt[p//2] == 8 for p in ps)
    print("7840", len(core), "core primes,", len(laws), "extreme laws")


def main():
    flags = proper_masks()
    table = read("centers10.json")
    extra = read("exceptions10.json")
    assert len(table) == 2048
    # First verify a separate, deliberately stricter residue-only mask:
    # neither input may be a multiple of 3, 5 or 7, even those primes.
    for a in range(105):
        use = (np.gcd(P, 105) == 1) & (np.gcd(a-P, 105) == 1)
        verify(V[:, use], None, True)
    counts = Counter()
    good = []
    for n, blockers in zip(range(4096, 8192, 2), table):
        assert blockers == sorted(set(blockers))
        counts[tuple(blockers)] += 1
        if not blockers:
            good.append(n)
        hits = flags[P] | flags[n-P]
        for d, ok in frontier(blockers):
            A = V[:, (hits & active(d)) == 0]
            verify(A, extra.pop(f"{n}-{d}", None), ok)
    assert not extra
    assert counts == {(): 400, (3,): 135, (15,): 148, (21,): 55,
                      (15, 21): 1009, (105,): 301}
    assert [n for n in good if n % 3] == [7840]
    assert table[(4862-4096)//2] == [105] and gcd(4862, 105) == 1
    assert table[(6900-4096)//2] == []
    print("full window", sorted(counts.items()))
    simplex()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
