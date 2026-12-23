"""A 68-bit Goldbach example and the 66-sign boundary cases.

Python 3.10+, NumPy. Arithmetic certificates use Python integers.
"""
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
import json
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

N = 315 << 59
P0 = 24595658764878960469
Q0 = 156989478210699438251
X0 = P0//2
MASK = X0 ^ ((1 << 26)-1)
coeffs = [(pow(2, i+1, 35)*(1-2*((MASK >> i) & 1))) % 35 for i in range(26, 65)]
weights = sorted(set(coeffs))
sizes = [coeffs.count(t) for t in weights]


def sample(K, n):
    stream = np.random.Generator(np.random.PCG64(394+K))
    rand = stream.bit_generator.random_raw((n,39))
    idx = np.argpartition(rand, K-1, axis=1)[:, :K]
    order = np.array([b for b, v in enumerate(sizes) for _ in range(v)])
    table = order[idx]
    return np.vstack([(table == j).sum(axis=1) for j in range(12)]).astype(np.int64)


def form(C, K):
    n = len(sizes)-1
    rows = [np.ones(C.shape[1], dtype=np.int64)]
    den = 39*38
    goal = [den]
    for i in range(n):
        rows.append(C[i])
        goal.append(K*sizes[i]*38)
        for j in range(i, n):
            rows.append(C[i]*(C[j]-int(i == j)))
            goal.append(K*(K-1)*sizes[i]*(sizes[j]-int(i == j)))
    return np.vstack(rows), np.array(goal, np.int64)


def check_prime(n, a, powers):
    # The checked part of the order exceeds sqrt(n).
    assert pow(a, n-1, n) == 1
    f = 1
    for p, e in powers.items():
        assert p >= 2 and e >= 1 and all(p % j for j in range(2, isqrt(p)+1))
        f *= p**e
        assert gcd(pow(a, (n-1)//p, n)-1, n) == 1
    assert (n-1) % f == 0 and f*f > n


def system(G, q):
    # Fraction-free elimination. Only the final integer identity matters.
    n = len(q)
    A = [r+[t] for r, t in zip(G.tolist(), q.tolist())]
    prev = 1
    for j in range(n):
        row = A[j]
        p = row[j]
        assert p > 0
        for i in range(j+1, n):
            a = A[i]
            b = a[j]
            a[j+1:] = [(p*u-b*v)//prev for u, v in zip(a[j+1:], row[j+1:])]
        prev = p
    den = prev
    z = [0]*n
    for j in reversed(range(n)):
        z[j] = (den*A[j][-1]-sum(u*v for u, v in zip(A[j][j+1:-1], z[j+1:])))//A[j][j]
    assert all(sum(a*b for a, b in zip(row, z)) == t*den
               for row, t in zip(G.tolist(), q.tolist()))
    return z


def residue_laws():
    assert len(weights) == 12 and sum(sizes) == 39
    for K in (17, 18):
        C = sample(K, 98000)
        assert C.shape == (12, 98000)
        assert (C >= 0).all() and (C <= np.array(sizes)[:, None]).all()
        assert (C.sum(axis=0) == K).all()
        res = np.array(weights) @ C % 35
        for r in range(35):
            A, q = form(C[:, res == r], K)
            assert A.dtype == np.int64 and int(abs(A).max()) <= 16
            # Each entry is at most 98000 * 16**2 in absolute value.
            G = A @ np.asfortranarray(A.T)
            z = system(G, q)
            assert all(sum(a*b for a, b in zip(row, z)) > 0 for row in A.T.tolist())
        print("exact positive laws for all 35 residues at count", K, flush=True)


def large_pair():
    assert N == P0+Q0 and 1 << 67 <= N < 1 << 68
    assert 0 < P0 < 1 << 66 and N % 105 == 0 and gcd(P0*Q0, 105) == 1
    check_prime(P0, 6, {2: 2, 3: 4, 4507: 1, 5857: 1})
    check_prime(Q0, 2, {2: 1, 5: 3, 43: 1, 4691: 1, 9929: 1})
    alt = sum(1 << i for i in range(1, 65, 2))
    assert X0 ^ alt == (1 << 8) + (1 << 25)
    assert X0 ^ MASK == (1 << 26)-1
    z = [1]+[1-2*((X0 ^ MASK) >> j & 1) for j in range(65)]
    e = [1]+[(-1)**j*(1-2*(MASK >> j & 1)) for j in range(65)]
    assert sum(z) == 14 and e.count(-1) == 24
    assert [i for i in range(66) if z[i] != e[i]] == [9, 26]
    assert 14**2 == 3*66-2
    print("certified prime pair", P0, Q0, "mask", MASK)


def small_boundary():
    pack = json.loads(Path(__file__).with_name("pell8.json").read_bytes())
    assert len(pack) == 358
    for u in range(41):
        for v in range(27):
            if u+v > 33 or min(40-u+v, 26+u-v) < 19:
                continue
            if u+v in (0, 2, 3, 4):
                continue
            states = [(i, j) for i in range(-u, u+1, 2) for j in range(-v, v+1, 2)
                      if abs(4-i) <= 40-u and abs(-4-j) <= 26-v and (i+j) % 3]
            target = [1, Q(u, 10), Q(-2*v, 13), Q(u*(66-u), 65),
                      Q(-u*v, 65), Q(v*(66-v), 65)]
            ids, w = pack.pop(f"{u}-{v}")
            assert len(w) == len(ids) and min(w) > 0
            assert min(ids) >= 0 and max(ids) < len(states)
            cols = [(1, i, j, i*i, i*j, j*j) for i, j in (states[q] for q in ids)]
            for row, expected in zip(zip(*cols), target):
                assert sum(a*b for a, b in zip(row, w)) == expected*sum(w)
    assert not pack
    print("all 358 allowed cases at h=8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    large_pair()
    small_boundary()
    residue_laws()
