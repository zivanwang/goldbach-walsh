"""Sharp marginal obstruction on the whole 24,866 prime row. Python 3.10+.

All decisions are verified using arbitrary-precision integers. No LP library,
floating point arithmetic, network access, or external data files required.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt

N = 24866
B = 12
PRIMES = (
    19, 67, 73, 349, 367, 397, 487, 733, 769, 937, 1123, 1237, 1303,
    1327, 1597, 1663, 1699, 1723, 1873, 2083, 2089, 2293, 2383, 2593, 2707, 2719,
    2803, 3049, 3217, 3253, 3373, 3433, 3469, 3547, 3583, 3697, 3727, 3847, 3853,
    3967, 4159, 4273, 4357, 4423, 4597, 4723, 4999, 5023, 5167, 5179, 5323, 5419,
    5449, 5557, 5647, 5653, 5857, 5953, 6073, 6079, 6229, 6343, 6427, 6553, 6577,
    6637, 6733, 6823, 6907, 7027, 7129, 7297, 7477, 7507, 7573, 7789, 7963, 8167,
)
TERMS = [u for k in (1, 2) for u in combinations(range(B), k)]


def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def column(p):
    x = p//2
    bits = [1-2*((x >> j) & 1) for j in range(B)]
    return bits+[bits[i]*bits[j] for i, j in combinations(range(B), 2)]


def dot(row, v):
    return sum(x*y for x, y in zip(row, v))


def inverse(A):
    # Fraction-free elimination. Check the actual matrix identity afterwards.
    n = len(A)
    R = [list(row)+[int(i == j) for j in range(n)] for i, row in enumerate(A)]
    prev = 1
    for k in range(n):
        j = next(i for i in range(k, n) if R[i][k])
        R[j], R[k] = R[k], R[j]
        pivot = R[k][k]
        for i in range(k+1, n):
            v = R[i][k]
            for r in range(k+1, 2*n):
                z, rem = divmod(R[i][r]*pivot-v*R[k][r], prev)
                assert not rem
                R[i][r] = z
        prev = pivot
    D = abs(prev)
    answer = [[0]*n for _ in range(n)]
    for i in reversed(range(n)):
        for j in range(n):
            t = R[i][n+j]*D-sum(R[i][r]*answer[r][j] for r in range(i+1, n))
            answer[i][j], rem = divmod(t, R[i][i])
            assert not rem
    factor = gcd(D, *(v for row in answer for v in row))
    D //= factor
    cols = [[v//factor for v in q] for q in zip(*answer)]
    assert D > 0 and all(dot(row, q) == D*(i == j)
                         for i, row in enumerate(A) for j, q in enumerate(cols))
    return D, cols


def check():
    assert N.bit_length()-3 == B
    all_p = [p for p in range(3, 2 << B, 2) if prime(p) and prime(N-p)]
    assert len(all_p) == 136 and set(PRIMES) <= set(all_p)
    assert len(set(PRIMES)) == len(PRIMES) == len(TERMS) == 78
    for k, missing in ((4, 0), (5, 166)):
        blanks = 0
        for mask in combinations(range(B), k):
            m = sum(1 << i for i in mask)
            blanks += (1 << k)-len({(p//2) & m for p in all_p})
        assert blanks == missing
    A = list(zip(*(column(p) for p in PRIMES)))
    D, cols = inverse(A)
    C = [sum(q) for q in cols]
    assert all(c and all(v*c > 0 for v in q) for c, q in zip(C, cols))
    values = {p: dot(C, column(p)) for p in all_p}
    assert min(values.values()) == D
    assert [p for p in all_p if values[p] == D] == list(PRIMES)
    u = [sum((1 if c > 0 else -1)*v for c, v in zip(C, row))
         for row in zip(*cols)]
    assert min(u) > 0 and sum(u) == sum(map(abs, C))
    assert all(dot(row, u) == (D if c > 0 else -D) for row, c in zip(A, C))
    best = Fraction(D, sum(u))
    defects = [Fraction(D, abs(c)) for c in C]
    print("prime words, tight, equations:", len(all_p), len(PRIMES), len(C))
    print("D, sum abs C:", D, sum(u))
    print("minimum largest moment error:", best)
    print("range when only one moment may err:", min(defects), max(defects))
    print("terms at endpoints:", TERMS[defects.index(min(defects))],
          TERMS[defects.index(max(defects))])
    return D, cols, C, u


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
