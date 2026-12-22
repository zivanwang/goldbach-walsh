"""Check the finite combinatorial claims in reverse.md. No network calls."""
from itertools import combinations
from math import comb, isqrt
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from check_pairs import table, fwht


def pin_counts(x, b, s):
    # Which and how many assignments occur in *every* s-column projection?
    columns = ((x[:, None] >> np.arange(b)) & 1).T.copy()
    low, high, examined = len(x), 0, 0
    for positions in combinations(range(b), s):
        patterns = sum(columns[p] << j for j, p in enumerate(positions))
        counts = np.bincount(patterns, minlength=1 << s)
        low, high = min(low, int(counts.min())), max(high, int(counts.max()))
        examined += len(counts)
    assert examined == comb(b, s) * 2**s
    return low, high, examined


def diagnostics(n):
    k = n.bit_length()-1
    b = k-2
    sieve = np.frombuffer(table(n+1), np.uint8)
    primes = np.flatnonzero(sieve)
    x = primes[(primes < 2**(k-1)) & (sieve[n-primes] == 1)] // 2
    if n == 268904:
        assert len(x) == 1306
        for s, expected in [(3,(123,206)), (4,(50,116)), (5,(17,70)), (6,(4,42))]:
            lo, hi, cnt = pin_counts(x, b, s)
            assert (lo,hi) == expected
            print(n, 'positions', s, 'assignments', cnt, 'min/max', lo, hi)
        pat = sum(((x >> p) & 1) << j for j,p in enumerate((0,1,2,3,7,11,13)))
        assert not (pat == 45).any()
    else:
        assert n == 24476 and len(x) == 140
        assert pin_counts(x, b, 4)[0] > 0
    # D(S) is the number of rows having odd overlap with S.
    masks = np.zeros(len(primes), dtype=np.int64)
    strict, ordered = [], []
    for j in range(k):
        q = n + 2*j - primes
        possible = np.flatnonzero(q < n)
        hit = possible[sieve[q[possible]] == 1]
        masks[hit] |= 1 << j
        strict.append(int(np.count_nonzero(primes[hit] < q[hit])))
        ordered.append(len(hit))
    transform = fwht(np.bincount(masks, minlength=1<<k).astype(np.int64))
    assert not np.any((len(primes)-transform) % 2)
    distances = (len(primes)-transform) // 2
    assert distances[0] == 0
    assert [int(distances[1<<j]) for j in range(k)] == ordered
    for s in (1, 2, 7, (1<<k)-1, 1+int(np.argmin(distances[1:]))):
        assert int(distances[s]) == sum((int(m)&s).bit_count()%2 for m in masks)
    result = len(primes), min(strict), min(ordered), int(distances[1:].min())
    assert result == {24476:(2715,192,384,384),268904:(23552,1338,2676,2676)}[n]
    assert k*result[-1] >= len(primes) and k*k*min(ordered)>n
    print(n,'prime count / min strict / min ordered / probe distance',result)


def elementary_checks():
    def g(j):
        return j - j//2 - j//3 - j//5 + j//30
    assert all(g(j) in (0,1) and g(j+30)==g(j) for j in range(30))
    assert 2**15*3**10*5**6 > 30*2**39
    # The inequalities in the proof are justified by monotonicity.
    for k in range(16, 100):
        n = 2**k
        assert (13*(n-30)-30*(k+1)-20)*k > 10*(k+1)*(n+k)
        assert 2**k > (2*max(k,20)+1)*k*k
    assert comb(41,20)*4 < 4**20
    # The Hamming example hits all d-faces when d^2>b.
    for b in range(4, 100):
        d = isqrt(b)+1
        for a in range(b-d+1):
            assert max((b-2*a)**2, (b-2*(a+d))**2)>b


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    elementary_checks()
    for n in (24476,268904):
        diagnostics(n)
