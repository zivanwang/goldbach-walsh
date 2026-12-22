"""Illustration of recovery radii. Python 3.10+ with NumPy, no network.

The scale study uses the actual prime lists to measure coverage. The separate
check_diagonal.py instead decodes from masked observations.
"""
from math import log
from check_isolation import np, table


def gaps(p, where, infinity):
    # At each selected position find gaps to the preceding and following terms.
    diffs = np.diff(p, prepend=int(p[0])-infinity, append=int(p[-1])+infinity)
    return diffs[where], diffs[where+1]


def quantile(a, denom=10):
    # Smallest radius retaining at least 90% of this row.
    k = len(a)-len(a)//denom-1
    return int(np.partition(a, k)[k])


def radii(primes, primes_all, ps, n, M):
    # ps lists first primes in [3,M). Other allowed summands range over
    # the reflected list of odd integers [n-M+1,n-3].
    idx = np.flatnonzero(primes[n-ps])
    p = ps[idx]
    assert len(p) >= 2
    a, b = gaps(ps, idx, 4*M)
    left, right = np.searchsorted(primes_all, [n-M+1, n-2])
    qs = primes_all[left:right]
    j = np.searchsorted(qs, n-p)
    assert np.array_equal(qs[j], n-p)
    c, d = gaps(qs, j, 4*M)
    # The second summands decrease with word index.
    free = np.maximum(np.minimum(a, b), np.minimum(c, d))
    opposite = np.minimum(np.maximum(a, d), np.maximum(b, c))
    da, db = gaps(p, np.arange(len(p)), 4*M)
    equal = np.minimum(da, db)
    assert np.all(free <= opposite) and np.all(opposite <= equal)
    return tuple(quantile(t) for t in (free, opposite, equal))


def direct(inside, reflected):
    # Independent band scan, with indices in increasing word order.
    size = len(inside)
    needed = int((9*sum(inside & reflected)+9)//10)
    left = np.zeros((2, size), dtype=bool)
    right = np.zeros((2, size), dtype=bool)
    aligned = np.zeros(size, dtype=bool)
    result = []
    for gap in range(1, size):
        forward = inside[:-gap] & reflected[gap:]
        backward = inside[gap:] & reflected[:-gap]
        right[0, :-gap] |= forward
        right[1, :-gap] |= backward
        left[0, gap:] |= backward
        left[1, gap:] |= forward
        aligned[:-gap] |= forward & backward
        aligned[gap:] |= forward & backward
        free = (left[0] | right[0]) & (left[1] | right[1])
        opposite = (left[0] & left[1]) | (right[0] & right[1])
        marks = [free, opposite, aligned]
        while len(result) < 3 and int(marks[len(result)].sum()) >= needed:
            result.append(2*gap)
        if len(result) == 3:
            return tuple(result)
    raise AssertionError("less than two center words")


def small():
    count = 0
    for k in range(8, 12):
        X = 1 << k
        M = X//2
        prime = np.frombuffer(table(2*X+1), dtype=np.uint8).astype(bool)
        all_p = np.flatnonzero(prime)
        ps = all_p[(all_p >= 3) & (all_p < M)]
        candidates = np.arange(3, M, 2)
        for n in range(X, 2*X, 2):
            assert direct(prime[candidates], prime[n-candidates]) == radii(prime, all_p, ps, n, M)
            count += 1
    print("cross-check of direct and nearest-gap methods:", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    small()
    expected = {12: (10, 12, 36), 14: (12, 14, 60), 16: (14, 16, 72),
                18: (16, 18, 90), 20: (18, 22, 120), 22: (20, 24, 150)}
    count = 101
    for k in (12, 14, 16, 18, 20, 22):
        X = 1 << k
        M = X//2
        L = log(X)
        primes = np.frombuffer(table(2*X+1), dtype=np.uint8).astype(bool)
        primes_all = np.flatnonzero(primes)
        ps = primes_all[(primes_all >= 3) & (primes_all < M)]
        # Equally spaced midpoints rounded down to even integers.
        targets = [X+2*((2*i+1)*X//(4*count)) for i in range(count)]
        data = [radii(primes, primes_all, ps, n, M) for n in targets]
        a, b, c = [sorted(xs)[count//2] for xs in zip(*data)]
        assert (a, b, c) == expected[k]
        print(k, a, b, c, format(a/L, ".2f"), format(b/L, ".2f"),
              format(c/L**2, ".2f"), flush=True)
