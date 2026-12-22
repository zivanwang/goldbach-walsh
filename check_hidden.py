"""Exact finite tests on the true prime words for 24,476. Python 3.10+.

No libraries or data files are required. Run with assertions enabled.
The quadratic certificate is also in the repository's diagonal.json.
"""
from itertools import combinations
from math import isqrt

N = 24476
B = 12
FULL = (1 << B) - 1
POSITIONS = tuple(range(B))
COEFF = (
    -131, 261, 156, 154, -357, -57, -196, -14, 234, 167, 142, 31, 305,
    236, 134, 15, 146, -139, 66, -106, 10, -178, -53, -319, -37, 33,
    9, 56, 230, 218, 48, 30, -282, 86, -90, 184, 40, 7, -61,
    224, 175, -73, 142, -193, 102, 111, -34, -110, -56, -78, 122, -226,
    55, -5, 54, 118, -44, 6, 64, 68, -224, -8, 164, 21, 161,
    -43, 15, -194, 18, -131, -69, 144, -193, -400, -244, -7, 186, 29,
)


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def sign(x, block):
    return 1 - 2*((x & block).bit_count() % 2)


def quadratic(words):
    rows = [sum(1 << i for i in c) for j in (1, 2)
            for c in combinations(POSITIONS, j)]
    assert len(rows) == len(COEFF) == 78
    values = [sum(c*sign(x, mask) for c, mask in zip(COEFF, rows)) for x in words]
    assert min(values) > 0
    print("minimum of the mean-zero quadratic:", min(values))


def all_partitions(words):
    differences = {x ^ y for x, y in combinations(words, 2)}
    assert len(differences) == 3643
    present = sum(1 << a for a in differences)
    odd = [0]*(1 << B)
    # Bit a of odd[mask] says that the parity changes under difference a.
    for i in POSITIONS:
        m = 1 << i
        odd[m] = sum(1 << a for a in range(1 << B) if a & m)
    for m in range(1, 1 << B):
        odd[m] = odd[m & -m] ^ odd[m & (m-1)]
    counts = [0]*(B+1)
    exceptions = []

    def visit(rem, candidates, blocks):
        if rem == 0:
            counts[len(blocks)] += 1
            if not candidates:
                exceptions.append(blocks)
            return
        first = rem & -rem
        rest = rem ^ first
        sub = rest
        while True:
            block = first | sub
            visit(rest ^ sub, candidates & odd[block], blocks+(block,))
            if not sub:
                return
            sub = (sub-1) & rest

    visit(FULL, present, ())
    stirling = [1]+[0]*B
    for i in range(B):
        stirling = [0]+[stirling[j-1]+j*stirling[j] for j in range(1, B+1)]
    assert counts == stirling and sum(counts) == 4213597
    assert len(exceptions) == 66
    cc = [x for x in words if x < (1 << (B-1)) and (x ^ FULL) in words]
    assert cc == [309, 321, 441, 1014, 1344, 1764]
    seen = set()
    for blocks in exceptions:
        assert len(blocks) == B-1
        pair, = [m for m in blocks if m.bit_count() == 2]
        seen.add(pair)
        pos = next(x for x in cc if sign(x, pair) == 1)
        neg = next(x for x in cc if sign(x, pair) == -1)
        witness = (pos, pos ^ FULL, neg, neg ^ FULL)
        assert len(set(witness)) == 4 and set(witness) <= set(words)
        assert all(sum(sign(x, m) for x in witness) == 0 for m in blocks)
    assert len(seen) == 66
    print("partitions, two-word witnesses, four-word witnesses:",
          sum(counts), sum(counts)-len(exceptions), len(exceptions))


def projection_counts(words):
    # All histograms use actual counts. Verify the projection energy identity.
    size = len(words)
    squares = [sum(sign(x, m) for x in words)**2 for m in range(1 << B)]
    for k in (2, 4, 6, 8):
        hist = []
        for c in combinations(POSITIONS, k):
            mask = sum(1 << i for i in c)
            buckets = {0: 0}
            for i in c:
                buckets.update({u | (1 << i): 0 for u in buckets})
            for x in words:
                buckets[x & mask] += 1
            assert (1 << k)*sum(z*z for z in buckets.values()) == sum(
                squares[u] for u in buckets)
            if k == 6:
                # Test (1) in subroot.md for all 924 free sets, h=4.
                # Both sides include the constant then cancel the same square.
                free = FULL ^ mask
                left = 0
                sub = free
                while True:
                    if sub.bit_count() <= 4:
                        v = dict.fromkeys(buckets, 0)
                        for x in words:
                            v[x & mask] += sign(x, sub)
                        left += (1 << k)*sum(z*z for z in v.values())
                    if sub == 0:
                        break
                    sub = (sub-1) & free
                right = sum(z for m, z in enumerate(squares)
                            if (m & free).bit_count() <= 4)
                assert left-size**2 == right-squares[0]
            hist.append(sum(z*(2 << k) <= size for z in buckets.values()))
        print("fixed bits, masks, masks with half-count deficit, min, max:",
              k, len(hist), sum(z > 0 for z in hist), min(hist), max(hist))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    X = [x for x in range(1 << B) if prime(2*x+1) and prime(N-2*x-1)]
    assert len(X) == 140
    quadratic(X)
    all_partitions(X)
    projection_counts(X)
