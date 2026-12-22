"""Enclose prime-share minima. NumPy only. Run python -B check_prime_share.py.

Floating point proposes integer matrices and vectors. Every inequality and
every moment of the claimed laws on the four additional rows uses integers.
"""
from check_pairs import fwht, np
from check_two_repairs import masks, read, supports, walsh


def gram(n, order):
    b = n.bit_length()-3
    primes, _, extra, _ = supports(n)
    indices = np.array([0]+masks(b, order))
    xor = np.bitwise_xor.outer(indices, indices)

    def matrix(words):
        values = np.zeros(1 << b, dtype=np.int64)
        values[list(words)] = 1
        return fwht(values)[xor]
    return matrix(primes), matrix(primes | extra)


def rounded(x):
    assert np.isfinite(x).all() and abs(x).max() < 1 << 31
    return np.rint(x).astype(np.int64)


def magnitude(x):
    return int(np.abs(x).max())


def bound(n, order, lo):
    a, b = gram(n, order)
    d = len(a)
    assert d <= 697 and max(magnitude(a), magnitude(b)) < 10000
    # Prove 1000 A - lo B positive definite by integer congruence.
    c = 1000*a-lo*b
    w = rounded(10**6*np.linalg.inv(np.linalg.cholesky(c.astype(float))))
    assert d*d*magnitude(w)**2*magnitude(c) < 1 << 63
    h = (w @ np.asfortranarray(c)) @ w.T
    assert np.array_equal(h, h.T)
    assert all(2*int(h[i, i]) > sum(abs(int(x)) for x in h[i]) for i in range(d))
    # A single integer vector suffices for the strict upper bound.
    t = np.linalg.inv(np.linalg.cholesky(b.astype(float)))
    _, vectors = np.linalg.eigh(t @ a @ t.T)
    z = rounded(10**7*(t.T @ vectors[:, 0]))
    def quad(matrix):
        assert d*magnitude(matrix)*magnitude(z) < 1 << 63
        return sum(int(x)*int(y) for x, y in zip(z, matrix @ z))
    denominator = quad(b)
    assert denominator > 0 and 1000*quad(a) < (lo+1)*denominator
    print(n, len(a), int(a[0, 0]), int(b[0, 0]), lo, "< 1000 * min <", lo+1)


def verdicts():
    info = read("share-laws.json")
    assert set(info) == {"16916", "19898", "20432", "24478"}
    for key, coeff in info.items():
        n = int(key)
        words = sorted(supports(n)[0])
        assert all(type(c) is int for c in coeff)
        if n == 19898:
            f = walsh(12, 2, coeff)
            assert min(f[x] for x in words) > 0
        else:
            assert len(coeff) == len(words) and min(coeff) > 0
            for s in masks(12, 2):
                assert sum(y*(-1)**((x & s).bit_count())
                           for x, y in zip(words, coeff)) == 0
    print("true rows 16916, 20432, 24478 pass order two and 19898 fails")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verdicts()
    for target, low in [(16916, 21), (19898, 28), (20432, 23),
                        (24476, 22), (24478, 28)]:
        bound(target, 2, low)
    for target, low in [(268902, 100), (268904, 32), (268906, 54)]:
        bound(target, 3, low)
