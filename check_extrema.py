"""Recover sharp Walsh-bias certificates for two unfiltered Goldbach rows.

Run python -B check_extrema.py with assertions enabled and NumPy installed.
The approximate inverse only proposes integers. The conclusions use exact tests.
"""
import json
from fractions import Fraction
from pathlib import Path

from check_isolation import data, mag, np, prime


def signed_sums(A, v):
    # Arbitrary-precision integers, even for the 200+ digit instances.
    assert len(v) == A.shape[1] and all(type(x) is int for x in v)
    return [sum(x if s == 1 else -x for x, s in zip(v, row))
            for row in A.tolist()]


def guess(a, factor):
    scaled = a * factor
    assert np.isfinite(scaled).all() and np.max(np.abs(scaled)) < 2**61
    return np.rint(scaled).astype(np.int64)


def solve(M, rhs, scale):
    """Certify nonsingularity and solve Mx = scale * rhs by digit refinement."""
    m = len(rhs)
    assert scale > 0 and M.shape == (m, m)
    assert M.dtype == rhs.dtype == np.int64 and mag(rhs) == 1
    inv = np.linalg.inv(M.astype(float))
    D = 1 << 22
    K = guess(inv, D)
    assert mag(K)*m*m + D < 2**63
    R = M @ np.asfortranarray(K) - D*np.eye(m, dtype=np.int64)
    assert int(np.abs(R).sum(axis=0).max()) < D

    # At every step M*a + resid = denom * rhs. The final integer equation
    # is verified directly, so the accuracy of the approximation is immaterial.
    B = 1 << 24
    denom = 1
    a = [0]*m
    resid = rhs.copy()
    for _ in range(96):
        digit = guess(inv @ resid, B)
        assert mag(resid)*B + m*mag(digit) < 2**63
        resid = B*resid - M @ digit
        denom *= B
        a = [v*B + c for v, c in zip(a, digit.tolist())]
        if denom <= scale * (1 << 32):
            continue
        x = [(v*scale + denom//2)//denom for v in a]
        if signed_sums(M, x) == [scale*v for v in rhs.tolist()]:
            return x
    raise ArithmeticError("could not recover the certificate")


def verify(case, dimensions):
    n, t = case["n"], case["t"]
    p, V = data(n, t)
    # Independent trial division for both primes and direct bit products.
    b = n.bit_length() - 3
    assert p.tolist() == [2*x+1 for x in range(1 << b)
                          if prime(2*x+1) and prime(n-2*x-1)]
    from itertools import combinations
    A = V[1:]
    assert A.dtype == np.int64 and np.all(np.abs(A) == 1)
    masks = [S for j in range(1, t+1) for S in combinations(range(b), j)]
    X = 1 - 2*((p[None, :] >> np.arange(1, b+1)[:, None]) & 1)
    assert np.array_equal(A, np.stack([X[list(S)].prod(axis=0) for S in masks]))
    I, J, s = (case[k] for k in ("I", "J", "sign"))
    m = len(I)
    assert (len(A), len(p), m) == dimensions
    assert len(J) == m == len(s)
    assert all(type(x) is int for x in I+J+s)
    assert sorted(set(I)) == I and 0 <= min(I) <= max(I) < len(A)
    assert sorted(set(J)) == J and 0 <= min(J) <= max(J) < len(p)
    assert all(abs(x) == 1 for x in s)
    M = A[np.ix_(I, J)].copy()
    h, d = int(case["w_scale"]), int(case["z_scale"])
    w = solve(M, np.array(s, dtype=np.int64), h)
    z = solve(M.T.copy(), np.ones(m, dtype=np.int64), d)
    assert min(w) > 0 and all(u*v > 0 for u, v in zip(s, z))
    moments = signed_sums(A[:, J], w)
    levels = signed_sums(A[I, :].T, z)
    assert max(map(abs, moments)) == h and min(levels) == d
    assert [i for i, v in enumerate(moments) if abs(v) == h] == I
    assert [j for j, v in enumerate(levels) if v == d] == J
    delta = Fraction(h, sum(w))
    assert delta == Fraction(d, sum(map(abs, z))) == Fraction(case["ratio"])
    counts = [sum(len(masks[i]) == j for i in I) for j in range(1, t+1)]
    print(n, "optimal bias", format(float(delta), ".14g"),
          "support", m, "active by degree", counts)
    return delta, dict(zip(J, w)), dict(zip(I, z))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = json.loads(Path(__file__).with_name("extrema.json").read_bytes())
    assert [(c["n"], c["t"]) for c in cases] == [(24476, 2), (268904, 3)]
    for row, sizes in zip(cases, [(78, 140, 74), (696, 1306, 672)]):
        verify(row, sizes)
