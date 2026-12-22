"""Complete classification at the filtered 570,570 row. Python 3.10+ and NumPy.

Keep check_graph.py beside this file. Single-threaded numerical search,
followed by integer acceptance tests. Use --row for just the genuine row.
"""
import os
import sys
from itertools import combinations

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from check_graph import data

B = 17
SIZE = 1 << B
MASK = 608
H = 1 << 30
LIMIT = 1 << 63


def signs(x):
    return 1-2*((x[None, :] >> np.arange(B)[:, None]) & 1)


def level(x):
    return abs(1+signs(x ^ MASK).sum(axis=0))


def elements(x):
    """Signed sums on the two groups of size 11 and 7."""
    z = signs(x ^ MASK)
    flip = np.array([(-1)**j * (1-2*((MASK >> j) & 1)) for j in range(B)])
    assert sum(flip < 0) == 7
    return 1+z[flip > 0].sum(axis=0), z[flip < 0]


def exceptions(x):
    a, neg = elements(x)
    return (a == 11) & (neg.sum(axis=0) == -3)


def congruence(x, old, bad):
    a, neg = elements(x)
    q = a-neg.sum(axis=0)
    s = a+neg.sum(axis=0)
    assert ((q+2*x+1) % 3 == 0).all()
    band = (abs(s) <= 4) & (q % 3 != 0)
    assert band[old].all() and (q[bad] % 3 != 0).all()
    assert len(bad) == 21
    for j in bad:
        two = neg[:, j] == 1
        assert sum(two) == 2
        v = neg[two].sum(axis=0)
        # Twice a mean-zero separating quadratic.
        f = (q+3*v)**2-3*v**2-4-7*(s*s-16)
        assert int(f[band].min()) == 0 and f[j] == 48
        # The next, strictly separating form uses coefficient 8 and
        # the corresponding constant, see the note.
        g = (q+3*v)**2-3*v**2+126-8*s*s
        assert int(g[band].min()) >= 2 and g[j] == 2


def biggest(a):
    return max(abs(int(a.min())), abs(int(a.max())))


def correction(G, inv):
    assert G.dtype == np.int64 and np.isfinite(inv).all()
    assert biggest(G) <= 10000 and np.max(abs(inv)) < 1
    d = len(G)
    T = np.rint(H*inv).astype(np.int64)
    assert d*biggest(G)*biggest(T)+H < LIMIT
    R = G @ np.asfortranarray(T)
    R[np.diag_indices(d)] -= H
    assert d*max(biggest(T), biggest(R)) < LIMIT
    rho = int(abs(R).sum(axis=0).max())
    K = int(abs(T).sum(axis=0).max())
    assert rho < H
    return H-rho, K


def rows(x):
    z = signs(x)
    return np.vstack([np.ones(len(x), np.int64), z]
                     + [z[i]*z[j] for i, j in combinations(range(B), 2)])


def single_tests(Z, fresh):
    # The omitted last pair follows from the common boundary equation.
    d, m = Z.shape
    assert (d, m) == (153, 2536) and biggest(Z) == 1
    A = Z.astype(float)
    G = Z @ np.asfortranarray(Z.T)
    inv = np.linalg.inv(G.astype(float))
    left, right = correction(G, inv)
    basis = A.T @ inv
    count = 0
    for pos in range(0, len(fresh), 112):
        ids = fresh[pos:pos+112]
        D = level(ids)**2-18
        Q = -2*rows(ids)[:-1]
        Q[0] = D
        assert D.min() >= 46 and biggest(Q) <= 306
        target = m*Q/D
        z = basis @ target
        for j in range(120):
            u = np.maximum(z, 0.002)
            y = 2*u-z
            w = y-basis@(A@y-target)
            z += w-u
            if j % 4 != 3:
                continue
            done = w.min(axis=0) > 1e-5
            if not done.any():
                continue
            a = w[:, done]
            assert np.isfinite(a).all() and np.max(a) < 1000
            W = np.asfortranarray(np.rint(H*a).astype(np.int64))
            e = D[done]
            assert m*306*(biggest(W)+H) < LIMIT
            err = (Z @ W)*e - (m*H)*Q[:, done]
            assert d*biggest(err) < LIMIT
            for t, low, loss in zip(e, W.min(axis=0), abs(err).sum(axis=0)):
                assert int(low)*int(t)*left > right*int(loss)
                count += 1
            if done.all():
                break
            z, target = z[:, ~done], target[:, ~done]
            D, Q = D[~done], Q[:, ~done]
        else:
            raise ArithmeticError("Inconclusive candidate search")
    assert count == len(fresh)
    print("integer certificates at the minimum added mass", count, flush=True)


def masks(order):
    return np.array([sum(1 << j for j in t) for k in range(order+1)
                     for t in combinations(range(B), k)], dtype=np.int32)


def hadamard(a):
    out = a.copy()
    for bit in range(B):
        v = out.reshape((-1, 2, 1 << bit))
        x, y = v[:, 0].copy(), v[:, 1].copy()
        v[:, 0], v[:, 1] = x+y, x-y
    return out


def project(values, src, dst):
    w = np.zeros(SIZE, dtype=values.dtype)
    w[src] = values
    return hadamard(w)[dst]


def law(order, x):
    # The Gram entries are indexed by symmetric differences.
    U = masks(order)
    d, m = len(U), len(x)
    assert len(set(x)) == m and len(set(U)) == d
    v = np.zeros(SIZE, dtype=np.int64)
    v[x] = 1
    G = hadamard(v)[U[:, None] ^ U]
    inv = np.linalg.inv(G.astype(float))
    z = project(m*inv[:, 0], U, x)
    for _ in range(500):
        u = np.maximum(z, 0.001)
        y = 2*u-z
        r = project(y, x, U)
        r[0] -= m
        w = y-project(inv @ r, U, x)
        if w.min() > 1e-5:
            break
        z += w-u
    else:
        raise ArithmeticError("Inconclusive law search")
    assert np.isfinite(w).all() and np.max(w) < 1000
    W = np.rint(H*w).astype(np.int64)
    assert m*(biggest(W)+H) < LIMIT
    r = project(W, x, U)
    r[0] -= m*H
    left, right = correction(G, inv)
    assert int(W.min())*left > right*sum(abs(int(a)) for a in r)
    print("positive law", order, "on", m, "points", flush=True)


def nearby():
    # The second summand is required to be composite at the center.
    n = 570570
    omega = np.zeros(n+85, np.int16)
    for j in range(2, len(omega)):
        if not omega[j]:
            d = j
            while d < len(omega):
                omega[d::d] += 1
                d *= j
    x = np.arange(SIZE, dtype=np.int64)
    q = n-2*x-1
    composite = (omega[2*x+1] == 1) & (omega[q] >= 2)
    keep = np.zeros(SIZE, bool)
    for h in range(2, 85, 2):
        keep |= composite & (omega[q-h] == 1) & (omega[q+h] == 1)
        if h == 82:
            early = x[keep]
    late = x[keep]
    assert (len(early), len(late)) == (6170, 6632)
    assert np.bincount(omega[q[keep]]).tolist() == [0, 0, 5432, 1171, 29]
    hit = (level(late) >= 8) & ~exceptions(late)
    assert hit.sum() == 701
    return early, late


def no_law(x):
    U = masks(4)
    v = np.zeros(SIZE, dtype=np.int64)
    v[x] = 1
    G = hadamard(v)[U[:, None] ^ U]
    inv = np.linalg.inv(G.astype(float))
    z = project(len(x)*inv[:, 0], U, x)
    for j in range(400):
        u = np.maximum(z, 0.001)
        y = 2*u-z
        r = project(y, x, U)
        r[0] -= len(x)
        a = inv @ r
        f = project(a, U, x)
        if j % 5 == 0 and (f-a[0]).min() > 0:
            a[0] = 0
            c = np.rint(a*(10**9/max(abs(a)))).astype(np.int64)
            assert c[0] == 0 and sum(abs(int(t)) for t in c) < LIMIT
            values = project(c, U, x)
            if values.min() > 0:
                print("strict order-four obstruction", len(x), int(values.min()), flush=True)
                return
        z += y-f-u
    raise ArithmeticError("Inconclusive separator search")


def orbit_bound(x, denom, dual, basis=None, weights=None):
    # Anchoring preserves even products. The two groups have 11 and 7 signs.
    from fractions import Fraction

    def col(a, b):
        return (1, a*a, a*b, b*b, a**4, a**3*b, a*a*b*b, a*b**3, b**4)

    def hit(a, b):
        return int(abs(a+b) >= 8 and (a, b) != (11, -3))

    target = [1, 11, 0, 7, 341, 0, 77, 0, 133]
    u, neg = elements(x)
    v = neg.sum(axis=0)
    assert (u != 0).all()
    allowed = set(zip(abs(u).tolist(), (np.sign(u)*v).tolist()))
    for a, b in allowed:
        assert sum(i*j for i, j in zip(dual, col(a, b))) <= denom*hit(a, b)
    num = sum(i*j for i, j in zip(dual, target))
    if basis is not None:
        assert set(basis) <= allowed and min(weights) > 0
        for row, z in zip(zip(*(col(a, b) for a, b in basis)), target):
            assert sum(i*j for i, j in zip(row, weights)) == denom*z
        assert sum(hit(a, b)*w for (a, b), w in zip(basis, weights)) == num
    return Fraction(num, denom)


def bounds(x, words, late):
    from fractions import Fraction

    q = [-1907, -2546, -3836, 700, 43, 308, 672, 392, -98]
    f = orbit_bound(x, 28183680, [-567, -7728, -23688, -15330, 210, 1120, 1932, 1512, 427],
                    [(1,-7), (1,-1), (1,5), (3,-3), (3,3), (5,-3), (5,1), (11,-3), (11,7)],
                    [755720, 8372000, 1084440, 5387200, 5880800, 1339800, 5042800, 236640, 84280])
    g = orbit_bound(x[(2*x+1) % 3 != 0], 8156160, q,
                    [(1,-3), (1,-1), (1,3), (1,5), (5,-3), (5,1), (9,-7), (9,-5), (11,7)],
                    [1318920, 2448000, 83040, 1190920, 661200, 2353000, 30960, 41760, 28360])
    a = orbit_bound(words, 138839040,
                    [-54000, -80100, -136560, -300, 1800, 9120, 16980, 10320, -1500])
    b = orbit_bound(late, 2782080, q)
    assert f == Fraction(301, 100656) and g == Fraction(709, 203904)
    assert a == Fraction(3269, 578496) and b == Fraction(709, 69552)
    print("sharp on full orbits", f, g, "lower bounds on actual inputs", a, b)


def main():
    p, _, V = data(570570)
    words = p//2
    x = np.arange(SIZE, dtype=np.int64)
    bad = x[exceptions(x)]
    good = (level(x) >= 8) & ~exceptions(x)
    boundary = words[level(words) == 4]
    old = words[level(words) <= 4]
    assert (rows(words) == V).all()
    assert len(words) == 9570 and len(old) == 7294 and len(boundary) == 2536
    assert np.flatnonzero(good).size == 12595
    assert good[words].sum() == 1031
    assert p[exceptions(words)].tolist() == [17749, 87253]
    assert (level(x[exceptions(x)]) == 8).all()
    congruence(x, old, bad)
    print("prime singles", int(good[words].sum()), "exceptions", p[exceptions(words)])
    pool = words if "--row" in sys.argv else x
    single_tests(rows(boundary)[:-1], pool[good[pool]])
    law(3, words[~good[words]])
    law(4, words)
    early, late = nearby()
    assert not np.intersect1d(words, late).size
    bounds(x, words, late)
    no_law(early)
    law(4, late)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
