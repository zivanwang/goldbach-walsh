"""A deliberately restricted 17-bit prime row. Python 3.10+, NumPy.

Verify the full row first, then the restricted set and all 153 omissions.
"""
from itertools import combinations
from check_graph import data, np


def certify(V):
    d, m = V.shape
    assert d <= 160 and m <= 10000 and V.dtype == np.int64
    assert (abs(V) == 1).all() and (V[0] == 1).all()
    A = V.astype(float)
    G = V @ np.asfortranarray(V.T)
    inv = np.linalg.inv(G.astype(float))
    H = A.T @ inv
    z = m*H[:, 0]
    for _ in range(100):
        y = np.maximum(z, 0.005)
        t = 2*y-z
        r = A @ t
        r[0] -= m
        u = H @ r
        w = t-u
        if w.min() > 1e-5:
            break
        z = y-u
    else:
        raise ArithmeticError("Inconclusive numerical proposal")
    assert np.isfinite(inv).all() and np.max(abs(inv)) < 50
    assert np.isfinite(w).all() and min(w) > 0 and max(w) < 1000
    scale = 1 << 32
    W = np.rint(w*scale).astype(np.int64)
    T = np.rint(inv*scale).astype(np.int64)
    assert m*d*int(abs(T).max())+scale < 2**63
    assert m*(int(W.max())+scale) < 2**63
    r = V @ W
    r[0] -= m*scale
    R = G @ np.asfortranarray(T)
    R[np.diag_indices(d)] -= scale
    assert max(int(abs(R).max()), int(abs(T).max()))*d < 2**63
    rho = int(abs(R).sum(axis=0).max())
    K = int(abs(T).sum(axis=0).max())
    assert rho < scale and int(min(W))*(scale-rho) > K*sum(abs(int(a)) for a in r)


def main():
    p, pairs, V = data(570570)
    assert V.shape == (154, 9570)
    certify(V)
    # Row zero is the anchor. Negate original bit signs 5, 6 and 9.
    Y = V[:18].copy()
    Y[[6, 7, 10]] *= -1
    total = Y.sum(axis=0)
    keep = abs(total) <= 4
    boundary = abs(total) == 4
    assert keep.sum() == 7294 and boundary.sum() == 2536
    # Count all cells by one full Walsh transform and smaller inverse transforms.
    def transform(Z):
        gap = 1
        while gap < len(Z):
            a = Z.reshape(-1, gap*2)
            old = a[:, :gap].copy()
            a[:, :gap] += a[:, gap:]
            a[:, gap:] = old-a[:, gap:]
            gap *= 2

    values = np.bincount(p[keep]//2, minlength=1 << 17).astype(np.int64)
    transform(values)
    for k, low in ((5, 79), (6, 19), (7, 1)):
        smallest = len(p)
        for coords in combinations(range(17), k):
            masks = [0]
            for i in coords:
                masks += [v+(1 << i) for v in masks]
            counts = values[masks]
            transform(counts)
            assert (counts % (1 << k) == 0).all()
            smallest = min(smallest, int(counts.min())//(1 << k))
        assert smallest == low
    tests = list(combinations(range(18), 2))
    assert (sum(Y[i]*Y[j] for i, j in tests) == (total**2-18)//2).all()
    assert ((total[keep]**2-18)//2 <= -1).all()
    sizes = []
    for i, j in tests:
        selected = boundary & (Y[i] != Y[j])
        M = Y[:, selected]
        r = [k for k in range(18) if k not in (i, j)]
        rest = [M[a]*M[b] for a, b in combinations(r, 2)]
        assert (sum(rest) == 0).all() and (M[i] == -M[j]).all()
        # All products touching j are negatives of ones touching i, apart
        # from the omitted product. One further row is a linear combination.
        A = np.vstack([np.ones(M.shape[1], dtype=np.int64),
                       M[i]*M[r], np.stack(rest[:-1])])
        assert A.shape[0] == 136
        certify(A)
        sizes.append(M.shape[1])
    assert len(sizes) == 153 and (min(sizes), max(sizes)) == (1184, 1375)
    print("570570: full row", len(p), "band", keep.sum(), "boundary",
          boundary.sum(), "omissions", len(sizes), "range", min(sizes), max(sizes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
