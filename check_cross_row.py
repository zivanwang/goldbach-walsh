"""Two genuine prime labels at 570570 and three scaled pairs from 190190.

Python 3.10+ and NumPy. Keep check_congruence.py and check_graph.py nearby.
"""
from itertools import combinations
from check_congruence import (MASK, H, LIMIT, np, data, level, rows, elements,
                              biggest, correction)
from check_graph import prime


def square(a):
    # Coefficients of a squared linear form in anchor and variable signs.
    return np.array([int(a @ a)]+[2*a[i]*a[j] for i, j in combinations(range(18), 2)],
                    dtype=np.int64)


def identities(j):
    sign = np.array([1]+[1-2*((MASK >> i) & 1) for i in range(17)], dtype=np.int64)
    q = np.array([1]+[(-1)**i for i in range(17)], dtype=np.int64)
    which = np.flatnonzero(q != sign)
    c = np.zeros(18, dtype=np.int64)
    c[which] = sign[which]*(elements(np.array([j]))[1][:, 0] == 1)
    assert np.count_nonzero(c) == 2
    s2 = square(sign)
    g = square(q+3*c)-3*square(c)-8*s2
    g[0] += 126
    assert g[0] == 0
    rel = np.array([s2, g])
    rel[:, 0] -= (16, 2)
    return rel


def certify(x, added, weights, base, drop, rel):
    # weights and base are integer units of total mass.
    A = rows(x)
    goal = -rows(added) @ np.array(weights, dtype=np.int64)
    goal[0] = base
    assert rel.shape == (len(drop), len(goal))
    assert biggest(rel) < 1000 and biggest(goal) < 2000
    assert (rel @ A == 0).all() and (rel @ goal == 0).all()
    B = rel[:, drop]
    if len(drop) == 1:
        assert B[0, 0] != 0
    else:
        assert len(drop) == 2 and B[0, 0]*B[1, 1] != B[0, 1]*B[1, 0]
    V = np.delete(A, drop, axis=0)
    q = np.delete(goal, drop)
    d, m = V.shape
    assert d <= 154 and m <= 2600 and biggest(V) == 1
    G = V @ np.asfortranarray(V.T)
    inv = np.linalg.inv(G.astype(float))
    left, right = correction(G, inv)
    F = V.astype(float)
    T = F.T @ inv
    target = (m*q)/base
    z = T @ target
    for _ in range(800):
        u = np.maximum(z, 0.0002)
        y = 2*u-z
        w = y-T@(F@y-target)
        if w.min() > 1e-5:
            break
        z += w-u
    else:
        raise ArithmeticError("Inconclusive search")
    assert np.isfinite(w).all() and np.max(w) < 1000
    W = np.rint(H*w).astype(np.int64)
    assert m*(base*biggest(W)+biggest(q)*H) < LIMIT
    r = base*(V @ W)-m*H*q
    assert int(W.min())*base*left > right*sum(abs(int(v)) for v in r)
    if len(added) > 5:
        print("verified", len(added)-1, "common scaled pairs for", 2*added[0]+1)
    else:
        print("verified", (2*added+1).tolist(), "old points", m,
              "units", base, weights, flush=True)


def main():
    p, _, _ = data(570570)
    band = (p//2)[level(p//2) <= 4]
    boundary = band[level(band) == 4]
    two = np.array([17749, 87253])//2
    assert set(two) <= set(p//2) and (level(two) == 8).all()
    lower = np.array([9109, 32173, 76243], dtype=np.int64)
    assert all(prime(int(p)) and prime(190190-int(p)) for p in lower)
    extra = (3*lower)//2
    assert (level(extra) == 4).all()
    assert (570570-(2*extra+1) == 3*(190190-lower)).all()
    assert len(set(extra)) == 3 and not (set(extra) & set(band))

    small = np.array([a for a in range(3, (1 << 18)//3+1, 2)
                      if prime(a) and prime(190190-a)], dtype=np.int64)
    eligible = (3*small)//2
    common = eligible[level(eligible) == 4]
    for j in two:
        g = identities(j)[1].copy()
        g[0] += 2
        common = common[g @ rows(common) == -14]
    assert len(common) == 65 and set(extra) <= set(common)

    # Both candidates together at 1/48 each, with genuine old points only.
    certify(boundary, two, [1, 1], 46, [153], identities(two[0])[:1])
    for j, toss in zip(two, [112, 115]):
        rel = identities(j)
        g = rel[1].copy()
        g[0] += 2
        assert (g @ rows(band)).min() == 2
        assert (g @ rows(np.array([j])))[0] == 2
        assert (g @ rows(extra) == -14).all()
        x = boundary[g @ rows(boundary) == 2]
        certify(x, np.r_[j, extra], [1, 1, 1, 1], 20, [153, toss], rel)
        certify(x, np.r_[j, common], [65]+[3]*65, 1300, [153, toss], rel)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
