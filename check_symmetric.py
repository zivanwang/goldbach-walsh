"""Exact thresholds for small symmetric prime shifts. Requires NumPy.

Run python -B check_symmetric.py. There is no API or account access.
"""
import json
from itertools import combinations
from pathlib import Path

from check_subsets import gram, positive, np
from check_isolation import prime


def factors(m):
    count = 0
    d = 2
    while d*d <= m:
        while m % d == 0:
            m //= d
            count += 1
        d += 1
    return count+int(m > 1)


def verify(case):
    n, t = case["n"], case["t"]
    b = n.bit_length()-3
    radius = max(case["combined"]["radius"], case["secondary"]["radius"])
    assert radius <= 16 and n**33 < 3**400
    first, distances = [], []
    for p in range(3, 1 << (b+1), 2):
        if not prime(p):
            continue
        y = n-p
        if prime(y):
            first.append(p)
            distances.append(0)
        elif factors(y) <= 4:
            for h in range(2, radius+1, 2):
                if prime(y-h) and prime(y+h):
                    first.append(p)
                    distances.append(h)
                    break

    ps = np.array(first, dtype=np.int64)
    steps = np.array(distances)
    assert int(sum(steps == 0)) == case["base"]
    bits = 1-2*((ps[None, :] >> np.arange(1, b+1)[:, None]) & 1)
    masks = [S for j in range(t+1) for S in combinations(range(b), j)]
    V = np.stack([bits[list(S)].prod(axis=0, dtype=np.int64) for S in masks])
    assert np.all(np.abs(V) == 1) and np.all(V[0] == 1)
    if n == 268904:
        old = json.loads(Path(__file__).with_name("separators.json").read_bytes())
        coeff = next(z["coefficients"] for z in old if z["n"] == n and z["t"] == t)
        assert all(type(v) is int for v in coeff) and sum(map(abs, coeff)) < 2**63
        f = np.array(coeff, dtype=np.int64) @ V[1:]
        assert (int(f[steps == 0].min()), int(f[steps == 0].max())) == (1, 2245)
        assert int(sum(steps == 2)) == 185 and int(sum((steps == 2) & (f < 0))) == 105
        i = first.index(127133)
        assert steps[i] == 2 and int(f[i]) == int(f[steps == 2].min()) == -2243
        assert n-127133 == 141771 == 3*7*43*157
        assert prime(141769) and prime(141773)
        print("Old cubic at p=127133:", int(f[i]), "negative on 105 of 185 added words")
    log = []
    for name in ["combined", "secondary"]:
        row = case[name]
        h = row["radius"]
        assert type(h) is int and h >= 2 and h % 2 == 0
        allow = (steps > 0) if name == "secondary" else (steps >= 0)
        before, after = allow & (steps < h), allow & (steps <= h)
        assert 0 < int(sum(before)) == row["before"] < int(sum(after)) == row["after"]
        c = row["separator"]
        assert len(c)+1 == len(V) and all(type(a) is int for a in c)
        assert sum(map(abs, c)) < 2**63
        assert int((np.array(c, dtype=np.int64) @ V[1:, before]).min()) > 0
        # Positive law on all points at h, via integer residual inequalities.
        positive(V[:, after], gram(ps[after], b, masks))
        log.append((h, int(sum(before)), int(sum(after))))
    print(n, "order", t, "base", case["base"], "combined and secondary", log, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = json.loads(Path(__file__).with_name("symmetric.json").read_bytes())
    assert [(r["n"], r["t"], r["combined"]["radius"], r["secondary"]["radius"])
            for r in rows] == [
                (16384, 2, 4, 10), (24476, 2, 4, 12), (131072, 3, 6, 16),
                (262144, 3, 2, 12), (262156, 3, 2, 14), (263372, 3, 2, 12),
                (263374, 3, 2, 12), (268882, 3, 2, 12), (268904, 3, 2, 12),
                (268934, 3, 2, 12)]
    for row in rows:
        verify(row)
