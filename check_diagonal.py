"""Infer the center from off-diagonal bands only. Run python -B check_diagonal.py.

The observation generator has access to a prime sieve. The decoder is given
only the dimension and the observed binary diagonals. True center bits enter
a separate final check. No network or optimization solver is needed.
"""
from itertools import combinations, product
from pathlib import Path
import json

from check_isolation import table
from check_subsets import gram, positive, np


def universe(n):
    size = (1 << (n.bit_length()-3))-1
    flags = np.frombuffer(table(n+1), dtype=np.uint8)
    odds = 2*np.arange(1, size+1)+1
    return flags[odds].astype(bool), flags[n-odds].astype(bool)


def observe(left, right, radius):
    # Keys j-i are signed. No data for j=i are returned.
    assert radius >= 0 and radius % 2 == 0
    assert len(left) == len(right)
    observed = {}
    for k in range(1, min(len(left), radius//2+1)):
        observed[k] = left[:-k] & right[k:]
        observed[-k] = left[k:] & right[:-k]
    return observed


def decode(size, observed):
    a = np.zeros(size, dtype=bool)
    b = np.zeros(size, dtype=bool)
    edges = []
    for k, v in observed.items():
        assert 0 < abs(k) < size and len(v) == size-abs(k)
        i = slice(0, -k) if k > 0 else slice(-k, None)
        j = slice(k, None) if k > 0 else slice(0, k)
        a[i] |= v
        b[j] |= v
        edges.append((i, j, v))
    can_a = np.ones(size, dtype=bool)
    can_b = np.ones(size, dtype=bool)
    for i, j, v in edges:
        assert np.array_equal(a[i] & b[j], v), "inconsistent observations"
        can_a[i] &= ~(~v & b[j])
        can_b[j] &= ~(~v & a[i])
    return a, b, a & b, can_a & can_b


def exhaustive():
    # For all Boolean inputs of length at most five, group by visible data.
    # Compare the returned inner and outer sets with the exact intersection
    # and union over all input pairs in each group.
    count = 0
    for d in range(1, 6):
        arrays = [np.array(a, dtype=bool) for a in product((0, 1), repeat=d)]
        for s in range(d):
            groups = {}
            for a in arrays:
                for b in arrays:
                    obs = observe(a, b, 2*s)
                    key = tuple(v.tobytes() for v in obs.values())
                    if key not in groups:
                        groups[key] = [obs, a & b, a & b]
                    else:
                        groups[key][1] &= a & b
                        groups[key][2] |= a & b
            for obs, intersection, union in groups.values():
                _, _, forced, possible = decode(d, obs)
                assert np.array_equal(forced, intersection)
                assert np.array_equal(possible, union)
                count += 1
    print("all observation classes up to size 5:", count)


def characters(mask, t):
    # Array index i-1 corresponds to word i=(p-1)/2. The word 0 is excluded.
    b = len(mask).bit_length()
    assert len(mask) == (1 << b)-1
    words = np.flatnonzero(mask)+1
    S = [T for k in range(t+1) for T in combinations(range(b), k)]
    bits = 1-2*((words[None, :] >> np.arange(b)[:, None]) & 1)
    V = np.stack([bits[list(T)].prod(axis=0, dtype=np.int64) for T in S])
    assert V.dtype == np.int64 and np.all(np.abs(V) == 1)
    return 2*words+1, V, S


def law(mask, t):
    p, V, S = characters(mask, t)
    positive(V, gram(p, len(mask).bit_length(), S))


def obstruction(mask, t, coeff):
    _, V, _ = characters(mask, t)
    assert len(coeff) == len(V)-1 and all(type(v) is int for v in coeff)
    assert sum(map(abs, coeff)) < 2**63
    assert int((np.array(coeff, dtype=np.int64) @ V[1:]).min()) >= 1


def verify(case):
    n, t, h, full = [case[k] for k in ("n", "t", "decision", "identification")]
    assert 2 <= h <= full and full % 2 == h % 2 == 0
    left, right = universe(n)
    d = len(left)
    data = observe(left, right, full)

    def band(radius):
        return {k: v for k, v in data.items() if 2*abs(k) <= radius}

    a0, b0, low0, high0 = decode(d, band(h-2))
    _, _, low, high = decode(d, band(h))
    extra = case["completion"]
    # At the last smaller radius the other decision can actually occur.
    if case["passes"]:
        assert not extra
        # The forced set itself is the diagonal of the minimal completion.
        obstruction(low0, t, case["separator"])
        law(low, t)
    else:
        obstruction(high, t, case["separator"])
        # Check simultaneous compatibility, not merely pointwise possibility.
        assert all(type(x) is int and 1 <= x <= d for x in extra)
        add = np.zeros(d, dtype=bool)
        add[np.array(extra, dtype=int)-1] = True
        assert sum(add) == len(extra) and not np.any(add & ~high0)
        assert not np.any(add & low0)
        a0 |= add
        b0 |= add
        law(a0 & b0, t)
    alt = observe(a0, b0, h-2)
    assert all(np.array_equal(alt[k], v) for k, v in band(h-2).items())
    _, _, lower, upper = decode(d, data)
    _, _, prev_lo, prev_hi = decode(d, band(full-2))
    assert np.array_equal(lower, upper)
    assert np.any(prev_lo != prev_hi)
    # Only now compare the inferred diagonal with the true one.
    center = left & right
    assert np.array_equal(center, lower)
    assert not np.any(low & ~center) and not np.any(center & ~high)
    print(n, t, "pass" if case["passes"] else "fail",
          "decision", h, "bounds", int(sum(low)), int(sum(high)),
          "other at", h-2, int(sum(a0 & b0)),
          "full", full, "center", int(sum(center)), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exhaustive()
    rows = json.loads(Path(__file__).with_name("diagonal.json").read_bytes())
    assert [(r["n"], r["t"], r["passes"], r["decision"], r["identification"])
            for r in rows] == [
        (24474, 2, True, 8, 30), (24476, 2, False, 16, 30),
        (24478, 2, True, 20, 30), (131072, 3, False, 18, 42),
        (262144, 3, False, 26, 48), (268902, 3, True, 10, 48),
        (268904, 3, False, 26, 48), (268906, 3, True, 14, 48),
        (1048576, 2, True, 4, 54), (1048576, 3, True, 8, 54)]
    for r in rows:
        verify(r)
