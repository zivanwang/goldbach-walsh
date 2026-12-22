"""Verify minimum composite mass for two prime-pair rows and three relaxations.

Run python -B check_repair.py from the repository root with NumPy installed.
The asymptotic arguments in sieve.md and transfer.md do not rely on these rows.
"""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from check_extrema import np, prime, signed_sums, solve


def omega(m):
    """Number of prime factors counted with multiplicity, by trial division."""
    count = 0
    a = 2
    while a*a <= m:
        while m % a == 0:
            m //= a
            count += 1
        a += 1
    return count + int(m > 1)


def verify(case):
    n, t, cap = (case[k] for k in ("n", "t", "cap"))
    b = n.bit_length()-3
    # Every candidate second summand is odd and above n/2. In these two
    # dimensions the roughness cutoff n^(33/400) is below 3.
    assert n**33 < 3**400
    pairs = []
    for p in range(3, 1 << (b+1), 2):
        if prime(p):
            r = omega(n-p)
            assert (r == 1) == prime(n-p)
            if cap is None or r <= cap:
                pairs.append((p, r))
    J = case["J"]
    assert all(type(j) is int for j in J) and J == sorted(set(J))
    assert 0 <= min(J) <= max(J) < len(pairs)
    p = np.array([p for p, r in pairs], dtype=np.int64)
    cost = np.array([int(r > 1) for p, r in pairs], dtype=np.int64)
    signs = 1-2*((p[None, :] >> np.arange(1, b+1)[:, None]) & 1)
    masks = [S for k in range(t+1) for S in combinations(range(b), k)]
    assert len(J) == len(masks)
    V = np.stack([signs[list(S)].prod(axis=0, dtype=np.int64) for S in masks])
    assert V.dtype == np.int64 and np.all(V[0] == 1) and np.all(np.abs(V) == 1)
    M = V[:, J].copy()
    h, d = int(case["ws"]), int(case["zs"])
    e = np.zeros(len(J), dtype=np.int64)
    e[0] = 1
    w = solve(M, e, h)
    z = solve(M.T.copy(), cost[J], d)
    assert min(w) > 0 and sum(w) == h
    assert signed_sums(M, w) == [h]+[0]*(len(w)-1)
    # Chunk the full set of inequalities to limit temporary list sizes.
    tight = []
    for lo in range(0, len(pairs), 256):
        dual = signed_sums(V[:, lo:lo+256].T, z)
        for j, value in enumerate(dual, lo):
            bound = d*int(cost[j])
            assert value <= bound
            if value == bound:
                tight.append(j)
    assert tight == J
    r = Fraction(sum(v*c for v, c in zip(w, cost[J].tolist())), h)
    assert r == Fraction(z[0], d) == Fraction(case["ratio"]) and r > 0
    used = [pairs[j][1] for j in J]
    print(n, "cap", cap, "words", len(pairs), "minimum", format(float(r), ".14g"),
          "support by factor count", [used.count(i) for i in range(1, max(used)+1)])
    return r, {pairs[j][0]: Fraction(v, h) for j, v in zip(J, w)}, z, d


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = json.loads(Path(__file__).with_name("repairs.json").read_bytes())
    assert [(r["n"], r["t"], r["cap"]) for r in rows] == [
        (n, t, k) for n, t in [(24476, 2), (268904, 3)] for k in [2, 4, None]]
    cases = [verify(row) for row in rows]
    assert cases[0][0] > cases[1][0] == cases[2][0]
    assert cases[1][1] == cases[2][1]
    assert cases[3][0] > cases[4][0] > cases[5][0]
