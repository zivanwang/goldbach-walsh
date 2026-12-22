"""Exact positive integer distributions carrying three factors to one.

Python 3.10+ with NumPy. Run python check_bridges.py for all six tests.
Run python check_bridges.py 4194308 --draw 6 for a sample of six moves.
"""
from itertools import combinations, accumulate
from argparse import ArgumentParser
from bisect import bisect_right
from random import Random
from math import gcd

from check_subsets import np, proposal
from check_pairs import table


CASES = {
    # n: (flipped positions, all overlaps, retained words)
    2097156: ((0,), 552, 552),
    4194306: ((0,), 757, 757),
    2097152: ((5, 8, 17), 438, 392),
    4194304: ((5, 6, 14), 701, 592),
    4194308: ((0, 1, 2), 634, 490),
    4194310: ((0, 1, 2), 845, 684),
}


def layers(n):
    primes = np.frombuffer(table(n+1), np.uint8).astype(bool)
    primes[2] = True  # table marks odd primes only. Check even inputs too.
    count = np.zeros(n+1, dtype=np.uint8)
    # At most floor(log2(n)) prime factors on the positive inputs.
    assert n.bit_length() < 255
    for p in np.flatnonzero(primes):
        power = int(p)
        while power <= n:
            count[power::power] += 1
            power *= int(p)
    assert np.all(primes == (count == 1))
    p = 2*np.arange(1 << (n.bit_length()-3))+1
    return primes[p] & (count[n-p] == 3), primes[p] & primes[n-p]


def signs(words, b, t=2):
    sets = [s for k in range(t+1) for s in combinations(range(b), k)]
    bits = 1-2*((words[None, :] >> np.arange(b)[:, None]) & 1)
    rows = np.stack([bits[list(s)].prod(axis=0, dtype=np.int64) for s in sets])
    return rows, sets


def solve_integer(G, rhs):
    # Fraction-free symmetric elimination. Only the upper triangle is used.
    rows = [r+[int(rhs[i])] for i, r in enumerate(G.tolist())]
    size = len(rows)
    last = 1
    for k in range(size-1):
        base = rows[k]
        pivot = base[k]
        assert pivot > 0
        for i in range(k+1, size):
            r = rows[i]
            v = base[i]
            for j in range(i, size+1):
                r[j] = (r[j]*pivot - base[j]*v)//last
        last = pivot
    det = rows[-1][-2]
    assert det > 0
    a = [0]*size
    for i in reversed(range(size)):
        r = rows[i]
        s = det*r[-1]-sum(r[j]*a[j] for j in range(i+1, size))
        a[i], rem = divmod(s, r[i])
        assert not rem
    assert (G.astype(object) @ a).tolist() == [det*int(s) for s in rhs]
    return a, det


def integer_weights(x, b, S):
    V, labels = signs(x, b)
    if len(S) == 3:
        # Products of two selected signs equal signed singletons.
        V = V[[i for i, u in enumerate(labels) if len(set(u) ^ set(S)) >= len(u)]]
    assert len(x) < 10000 and int(abs(V).max()) == 1
    G = V @ V.T
    _, w = proposal(V, G)
    assert np.isfinite(w).all() and np.max(abs(w)) < 10000
    u = np.rint(w*100000000).astype(np.int64)
    # Bounds above keep every summation in this step below 2^63.
    q = V @ u
    q[0] -= len(x)*100000000
    a, det = solve_integer(G, -q)
    W = [int(z)*det+int(y) for z, y in zip(u, V.T.astype(object) @ a)]
    factor = gcd(*W)
    W = [v//factor for v in W]
    assert min(W) > 0
    return W


def verify(n):
    S, raw_count, target_count = CASES[n]
    b = n.bit_length()-3
    d = sum(1 << i for i in S)
    T, P = layers(n)
    x = np.flatnonzero(T)
    x = x[P[x ^ d]]
    assert len(x) == raw_count
    assert 1 not in x and (1 ^ d) not in x  # p = 3 and p' = 3
    if len(S) == 3:
        s = (0, 1, -1)[n % 3]
        z = np.stack([s*(-1)**i*(1-2*((x >> i) & 1)) for i in S])
        assert not np.any(z.sum(axis=0) % 3 == 1)
        x = x[z.prod(axis=0) == 1]
    y = x ^ d
    assert len(x) == target_count and T[x].all() and P[y].all()
    W = integer_weights(x, b, S)
    mass = sum(W)
    # Rebuild the complete matrices on both sides after solving.
    for words in (x, y):
        A, _ = signs(words, b)
        assert (A.astype(object) @ W).tolist() == [mass]+[0]*(len(A)-1)
    p, r = 2*x+1, 2*y+1
    if len(S) == 3:
        assert 4*sum(w for w, q in zip(W, n-p) if q % 3 == 0) == 3*mass
    steps = sorted(set((r-p).tolist()))
    for h in steps:
        assert len(steps)*sum(w for w, v in zip(W, r-p) if v == h) == mass
    assert sum(w*int(h)**2 for w, h in zip(W, r-p)) == 4*sum(4**j for j in S)*mass
    print(n, S, len(x), "positive integer weights, equal step masses", steps, flush=True)
    return p.tolist(), r.tolist(), W


def factor3(n):
    out = []
    j = 3
    while j*j <= n:
        while n % j == 0:
            out.append(j)
            n //= j
        j += 2
    if n > 1:
        out.append(n)
    assert len(out) == 3
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=CASES, nargs="?")
    parser.add_argument("--draw", type=int, default=0)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    rng = Random(args.seed)
    for n in ([args.n] if args.n else CASES):
        p, r, W = verify(n)
        totals = list(accumulate(W))
        for _ in range(args.draw):
            j = bisect_right(totals, rng.randrange(totals[-1]))
            u, v, w = factor3(n-p[j])
            print(f"  {n} = {p[j]} + {u}*{v}*{w} = {r[j]} + {n-r[j]}")
