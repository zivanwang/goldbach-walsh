"""An exact four-class sampler for two finite centers. Python 3.10+, NumPy.

Run python sample_switch.py 268904 8 for eight draws. No data file required.
"""
from random import Random
from itertools import accumulate
from bisect import bisect_right
from argparse import ArgumentParser

from check_switches import flags, calibrated, characters


def first_column(G):
    # Symmetric fraction-free elimination with the right-hand side e_0.
    rows = [r+[int(i == 0)] for i, r in enumerate(G.tolist())]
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
    # Independently check the defining equations over Python integers.
    assert (G.astype(object) @ a).tolist() == [det]+[0]*(size-1)
    return a, det


def integer_law(mask):
    p, V, _ = characters(mask, 2)
    assert V.shape[1] < 2**30 and int(abs(V).max()) == 1
    a, d = first_column(V @ V.T)
    w = (V.T.astype(object) @ a).tolist()
    assert all(type(x) is int for x in w) and min(w) > 0 and sum(w) == d
    assert max(w) < 36*min(w)
    assert (V.astype(object) @ w).tolist() == [d]+[0]*(len(a)-1)
    return p.tolist(), w


CASES = {268904: (1306, 1216, 1200, 1031),
         1048576: (4239, 3980, 3817, 3573)}


def four_laws(n):
    prime, p = flags(n, n)
    semi = calibrated(prime)
    assert not (prime & semi).any()
    groups = {"P": prime, "S": semi}
    result = {}
    for u, first in groups.items():
        for v, second in groups.items():
            mask = first[p] & second[n-p]
            words, weights = integer_law(mask)
            result[u+v] = (words, list(accumulate(weights)))
    assert tuple(len(v[0]) for v in result.values()) == CASES[n]
    return result


def draw(n, laws, rng):
    label = rng.choice("PS")+rng.choice("PS")
    numbers, cumulative = laws[label]
    p = numbers[bisect_right(cumulative, rng.randrange(cumulative[-1]))]
    return label, p, n-p


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("center", type=int, nargs="?", default=268904, choices=CASES)
    parser.add_argument("count", type=int, nargs="?", default=4)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    laws = four_laws(args.center)
    print("P means prime. S means two primes in the selected range.")
    print("All four exact integer laws verified", CASES[args.center])
    rng = Random(args.seed)
    for _ in range(args.count):
        label, p, q = draw(args.center, laws, rng)
        print(f"{label}   {p} + {q} = {args.center}")
