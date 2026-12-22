"""Exact finite certificates. No external dependencies and no floating point.

Run python -B check_two_repairs.py from the repository root.
"""
from itertools import combinations
import json
from math import isqrt
from pathlib import Path


def read(name):
    return json.loads(Path(__file__).with_name(name).read_bytes())


def masks(b, t):
    return [sum(1 << j for j in J) for k in range(1, t+1)
            for J in combinations(range(b), k)]


def walsh(b, t, coeff):
    m = masks(b, t)
    assert len(coeff) == len(m) and all(type(c) is int for c in coeff)
    values = [0]*(1 << b)
    for i, c in zip(m, coeff):
        values[i] = c
    h = 1
    while h < len(values):
        for left in range(0, len(values), 2*h):
            for x in range(left, left+h):
                a, b0 = values[x], values[x+h]
                values[x], values[x+h] = a+b0, a-b0
        h *= 2
    assert sum(values) == 0
    return values


def supports(n):
    # Least prime factor. A prime has itself as least factor.
    least = list(range(n+1))
    for i in range(2, isqrt(n)+1):
        if least[i] == i:
            for j in range(i*i, n+1, i):
                if least[j] == j:
                    least[j] = i
    b = n.bit_length()-3
    full, wide, narrow, other = set(), set(), set(), set()
    for x in range(1, 1 << b):
        p = 2*x+1
        if least[p] != p:
            continue
        q = n-p
        l = least[q]
        r = q//l
        if l == q:
            full.add(x)
            continue
        other.add(x)
        if l < r and least[r] == r and l**10 >= n:
            wide.add(x)
            if l**25 <= r**23:
                narrow.add(x)
    return full, wide, narrow, other


def minimum_two():
    n = 24476
    true, wide, narrow, other = supports(n)
    assert (len(true), len(wide), len(narrow), len(other)) == (140, 329, 320, 887)
    singles = read("singletons.json")
    assert len(singles) == 69
    covered = set()
    for coeff in singles:
        f = walsh(12, 2, coeff)
        assert min(f[x] for x in true) > 0
        covered.update(x for x in other if f[x] > 0)
    assert covered == other
    add = {134, 1953}
    assert add <= narrow
    assert 269+3*8069 == n == 3907+67*307
    words = sorted(true | add)
    weights = read("two-weights.json")
    assert len(words) == len(weights) == 142
    assert all(type(w) is int and w > 0 for w in weights)
    for m in masks(12, 2):
        assert sum(w*(-1)**((m & x).bit_count()) for x, w in zip(words, weights)) == 0
    spent = sum(w for x, w in zip(words, weights) if x in add)
    assert 20*spent < sum(weights)
    print("24476: 887 singleton additions excluded, 142 positive integer weights")
    print("minimum additions 2, 78 moments zero, added probability < 1/20")


def witness():
    row, = (r for r in read("diagonal.json") if r["n"] == 268904 and r["t"] == 3)
    f = walsh(16, 3, row["separator"])
    true, wide, narrow, _ = supports(268904)
    assert [len(x) for x in (true, wide, narrow)] == [1306, 2535, 2426]
    assert min(f[x] for x in true) == 9
    assert min(abs(v) for v in f) > 0
    hits = [x for x in narrow if f[x] < 0]
    assert len(hits) == 1234
    print("268904: negative hits on primes 0, on the 2426 extra narrow words", len(hits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    minimum_two()
    witness()
