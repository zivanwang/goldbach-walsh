"""Check all admissible one-point tests for a 10-bit band under 3, 5, 7.

Use Python 3.10+ and NumPy. The only other code dependency is check_window10.py.
"""
from collections import Counter
from itertools import combinations
from math import gcd
from check_window10 import (np, DS, P, X, Z, LEVEL, V, read, prime, check_data)


def mask(n, d):
    return (np.gcd(P, d) == 1) & (np.gcd(n-P, d) == 1)


def compact():
    answers = {}
    for key, proof in read("sieve10.json").items():
        d, n, u = map(int, key.split("-"))
        assert d in DS and 0 <= n < d and 1 <= u < 2048 and u % 2
        j = u//2
        use = mask(n, d)
        assert LEVEL[j] >= 7 and use[j]
        ids = np.r_[X[(LEVEL <= 3) & use], j]
        ok = len(proof) == 2
        check_data(V[:, ids], proof, ok)
        answers[d, n, u] = ok
    return answers


def classify():
    proofs = compact()
    histogram = Counter()
    table = {}
    triples = []
    for a in range(105):
        for u in P[(LEVEL >= 7) & mask(a, 105)].tolist():
            yes, no = set(), set()
            for d in DS:
                ok = proofs.get((d, a % d, u))
                if ok is True:
                    yes.update(k for k in DS if d % k == 0)
                if ok is False:
                    no.update(k for k in DS if k % d == 0)
            assert not yes & no and yes | no == set(DS)
            minimal = tuple(d for d in DS if d in no
                            and all(d == k or d % k for k in no))
            histogram[minimal] += 1
            table[a, u] = minimal
            if minimal == (105,):
                triples.append((a, u))
    assert len(table) == 1344 and histogram[()] == 173
    assert sorted(triples) == [(75, 67), (75, 73), (75, 521), (75, 577),
                               (75, 2039), (90, 73), (90, 577)]
    assert table[4122 % 105, 11] == (15, 21, 35)
    assert table[6900 % 105, 37] == (7,)
    print("verified tests", len(proofs), "histogram", sorted(histogram.items()))
    return table


def block_test(n, u, shift, d, prices):
    # Turn the 11 coordinates into vertices. Orient a word to positive sum.
    z = V[:11]*V[:11, shift:shift+1]
    s = z.sum(axis=0)
    neg = (z*np.sign(s) < 0).astype(np.int64)
    edge = neg[:, u//2]
    assert edge.sum() == 2 and mask(n, d)[u//2]
    keep = mask(n, d) & (abs(s) == 3) & ((edge @ neg) <= 1)
    i, j = np.triu_indices(11, 1)
    B = (neg[i]*neg[j])[:, keep]
    demand = np.array([7, 5, 0])[edge[i]+edge[j]]
    assert (B.sum(axis=0) == 6).all() and demand.sum() == 342
    assert (B.sum(axis=1)[demand > 0] > 0).all()
    assert len(prices) == 55 and all(type(a) is int and abs(a) < 10**8 for a in prices)
    w = np.array(prices, np.int64)
    assert (w @ B).min() >= 0 and w @ demand < 0
    return (B.shape[1], int(B.sum(axis=1)[demand > 0].min()), int(w @ demand))


def examples(table):
    certs = read("special10.json")
    for n, u, shift, d in [
            (4122, 11, 0, 15), (4122, 11, 0, 21), (4122, 11, 0, 35),
            (4122, 11, 12, 5), (6900, 37, 0, 7), (6900, 67, 0, 105),
            (6900, 73, 0, 105), (6900, 2039, 0, 105)]:
        assert prime(u) and prime(n-u)
        price = certs.pop(f"{n}-{u}-{shift}-{d}")
        result = block_test(n, u, shift, d, price)
        if n == 4122:
            print((n, u, shift, d), result)
    base = X[LEVEL[X ^ 12] <= 3]
    check_data(V[:, np.r_[base, 11//2]], certs.pop("free"), True)
    # Every genuine old word of these two centers passes all three residue tests.
    for n in (4122, 6900):
        row = X[np.array([prime(u) and prime(n-u) for u in P.tolist()])]
        assert mask(n, 105)[row].all()
    a = 6900 % 105
    five = [67, 73, 521, 577, 2039]
    assert all(u//2 in row and table[a, u] == (105,) for u in five)
    pool = X[(LEVEL <= 3) & mask(a, 105)]
    assert len(pool) == 303 and len(row) == 132
    for u, v in combinations(five, 2):
        check_data(V[:, np.r_[pool, u//2, v//2]], certs.pop(f"{u}+{v}"), True)
    assert Counter(LEVEL[row].tolist()) == {1: 51, 3: 44, 5: 26, 7: 10, 9: 1}
    check_data(V[:, row[LEVEL[row] != 5]], certs.pop("large"), False)
    check_data(V[:, row[LEVEL[row] <= 5]], certs.pop("small"), True)
    assert not certs
    print("6900 verified all ten pairs, genuine failure without level 5, success through 5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    examples(classify())
