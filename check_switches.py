"""Finite parity experiments. Python 3.10+, NumPy, assertions enabled.

All arithmetic deciding membership or checking a certificate is integer or
rational. Positive-law searches in check_diagonal use floats for proposals.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
import json
from pathlib import Path

from check_pairs import np, table
from check_diagonal import law, obstruction, characters
from check_subsets import positive
from check_chen_constants import logs, upper_integral


def constants():
    d, a, c = Q(499, 1000), Q(1, 10), Q(3, 10)
    s = d/a
    main = logs((s-1)*(d-c)/c)[0]/2
    k = upper_integral(Q(2), s-2, lambda x, y:
        logs(y-1)[1]/x*logs((x+1)*(s-x-1)/(s-1))[1]/2, 1024)
    loss = upper_integral(c, Q(1, 3), lambda x, y:
        logs((1-2*x)/x)[1]/(x*(1-x)), 1024)
    loss += upper_integral(a, c, lambda x, y:
        logs((1-x-c)/c)[1]/(x*(1-x)), 1024)/2
    u = Q(14, 100)
    assert d*(1-u)/(d-u) < Q(123, 100)
    assert main-k-loss > Q(89, 1000)
    assert main-k-loss*d*(1-u)/(d-u) > Q(15, 1000)
    lower, upper = Q(14, 1000), Q(5, 3)
    assert min(80*lower-1, 1-upper/2) > 80*upper/10000
    assert lower/(2*upper) > Q(4, 1000)
    print("switch coefficient at 0.14 strictly above 0.015")


def flags(n, limit):
    primes = np.frombuffer(table(limit+1), np.uint8).astype(bool)
    p = 2*np.arange(1, 1 << (n.bit_length()-3))+1
    return primes, p


def fixed(n, labels):
    primes, p = flags(n, n)
    # First summand is prime or the product of distinct primes.
    smallest = 2
    while smallest**10 < n:
        smallest += 1
    good = primes.copy()
    good[:smallest] = False
    for h in range(smallest, isqrt(int(p[-1]))+1):
        if primes[h]:
            end = int(p[-1])//h
            good[h*(h+1):h*end+1:h] = primes[h+1:end+1]
    q = n-p
    out = []
    for ell in labels:
        assert ell == 1 or (primes[ell] and ell**10 >= n and ell**50 <= n**7)
        mask = good[p] & (q % ell == 0) & primes[q//ell]
        out.append(mask)
    return p, out


def verify_integer_weights(words, weights):
    assert len(words) == len(weights)
    assert all(type(w) is int and w > 0 for w in weights)
    assert max(weights) < 15*min(weights)
    for i in range(12):
        for j in range(i):
            counts = [0]*4
            for x, w in zip(words, weights):
                counts[2*(x >> i & 1)+(x >> j & 1)] += w
            assert min(counts) == max(counts)


def decision_tests(p, left, right, proof):
    # First use the displayed order-two laws and a quadratic threshold.
    weights = proof["weights3"]
    def alt(x):
        return sum((-1)**k * (x >> k & 1) for k in range(12))
    assert all(alt(x) != -1 for x in (p[left]//2).tolist())
    hit = sum(w for x, w in zip((p[right]//2).tolist(), weights) if alt(x) == -1)
    accuracy = (1+Q(hit, sum(weights)))/2
    assert Q(7977, 10000) < accuracy < Q(7978, 10000)

    # For a different positive pair of laws, force all third moments to
    # match and all singleton marginals to be fair, one combined sign system.
    arr = left | right
    label = np.where(right[arr], 1, -1)
    _, v, _ = characters(arr, 4)
    assert v.shape == (794, 662)
    y = v*label
    g = np.vstack((v[:1], y[:299], v[1:13]))
    positive(g, g @ g.T)
    # Strict separation at degree four.
    quartic = proof["quartic"]
    assert len(quartic) == 794 and all(type(x) is int and abs(x) <= 8 for x in quartic)
    assert int((np.array(quartic, dtype=np.int64) @ y).min()) == 9
    # Obstruction to matching all triples while keeping both pairwise fair.
    system = np.vstack((y[:299], v[1:79]))
    triple = proof["triple"]
    assert len(triple) == 377 and all(type(x) is int and abs(x) <= 500 for x in triple)
    assert int((np.array(triple, dtype=np.int64) @ system).min()) == 5
    assert sum(map(abs, triple[79:299])) == 22406
    print("24476: quadratic accuracy", float(accuracy), "minimum exact degree 4")
    print("some triple has label correlation at least 5/22406 under pairwise fairness")


def both_prime_and_prescribed():
    for n, counts in ((268904, {1:1306, 5:410}),
                      (1048576, {1:4239, 5:1272}),
                      (4194304, {1:13705, 5:4096, 7:2749})):
        primes, p = flags(n, n)
        q = n-p
        for ell, size in counts.items():
            if ell > 1:
                assert primes[ell] and ell**10 >= n and ell**50 <= n**7
            mask = primes[p] & (q % ell == 0) & primes[q//ell]
            assert int(mask.sum()) == size
            law(mask, 2)
        print("prime first summand", n, counts, "all pass order two")

def fixed_cases(proof):
    p, (a, b) = fixed(24476, [1, 3])
    assert (int(a.sum()), int(b.sum())) == (422, 240)
    assert not (a & b).any()
    assert np.all(p[a] % 3 != 2) and np.all(p[b] % 3 == 2)
    for mask, key in ((a, "weights1"), (b, "weights3")):
        verify_integer_weights((p[mask]//2).tolist(), proof[key])
    print("24476: 422 vs 240, all 66 two-bit tables exactly fair, residue exact")
    decision_tests(p, a, b, proof)
    _, (a, b) = fixed(268904, [1, 5])
    assert (int(a.sum()), int(b.sum())) == (3562, 973)
    law(a, 3)
    law(b, 2)
    obstruction(b, 3, proof["fixed"])
    print("268904: 3562 vs 973, both pass order two, only the prime side passes three")
    _, (a, b, c) = fixed(4194304, [1, 5, 7])
    assert tuple(int(m.sum()) for m in (a, b, c)) == (41176, 11156, 7658)
    for mask in a, b, c:
        law(mask, 2)
    print("4194304: 41176 / 11156 / 7658, all three labels pass order two")


def log_limits(x):
    # Range reduction and a nonnegative series. logs from v1.7 has
    # directed rounding to multiples of 10^-12.
    k = x.bit_length()-1
    l2, h2 = logs(Q(2))
    a, b = logs(Q(x, 1 << k))
    return k*l2+a, k*h2+b


def liouville_examples(proof):
    N = 65536
    primes, _ = flags(N, N)
    signs = np.ones(N+1, dtype=np.int8)
    for j in np.flatnonzero(primes):
        h = int(j)
        while h <= N:
            signs[h::h] *= -1
            h *= int(j)
    for n, sizes in ((1024, (39, 35, 22)), (24476, (504, 383, 140)),
                     (65536, (1739, 1337, 435))):
        _, p = flags(n, n)
        q = n-p
        a = primes[p]
        plus = a & (signs[q] == 1)
        minus = a & (signs[q] == -1)
        pair = a & primes[q]
        assert not np.any(plus & pair)
        odd_composite = minus & ~pair
        assert tuple(int(w.sum()) for w in (plus, odd_composite, pair)) == sizes
        law(minus, 2)
        if n == 1024:
            obstruction(plus, 2, proof["even"])
            # Evaluate one correlation including the log weight.
            x = p[a]//2
            values = signs[q[a]]*(1-2*((x >> 2 ^ x >> 4 ^ x >> 6) & 1))
            assert int(values.sum()) == -30 and len(values) == 96
            limits = [log_limits(int(r)) for r in p[a]]
            upper = sum(u if v > 0 else -l for v, (l, u) in zip(values, limits))
            assert 8*37*upper < -sum(u for _, u in limits)
        else:
            law(plus, 2)
            law(odd_composite, 2)
            if n == 24476:
                obstruction(pair, 2, proof["prime"])
            else:
                law(pair, 2)
        print("Liouville", n, sizes, "certified")


def calibrated(primes):
    # q=l*r, q^(1/4) <= l <= q^(e/(3+e)), l<r.
    # The lower bound is r<=l^3. The upper is 3 log l <= e log r.
    lo = sum(Q(1, factorial(j)) for j in range(19))
    hi = lo + 2*Q(1, factorial(19))
    top = len(primes)-1
    good = np.zeros_like(primes)
    for l in range(3, isqrt(top)+1, 2):
        if not primes[l]:
            continue
        a, b = log_limits(l)
        end = min(top//l, l**3)
        # Find the first integer r satisfying the upper exponent test.
        first, after = l+1, end+1
        while first < after:
            m = (first+after)//2
            c, d = log_limits(m)
            if 3*b < lo*c:
                after = m
            else:
                assert 3*a > hi*d
                first = m+1
        if first <= end:
            good[l*first:l*end+1:l] = primes[first:end+1]
    return good


def symmetric(proof):
    for n, cases in ((268904, [(2, (278, 273, 275, 215)), (4, (358, 317, 340, 278))]),
                     (1048576, [(2, (692, 683, 649, 566))])):
        primes, p = flags(n, n+4)
        semi = calibrated(primes)
        assert not (primes & semi).any()
        for h, expected in cases:
            u, v = n-h-p, n+h-p
            sets = (primes[p] & primes[u] & primes[v],
                    primes[p] & primes[u] & semi[v],
                    primes[p] & semi[u] & primes[v],
                    primes[p] & semi[u] & semi[v])
            assert tuple(int(x.sum()) for x in sets) == expected
            for j, mask in enumerate(sets):
                if (n, h) == (268904, 2) and j >= 2:
                    obstruction(mask, 2, proof["right" if j == 2 else "both"])
                else:
                    law(mask, 2)
            print(n, h, expected, "SP and SS fail" if (n, h) == (268904, 2)
                  else "all pass order two")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certificates = json.loads(Path(__file__).with_name("switches.json").read_bytes())
    constants()
    fixed_cases(certificates)
    symmetric(certificates)
    liouville_examples(certificates)
    both_prime_and_prescribed()
