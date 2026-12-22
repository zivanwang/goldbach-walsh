"""Finite checks for the band theorem and the modulus-three construction.

Python 3.10+, standard library only. The proofs for all h are in single-band.md
and modulo-three.md. This script checks formulas and constructs small laws.
"""
from fractions import Fraction as Q


def interpolate(lattice, mean, second):
    # Mixtures of the nearest bracketing points and the two extremes.
    assert lattice[0] <= mean <= lattice[-1]
    lo = max(z for z in lattice if z <= mean)
    hi = min(z for z in lattice if z >= mean)
    a, b = lattice[0], lattice[-1]
    low = (lo+hi)*mean-lo*hi
    high = (a+b)*mean-a*b
    assert low <= second <= high
    t = Q(0) if low == high else Q(second-low, high-low)
    law = {}
    for i, j, w in ((lo, hi, 1-t), (a, b, t)):
        v = Q(0) if i == j else Q(mean-i, j-i)
        law[i] = law.get(i, 0)+w*(1-v)
        law[j] = law.get(j, 0)+w*v
    for k, value in enumerate((1, mean, second)):
        assert sum(z**k*p for z, p in law.items()) == value
    assert min(law.values()) >= 0
    return law


def repair(h, c):
    r = h*h+2
    k = (r-c)//2
    assert h < c <= r and (c-r) % 2 == 0
    w = Q(2, c*c-h*h)
    if w > Q(1, r+r % 2):
        return False
    if h > 1 and c*c == 3*r:
        # The prescribed E[ST] on the old band cannot be attained.
        assert w == Q(1, r+1)
        possible = {s*t for s in (-h, h) for t in (-1, 1)
                    if (s-t-2*k) % 4 == 0}
        assert len(possible) == 1 and Q(c, r) not in possible
        return False
    D = c*c-r
    mu = Q(k*(D+2+2*c), h*D)
    nu = Q(k*(D+2-2*k), D)
    var = Q((r*r-c*c)*(D-2*r+2)*(D+2), 4*h*h*D*D)
    assert var == nu-mu*mu
    if k >= 2 and D > 2*r-2 and h >= 4:
        assert var >= 1
    # Use only four possible values even when k is large.
    l = 2*((mu+k)//2)-k
    L = sorted({-k, k, l, min(l+2, k)})
    assert L[0] == -k and L[-1] == k
    law = interpolate(L, mu, nu)
    assert all(abs(h-v) <= r-k and (h-v-r+k) % 2 == 0 for v in law)
    assert (1-w)*h*h+w*c*c == r
    assert (1-w)*nu+w*k*k == k
    assert (1-w)*h*mu-w*c*k == k
    return True


def moments(r):
    return [1, 1, r, 3*r-2, 3*r*r-2*r, 15*r*r-30*r+16]


def quadrature(nodes, target):
    w = []
    for x in nodes:
        coeff = [1]
        den = 1
        for y in nodes:
            if x == y:
                continue
            coeff = [i-y*j for i, j in zip([0]+coeff, coeff+[0])]
            den *= x-y
        num = sum(i*j for i, j in zip(coeff, target))
        w.append(Q(num, den))
    assert min(w) >= 0
    assert all(sum(p*x**k for p, x in zip(w, nodes)) == t
               for k, t in enumerate(target))
    return w


def donor(h, last):
    r = h*h+2
    assert h >= 3 and last >= h+2
    # Symmetric unanchored b-bit signs can have the following two magnitudes.
    t = Q(r-1-(h-1)**2, (h+1)**2-(h-1)**2)
    assert 0 <= t <= 1 and (1-t)*(h-1)**2+t*(h+1)**2 == r-1
    l, m = r % 2, last**2
    c0 = 3*r-2+2*l
    vals = quadrature([l, m, r*r], [1, r, 3*r*r-2*r])
    assert vals[2] == Q((r-l)*(c0-m), (r*r-l)*(r*r-m))
    if m != 3*r:
        assert vals[2] > 0
        return 4, vals[2]
    assert vals[2] == 0
    c = last
    nodes = [1, -1, c, -c, 2-c, r]
    w = quadrature(nodes, moments(r))
    assert min(w) > 0 and w[-1] == Q(6*(r-1)*(r-3), (r+c-2)*(r*r-1)*(r*r-c*c))
    if h == 5:
        assert w == [Q(37,80), Q(13,70), Q(299,1440), Q(13,180), Q(39,544), Q(1,4284)]
    return 5, w[-1]


def modular(h, c):
    r = h*h+2
    a = (r+c)//2-2
    d = r-a
    assert c*c == 3*h*h+16 and a % 2 == 1 and h % 4 == 0
    assert repair(h, c) and (r-4) % 3 != 0
    # The proposed extra word makes the zero-mean form strictly positive.
    assert (r+2)**2-12-4-(r-4)//2*(c*c-h*h) == 2*r+12
    for left in range(3):
        u, v = a-left, d-(2-left)
        assert u+v == h*h
        for shift in ((-2, 2) if left == 1 else (0,)):
            mu = Q(u, h)
            low, high = max(-u, h-v), min(u, h+v)
            if h >= 16:
                assert u >= 2*h and v >= 2*h
                low, high = -h, 2*h
            # Retain endpoints and points near the required mean.
            samples = {i for m in (low, high, int(mu)) for i in range(m-6, m+7)}
            lattice = sorted(i for i in samples if low <= i <= high
                             and (i-u) % 2 == 0 and (2*i-h+shift) % 3 != 0)
            interpolate(lattice, mu, Q(u))


def main():
    examples = []
    for h in range(1, 53):
        r = h*h+2
        last = h
        for c in range(h+2, r+1, 2):
            ok = repair(h, c)
            assert ok == (c*c >= 3*r-2 and (c*c != 3*r or h == 1))
            if not ok:
                last = c
        if h >= 3:
            t, mass = donor(h, last)
            if h <= 6 or t == 5:
                examples.append((h, r-1, last, t, str(mass)))
    print("h, bits, last failure, order, sharp mass", examples)
    h, c = 5, 9
    exceptional = []
    for _ in range(12):
        assert c*c == 3*(h*h+2)
        assert not repair(h, c) and repair(h, c+2)
        assert donor(h, c)[0] == 5
        exceptional.append(h*h+1)
        h, c = 2*h+c, 3*h+2*c
    print("first exceptional bit widths", exceptional[:5])
    h, c = 4, 8
    for _ in range(12):
        modular(h, c)
        h, c = 2*h+c, 3*h+2*c
    print("modulus-three family checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
