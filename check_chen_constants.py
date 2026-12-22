"""Rational check of the Chen weights. Python 3.10+, no third-party packages."""
from fractions import Fraction as Q
from math import ceil, floor

D = Q(499, 1000)
A = Q(1, 10)
B = Q(3, 10)
S = D / A
T = 10**12


def logs(x):
    """Enclose log(x) using the positive odd-power series and its tail."""
    assert x >= 1
    z = (x-1)/(x+1)
    w = z
    lo = Q(0)
    for j in range(1, 48, 2):
        lo += 2*w/j
        w *= z*z
    hi = lo + 2*w/(49*(1-z*z))
    return Q(floor(T*lo), T), Q(ceil(T*hi), T)


def upper_integral(l, r, majorant, cells):
    step = (r-l)/cells
    total = 0
    for j in range(cells):
        x = l+j*step
        total += ceil(T*majorant(x, x+step))
    return Q(total, T)*step


def margins(cells=1024):
    assert 4 < S < 5 and 1 < (D-B)/A < 3 < S-1 < 4
    assert 3*B+A == 1 and B < Q(1, 3) and A < D-B
    # Twice the elementary part is a single logarithm.
    main = logs((S-1)*(D-B)/B)[0]/2

    def correction(x, y):
        # log(u-1) increases while 1/u and (u+1)(S-u-1) decrease.
        return logs(y-1)[1]/x * logs((x+1)*(S-x-1)/(S-1))[1]/2

    k = upper_integral(Q(2), S-2, correction, cells)

    def three_large(x, y):
        return logs((1-2*x)/x)[1]/(x*(1-x))

    def one_small(x, y):
        return logs((1-x-B)/B)[1]/(x*(1-x))

    h = upper_integral(B, Q(1, 3), three_large, cells)
    j = upper_integral(A, B, one_small, cells)
    wide = main-k-h-j/2
    price = logs(Q(25, 23))[1]
    narrow = wide-price
    print("cells per integral", cells)
    for tag, value in [("main lower", main), ("correction upper", k),
                       ("three large upper", h), ("one small half upper", j/2),
                       ("wide lower", wide), ("balanced upper", price),
                       ("narrow lower", narrow)]:
        print(tag, float(value))
    # Comparisons use fractions. Floating point is only used for display.
    assert wide > Q(9032, 100000)
    assert narrow > Q(694, 100000)
    assert D/(3*A) < Q(5, 3)
    for low, high, fraction in [(Q(89, 1000), 12, Q(1, 10**6)),
                                (Q(6, 1000), 180, Q(1, 10**8))]:
        slack = min(high*low-1, 1-Q(1, 2)*Q(5, 3))
        assert slack > 0 and slack**2 > (high*Q(5, 3))**2*fraction


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
