"""Rational checks for the explicit margins in sieve.md. No dependencies."""
from fractions import Fraction as F


def log_interval(x, m=64):
    # log x = 2 atanh((x-1)/(x+1)), x >= 1.
    assert x >= 1
    r = (x-1)/(x+1)
    lo = 2*sum((r**j)/j for j in range(1, 2*m, 2))
    return lo, lo + 2*r**(2*m+1)/((2*m+1)*(1-r*r))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    theta, v, y = F(33, 100), F(33, 400), F(3, 10)
    assert 3*theta < 1 and theta == 4*v and 0 < theta-y < v
    assert 5-1/y == F(5, 3)
    rho = y/theta
    assert rho == F(10, 11)
    # I = log(4*rho) - (1/rho-1)*log((3/4)/(1-rho)).
    I_hi = (log_interval(4*rho)[1]
            - (1/rho-1)*log_interval(F(3, 4)/(1-rho))[0])
    lower = log_interval(F(3))[0] - F(3, 5)*I_hi
    upper = 2 - 2*log_interval(F(3, 2))[0]
    assert lower > F(9, 20) and upper < F(6, 5)
    a, A = F(4, 5), F(12, 5)
    assert A == 3*a and min(A*lower-1, 1-a*upper) > F(1, 25)
    assert A*upper/100 < F(1, 25)
    assert (lower/(3*upper))**2 > F(1, 64)
    print("lower >", F(9, 20), "upper <", F(6, 5),
          "weight ratio", A/a, "deletion and witness margins pass")
