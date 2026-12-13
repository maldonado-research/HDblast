"""Rational enclosures for the electric kernel, pole and step residue in electric.md."""

from fractions import Fraction as F
from math import factorial


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def atan_inv_bounds(k):
    # Alternating Taylor series through degree 79, then the next term.
    lo = sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(40))
    return lo, lo+F(1, 81*k**81)


def exp_bounds(x):
    # Positive Taylor series, then eleven squarings with outward rounding.
    y = x/2048
    check(0 < y < 1, "exp range")
    lo = sum(y**i/factorial(i) for i in range(30))
    hi = lo + 2*y**30/factorial(30)
    grid = 10**40
    lower = int(grid*lo)
    upper = int(grid*hi)+1
    for _ in range(11):
        lower = lower**2//grid
        upper = -((-upper**2)//grid)
    return F(lower, grid), F(upper, grid)


def main():
    l, h = atan_inv_bounds(5)
    u, v = atan_inv_bounds(239)
    # pi = 16 atan(1/5) - 4 atan(1/239).
    p0, p1 = F("3.1415926535897932"), F("3.1415926535897933")
    check(p0 < 16*l-4*v < 16*h-4*u < p1, "pi")
    q, c = F(".303"), F("5.65e-9")
    a0, a1 = q**2/(6*p1**2), q**2/(6*p0**2)
    check(12/(F("4.699")*452540941) < c, "modes")
    check(F(".00155") < a0 < a1 < F(".001551"), "coefficient")

    R, M = 10**6, F(".574")
    check(exp_bounds(F(14))[0] > R, "log R")
    check(1-14*a1-a1*M**2/(8*R**2)-a1*M**4/(4*(2*R)**4) > F(".978"), "contact coefficient")
    check(F(".978") - c**2/F(".56")**2 > F(".97"), "low edge")
    check(1-24*a1 > F(".96") and exp_bounds(F(24))[0] > 25*10**9,
          "finite shell range")

    K0, K1 = F("1.32992276e280"), F("1.32992277e280")
    check(K0 < exp_bounds(1/a1)[0] and exp_bounds(1/a0)[1] < K1, "critical radius")
    check(M**2+c**2/a0 < 1 and 3*M**2+2*c**2/a0 < 1, "root and derivative errors")
    check(K0**2 > 10, "large root")
    check(F("2.6598e280")**2 < 4*K0**2-3, "positive rate")
    V2 = 4*R**2 + M**2
    check(M**2/2+V2**2/(4*K0**2) < 1 and c**2/a0 < 1, "prepared numerator")
    res0, res1 = F("2.82e-549"), F("2.84e-549")
    check(res0 < (2*R**2-1)/(4*K1**2+4), "residue lower")
    check((2*R**2+1)/(4*K0**2-4) < res1, "residue upper")
    check(F("4.76e-278")*F("2.6598e280") > 1264, "time threshold")
    check(res0*exp_bounds(F(1264))[0] > F("2.5"), "growth at 1264")
    check(res0*exp_bounds(F(1300))[0] > 10**16+1, "growth at 1300")
    print("Checked the electric coefficient, critical cutoff, rate and step residue.")
    print("K* / 10^280 in (1.32992276, 1.32992277)")
    print("Normalized Laplace residue times 10^549 in (2.82, 2.84)")


if __name__ == "__main__":
    main()
