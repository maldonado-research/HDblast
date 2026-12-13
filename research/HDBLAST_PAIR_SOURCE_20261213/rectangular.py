"""Rational base-scale comparisons for rectangular.md. See also cone.py and scattering.py."""
from fractions import Fraction as F
from math import factorial, isqrt


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def root(v):
    return F(isqrt((10**24*v)//1), 10**12)


def exp_lower(v):
    check(0 < v < 2**20, "exponent")
    a = 1 - v/2**20
    for _ in range(20):
        a = F((10**24*a*a)//1, 10**24)
    return a


pi0, pi1 = F("3.141"), F("3.142")
q, mu, d = F(".303"), F(".28612"), F(".003")
T = 906000


def cost(frac, gamma2, bound2, fourth, U):
    gamma = root(gamma2)
    width = gamma*(1-2*d)
    mass2 = mu**2 + root(fourth) + F("1e-12")
    endpoint = mu**2 + (U+root(bound2)+F("1e-12"))**2
    gain = (q**2*gamma*width**2/(2*pi1**3*F("2.72")*T)
            * exp_lower(pi1*T*mass2/width))
    v = pi0*T*U**2/width
    gain *= 1-1/sum(v**i/factorial(i) for i in range(33))
    err = q**2*U**2*endpoint/(4*pi0**2*d)
    return frac*max(0, root(gain)-root(err)-F("1e-12"))**2


def row(separate, R, r, h, z, angle, U3, U12, ceiling, limit):
    check(0 < h < z < 1 and 0 < angle < 1, "sites")
    check((F("3.317")*R+F("1.415")*r)**2+max(U3,U12)**2 < (4*R)**2, "ball")
    work = (F("5.01e-36") + F("1.98")*(2*F("3.17e-18")*(R+r)
                                     + F("5.65e-9")*(R**2 + F(r**2,4))/2))
    mass = F(".0001")*F(".028")*4*R
    check(ceiling > work and (ceiling-work)**2 > mass**2*ceiling, "budget")
    var3 = r**2 * ((2-h) if separate else h)
    max3 = 11*R**2*h**10
    long_cost = cost(h, var3, max3, max3**2/56, U3)
    var12 = R**2*(1-z**11)/(1-z)
    max12 = (2*(1-z) if separate else 2)*r**2*angle**2
    short_cost = cost((1-z)*2*angle/pi1, var12, max12, max12**2/5, U12)
    print("disjoint" if separate else "both", "R, long cost, short cost, budget cap, base density",
          R, float(long_cost), float(short_cost), ceiling, float(limit))
    check(min(long_cost, short_cost) > ceiling, "cost")
    if separate:
        check(long_cost > 9810 and short_cost > 8350, "disjoint row")
    else:
        check(min(long_cost, short_cost) > 4_530_000, "both placements")
    check(F("2.001e-25")*ceiling/F(".9999")**4 < limit, "density")
    check(limit*F(25*10**9, 4*R)**2 < F("2e-13"), "bootstrap")


if __name__ == "__main__":
    check(F("3.317")**2 > 11 and F("1.415")**2 > 2, "profile")
    check(mu*q/pi0 < F(".028") and F(".028")*25*10**9 < 8*10**8, "mass")
    row(False, 25_000_000, 5_200_000, F(".025"), F(".85"), F("6.5e-7"),
        F("1.2"), F("10.5"), 4_130_000, F("8.3e-19"))
    row(True, 1_000_000, 100_000, F(".035"), F(".90"), F("2e-5"),
        F(".5"), F("2.2"), 6600, F("1.33e-21"))
