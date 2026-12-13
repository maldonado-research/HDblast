"""Exact comparisons in the two-wave Dirac argument. See cone.md."""
from fractions import Fraction as F
from math import isqrt


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def lower_exp(x):
    check(0 < x < 2**20, "exponent")
    a = 1 - x / 2**20
    for _ in range(20):
        a = F((10**24 * a**2) // 1, 10**24)
    return a


def main():
    pi_lo, pi_hi = F("3.141"), F("3.142")
    mu, q = F(".28612"), F(".303")
    T, R, Kmin, Kmax = 906000, 4*10**9, 15*10**9, 25*10**9
    d, U, a = F(".002"), 140, F("9.1e-9")
    check(Kmin**2 > 13*R**2 + U**2 and Kmin < Kmax, "trimmed cylinder")
    check(mu*q/pi_lo < F(".028") and F(".028")*Kmax < 8*10**8, "mass work")
    check(2*a/pi_hi > F("5.79e-9"), "angular fraction")
    gamma = F(".999999")*R
    check(gamma**2 < R**2*(1-a*a), "longitudinal rms")
    check(F(".517")**2 > F(4,15), "fourth moment")
    b = mu**2+F(".517")*R**2*a**2
    width = (1-2*d)*gamma
    # 1-exp(-x) >= 1-2^(-17) once x>12 and exp(12)>2^17.
    check(pi_lo*T*U**2 > 12*width and F("2.7")**12 > 2**17, "transverse integral")
    G = (q**2*gamma*width**2/(2*pi_hi**3*F("2.72")*T)
         *lower_exp(pi_hi*T*b/width)*(1-F(1,2**17)))
    check(F("1.415")**2 > 2, "endpoint")
    err = q**2*U**2*(mu**2+(U+F("1.415")*a*R)**2)/(4*pi_lo**2*d)
    low, high = isqrt(G//1), isqrt(err//1)+1
    check(low > high, "positive amplitude margin")
    cost = 2*a/pi_hi*(low-high)**2
    work = F("5.01e-36")+F("1.98")*(2*F("3.17e-18")*R+F("5.65e-9")*R**2/2)
    limit = 118*10**9
    check(cost > 134*10**9 > limit and work < 90*10**9, "contradiction")
    check((limit-work)**2 > (8*10**4)**2*limit, "upper root")
    cap = F("2.001e-25")*limit/F(".9999")**4
    check(cap < F("2.37e-14") < F("2e-13"), "density")
    check(cap < F("3.4e-12")*F(".118")**2/2, "late kinetic ratio")
    print("Cone fraction, G, error", float(2*a/pi_hi), float(G), float(err))
    print("Particle lower, scalar work upper, total ceiling, density",
          float(cost), float(work), limit, float(cap))


if __name__ == "__main__":
    main()
