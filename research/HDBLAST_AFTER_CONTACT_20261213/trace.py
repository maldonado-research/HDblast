"""Rational margins in trace.md for the frozen gravitational response."""
from fractions import Fraction as F


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def main():
    pi0, pi1 = F("3.141"), F("3.142")
    q = F(".303")
    lo, hi = F(".28611"), F(".28612")
    rate0, rate1 = 452540941, 452540942
    R, T = 10**6, 906000
    rootT, rootR = 952, 1000
    check(rootT**2 > T and rootR**2 == R, "root bounds")
    gamma0, gamma = F("7.9e-44"), F("8.1e-44")
    check(gamma0 < F("1.999e-25")*lo**2/rate1**2, "gravity lower")
    check(gamma > F("2.001e-25")*hi**2/rate0**2, "gravity upper")
    c = F(".00233")
    check(q*q/(4*pi0**2) < c, "mass weight")
    k = F("4.71e-10")
    check(k*rate0*F("4.699") > 1, "curvature frequency")
    check(2*lo > F(".56") and (4+4*hi**2/R**2)/(2*lo) + 1 < 9, "log kernel")
    check(F("2.7")**3 > 9 and F("2.7")**14 > R, "logarithms")
    check(2/hi > 2*F("2.72"), "positive finite part")
    check(3/lo < F("2.7")**3, "asinh upper")
    check(F(5,4)*hi**2 < F(".11"), "static tail")
    M = 1+F("2e-45")
    check(M*(1-8*gamma*c) > 1, "coercivity")
    check(2*k*k < (2*lo)**2/4 and (1-F(1,4))**-2 <= 1+4*F(1,4), "low frequency")
    check(1-4*gamma*c-4*gamma*c*k**2/(2*lo)**2 > F(".99"), "curvature derivative")
    check(gamma*c*(14+F(".11")/R**2) < F("3e-45"), "contact")
    check((2*R+1)**2 > 4*(R**2+hi**2), "radial frequency")
    p = F("3.5e-43")
    check(gamma**2*c**2*pi1*(2*R+1)/2 < p**2, "source")
    delta = F("1.1e-7")
    check(M*k*k*T**2 < delta*F("1.73") and F("1.73")**2 < 3, "restoring")
    check(1+M*rootT*p < F("1.0001"), "initial terms")
    check(max(1+M*rootT*p,M*rootT)/(1-delta) < 953, "solution")
    G = F("1.001")
    check(1+p+k*k*T*rootT*953/F("1.73") < G, "source norm")
    check(F(".11")*rootT/(R*rootR)+F(".887") < F(".9")
          and pi1/4 < F(".887")**2, "cosine tail")
    check(4*rootT+2 < 3811 and pi1/(4*lo) < 4, "cosine full")
    tail = gamma*c*(F(".11")*F("1.0001")/(R*rootR)+F(".9")*M**2*G)/(1-delta)
    check(tail < F("2e-46"), "acceleration tail")
    check((1+k*k*T*T/2)*F("2e-46") < F(".003")*gamma0, "response tail")
    classical = (F("3e-45")+3811*gamma*c*M*G+rootT*p)/(1-delta)
    check(classical < F("4e-40"), "classical difference")
    check(hi*F(".000046")/rate0 < F("3e-14"), "initial slope")
    check(k*T < F(".00043") and k*k*T*T/2+F("3e-14")*T/lo < F("1.99e-7"),
          "classical curvature progression")
    check(1+F("3e-14")*rootT/lo < 2, "curvature source")
    print("Frozen trace margins passed. Cutoff error coefficient below", float(tail))
    print("Classical comparison coefficient below", float(classical))


if __name__ == "__main__":
    main()
