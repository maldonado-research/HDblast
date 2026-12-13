"""Rational checks for scattering.md. Also run the referenced shell enclosures."""
from fractions import Fraction as F
from math import factorial, isqrt


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exp_lower(v):
    """Lower bound exp(-v) via Bernoulli's inequality and downward squaring."""
    check(0 <= v < 2**20, "argument")
    y = 1 - v / 2**20
    scale = 10**30
    for _ in range(20):
        y = F((scale*y*y)//1, scale)
    return y


def root_lower(v):
    scale = 10**14
    return F(isqrt((scale**2*v)//1), scale)


T = 906000
q = F(".303")
mu = F(".28612")
delta = F(".003")
U = F(".3")
pi_lo, pi_hi = F("3.14"), F("3.142")
eps = F("2.001e-25")
alpha = F(".9999")
X0 = F("3.17e-18")


def shell():
    time, H, speed, E = map(F, [".002", ".03", ".168", ".0132"])
    cap, trace, residual = map(F, ["2e-13", "2e-10", "1e-12"])
    check(1-H*time > alpha, "radius")
    check(F("4.699")*alpha > F("4.69"), "radius lower")
    check(452540942*time/alpha < T, "conformal horizon")
    check(12/(F("4.699")*452540941) < F("5.65e-9"), "curl units")
    check(F("8e8")**2*eps*cap < (trace*alpha)**2, "trace")
    check((F("2e-60")+F(".01313")+H*time*trace)/(1-6*H*time) < E, "energy")
    check(2*E < speed**2 and speed*time < F(".0004"), "scalar")
    upper = -1/F("4.71")**2+2*E*(2+E)+2*residual+(1+E)*trace
    check(upper < F(".009") and F(".009")*time < F(".000045"), "contraction")
    lower = 1/F("4.69")**2 + 2*H**2 + (1+E)*(6*E+trace) + 2*residual
    check(F(".000046")+time*lower+2*E < H, "expansion-rate lower")
    check(3*H*speed+5201360000*cap < F(".02"), "scalar acceleration")
    check(H*speed < F(".006"), "H times speed")
    check(2*E*5201360000**2 < (F("1.87")*452540941)**2, "drive")
    check(F("1.87")+F(".102") < F("1.98"), "variation")
    check(F("1e-35") < X0**2 and F("5.01e-36")*eps < F("2e-60"), "seed")


def cylinder():
    check(F(".28611")*alpha > F(".28"), "mass lower")
    check(sum(F(50**j, factorial(j)) for j in range(110)) > 1+2*10**20/F(".28"),
          "inverse hyperbolic sine")
    check(2*mu**2 * q**2/(2*pi_lo**2) * 100**2 * 50 < 20**2, "mass coefficient")
    check(q**2/(2*pi_hi**3) > F(".00147") and pi_hi*mu**2 < F(".258"), "rate constants")
    check(sum(F(1, factorial(i)) for i in range(6))+F(7, 6*720) < F("2.72"), "Euler")
    check(20*(1-alpha) == F(".002"), "mass work")
    print("N, trial R, lower D, upper Q, upper density (rounded)")
    for N, rho, limit in [(3, ".029", "2e-25"), (12, ".033", "1.01e-24"),
                          (24, ".036", "2.4e-24"), (1024, ".063", "3.2e-22"),
                          (2900, ".079", "1.4e-21"), (20000, ".141", "3.1e-20")]:
        R = T*F(rho)
        s = R*(1-2*delta)
        G = F(".00147")*s**3/(F("2.72")*T)*exp_lower(F(".258")*T/s)
        G *= 1-1/sum((pi_lo*T*U**2/s)**j/factorial(j) for j in range(33))
        E = q**2*U**2*(mu**2+U**2)/(4*pi_lo**2*delta)
        lower = max(0, root_lower(G)-root_lower(E)-F("1e-14"))**2
        budget = F("5.01e-36") + F("1.98")*(2*X0*R + F("5.65e-9")*N/24*R**2)
        upper = (budget+F(".001"))/F(".999")
        density = eps*upper/alpha**4
        print(N, int(R), "%.9g %.9g %.9g" % (lower, upper, density))
        check(lower > upper and density < F(limit) < F("2e-13"), N)
        if N == 12:
            check(G > 6 and E < F(".0121"), "energy terms")
            check(lower > F("5.48") and upper < F("5.01"), "energy comparison")
            check(R == 29898 and 33*R < 10**6, "cutoff")
            check(density < F("1.45e-22")*F(".118")**2/2, "kinetic ratio")


if __name__ == "__main__":
    shell()
    cylinder()
