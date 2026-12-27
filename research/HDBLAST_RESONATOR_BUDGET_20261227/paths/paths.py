"""Inequality checks and a small lossless delay experiment. Standard library only."""

import cmath
from fractions import Fraction as F
from math import cos, exp, fsum, log, pi, sin, sqrt


def certificate():
    """Rational arithmetic using the source inequalities cited in paths.md."""
    m = 2**24
    t = F(".00032")
    d = F(".00001")
    # ln(2) < 0.694 by the degree-five lower polynomial for exp.
    term = polynomial = F(1)
    for j in range(1, 6):
        term *= F(".694") / j
        polynomial += term
    assert polynomial > 2
    lag = t * (1 + 12 * F(".694")) / m
    variance = F(5, 4) * t**2 / m

    jmax = F(".205")
    zmax = F("2.56")
    assert jmax + t * 4 < F(".207")
    assert 16 * jmax + jmax * zmax < 4
    j2 = 50 * F(22, 7)**2 * jmax + 32 * jmax * zmax + 4*zmax + 16*jmax**2
    assert j2 < 130
    p1 = F("4.1")
    assert 4 + t * 130 < p1
    assert 16 * F("3.84") + 4 * jmax < 63
    assert 4 + 2 * 5 < 210
    assert 16 + 63 + 2*(3*4*5 + 63*F(5, 4)) + 84*25 < 10**6
    g1 = p1 + (jmax + 2*t*4) * 210 + t*jmax*10**6
    assert p1 + 2*g1 < 232
    c1 = p1 + 232*F(".0071")
    assert c1 < 6
    yerr, eerr, cerr, berr = map(F, ("4.13e-8", "7.30e-10", "1.1e-9", "1.57e-14"))
    assert 232 * lag < yerr and p1 * lag < eerr
    assert c1 * lag < cerr and p1 * variance / 2 < berr
    assert (yerr + eerr)/(2*F(".13")) < F(".162e-6")
    print("Delay count per class", m)
    print("Upper bounds on angular L1, power, normal flux and inventory")
    print(*(float(x) for x in (yerr, eerr, cerr, berr)))
    print("Normalized TV bound in ppm", float((yerr + eerr)*10**6/F(".26")))

    # A = sqrt(4.24) and g = 3A/e - e/A for e = 1.8.
    alo, ahi, e = F("2.059"), F("2.060"), F("1.8")
    assert alo**2 < 1+e**2 < ahi**2
    assert F("2.5") < 3*alo/e - e/alo < 3*ahi/e - e/ahi < zmax
    bmin = F("1.32")
    assert alo - 2*e*(F(".203")+berr) > bmin
    assert F(".064") > berr and 16*(F(".203")+berr) - F("2.5") < 3
    k, q = F(".228"), F("2.73")
    assert F(".3")/bmin < k and 2*e/bmin < q
    assert F(".3")*(2*e)/bmin**2 < F(".62") and (2*e/bmin)**2 < 8
    assert 3*F(".207") + 6 < 7
    assert zmax**2/32 < F(".207") and zmax-8*(F(".203")+berr) > 0
    assert k*F(".207") < F(".05")

    vs = F(".62") * berr * F(".207") + k * (3*berr + cerr)
    assert vs < F("3e-10")
    assert F("1.49e-7") - vs - berr/3 > F("1.48e-7")
    assert F(".75") * F(".064") - F("1.4")*d - vs - F(5, 3)*berr > 0
    rate = (F(".62") * berr * 7 + k*(16*berr*F(".207") + 3*eerr + 4*cerr/d)
            + 8*berr*F(".207")*F(".05") + q*(eerr*F(".05") + F(".207")*vs))
    assert rate < F(".00011")
    assert F("1.801") + eerr + 2*rate < F("1.802")
    print("Bounds on work-store change and pressure-rate change",
          float(vs + berr/3), float(eerr + 2*rate))


def delays(m):
    """Conditional means of -log(u) in m equal cells for a small example."""
    def primitive(j):
        return (j/m)*(1-log(j/m)) if j else 0.0
    return [m*(primitive(j+1)-primitive(j)) for j in range(m)]


def field(s):
    return sqrt(2)*sin(pi*s)*cmath.exp(-73j*s) if 0 < s < 1 else 0j


def cumulative(s):
    z = max(0, min(s, 1))
    return z - sin(2*pi*z)/(2*pi)


def leakage(s):
    z = min(s, 1)
    osc = (cmath.exp(2j*pi*z)-exp(-z))/(1+2j*pi)
    return exp(z-s) * (1-exp(-z)-osc.real)


def experiment(m):
    ds = delays(m)
    assert min(ds) > 0 and abs(fsum(ds)/m - 1) < 1e-13
    # Two directions at each matched line. Each complex input is independent.
    for omega in (0.0, 0.25, 73.0, 1024.0):
        a, b = 2-3j, -1+0.5j
        for u in ds:
            phase = cmath.exp(1j*omega*u)
            c, d = phase*b, phase*a
            assert abs(abs(c)**2 + abs(d)**2 - abs(a)**2 - abs(b)**2) < 2e-14
    peak, residual = 0.0, 0.0
    for j in range(181):
        s = j / 20
        emitted = fsum(abs(field(s-u))**2 for u in ds)/m
        escaped = fsum(cumulative(s-u) for u in ds)/m
        stored = fsum(cumulative(s) - cumulative(s-u) for u in ds)/m
        peak = max(peak, abs(emitted - leakage(s)))
        residual = max(residual, abs(escaped + stored - cumulative(s)))
        assert stored >= -1e-14
    assert abs(escaped - 1) < 1e-12
    assert residual < 1e-13 and peak <= 2*pi*(1+log(m)/2)/m
    print("Small test, M, peak sampled current error, balance residual", m, peak, residual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    certificate()
    for size in (64, 256, 1024):
        experiment(size)
