"""Frozen passive feedback, exact budget checks and finite-mode examples.

Run with python3 -IB check.py (NumPy) or add --bounds (standard library).
"""
from fractions import Fraction as Q
from math import ceil, cos, pi, sin, sqrt

import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled")

C, D = 11 / (5 * sqrt(5)), 2 / (5 * sqrt(5))
TMIN = Q(".00016")
FIRST = pi / 80_000


def moment(a, theta=680_000, h=Q(".0005")):
    """Upper bound for thermal mean of 1/(a^2+v^2), any center."""
    return Q(5) / Q("11.5") * (h/a**2 + Q(22, 7)/(2*TMIN*theta*a))


def exact_checks():
    """Rational checks given the earlier thermal and pressure ceilings."""
    supply, ceiling = Q("1.264"), Q(".0002435")
    K = Q(".001265")
    assert moment(Q(5)) < K
    assert Q("30.25") - 750*supply*K > 0
    for length, lower in [
        (Q(".00000817"), Q(".0002437")),
        (Q(".00001"), Q(".0002969")),
        (Q("3.14159")/80_000, Q(".001147")),
    ]:
        ratio = Q("30.25")*length - supply*K*max(0, 750*length-25*TMIN)
        assert ratio > lower > ceiling
        print("Minimum delay", float(length), "requires B/J >", float(lower))

    assert Q(".968") < (Q("30.75")*Q(".032"))**2
    # The second line uses the narrower step bound for the hotter range.
    for theta, h, delay, rms, eta in [
        (680_000, Q(".0005"), Q("4e-10"), Q(".3181"), Q(".809")),
        (1_350_000, Q(".000192"), Q("2e-10"), Q(".22564"), Q(".9158")),
    ]:
        assert (Q("1.8") * theta * h)**3 * Q("1e-8") > 1
        assert Q("281.25")*moment(Q("17.5"), theta, h) < rms**2
        u = Q("30.75")*11_212_000*delay
        assert 0 < u < 1
        assert 1 - ((rms + u)/(1+rms*u))**2 > eta
        assert eta*supply > 1
        assert Q("30.25")*delay + 50*TMIN*K/eta < Q(".0000128")
        print("Temperature >=", theta, "delay <=", float(delay),
              "gives Y/W >", float(eta), "and B/Y < 0.0000128")


def modes(branch):
    scale = 1.8 * (1.1e-8)**(1/3)
    n = np.arange(2, ceil(22_560_000*scale)+2, dtype=float)
    omega = np.sqrt(n*n - 1)/scale
    keep = ((omega >= 680_000) & (omega <= 22_560_000)
            & ((omega // 80_000) % 2 == branch))
    n, omega = n[keep], omega[keep]
    assert n.size == (43_711, 43_878)[branch]
    p = (n*omega)**2 / np.expm1(omega/1_350_000)
    T = (branch+1) * float(TMIN)
    v = 2*T*(omega - (5_320_000 + 80_000*branch))
    H = 1/(1 + 1j*v)
    t = -D*(1+4*H)
    r = C*(1-.4*H) - .8*D*H
    assert np.max(abs(abs(t)**2 + abs(r)**2 - 1)) < 2e-15
    return omega, p/p.sum(), T, v, H, t, r


def evaluate(data, delay, rho, phi):
    """Fresh amplitude 1 at each carrier before weighting by its power."""
    omega, p, T, v, H, t, r = data
    incoming = sqrt(1-rho*rho)
    z = np.exp(1j*(phi - omega*delay))
    loop = rho*z*r
    x = incoming/(1-loop)
    gain = abs(t*x)**2
    unused = abs(incoming*z*r*x - rho)**2
    residual = np.max(abs(gain + unused - 1))
    assert residual < 1e-13
    Y = np.sum(p*gain)
    pole = .8*T*np.sum(p*abs(H*x)**2)/Y
    line = delay*np.sum(p*abs(r*x)**2)/Y
    check = 30.25*delay+(25*T-750*delay)*np.sum(p*gain/(25+v*v))/Y
    assert abs((pole+line)/check - 1) < 2e-13
    if delay == 0 and rho == C and phi == 0:
        assert np.max(abs(gain - (25+v*v)/(17.5**2+v*v))) < 4e-14

    # Sum 512 then 1024 encounters by repeated doubling without division.
    series = np.full_like(loop, incoming)
    power = loop
    errors = []
    for j in range(1, 11):
        series *= 1+power
        power = power*power
        if j >= 9:
            errors.append(np.max(abs(series/x - 1)))
    assert errors[0] < 6e-8 and errors[1] < 2e-14
    return Y, pole, line, residual, *errors


def envelope(data, delay, cells):
    """Upper for any common phase, even allowing a separate rho per mode."""
    omega, p, _, _, _, _, r = data
    z = r*np.exp(-1j*omega*delay)
    s = abs(r)
    k2 = (2*s/(1-s*s))**2
    half = pi/cells
    best = 0.
    for i in range(cells):
        phi = (2*i+1)*half - pi
        a = z.real*cos(phi) - z.imag*sin(phi)
        b = z.real*sin(phi) + z.imag*cos(phi)
        # Minimum absolute angle in a phase cell, clipped to pi/2.
        sine = np.where(a >= s*cos(half), 0.,
                        np.where(a <= -s*sin(half), 1.,
                                 (abs(b)*cos(half)-a*sin(half))/s))
        bound = 2/(1+np.sqrt(1+k2*sine*sine))
        best = max(best, np.sum(p*bound))
    return best


def examples():
    print("Branch, delay, rho, phi, Y/W, pole/Y, line/Y, "
          "energy error, 512-encounter error, 1024-encounter error")
    for i, branch in enumerate(("fast", "slow")):
        data = modes(i)
        # Reproducible trial settings. Upper bounds do not use these.
        for delay, rho, phi in [
            (0., C, 0.),
            (4e-10, C, 11_348_000*4e-10),
            (5e-9, .98, .03125),
            (1e-5, (.809984, .812165)[i], (2.919474, -2.576766)[i]),
            (FIRST, (.796569, .806380)[i], (1.57229, -1.571028)[i]),
        ]:
            out = evaluate(data, delay, rho, phi)
            print(branch, *("%.10g" % x for x in (delay, rho, phi, *out)))
        for delay, limit in ((3e-8, .565), (1e-5, .077), (FIRST, .105)):
            coarse, fine = [envelope(data, delay, count) for count in (64, 256)]
            assert fine < coarse and fine < limit
            print(branch, "delay %.9g phase envelopes %.9g %.9g" %
                  (delay, coarse, fine))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--bounds"]):
        raise SystemExit("Usage: python3 -IB check.py [--bounds]")
    exact_checks()
    if not sys.argv[1:]:
        import numpy as np
        examples()
