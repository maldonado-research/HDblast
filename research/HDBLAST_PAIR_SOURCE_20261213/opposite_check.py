"""Independent quadrature and direct evolution checks for opposite.md."""

import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, roots_laguerre, loggamma
from scipy.integrate import solve_ivp

PI = np.pi
MU = .28611890789888017
Q = .303


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def reduced(beta, width, order):
    """Midpoint of the phase envelope by angular and exponential coordinates."""
    A = beta * width
    L = A * width
    x, w = roots_legendre(order)
    x = .5 * (1 + x[:, None])
    d = 1 - x * x
    w = w[:, None]  # Includes the reflected half of the interval.
    v, r = roots_laguerre(24)
    h = PI * MU**2 / beta / d
    energy = np.sqrt(MU**2 + beta * d * v / PI + A**2 * (1 + x)**2)
    energy += np.sqrt(MU**2 + beta * d * v / PI + A**2 * (1 - x)**2)
    energy *= .5
    ref = A * beta / (2 * PI) * d * np.exp(-h)
    lc = np.array([np.sum(w * ref), np.sum(w * r * ref * energy)])
    y0 = (MU**2 / beta / d) / (1 + np.sqrt(1 + MU**2 / (d * A**2)))
    counts = []
    for j in [1, 2]:
        y = y0 + v / (2 * j * PI)
        C = np.ones_like(y)
        for u in (L * (1 + x), L * (1 - x)):
            C *= np.expm1(-2 * PI * u) / np.expm1(-2 * PI * (u + y))
        measure = (A * beta / (2 * j * PI)) * (d + 2 * y / L + (y / L)**2)
        weight = measure * np.exp(-2 * PI * j * y0) * w * r * C**j
        counts.append([np.sum(weight), np.sum(weight * A * (1 + y / L))])
    return np.array([lc, *counts])


def direct(beta, width, order):
    """Finite momentum box with ordinary cylindrical coordinates."""
    A = beta * width
    v, w = roots_legendre(order)
    k = .505 * A * (1 + v[:, None])
    z = MU**2 + 40 * beta / PI * (1 + v)
    ap, am = A + k, A - k
    wp, wm = np.sqrt(ap**2 + z), np.sqrt(am**2 + z)
    H = PI * width * (z / (wp + ap) + np.where(am > 0, z / (wm + am), wm - am))
    u, d = width * (A + .5 * (wp - wm)), width * (A - .5 * (wp - wm))
    f = np.exp(-H) * np.expm1(-2 * PI * u) * np.expm1(-2 * PI * d)
    f /= np.expm1(-2 * PI * width * wp) * np.expm1(-2 * PI * width * wm)
    fl = np.exp(-PI * z / (beta * np.where(k < A, 1 - (k / A)**2, 1e-200)))
    weight = w[:, None] * w * (.505 * A * 40 * beta / PI)
    return np.array([[np.sum(weight * prob), np.sum(weight * prob * .5 * (wp + wm))]
                     for prob in (fl, f, f**2)])


def quadrature(beta, width):
    a = reduced(beta, width, 80)
    lc, one, two = b = reduced(beta, width, 160)
    c = direct(beta, width, 240)
    err1, err2 = np.max(abs(a / b - 1)), np.max(abs(c / b - 1))
    need(max(err1, err2) < 1e-9, (beta, width, err1, err2))
    return dict(beta=beta, T=width, local=(2 * Q**2 / PI**2 * lc).tolist(),
                singleRatio=(one / lc).tolist(), blocking=(two / lc).tolist(),
                centerRatio=((one - two) / lc).tolist(),
                change=float(err1), directDifference=float(err2))


def spinor(beta, width, offset, ell):
    """Check the connection phase at short widths with the same pulse separation ratio."""
    A = width * beta
    L = A * width
    D = 80 * width
    k = offset * A
    m = np.hypot(MU, ell)
    wp, wm = np.hypot(m, k + A), np.hypot(m, k - A)
    u, v = L + width * (wp - wm) / 2, L - width * (wp - wm) / 2
    y = width * (wp + wm) / 2 - L
    f = np.exp(-2 * PI * y) * np.expm1(-2 * PI * u) * np.expm1(-2 * PI * v)
    f /= np.expm1(-2 * PI * width * wp) * np.expm1(-2 * PI * width * wm)
    theta = (loggamma(1j * width * wp) - loggamma(-1j * width * wp)
             + loggamma(1 - 1j * y) + loggamma(-1j * (2 * L + y))
             - loggamma(-1j * v) - loggamma(1 + 1j * u)).imag
    ideal = 4 * f * (1 - f) * np.sin(theta + D * wp)**2
    angle = .5 * np.arctan2(m, k - A)
    start = np.array([np.cos(angle), np.sin(angle)], dtype=complex)
    finish = np.array([-start[1], start[0]])

    def rhs(t, s):
        p = k + A * (np.tanh((t + D / 2) / width) - np.tanh((t - D / 2) / width) - 1)
        return -1j * np.array([p * s[0] + m * s[1], m * s[0] - p * s[1]])

    end = D / 2 + 20 * width
    computed = []
    for tol in (3e-11, 3e-13):
        sol = solve_ivp(rhs, (-end, end), start, method="DOP853", rtol=tol, atol=tol * .01)
        need(sol.success, "ODE")
        computed.append(float(abs(finish @ sol.y[:, -1])**2))
    need(abs(ideal - computed[-1]) < 1e-10 and abs(computed[-1] - computed[0]) < 1e-8, "phase")
    return dict(beta=beta, T=width, kOverA=offset, ell=ell,
                ideal=float(ideal), numerical=computed, relativeToMean=float(ideal / (2*f*(1-f))))


def survey():
    return dict(quadrature=[quadrature(b, t) for b in (.01, .02, .0319, .045, .1)
                            for t in (1000, 4000, 10000)],
                spinor=[spinor(*args) for args in [(.045, 6, -.1, .1), (.045, 6, .1, .1),
                                                  (.045, 12, -.15, .03), (.1, 9, .3, .02)]])


if __name__ == "__main__":
    results = survey()
    reference = json.loads(Path(__file__).with_name("opposite.json").read_text())
    for section in results:
        for a, b in zip(results[section], reference[section], strict=True):
            for name in a:
                if name in ("change", "directDifference"):
                    continue
                need(np.allclose(a[name], b[name], atol=2e-11 if section == "spinor" else 0,
                                 rtol=1e-8), (section, name))
    print("Verified 15 momentum integrals and four coherent spinor tests.")
