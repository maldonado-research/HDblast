"""Weak mass ramp. Differentiate spinors before taking any cutoff limit."""

from math import asinh, cos, hypot, pi, sin, sqrt
from cmath import exp as phase

import numpy as np
from scipy.integrate import quad, solve_ivp

MU = .28611890789888017
T = 1.7
V = -.07


def need(condition, what):
    if not condition:
        raise ArithmeticError(what)


def mode(r, instantaneous):
    """First derivative of a negative state, in the fixed Cartesian spinor basis."""
    w = hypot(MU, r)
    angle = .5 * np.arctan2(MU, r)
    pos = np.array([cos(angle), sin(angle)])
    neg = np.array([-sin(angle), cos(angle)])
    H = np.array([[r, MU], [MU, -r]])
    coeff = V * r / (4j * w**3)
    initial = np.concatenate([neg, (1 - instantaneous) * coeff * pos])

    def rhs(t, z):
        psi, response = z[:2], z[2:]
        return -1j * np.concatenate([H @ psi, H @ response + V * t * psi[::-1]])

    sol = solve_ivp(rhs, (0, T), initial, method="DOP853", rtol=3e-13, atol=3e-15)
    need(sol.success, sol.message)
    psi, response = sol.y[:2, -1], sol.y[2:, -1]
    # Differentiate the terminal eigenvector as well as the propagated state.
    a = pos @ response + V * T * r / (2 * w**2) * (neg @ psi)
    exact = coeff * (phase(1j * w * T) - instantaneous * phase(-1j * w * T))
    mass = 4 * (r / w) * ((neg @ psi).conjugate() * a).real
    target = instantaneous * V * r**2 * sin(2 * w * T) / w**4
    energy = 4 * w * abs(a)**2
    trig = 1 + instantaneous * (1 - 2 * cos(2 * w * T))
    expected = V**2 * r**2 * trig / (4 * w**5)
    return max(abs(a - exact), abs(mass - target), abs(energy - expected))


def integral(f, a, b):
    val, err = quad(f, a, b, epsabs=1e-12, epsrel=1e-12, limit=1024)
    need(err < 2e-10, err)
    return val


def primitive(k):
    x = k / hypot(k, MU)
    return asinh(k / MU) - x - x**3 / 3


def shell(n):
    """Compare radial integrals with the half-period endpoint estimates."""
    wa, wb = n * pi / T, (n + .5) * pi / T
    a, b = sqrt(wa**2 - MU**2), sqrt(wb**2 - MU**2)
    lower, upper = 2 * (a / wa)**3, 2 * (b / wb)**3
    change = 2 * T * integral(
        lambda r: (r / hypot(r, MU))**4 * sin(2 * T * hypot(r, MU)), a, b
    )
    need(lower - 1e-11 <= change <= upper + 1e-11, (n, change, lower, upper))
    return change


def check():
    errors = [mode(r, inst) for r in (0, .12, .6, 2, 19, 31) for inst in (0, 1)]
    need(max(errors) < 1e-11, errors)
    print("12 spinor tests, largest absolute discrepancy", max(errors))
    print("n   unscaled logarithmic primitive   derivative increment in scaled units")
    for n in (2, 8, 32, 128):
        w = n * pi / T
        k = sqrt(w**2 - MU**2)
        exact = primitive(k)
        raw = integral(lambda r: r**4 / hypot(r, MU)**5, 0, k)
        need(abs(raw - exact) < 1e-11, (n, raw, exact))
        # After subtracting the energy primitive, the residual tails converge.
        end = sqrt((2 * w)**2 - MU**2)
        residual = integral(
            lambda r: r**4 * cos(2 * T * hypot(r, MU)) / hypot(r, MU)**5, k, end
        )
        need(abs(residual) <= 1 / (T * w) and w >= 2 * MU, (n, residual))
        print(f"{n:<3d} {exact:18.10f} {shell(n):33.10f}")


if __name__ == "__main__":
    check()
