"""Independent numerical audit of junction.md. Requires NumPy and SciPy.

Run python3 -IB force_bound.py with prices.csv beside this file.
For a different file location, append the path to prices.csv.
This integrates the physical angular kernel directly. Only certificate.py
provides rigorous upper bounds.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre, zeta

SIGMA = 0.10278215185262488
Q = 0.024014565043684
L = Q + 0.03957850769 / 2
J0 = 4484
H = 13e-6


def ratio(x):
    return 1 - np.expm1(x) * np.log(-np.expm1(-x)) / x


def rule(n):
    nodes, weights = roots_legendre(n)
    return (nodes + 1) / 2, weights / 2


def integrate(w, m, xmax, nx, nv):
    # The positive part ends at xmax in frequency. Flatten both endpoints.
    t, weight = rule(nx)
    x = xmax[:, None] * np.sin(np.pi * t / 2)**2
    dx = xmax[:, None] * (np.pi / 2) * np.sin(np.pi * t) * weight
    measure = dx * x**4 / (np.expm1(x) * 24 * zeta(5))
    z = w[:, None] * ratio(x) - .82 - m[:, None]
    slope = 18 - m[:, None]
    dmax = np.clip(z / slope, 0, 1)
    vmax = np.sqrt(dmax * (2 - dmax))
    angular = np.zeros_like(z)
    # Evaluate the full kernel on the physical domain, including the cutoff.
    for a, da in zip(*rule(nv)):
        v = a * vmax
        deficit = v**2 / (1 + np.sqrt(1 - v**2))
        angular += 3 * v**2 * vmax * da * np.maximum(z - slope * deficit, 0)
    return np.sum(measure * angular, axis=1)


def main(path):
    w, m = np.loadtxt(path, delimiter=",", unpack=True)
    assert len(w) == 512 and np.all((0 < w) & (w < 1) & (0 <= m) & (m < 1))
    assert 8 * zeta(5) * 16000 / (3 * np.pi**2) < J0
    y = np.arange(len(w)) * L / len(w)
    q = np.minimum(y, Q)
    s = SIGMA - q
    p = s - 2 * (y - q)
    e = 1.8
    core = np.hypot(1, e)
    b = core - 2 * e * s
    k = e / core + 6 * p + 4 * s
    # Radial Einstein component from junction_check.md.
    force = (3 * b * k / e + 3 * (b**2 - 1) / e**2 - 6) / 6
    capacity = np.sqrt(1 - y / SIGMA)**5
    assert np.all(np.diff(force) < 0)
    xmax = np.array([brentq(lambda x: ratio(x) - c, 1e-10, 4)
                     for c in (.82 + m) / w])
    previous = None
    for nx, nv in [(48, 12), (96, 24)]:
        values = capacity * integrate(w, m, xmax, nx, nv) + m * force / J0
        print(nx, nv, "max", values.max(), "index", values.argmax(),
              "least slack", H - values.max())
        assert values.max() < H
        if previous is not None:
            delta = np.max(np.abs(values - previous))
            print("Largest absolute change", delta)
            assert delta < 1e-13
        previous = values
    lower = (L * w.mean() - Q) / H
    allowed = J0 * .145090593
    print("Scaled time lower bound and allowed time", lower, allowed)
    assert lower > allowed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("prices.csv"))
