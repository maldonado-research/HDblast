"""Initial rate of change of the two bound charge coefficients."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

spec = spec_from_file_location("gauss", Path(__file__).with_name("gauss.py"))
g = module_from_spec(spec)
spec.loader.exec_module(g)
kappa = 0.303**2 / (2 * np.pi**3)


def full(n, m):
    sites, w = g.sites(n, m)
    U = g.fields(sites)
    E = g.apply(np.array([0.45, 0.32, 0.0, 0.0]), U)
    rate = g.M * kappa * np.exp(-np.pi * g.M**2 / g.norm(E))
    return g.SIGMA * g.K * ((w * rate) @ g.project(U, E)[:, 2:])


def integrated(n):
    t, weight = np.polynomial.legendre.leggauss(n)
    t = (t[:, None] + 1) / 2
    p = np.sqrt(11) * t**5
    v = 0.45 * np.sqrt(2 * t)
    chi = 2 * np.pi * (np.arange(n) + 0.25) / n
    s = 0.32 * p + v * np.cos(chi)
    F = np.hypot(s, v * np.sin(chi))
    L = np.array([np.sqrt(13 / 11) * (12 * t - 11), np.sqrt(15 / 11) * (66 - 156 * t + 91 * t * t)])
    integrand = p * s * np.exp(-np.pi * g.M**2 / F)
    return g.SIGMA * g.M * kappa * np.sqrt([24, 52]) * ((L * integrand).mean(axis=2) @ (weight / 2))


if __name__ == "__main__":
    small = full(8, 2)
    medium = full(12, 4)
    large = full(32, 24)
    a, b = integrated(128), integrated(256)
    for label, row in zip(
        ["8x2x2", "12x4x4", "32x24x24", "128x128", "256x256"], [small, medium, large, a, b]
    ):
        print(label, *[f"{v:.10g}" for v in row])
    g.check(np.max(abs(a / b - 1)) < 1e-6, "analytic phase average")
    g.check(np.max(abs(large / b - 1)) < 0.002, "phase convergence")
    g.check(small[1] < 0 and min(b) > 0, "under-resolution control")
