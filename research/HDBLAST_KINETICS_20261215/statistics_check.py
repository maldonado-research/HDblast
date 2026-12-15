"""Integrate weighted injection with quantum factors on a fixed background."""

from pathlib import Path
import runpy
import numpy as np
from scipy.special import roots_legendre
from scipy.interpolate import CubicSpline

sibling = Path(__file__).resolve().parent
v = runpy.run_path(str(sibling / "volterra_check.py"))
low, high = (1 - v["KAPPA"]) / 4, (1 + v["KAPPA"]) / 4
width = high - low
C, beta = v["C"], v["BETA"]


def optical_depth(nt, order):
    t = np.linspace(0.0, 0.01, nt + 1)
    births = v["BirthIntegral"](t, order)
    slope = t * 0
    for _ in range(30):
        depth = CubicSpline(t, slope).antiderivative()
        updated = v["rate"](t) * births.moments(depth)
        diff = abs(updated - slope).max()
        slope = updated
    assert diff < 1e-12
    return depth


def occup(n, k, depth, order, lepton=True):
    # k on the instantaneous band. There is a lower limit to birth time
    # for the hard edge. Cluster u near n to capture rapid soft-mode loss.
    x, w = roots_legendre(order)
    x = (x + 1) / 2
    win = np.minimum(n, np.log(np.exp(n) * high / k))
    assert win.min() > -2e-15
    win = np.maximum(win, 0)[:, None]
    u = n - win * x**4
    jac = win * 2 * x**3 * w
    eps = (depth(n) - depth(u)) / k[:, None]
    weight = jac * 4 * C * u / width * np.exp(-2 * u - eps)
    s = (k[:, None] * np.exp(-u) - low) / width
    assert s.min() > -1e-14 and s.max() < 1 + 1e-14
    occ = 40 * beta / (k * k)
    return (
        occ * np.sum(weight * 2 * s, axis=1) / 12
        if lepton
        else occ * np.sum(weight * 2 * (1 - s), axis=1) / 4
    )


def probe(n, depth, order, panels):
    # Split at s=1/2 and support-change k=high for either daughter.
    # Each half in log(p_soft), with p being the physical momentum in m units.
    x, w = roots_legendre(order)
    boundary = 0.5 - high * np.exp(-n)
    nodes = np.unique(
        np.r_[np.linspace(np.log(low), np.log(0.25), panels + 1), np.log(boundary)]
    )
    r = (x + 1) / 2
    p = np.exp(nodes[:-1, None] + np.diff(nodes)[:, None] * r)
    weight = (w * p * np.diff(nodes)[:, None] / (2 * width)).flatten()
    p = p.flatten()
    ell = np.r_[p, 0.5 - p]
    higgs = np.r_[0.5 - p, p]
    measure = np.tile(weight, 2) * 2 * (ell - low) / width
    f_l = occup(n, np.exp(n) * ell, depth, order)
    b = occup(n, np.exp(n) * higgs, depth, order, False)
    assert min(f_l) >= 0 and max(f_l) < 0.0262 and min(b) >= 0
    gain = (1 - f_l) * (1 + b)
    inverse = 1 / ell + 1 / higgs
    exact = 2 * np.log(high / low) / width
    assert abs(measure.sum() - 1) < 1e-11 and abs(measure @ inverse - exact) < 1e-9
    # All pairs have the same total energy, so the event and energy
    # ratios coincide. Use separate measures for the two observables.
    inv = measure * inverse / exact

    def summary(m):
        h = m @ b
        f = m @ f_l
        g = m @ (f_l * b)
        assert abs(m @ gain - (1 + h - f - g)) < 1e-11
        assert h > f
        return [m @ gain, 1 + h - f - g / 0.01, g / (h - f)]

    return np.array([*summary(measure), *summary(inv)])


def balance():
    # A separate equilibrium control with zero chemical potentials.
    # Dimensionless energies share a common temperature.
    for total in (0.1, 1.0, 5.0, 10.0, 20.0):
        for scalar in (total * 1e-4, total / 5, total * 0.9):
            parent = 1 / (1 + np.exp(total))
            lepton = 1 / (1 + np.exp(total - scalar))
            boson = 1 / np.expm1(scalar)
            direct = parent * (1 - lepton) * (1 + boson)
            reverse = (1 - parent) * lepton * boson
            assert abs(reverse / direct - 1) < 2e-14
    print("15 thermal detailed-balance checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    balance()
    t = 0.001
    prev = None
    for nt, order, panels in ((256, 40, 10), (512, 72, 20), (1024, 96, 32)):
        depth = optical_depth(nt, order)
        result = probe(t, depth, order, panels)
        if prev is not None:
            print("max abs change", abs(result - prev).max())
            np.testing.assert_allclose(result, prev, rtol=2e-7, atol=1e-14)
        prev = result
    print("Optical variable", depth(t))
    for label, values in zip(("ordinary", "inverse"), result.reshape(2, 3)):
        print(
            label,
            "forward, net at .01, zero correction at parent",
            *(f"{x:.12g}" for x in values),
        )
    print("Normalized inverse", result[3] / result[0], result[4] / result[1])
    assert 1.00252 < result[0] < 1.00628
    assert abs(result[0] - 1.003637485) < 1e-8
    assert abs(result[3] - 1.809057855) < 1e-8
    assert 4.48e-8 < result[2] < 4.50e-8 and 2.11e-8 < result[5] < 2.12e-8
    assert result[1] > 1.0024 and result[4] > 1.649
    assert result[3] / result[0] > 1.656 and result[4] / result[1] > 1.639
