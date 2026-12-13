"""Compare oscillator quadrature with the echo impedance and exact pulse work.

Run python -I -B spectrum.py with NumPy and SciPy. All times use the channel clock.
The tail estimates bound truncation analytically. Quadrature checks are numerical.
"""

from fractions import Fraction as F
from math import pi

import numpy as np
from scipy.special import roots_legendre


# Impedance z = 1. Each pair is (starting time, signed height) of a triangle.
D, d = 2, F(5, 8)
PULSES = (
    ((0, 1),),
    ((0, 1), (D, 1)),
    ((0, 1), (D, -1)),
    ((0, 1), (F(17, 8), F(-1, 2)), (F(15, 4), F(1, 4)), (F(51, 8), F(3, 4))),
)
REFLECTIONS = tuple(F(i, 1000) for i in (-800, -316, -300, 0, 300, 316, 800))
SIGMAS = (0.1, 1.3, 4., 0.4 + 1.7j)
PERIODS = 8192
T = 2*pi/D
OMEGA = PERIODS*T
MEAN = 2/pi


def work(pulses, r):
    """Integrate v P by exact piecewise linear interpolation of both factors."""
    stop = max(t for t, _ in pulses) + 2*d
    shifts = range(stop // D + 1)
    knots = sorted({q for t, _ in pulses for i in range(3) for k in shifts
                    if (q := t + i*d + k*D) <= stop})

    def velocity(s):
        return sum(a*max(0, 1-abs(s-t-d)/d) for t, a in pulses)

    def force(s):
        return velocity(s) + 2*sum((-r)**k * velocity(s-k*D) for k in shifts if k)

    values = [(s, velocity(s), force(s)) for s in knots]
    return sum((t-s)*(2*u*p + u*q + v*p + 2*v*q)/6
               for (s, u, p), (t, v, q) in zip(values, values[1:]))


def integrate(order):
    """Apply Gauss-Legendre separately on each half period of the density."""
    x, w = roots_legendre(order)
    offsets = T*np.r_[1+x, 3+x]/4
    weights = T*np.r_[w, w]/4
    omega = np.arange(PERIODS)[:, None]*T + offsets
    omega2 = omega**2
    # The density and quadrature weights repeat exactly, so sum periods first.
    kernels = [np.sum(p/(p*p+omega2), axis=0) for p in SIGMAS]
    # Triangle Fourier transform magnitude is d sinc^2(omega d / 2).
    envelope = 0.5*float(d)**2*np.sinc(omega*float(d)/(2*pi))**4
    spectra = []
    for pulses in PULSES:
        power = sum(float(a)**2 for _, a in pulses)
        for i, (t, a) in enumerate(pulses):
            for u, b in pulses[:i]:
                power = power + float(2*a*b)*np.cos(float(t-u)*omega)
        spectra.append(np.sum(envelope*power, axis=0))

    response, energy = [], []
    for r in map(float, REFLECTIONS):
        rho = MEAN*(1-r*r)/(1+2*r*np.cos(D*offsets)+r*r)
        response.append([np.dot(weights*rho, k) + MEAN*np.arctan(p/OMEGA)
                         for k, p in zip(kernels, SIGMAS)])
        energy.append([np.dot(weights*rho, k) for k in spectra])
    return np.asarray(response), np.asarray(energy)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    exact = [[work(pulses, r) for pulses in PULSES] for r in REFLECTIONS]
    base = exact[REFLECTIONS.index(0)]
    for r, row in zip(REFLECTIONS, exact):
        assert row[0] == 2*d/3
        assert row[1]/row[0] == 2-2*r and row[2]/row[0] == 2+2*r
        k = (1+abs(r))/(1-abs(r))
        assert all(e0/k <= e <= k*e0 for e, e0 in zip(row, base))

    refl = np.array(REFLECTIONS, dtype=float)[:, None]
    q = refl*np.exp(-D*np.array(SIGMAS))
    target = (1-q)/(1+q)
    coarse_z, coarse_e = integrate(48)
    fine_z, fine_e = integrate(96)
    # See mimic.md for bounds on the unintegrated high frequency tails.
    sigma = np.abs(SIGMAS)
    assert OMEGA > 2*max(sigma)
    z_tail = 4*MEAN*sigma/(3*T*(PERIODS-1)**3)
    rho_max = MEAN*(1+abs(refl))/(1-abs(refl))
    amplitudes = np.array([float(sum(abs(a) for _, a in p)) for p in PULSES])
    e_tail = 8*rho_max*amplitudes**2/(3*float(d)**2*OMEGA**3)

    for name, fine, coarse, reference, tail in (
            ("Impedance", fine_z, coarse_z, target, z_tail),
            ("Energy", fine_e, coarse_e, np.array(exact, dtype=float), e_tail)):
        error = abs(fine-reference)
        change = abs(fine-coarse)
        print(f"{name} ({fine.size} cases)  max absolute difference {error.max():.4g}"
              f"  max refinement change {change.max():.4g}  max tail bound {tail.max():.4g}")
        assert np.all(error <= tail + 1e-11)
        assert np.max(change) < 1e-10
    assert np.min(fine_z.real) > 0 and np.min(fine_e) > 0
    for r in (F(-3, 10), F(3, 10)):
        one, two = fine_e[REFLECTIONS.index(r), :2]
        print(f"R = {float(r):+.1f}  spectral two-pulse energy ratio {two/one:.9f}")


if __name__ == "__main__":
    main()
