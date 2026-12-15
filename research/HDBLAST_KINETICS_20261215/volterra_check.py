"""Independent scalar Volterra check for a moving isotropic two-body source.

Run python3 -I -B volterra_check.py with NumPy and SciPy. Each birth contributes
its unscattered part with survival exp[-(Z(n)-Z(u))/k]. The angular law at each
birth makes k uniform, so the solver has no momentum mesh. The time iteration
and all reported convergence checks are numerical, not rigorous enclosures.
"""
from math import pi, sqrt

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
from scipy.optimize import brentq
from scipy.special import exp1, roots_legendre


BETA, G, XI = 1.4773856488888, 5.1e-7, 16*pi
C, END = .000663201231, .01
KAPPA = sqrt(.9996)
TC = (90*160*BETA/(106.75*24*pi**4))**.25


def rate(n):
    # q=20 exp(-3n/2), a=exp(n), V=C n^2.
    return XI*160*BETA/(16*pi*pi*G*20)*np.exp(.5*n)


def kernels(z, low, high, full=True):
    """Integrate exp(-z/k) against dk/k, dk and k dk on [low, high]."""
    assert np.min(z) >= -5e-16
    z = np.maximum(z, 0.)
    lo, hi = z/low, z/high
    # At zero use the finite limit of the E1 difference.
    positive = z > 0
    inv = exp1(np.where(positive, hi, 1.))-exp1(np.where(positive, lo, 1.))
    inv = np.where(positive, inv, np.log(high/low))
    assert np.min(inv) >= 0 and np.max(inv-np.log(high/low)) < 1e-12
    if not full:
        return inv
    # Two integrations by parts use the same E1 kernel.
    upper, lower = high*np.exp(-hi), low*np.exp(-lo)
    number = upper-lower-z*inv
    energy = (high*upper-low*lower-z*number)/2
    return inv, number, energy


def check_kernels():
    """Independent spot check only, using Gauss quadrature in log k."""
    x, w = roots_legendre(96)
    dz = np.array([0., 1e-16, 1e-6, 1e-4, .001, .02, .06])
    for birth in (0., END/2, END):
        low, high = np.exp(birth)*(1+KAPPA*np.array([-1, 1]))/4
        half = np.log(high/low)/2
        k = low*np.exp((x+1)*half)
        for j, expected in enumerate(kernels(dz, low, high)):
            direct = half*(np.exp(-dz[:, None]/k) @ (w*k**j))
            np.testing.assert_allclose(direct, expected, rtol=1e-12, atol=1e-14)


class BirthIntegral:
    """Evaluate the moving birth spectrum at a vector of times."""
    def __init__(self, times, order):
        x, w = roots_legendre(order)
        x = (x+1)/2
        # Cluster birth times near the observation time with u=n(1-x^4).
        self.t = times[:, None]
        self.u = self.t*(1-x**4)
        scale = np.exp(self.u)
        self.low = scale*((1-KAPPA)/4)
        self.high = scale*((1+KAPPA)/4)
        injection = 8*C*self.u/scale
        self.weight = 2*self.t*w*x**3*injection/(self.high-self.low)

    def moments(self, optical, full=False):
        z = optical(self.t)-optical(self.u)
        values = kernels(z, self.low, self.high, full)

        def integrate(moment):
            return np.sum(self.weight*moment, axis=1)

        return tuple(map(integrate, values)) if full else integrate(values)


def solve(steps, order):
    n = np.linspace(0., END, steps+1)
    k = rate(n)
    births = BirthIntegral(n, order)
    # Solve Z'=K R[Z] by fixed-point iteration on its spline-interpolated slope.
    slope = np.zeros_like(n)
    for iteration in range(1, 61):
        optical = CubicSpline(n, slope).antiderivative()
        update = k*births.moments(optical)
        if np.max(abs(update-slope)) < 2e-13:
            break
        slope = update
    else:
        raise AssertionError('Optical-depth iteration failed')
    R, N, U = births.moments(optical, full=True)
    # Check the equation between nodes with a finer birth integral.
    mid = (n[:-1]+n[1:])/2
    check = rate(mid)*BirthIntegral(mid, order+16).moments(optical)
    defect = np.max(abs(optical(mid, 1)-check))
    I = 8*C*(-np.expm1(-n)-n*np.exp(-n))
    B = C*n*n-U
    D = I-N
    assert np.all(R >= 0) and np.all(N >= 0) and np.all(U >= 0)
    assert np.min(np.diff(B)) >= -1e-22 and np.min(np.diff(D)) >= -1e-22
    assert np.min(U*R-N*N) >= -1e-27

    # Compute D and B a second way, integrating the removal fluxes.
    def flux(v):
        return CubicSpline(n, v).antiderivative()(n)

    errD = np.max(abs(flux(k*R*R)-D))
    errB = np.max(abs(flux(k*N*R)-B))
    print(f'{steps:4d} intervals, {order:2d} birth nodes, {iteration} updates, '
          f'midpoint residual {defect:.3g}, balance errors {errD:.3g}, {errB:.3g}')
    assert defect < 1e-6 and errD < 4e-17 and errB < 3e-18
    # Numerical per-particle growth rate for matching the thermal count alone.
    target = 95.5*1.2020569031595943*(TC*B[-1]**.25)**3 / (pi*pi*160*BETA/(8*pi*pi))
    def diff(growth):
        return simpson(k*R*R*np.exp(growth*(END-n)),x=n)-target
    needed = brentq(diff, 650, 700)
    assert abs(needed-670.63044) < .002
    print('Count-matching rate in Hubble units',needed)
    return np.array([I[-1], N[-1], U[-1], R[-1], D[-1], B[-1],
                     TC*B[-1]**.25, optical(END)]), (defect, errD, errB)


def main():
    check_kernels()
    previous = None
    for steps, order in ((128, 48), (256, 64), (512, 80), (1024, 96)):
        result, errors = solve(steps, order)
        if previous is not None:
            relative = np.max(abs(result[4:6]/previous[4:6]-1))
            assert relative < 2e-9
        previous = result
    assert relative < 1e-11
    assert errors[0] < 1e-10 and errors[1] < 5e-20 and errors[2] < 5e-21
    assert abs(result[4]-4.290928075e-8) < 1e-16
    assert abs(result[5]-5.812217403e-9) < 1e-17
    print('Final relative change in processed count and energy', relative)
    for label, value in zip(('I', 'N', 'U', 'R', 'D', 'B', 'aT', 'Z'), result, strict=True):
        print(label, f'{value:.13g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    main()
