"""Transverse modes at the Cloud 8 electric zero, with an optional short-wave pump."""
from pathlib import Path
import json
from math import pi, sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_laguerre

ROOT = Path(__file__).resolve().parent


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def snapshot(i, order=6, root=ROOT):
    state = json.loads((root / f'zero{i}.json').read_text())
    A, y, count = np.load(root / f'birth{i}.npy', allow_pickle=False).T[:, :, None]
    nodes, weights = roots_laguerre(order)
    mass = state['mu']
    a = state['alpha']
    hz = state['rate']
    w = count * weights
    transverse = y * nodes / pi
    longitudinal = (state['potential'] - A) ** 2
    energy2 = (mass * a)**2 + longitudinal + transverse
    u = transverse / energy2
    z = longitudinal / energy2
    dW = w / (a*a*np.sqrt(energy2))
    W = dW.sum()
    check(np.all((z + u < 1) & (z > 0) & (u > 0) & (dW > 0)), 'physical weights')
    measure_z = dW * z
    np.testing.assert_allclose([w.sum(), (w*np.sqrt(energy2)).sum(), W],
                               [2*state['pairs'], state['D'], state['mass_trace']/(mass*mass*a**4)],
                               rtol=1e-10, atol=0)

    def iz(r):
        return (measure_z / (1 + r*u)**1.5).sum()

    def growth2(r):
        return iz(r) - W/(1+r)

    def slope(r):
        return W - 1.5*(1+r)**2 * (measure_z*u / (1 + r*u)**2.5).sum()

    edge = 12000.
    check(slope(0) > 0 > slope(edge) and (edge+5)*u.max() < 4, 'derivative')
    rmax = brentq(slope, 0, edge)
    peak2 = growth2(rmax)
    check(peak2 > iz(edge) > 0, 'tail')
    growth = sqrt(peak2)
    k = growth*sqrt(rmax)
    check(0.9998*sqrt(W) < growth < sqrt(W), 'upper envelope')
    rf = brentq(lambda r: r*growth2(r)-.005**2, 1., rmax)
    check(np.isclose(sqrt(growth2(rf)), growth, rtol=1e-5, atol=0), 'fixed k')

    # Two polarizations at the same physical k in both examples.
    wave = .005
    pump = abs(state['B'] * state['u'])/hz
    bare = wave * (pump-wave)
    lower, upper = bare-W, (bare+sqrt(bare**2 + 4*W*wave**2))/2
    check(0 < lower < upper and sqrt(lower) > 1250*sqrt(W), 'helicity interval')

    def matrix(rate2):
        r = wave**2/rate2
        h = np.sqrt(1 + r*u)
        iy = (dW*u/(h*(h+1))).sum()
        return np.array([[rate2 + wave**2 + W - (1+r)*iy, 1j*wave*pump],
                         [-1j*wave*pump, rate2 + wave**2 + W - (1+r)*iz(r)]])

    def smallest(rate2):
        return np.linalg.eigvalsh(matrix(rate2))[0]

    check(smallest(lower) < 0 < smallest(upper), 'eigenvalue bracket')
    root2 = brentq(smallest, lower, upper, xtol=1e-17)
    return np.array([W, rmax, growth, k, 1/growth, 2*pi*50e-6/(k*hz),
                     pump, sqrt(lower), sqrt(root2), sqrt(upper),
                     2*pi*50e-6/(wave*hz), state['a']*hz*wave])


if __name__ == '__main__':
    for i, reference in enumerate(((5.5301162e-9, 5288.44, .00007435068, .005406905),
                                   (5.4359365e-9, 5377.40, .00007371509, .005405581))):
        main = snapshot(i)
        np.testing.assert_allclose(main[:4], reference, rtol=1e-6, atol=0)
        np.testing.assert_allclose(main, snapshot(i, 12), rtol=1e-9, atol=0)
        print('Pulse', i, 'beam (W, r, growth, k, e-fold time, wavelength)', main[:6])
        print('Pump (g, lower, growth, upper, wavelength, harmonic)', main[6:])
