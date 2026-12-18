"""Finite-volume check of two identical donors coupled to a cubic lattice.

Run python3 -I -B finite.py > replay.csv with NumPy and SciPy installed.
All three axes have antiperiodic boundary conditions. N is even.
"""
import csv
import os
import sys

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

J = .08
DELTA = 1/8
B = 6*J
G2 = B*DELTA
SECTORS = ('odd', 'even', 'separate')
GRIDS = (4, 6, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192)


def angles(n):
    """Half the antiperiodic grid, with conjugate partners implicit."""
    assert n % 2 == 0 and n >= 4
    k = np.pi*(2*np.arange(n//2)+1)/n
    return 2*np.sin(k/2)**2  # 1 - cos(k), stable near zero


def form_factor(v, sector):
    """Fourier intensity of a normalized conversion vector."""
    if sector == 'odd':
        return v
    if sector == 'even':
        return 2-v
    assert sector == 'separate'
    return np.ones_like(v)


def moments(n, sector, energy, third=False):
    """Average w/(epsilon-E)^p over a finite grid for p=1,2 and optionally 3."""
    assert energy <= 0
    x = angles(n)
    weight = form_factor(x, sector)
    first, second, last = 0., 0., 0.
    for start in range(0, n//2, 64):
        sl = slice(start, start+64)
        # epsilon-E = 2J [cosh(u) - cos(k_z)].
        d = x[sl, None]+x[None, :]-energy/(2*J)
        sh = np.sqrt(d*(2+d))
        t = np.tanh(n*np.arcsinh(np.sqrt(d/2)))
        # Finite antiperiodic sum and its negative derivative in cosh(u).
        h1 = t/sh
        h2 = ((1+d)*h1-(n/2)*(1-t*t))/(sh*sh)
        w = weight[sl, None]
        first += np.sum(w*h1)
        second += np.sum(w*h2)
        if third:
            h3 = (3*(1+d)*h2-(1+n*n/2*(1-t*t))*h1)/(2*sh*sh)
            last += np.sum(w*h3)
    count = (n//2)**2
    pair = first/(2*J*count), second/((2*J)**2*count)
    return (*pair, last/((2*J)**3*count)) if third else pair


def direct_fourier(n, sector, energy):
    """Uncompressed sum over all n^3 momenta, used only for small grids."""
    k = np.pi*(2*np.arange(n)+1)/n
    v = 1-np.cos(k)
    gaps = 2*J*(v[:, None, None]+v[None, :, None]+v[None, None, :])-energy
    w = form_factor(v, sector)[:, None, None]
    return np.mean(w/gaps), np.mean(w/gaps**2), np.mean(w/gaps**3)


def solve_level(n, sector, previous=None):
    """Lower pole and donor spectral weight in one symmetry sector."""
    def residual(e):
        return e-DELTA+G2*moments(n, sector, e)[0]

    if sector == 'odd':
        energy = 0.
    elif n >= 256 and previous is not None:
        # One Newton step from the preceding grid. Fall back to bracketing.
        i1, i2 = moments(n, sector, previous)
        energy = previous-(previous-DELTA+G2*i1)/(1+G2*i2)
        if energy >= 0 or abs(residual(energy)) > 1.e-14:
            energy = brentq(residual, -1., 0., xtol=1.e-15)
    else:
        energy = brentq(residual, -1., 0., xtol=1.e-15)
    i1, i2, i3 = moments(n, sector, energy, third=True)
    defect = energy-DELTA+G2*i1
    z = 1/(1+G2*i2)
    assert abs(defect) < 3.e-14 and 0 < z < 1
    if n <= 32:
        brute = direct_fourier(n, sector, energy)
        np.testing.assert_allclose([i1, i2, i3], brute, rtol=1.e-13)
    dZ_ddelta = -2*G2*z**3*i3
    dZ_dg2 = -z*z*i2-i1*dZ_ddelta
    if n <= 16:
        # One-sided differences remain on the bound side in the odd sector.
        def shifted(delta, g2):
            def f(e):
                return e-delta+g2*moments(n, sector, e)[0]
            e = brentq(f, -1., 0., xtol=1.e-15)
            return np.array([e, 1/(1+g2*moments(n, sector, e)[1])])

        for d, a, expected in [(-1, 0, [-z, -dZ_ddelta]),
                               (0, 1, [-z*i1, dZ_dg2])]:
            h = 1.e-7
            y1 = shifted(DELTA+d*h, G2+a*h)
            y2 = shifted(DELTA+2*d*h, G2+2*a*h)
            slope = (4*y1-y2-3*np.array([energy, z]))/(2*h)
            np.testing.assert_allclose(slope, expected, rtol=3.e-7, atol=1.e-8)
    return energy, z, defect, dZ_ddelta, dZ_dg2


def dense_checks(n, rows):
    """Independent real-space matrices with the wrap-around hopping reversed."""
    assert n <= 8
    K = np.eye(n**3)*B
    lattice = np.arange(n**3).reshape((n,)*3)
    for axis in range(3):
        a = lattice.swapaxes(0, axis)
        K[a[:-1], a[1:]] = K[a[1:], a[:-1]] = -J
        K[a[-1], a[0]] = K[a[0], a[-1]] = J
    for count in (1, 2):
        H = np.zeros((n**3+count, n**3+count))
        H[count:, count:] = K
        for i in range(count):
            H[i, i] = DELTA
            pos = count+lattice[i, 0, 0]
            H[pos, i] = H[i, pos] = np.sqrt(G2)
        val, vec = eigh(H, subset_by_index=(0, count))
        assert val[count] > 0
        sectors = ('even', 'odd') if count == 2 else ('separate',)
        for column, sector in enumerate(sectors):
            energy, z = rows[sector][:2]
            donor = vec[:count, column]
            expected = np.array([1.]) if count == 1 else np.array(
                [1., 1. if sector == 'even' else -1.])/np.sqrt(2)
            assert abs(val[column]-energy) < 1.e-13
            assert abs((donor@expected)**2-z) < 1.e-12
            assert abs(donor@donor-z) < 1.e-12


def main():
    if not __debug__:
        raise RuntimeError('Do not disable the numerical checks')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('N sector energy Z Z_squared dE_ddelta dE_dg2 residual W_N dZ_ddelta dZ_dg2'.split())
    prior = {}
    history = []
    for n in GRIDS:
        rows = {s: solve_level(n, s, prior.get(s)) for s in SECTORS}
        if n <= 8:
            dense_checks(n, rows)
        # Isotropy gives <(1-cos k_x)/epsilon^2> = <1/epsilon>/B.
        green, second = moments(n, 'separate', 0.)
        W = B*green
        check = -2*DELTA*rows['odd'][1]**3*second
        assert abs(rows['odd'][3]/check-1) < 1.e-12
        assert abs(rows['odd'][1]-1/(1+DELTA*W/B)) < 1.e-13
        for sector, (e, z, defect, dz, dg) in rows.items():
            writer.writerow([n, sector, e, z, z*z, z, (e-DELTA)*z/G2, defect, W, dz, dg])
            prior[sector] = e
        history.append((n, W))
        sys.stdout.flush()

    # No infinite-lattice constant enters the solve or extrapolation.
    # Eliminate the leading 1/N correction and then the 1/N^3 correction.
    first = [2*history[i][1]-history[i-1][1] for i in (-3, -2, -1)]
    second = [(8*b-a)/7 for a, b in zip(first[:-1], first[1:])]
    limit = second[-1]
    z = 1/(1+DELTA*limit/B)
    print('W estimates after first extrapolation', *first, file=sys.stderr)
    print('W estimates after second extrapolation', *second, file=sys.stderr)
    print('Odd extrapolated Z and Z squared', z, z*z, file=sys.stderr)
    assert abs(second[-1]-second[-2]) < 1.e-11


if __name__ == '__main__':
    main()
