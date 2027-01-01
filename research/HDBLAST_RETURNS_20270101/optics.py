"""Repeated specular returns in the planar limit, first order in emission."""
from math import inf
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'HDBLAST_RESERVOIR_20270101'))
from feedback import START, TAU, BAND, run, loss


def unit(order):
    u, w = roots_legendre(order)
    return (1 + u) / 2, w / 2


def derivative(u):
    """Differentiate an interpolant on the given nodes."""
    d = u[:, None] - u
    np.fill_diagonal(d, 1.)
    p = np.prod(d, axis=1)
    matrix = p[:, None] / p / d
    np.fill_diagonal(matrix, 0.)
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    return matrix


class Wall:
    def __init__(self, method, steps):
        track = []
        _, status, err, out = run(TAU, tight=True, method=method, track=track)
        assert status == 'slow' and err < 1.e-9
        self.end = out['cut'][0]
        self.path = track[-1]
        t = np.linspace(START, self.end, steps + 1)
        N, H = self.path(t)[:2]
        self.Na = N[0]
        self.ra = self.path(START)[6]
        x = np.exp(N - N[0])
        F = np.sqrt(1 + H**2) / (H * x**2)
        # Subtract a constant before integrating to resolve short chords.
        self.base = F[-1]
        self.F = CubicSpline(x, F - self.base)
        self.eta = self.F.antiderivative()
        self.Zc = 1 / x[-1]
        self.chic = np.arcsinh(H[-1])
        # Conformal speed v=1/(x^2 F). Check signs of its eta derivatives.
        grid = np.linspace(1., x[-1], 8*steps+1)
        G, G1, G2 = self.F(grid)+self.base, self.F(grid, 1), self.F(grid, 2)
        p = -2/grid - G1/G
        assert np.all(p < 0)
        assert np.all(p*p + 2/grid**2 - G2/G + (G1/G)**2 - p*G1/G > 0)

    def emission(self, order):
        u, w = unit(order)
        span = self.end - START
        N, _, _, _, _, _, r, _ = self.path(START + span*u)
        Z = np.exp(self.Na - N)
        flux = np.array([[loss(1., band, density) for density in r] for band in (inf, BAND)])
        return Z, flux * span * w / (self.ra * Z**4)

    def bounce(self, Ze, span, n):
        """Find n successive chords ending at Z=Ze-span. Last axis indexes contacts."""
        h = np.broadcast_to(span[..., None] / n, span.shape + (n,))
        for i in range(8):
            Z = np.concatenate([Ze[..., None], Ze[..., None] - h.cumsum(axis=-1)], axis=-1)
            x = 1 / Z
            F = self.F(x) + self.base
            chi = np.arctanh(Z**2 / F)
            dx = np.diff(x)
            avg = self.base + np.diff(self.eta(x)) / dx
            short = dx < 1.e-4
            if np.any(short):
                mid = x[..., :-1][short] + dx[short]/2
                avg[short] = (F[..., :-1][short] + F[..., 1:][short]
                              + 4*(self.base + self.F(mid))) / 6
            theta = np.arctanh(Z[..., :-1] * Z[..., 1:] / avg)
            d = chi[..., :-1] - theta
            b = theta - chi[..., 1:]
            if n == 1:
                break
            defect = b[..., :-1] - d[..., 1:]
            if np.max(np.abs(defect)) < 1.e-13:
                break
            # At low density F is nearly constant and the chord rapidity
            # nearly Z_i Z_{i+1}/F. Precondition with the second difference.
            correction = np.zeros_like(h)
            correction[..., 1:] = (defect * F[..., 1:-1] / Z[..., 1:-1]).cumsum(axis=-1)
            h = h + correction - np.mean(correction, axis=-1, keepdims=True)
        else:
            raise ArithmeticError((n, np.max(np.abs(defect))))
        assert np.all(b > 0) and np.all(d + 1.e-13 > b)
        return d[..., 0], b, chi[..., 1:], Z[..., 1:]


def moments(wall, nt, nu, count):
    Z, flux = wall.emission(nt)
    emission = flux.sum(axis=1)
    flux = flux / emission[:, None]
    u, w = unit(nu)
    # Add the cut to the interpolation grid.
    du = derivative(np.append(u, 1.))[:-1]
    span = (Z[:, None] - wall.Zc) * np.append(u, 1.)
    Ze = np.broadcast_to(Z[:, None], span.shape)
    rows = []
    for j in range(1, count + 1):
        a, all_b, all_chi, _ = wall.bounce(Ze, span, j)
        b, chi = all_b[..., -1], all_chi[..., -1]
        cone = -np.expm1(1.5 * np.log1p(-np.tanh(a)**2))
        df = (cone @ du.T) * w
        assert df.min() > 0
        np.testing.assert_allclose(df.sum(axis=-1), cone[:, -1], rtol=1.e-6)
        if j > 1:
            assert np.all(cone[:, -1] < last)
        last = cone[:, -1]
        a, b, chi = (v[:, :-1] for v in (a, b, chi))
        D = np.cosh(b) / np.cosh(a)
        P = np.sinh(b) / np.cosh(a)
        A = D * np.cosh(chi)
        W = P * np.sinh(chi)
        rem = chi - wall.chic
        lower = np.maximum(rem - 2*b, 0.) / np.cosh(a)
        upper = rem * b**-1 * P
        K = np.cosh(chi-b)
        lo = np.maximum(0., K - np.cosh(wall.chic+b)) / np.cosh(a)
        hi = (K - np.cosh(np.maximum(wall.chic-b, 0.))) / np.cosh(a)
        m = np.array([df, df*D, df*P, df*A, df*W, df*lower, df*upper, df*lo, df*hi])
        rows.append(flux @ m.sum(axis=-1).T)
    return emission, np.array(rows)


def trial(method, steps, nt, nu, count):
    wall = Wall(method, steps)
    E, rows = moments(wall, nt, nu, count)
    print(method, steps, nt, nu, count, 'emitted', E)
    print('first share, energy, incident pressure', rows[0, :, :3])
    for n in (8, 32, 64, 128):
        if n > count:
            continue
        stress = 2*rows[:n, :, 2].sum(axis=0)[:, None] + rows[n-1, :, 5:7]
        work = 2*rows[:n, :, 4].sum(axis=0)[:, None] + rows[n-1, :, 7:9]
        assert np.all(stress[:, 0] <= stress[:, 1]) and np.all(work[:, 0] <= work[:, 1])
        print(n, 'mirror pressure and H-weighted pressure intervals', np.column_stack([stress, work]))
    for S in (0., .5):
        vals = (rows * (S**np.arange(count))[:, None, None]).sum(axis=0)
        print('S', S, 'absorbed', (1-S)*vals[:, 1], 'stress', (1+S)*vals[:, 2],
              'mass source reduction', (1-S)*vals[:, 3]+(1+S)*vals[:, 4])
    return E, rows


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    np.set_printoptions(precision=11)
    E1, first = trial('LSODA', 2048, 20, 12, 64)
    E2, second = trial('Radau', 4096, 28, 16, 128)
    np.testing.assert_allclose(E1, E2, rtol=5.e-7)
    np.testing.assert_allclose(first[:, :, :5], second[:64, :, :5], rtol=1.e-6)
