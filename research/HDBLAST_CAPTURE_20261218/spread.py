"""Static coupling spread for two detuned donors in a common cubic channel.

Run python3 -I -B spread.py to verify the accompanying CSV.
Use --write to regenerate spread.csv. Requires NumPy and SciPy.
"""
import csv
from fractions import Fraction
from math import fsum, hypot, log1p, pi, sin, sqrt
import os
from pathlib import Path
import sys

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ellipe, ellipkm1, erfcx, i0e, roots_legendre

A, D, H = .48, .125, .00125
WIDTHS = (1.e-4, 1.e-3, 1.e-2)
HEAD = ('r q_min q_max q_second two_pole_fraction odd even incoherent '
        'odd_deep odd_shallow even_deep even_shallow').split()


def gauss(n, left, right):
    nodes, weights = roots_legendre(n)
    return left+(right-left)*(.5*nodes+.5), .5*(right-left)*weights


class Transform:
    """W(-a x^2) and its x derivative, with three analytic large-t terms."""
    def __init__(self, n):
        u, weights = gauss(n, 0., 1.)
        t = (u/(1-u))**2
        jac = 2*u/(1-u)**3
        self.c = (3/(2*pi))**1.5
        s = 1/(1+t)
        tail = self.c*s**1.5*(1+s*(21/8+s*897/128))
        self.t = t
        self.residual = weights*jac*(i0e(t/3)**3-tail)

    def __call__(self, x):
        assert x >= 0.
        # H_p = integral exp(-x^2 t) (1+t)^(-p) dt, starting at p=3/2.
        b = sqrt(pi)*erfcx(x)
        v, dv = 2-2*x*b, 4*x-2*(1+2*x*x)*b
        w, dw = v, dv
        for p, c in ((1.5, 21/8), (2.5, 897/128)):
            v, dv = (1-x*x*v)/p, -(2*x*v+x*x*dv)/p
            w += c*v
            dw += c*dv
        rest = self.residual*np.exp(-x*x*self.t)
        return self.c*w+rest.sum(), self.c*dw-2*x*(self.t@rest)


def angular_zero():
    """Independent W check by integrating the square-lattice Green function."""
    def integrand(u):
        k = pi*u*u
        # xi-1 computed without cancellation close to zero momentum.
        v = sin(k/2)**2
        return (6*u/pi)*ellipkm1(v*(2+v)/(1+v)**2)/(1+v)
    result, err = quad(integrand, 0., 1., epsabs=1.e-13, epsrel=1.e-13, limit=300)
    assert err < 2.e-12
    return result


class Poles:
    """The two roots in q at fixed x. Branch 0 is the deeper level."""
    def __init__(self, n):
        self.W = Transform(n)
        self.offset, jac, z, mean, _, _ = self.level(0., 1)
        self.scale = jac*mean/(2*A)
        assert z == 0 and self.level(0., 0)[0] < -D*max(WIDTHS)
        assert 0 < self.offset < D*min(WIDTHS)

    def level(self, x, branch):
        """Return q-d, dq/dx, Z, averaged form factor, odd and even weights."""
        w, dw = self.W(x)
        e = D+A*x*x
        plus, minus = (2+x*x)*w-1, 1-x*x*w
        dp = (2+x*x)*dw+2*x*w
        dm = -x*x*dw-2*x*w
        v = .5*e*(plus+minus)+hypot(.5*e*(plus-minus), H*sqrt(plus*minus))
        if branch == 0:
            q = (e*e-H*H)/v
            delta = q-D
            ratio = -H/(e-q*minus)
            even = 1/(1+ratio*ratio)
            odd = ratio*ratio*even
            vec = np.array([1., ratio])
        else:
            q = v/(plus*minus)
            ratio = H/(q*plus-e)
            odd = 1/(1+ratio*ratio)
            even = ratio*ratio*odd
            vec = np.array([ratio, 1.])
            # Avoid subtracting two numbers of order d near the second onset.
            delta = ((A+D*w)*x*x+H*ratio)/minus
        err = (e-q*np.array([plus, minus]))*vec + H*vec[::-1]
        assert max(abs(err)) < 1.e-13 and abs(q-D-delta) < 1.e-13
        mean = plus*even+minus*odd
        slope = 2*A*x-q*(dp*even+dm*odd)
        jac = slope/mean
        z = 2*A*x/slope
        assert jac > 0 and 0 <= z < 1
        return delta, jac, z, mean, odd, even

    def inverse(self, delta, branch):
        """Invert a monotone branch in x for a prescribed q-d."""
        return brentq(lambda x: self.level(x, branch)[0]-delta,
                      0., .55, xtol=1.e-17, rtol=1.e-15)

    def integrate(self, r, branch, order):
        """Return branch mass and odd/even survival contributions."""
        edge = r*D
        lo = -edge if branch == 0 else self.offset
        if edge <= lo:
            return np.zeros(3)
        samples = []
        # The shallow interval starts at x=0. Geometrically spaced panels
        # track the rapid onset of Z while preserving the full Jacobian.
        high = self.inverse(edge, branch)
        panels = [self.inverse(lo, 0)] if branch == 0 else [0.]
        if branch == 1:
            mark = self.scale
            while mark < high:
                panels.append(mark)
                mark *= 2
        panels.append(high)
        for left, right in zip(panels, panels[1:]):
            nodes, weights = gauss(order, left, right)
            for x, wt in zip(nodes, weights):
                _, jac, z, _, odd, even = self.level(x, branch)
                coeff = wt*jac
                samples.append((coeff, coeff*z*z*odd, coeff*z*z*even))
        return np.array([fsum(v) for v in zip(*samples)])/(2*edge)


class Direct:
    """Check in q using angular integrals and eigenvalues of the donor matrix."""
    def __init__(self, n):
        self.u, self.wt = gauss(n, 0., 1.)
        self.w0 = angular_zero()
        b = 2*self.w0-1
        v = (b-1)*D
        self.offset = 2*H**2/(v+hypot(v, 2*H*sqrt(b)))

    def W(self, x):
        if x == 0:
            return self.w0, -3*sqrt(6)/(2*pi)
        # Geometric k panels resolve xi-1 = 3 x^2 / 2 + sin(k/2)^2.
        edges = [0., x]
        while 2*edges[-1] < pi:
            edges.append(2*edges[-1])
        edges.append(pi)
        width = np.diff(edges)[:, None]
        k = np.array(edges[:-1])[:, None]+width*self.u
        wt = width*self.wt
        v = 1.5*x*x+np.sin(k/2)**2
        den = v*(2+v)
        w = 3/pi**2*np.sum(wt*ellipkm1(den/(1+v)**2)/(1+v))
        dw = -9*x/pi**2*np.sum(wt*ellipe(1/(1+v)**2)/den)
        return w, dw

    def probability(self, delta, branch):
        q = D+delta

        def eig(x, detail=False):
            w, dw = self.W(x)
            t = q*((1+x*x)*w-1)
            rho = hypot(t, H)
            # Rationalize rho-t so the shallow pole is resolved near x=0.
            fm = -delta+x*x*(A+q*w)
            if not detail:
                if branch == 0:
                    return fm-2*t-H**2/(rho+t)
                return fm+H**2/(rho+t)
            psmall = H**2/(2*rho*(rho+t))
            odd = psmall if branch == 0 else 1-psmall
            fp_prime = 2*A*x-q*(2*x*w+(2+x*x)*dw)
            fm_prime = 2*A*x+q*(2*x*w+x*x*dw)
            z = 2*A*x/((1-odd)*fp_prime+odd*fm_prime)
            assert 0 < z < 1 and 0 < odd < 1
            return z*z*odd, z*z*(1-odd)

        x = brentq(eig, 0., .55, xtol=1.e-17, rtol=1.e-15)
        return eig(x, True)

    def integrate(self, r, branch, order):
        edge = r*D
        if branch == 0:
            nodes, weights = gauss(order, -edge, edge)
        else:
            # Use a log grid in the excess coupling above the transition.
            size = 1.e-9
            length = log1p((edge-self.offset)/size)
            u, weights = gauss(4*order, 0., length)
            nodes = self.offset+size*np.expm1(u)
            weights *= size*np.exp(u)
        samples = []
        for delta, wt in zip(nodes, weights):
            odd, even = self.probability(delta, branch)
            samples.append((wt, wt*odd, wt*even))
        return np.array([fsum(v) for v in zip(*samples)])/(2*edge)


def calculate(poles, order):
    rows = []
    defect = 0.
    for r in WIDTHS:
        deep = poles.integrate(r, 0, order)
        shallow = poles.integrate(r, 1, order)
        fraction = .5-poles.offset/(2*r*D)
        defect = max(defect, abs(deep[0]-1), abs(shallow[0]-fraction))
        odd, even = deep[1:]+shallow[1:]
        assert 0 < fraction < 1 and 0 < odd < 1 and 0 < even < 1
        rows.append([r, D*(1-r), D*(1+r), D+poles.offset, fraction, odd, even,
                     (odd+even)/2, deep[1], shallow[1], deep[2], shallow[2]])
    return np.array(rows), defect


def fraction_check(rows):
    """Rational sign checks conditional on the Watson bounds in threshold.md."""
    brackets = [('0.01595832523', '0.01595832525'),
                ('0.45159583252', '0.45159583253'),
                ('0.49515958325', '0.49515958326')]
    d, h = Fraction(1, 8), Fraction(1, 800)
    for row, (lo, hi) in zip(rows, brackets):
        edge = d*Fraction(str(float(row[0])))
        assert float(lo) < row[4] < float(hi)
        for f, bound, sign in [(lo, '1.516386059146', 1), (hi, '1.516386059152', -1)]:
            b = 2*Fraction(bound)-1
            gap = edge*(1-2*Fraction(f))
            assert gap > 0
            assert sign*(gap*((b-1)*d+b*gap)-h*h) > 0


def compute():
    poles, direct = Poles(192), Direct(32)
    print('W(0), q_second, x scale', direct.w0, D+direct.offset, poles.scale)
    errors = [np.abs(np.array(poles.W(x))-direct.W(x))
              for x in (0., 1.e-7, 1.e-5, 1.e-3, .01, .05, .3, .32)]
    print('Maximum W and derivative differences', *np.max(errors, axis=0))
    assert np.max(errors) < 1.e-11
    assert 1.516386059146 < direct.w0 < 1.516386059152
    # The center has only the deep pole.
    central = direct.probability(0., 0)
    x = poles.inverse(0., 0)
    _, _, z, _, odd, even = poles.level(x, 0)
    np.testing.assert_allclose(central, z*z*np.array([odd, even]), rtol=0, atol=1.e-12)
    print('At q=d, energy, odd, even, mixture', -A*x*x, *central, sum(central)/2)
    final, mass = calculate(direct, 24)
    assert mass < 1.e-12
    fraction_check(final)
    print('Method, inner order, outer order, mass error, shift from saved grid')
    for n, order in [(32, 4), (64, 8), (96, 10), (144, 16), (192, 24)]:
        rows, mass = calculate(Poles(n), order)
        shift = np.max(abs(rows-final))
        print('Bessel', n, order, mass, shift)
        assert mass < 1.e-9 and shift < (1.e-8 if n == 32 else 5.e-11)
    for n, order in [(16, 12), (32, 24), (48, 36)]:
        rows, mass = calculate(Direct(n), order)
        shift = np.max(abs(rows-final))
        print('Angular', n, order, mass, shift)
        assert mass < 1.e-12 and shift < 2.e-12
    return final


def main():
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    if sys.argv[1:] not in ([], ['--write']):
        raise SystemExit('Run without arguments to check or with --write to regenerate')
    rows = compute()
    output = Path(__file__).with_suffix('.csv')
    if sys.argv[1:] == ['--write']:
        with output.open('w', newline='') as f:
            table = csv.writer(f, lineterminator='\n')
            table.writerow(HEAD)
            table.writerows(rows)
    with output.open(newline='') as f:
        table = csv.reader(f)
        assert next(table) == HEAD
        saved = np.array(list(table), dtype=float)
    np.testing.assert_allclose(rows, saved, rtol=0., atol=2.e-12)
    print('r, two-pole fraction, odd, even, incoherent')
    for row in rows:
        print(row[0], *row[4:8])
    print('All spread checks passed')


if __name__ == '__main__':
    main()
