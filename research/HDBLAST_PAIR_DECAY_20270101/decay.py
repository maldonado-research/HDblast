"""Tree-level pair decay into one half-space. All momenta in parent-mass units."""
import csv
from functools import lru_cache
from math import cos, cosh, fsum, inf, isclose, log, pi, sin, sinh, sqrt
from pathlib import Path
import sys

Z0 = pi**2/64
CASES = (0, 0.01, 0.1, 1, inf)


@lru_cache(None)
def gauss(n):
    """Gauss-Legendre nodes and weights on (0, 1)."""
    nodes = []
    for i in range(1, n+1):
        x = cos(pi*(i-0.25)/(n+0.5))
        for _ in range(12):
            p, q = 1., x
            for j in range(2, n+1):
                p, q = q, ((2*j-1)*x*q-(j-1)*p)/j
            d = n*(p-x*q)/(1-x*x)
            step = q/d
            if abs(step) < 2e-16:
                break
            x -= step
        else:
            raise ArithmeticError('root failed to converge')
        nodes.append(((1+x)/2, 1/((1-x*x)*d*d)))
    return nodes


def factor(x, h):
    if h == inf:
        return x*x  # h^2 times each spectral factor in this limit
    return 1. if h == 0 else x*x/(x*x+h*h)


def momentum_points(n):
    """Symmetrize over daughters and set x+y=sin(a), x-y=sin(b)."""
    for u, wu in gauss(n):
        a = u*pi/2
        for v, wv in gauss(n):
            b = v*a
            r, t = (a+b)/2, (a-b)/2
            x, y = sin(r)*cos(t), cos(r)*sin(t)
            e, f = (1+sin(a)*sin(b))/2, (cos(r)**2+sin(t)**2)/2
            w = (pi/2)*a*wu*wv*(cos(a)*cos(b))**2/2
            yield w, x, y, e, f, x/e, y/f


def angle_points(n):
    """Independent coordinates from the two emission angles a >= b."""
    for u, wu in gauss(n):
        a = u*pi/2
        t, nu = sin(a), cos(a)
        for v, wv in gauss(n):
            b = v*a
            s, mu = sin(b), cos(b)
            e, f = t/(s+t), s/(s+t)
            w = pi*a*wu*wv*(s*t)**2/(s+t)**3
            yield w, e*mu, f*nu, e, f, mu, nu


def moments(h, points):
    def samples():
        for weight, x, y, e, f, mu, nu in points:
            w = weight*factor(x, h)*factor(y, h)
            yield (w, w*(x+y), w*(e/mu+f/nu) if h else 0.,
                   w*(e*(1-mu)**2/(1+mu) + f*(1-nu)**2/(1+nu)))
    z, m, g, psi = map(fsum, zip(*samples()))
    return z, m/z, g/z if h else inf, psi/z


def endpoints(h, z, n):
    """Return the grazing coefficient and the finite normal integral C_h."""
    if h == 0:
        return 4/(35*z), inf
    a = fsum(w*((1-y*y)/2)**5*factor(y, h) for y, w in gauss(n))
    c = fsum(w*e**3*factor(e, h)*factor(1-e, h)/(1-e)
             for e, w in gauss(n))
    return 2*a/(z*(1 if h == inf else h*h)), c


def angular_integral(mu, s, h):
    """Return Z*rho/(2s) using (1-e)/e = s cosh(w), with s > 0."""
    def term(w):
        e = 1/(1+s*cosh(w))
        return e**4*factor(mu*e, h)*factor(e*s*sinh(w), h)
    # The discarded integral is below 4 exp(-80), for every case here.
    cap = 21 + int(log(1/s))
    return (fsum(v*term(w) for w, v in gauss(128)) +
            fsum(v*term(i+w) for i in range(1, cap) for w, v in gauss(16)))


def rho(mu, h, z):
    """Density per normal speed, with z from moments(h, ...)."""
    if mu == 1:
        return 0.
    s = sqrt((1-mu)*(1+mu))
    return 2*s*angular_integral(mu, s, h)/z


def check_density(h, z, a, c):
    # Integrate the single-particle density directly. Flatten the log at s=0.
    total = fsum(w*pi*u*sin(pi*u*u/2)*rho(cos(pi*u*u/2), h, z)
                 for u, w in gauss(128))
    mu = 1e-7
    grazing = rho(mu, h, z)/(a*(mu**2 if h else 1))
    # Two small s values cancel the unknown finite coefficient of s^2.
    def remainder(s):
        value = angular_integral(sqrt(1-s*s), s, h)
        leading = c if h else log(2/s)-11/6
        return (value-leading)/(s*s)
    s = min(0.0002, h*0.001) if h else 0.0002
    coeff = (remainder(s/4)-remainder(s))/log(4)
    expected = (5 if not h else -0.5 if h == inf else
                -factor(1, h)/(2*h*h))
    return total, grazing, coeff/expected


def main():
    fields = ('h', 'width_ratio', 'Z_scaled_at_inf', 'M', 'G', 'S',
              'grazing_coefficient', 'normal_integral_scaled_at_inf')
    rows = []
    for h in CASES:
        z, m, g, psi = moments(h, angle_points(192))
        a, c = endpoints(h, z, 192)
        # Cross-check a second domain and a lower quadrature order.
        for domain, n in ((momentum_points, 192), (angle_points, 96)):
            other = moments(h, domain(n))
            test = (*other, *endpoints(h, other[0], n))
            for p, q in zip(test, (z, m, g, psi, a, c)):
                assert isclose(p, q, rel_tol=1e-11), (h, p, q)
        if h == 0:
            assert isclose(z, Z0, rel_tol=1e-13)
            assert isclose(m*z, 4/45, rel_tol=1e-13)
        if h == inf:
            assert isclose(z, Z0/128, rel_tol=1e-13)
            assert isclose(m*z, 32/33075, rel_tol=1e-13)
            assert isclose(c, 1/42, rel_tol=1e-13)
        norm, grazing, normal_log = check_density(h, z, a, c)
        assert abs(norm-1) < 1e-11
        assert abs(grazing-1) < 1e-9
        assert abs(normal_log-1) < 2e-5
        width = 0 if h == inf else z/Z0
        rows.append([format(x, '.12g') for x in (h, width, z, m, g, psi, a, c)])
        print('h', h, 'M G S', *rows[-1][3:6], 'log coefficient ratio',
              format(normal_log, '.8f'))
    if sys.argv[1:]:
        with Path(sys.argv[1]).open('x', newline='') as file:
            csv.writer(file, lineterminator='\n').writerows([fields, *rows])
    else:
        with Path(__file__).with_suffix('.csv').open(newline='') as file:
            reader = csv.reader(file)
            assert next(reader) == list(fields)
            saved = list(reader)
            assert len(saved) == len(rows)
            for row, ref in zip(rows, saved):
                assert len(row) == len(ref)
                assert all(isclose(float(p), float(q), rel_tol=2e-11)
                           for p, q in zip(row, ref))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if len(sys.argv) > 2:
        raise SystemExit("usage: python3 -IB decay.py [new.csv]")
    main()
