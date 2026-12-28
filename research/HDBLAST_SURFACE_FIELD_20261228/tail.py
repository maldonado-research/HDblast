"""Cutoff and spectral checks for a real conformal spectator on a unit three-sphere.

Only the self-test needs NumPy and SciPy. See tail.md for interpolation semantics.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isfinite, isqrt, nextafter, sqrt
from operator import index

if not __debug__:
    raise SystemExit('Enable assertions')

_SCALE = 1 << 90


def _up(x):
    """Round a rational toward +infinity to a shared dyadic denominator."""
    return Q(-((-x.numerator * _SCALE)//x.denominator), _SCALE)


def _upper_float(x):
    try:
        f = float(x)
    except OverflowError:
        return float('inf')
    return nextafter(f, float('inf')) if f < x else f


def _hyperbolic(x):
    """Rational upper bounds for cosh(x), sinh(x) at nonnegative x."""
    assert x >= 0
    steps = 0
    while x > Q(1, 16):
        x /= 2
        steps += 1
    c = _up(1/(1-x*x/2))
    s = _up(x*c)
    for _ in range(steps):
        c, s = _up(2*c*c-1), _up(2*s*c)
    return c, s


@dataclass(frozen=True)
class Certificate:
    """Lower bound for V and upper derivative integrals of the clamped interpolant."""
    floor: Q
    l1: Q
    l2: Q
    tv2: Q
    square: Q
    mix: Q
    cube: Q

    def bound(self, N):
        """Upper bound on sum_{n>N} n^3 |beta_n|^2, rounded upward."""
        N = index(N)
        if N < 1:
            raise ValueError('Include at least the n=1 oscillator')
        m = N+1
        z = 1 + min(self.floor, Q(0))/m**2
        if z <= 0:
            raise ValueError('Increase the cutoff to guarantee positive tail frequencies')
        c = Q(isqrt((z.numerator*_SCALE**2)//z.denominator), _SCALE)
        if c == 0:
            raise ValueError('Insufficient lower bound on the frequency')
        M = self.l1/(4*(c*m)**2)
        if M > 400:
            return float('inf')
        C, S = _hyperbolic(M)
        # One integration by parts. The endpoints of V' vanish.
        b1 = C*(self.l2/(8*c**3) + 3*self.square/(16*c**5*m**2))
        b1 += S*self.square/(32*c**5*m**2)
        # Second integration by parts on the term containing (V'/(8 omega^3))'.
        b2 = C*(self.tv2/(16*c**4) + 5*self.mix/(16*c**6*m**2)
                + 9*self.cube/(32*c**8*m**4))
        b2 += S*(self.mix/(64*c**6*m**2) + 3*self.cube/(128*c**8*m**4)
                 + self.square/(32*c**5*m))
        return _upper_float(min(b1*b1/(2*N**2), b2*b2/(4*N**4)))


def tail_certificate(V):
    """Use the exact clamped cubic Hermite data of a scalar SciPy PPoly.

    The endpoint conventions are part of the model. Do not pass a switched
    potential with a finite step at either endpoint or at an interior knot.
    """
    assert V.c.shape == (4, len(V.x)-1) and len(V.x) >= 2
    # The supplied shapes may be Hermite splines built from numerical traces.
    # Check continuity and clamping to floating tolerances before rebuilding.
    for j in (0, 1):
        y = V(V.x, j)
        scale = max(1., max(abs(y)))
        assert all(isfinite(x) for x in y)
        assert max(abs(y[0]), abs(y[-1])) <= 1.e-11*scale
    t = [Q(float(x)) for x in V.x]
    v = [Q(float(x)) for x in V.c[3]] + [Q(0)]
    d = [Q(float(x)) for x in V.c[2]] + [Q(0)]
    v[0] = d[0] = Q(0)
    floor = l1 = l2 = tv2 = square = mix = cube = previous = Q(0)
    for j in range(len(t)-1):
        h = t[j+1]-t[j]
        assert h > 0
        a, b = v[j], v[j+1]
        p, r = d[j], d[j+1]
        # Reject arbitrary local cubics if they disagree with the shared data.
        scale = max(1, abs(a), abs(b), abs(p*h), abs(r*h))
        A, B = Q(float(V.c[0, j]))*h**3, Q(float(V.c[1, j]))*h**2
        assert abs(A+B+p*h+a-b) <= scale/10**10
        assert abs(3*A+2*B+(p-r)*h) <= scale/10**10
        # Bernstein coefficients of V, V' and V'' on one cell.
        floor = min(floor, a, a+h*p/3, b-h*r/3, b)
        q = 3*(b-a)/h-p-r
        left, right = 2*(q-p)/h, 2*(r-q)/h
        peak = max(abs(p), abs(q), abs(r))
        w = h*(abs(p)+abs(q)+abs(r))/3
        l1 += _up(w)
        l2 += _up(h*(abs(left)+abs(right))/2)
        tv2 += _up(abs(left-previous)+abs(right-left))
        previous = right
        square += _up(w*peak)
        mix += _up(w*max(abs(left),abs(right)))
        cube += _up(w*peak**2)
    tv2 += _up(abs(previous))
    return Certificate(floor, l1, l2, tv2, square, mix, cube)


def tail_bound(V, N):
    """Bound uncomputed dimensionless energy before the 1/(2 pi^2 R^4) factor."""
    return tail_certificate(V).bound(N)


def thermal_pair(occupations):
    """Worst pairwise Planck mismatch and n for pairs (n,2n), starting at n=1."""
    values = [float(x) for x in occupations]
    assert len(values) >= 2 and all(x >= 0 and isfinite(x) for x in values)
    bounds = []
    for n in range(1, len(values)//2+1):
        a, b = values[n-1], values[2*n-1]
        t = a+b
        root = sqrt(4*t*t+8*t+1)
        x = 2*t/(1-2*t+root) if t < .5 else (2*t-1+root)/6
        bounds.append((abs(x-a), n))
    return max(bounds)


def check():
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicHermiteSpline
    zero = CubicHermiteSpline([0, 1], [0, 0], [0, 0])
    assert tail_bound(zero, 1) == 0
    # On [0,1] use 3t^2-2t^3 and on [1,2] its reflection.
    pulse = CubicHermiteSpline([0, 1, 2], [0, 1, 0], [0, 0, 0])
    cert = tail_certificate(pulse)
    assert cert.floor == 0 and cert.l1 == 2 and cert.tv2 == 36
    n = np.arange(1, 129)
    def rhs(t, y):
        return np.concatenate((y[len(n):], -(n*n+pulse(t))*y[:len(n)]))
    sol = solve_ivp(rhs, (0., 2.), np.r_[np.ones(len(n)), -1j*n],
                    method='DOP853', rtol=1.e-12, atol=1.e-14)
    assert sol.success
    u, v = np.split(sol.y[:, -1], 2)
    beta2 = abs((u-1j*v/n)/2)**2
    for N in (4, 8, 16, 32, 64):
        actual = sum((n**3 * beta2)[N:])
        assert 0 < actual < cert.bound(N)
        print('Cutoff, sampled remainder to 128, upper bound', N, actual, cert.bound(N))
    assert thermal_pair(1/np.expm1(.25*n))[0] < 1.e-14
    gap, first = thermal_pair([1., 1.])
    assert first == 1 and abs(gap-(sqrt(33)-3)/6) < 1.e-14
    print('Clamped cubic and spectral checks passed')


if __name__ == '__main__':
    check()
