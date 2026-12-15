"""Matched donor examples. Compare scalar formulas to the full five-state matrix."""
from fractions import Fraction as Q
from math import cos, pi, sin, sqrt
from random import Random

import numpy as np
from scipy.linalg import expm


def sinc(t):
    return sin(t)/t if t else 1.


def modes(ell):
    l2 = ell**2
    gap = sqrt(16+l2**2)
    z = (4+l2+gap)/2
    # Avoid subtracting nearly equal values in the low frequency.
    return sqrt(z), ell*sqrt(2/z), 8/(gap*(gap+l2)), (1+l2/gap)/2


def count(x, ell):
    a, b, p, q = modes(ell)
    return 2-2*(p*cos(a*x)+q*cos(b*x))**2-(p*a*sin(a*x)+q*b*sin(b*x))**2/2


def mean(x, ell):
    if not ell:
        return 1-sinc(2*x)
    a, b, p, q = modes(ell)
    ans = limit(1, 1, ell)
    for f, w in ((a, p), (b, q)):
        ans -= w*w*(1-f*f/4)*sinc(2*f*x)
    for s in (-1, 1):
        ans -= 2*p*q*(1-s*a*b/4)*sinc((a+s*b)*x)
    return ans


def limit(u, v, ell):
    if not ell:
        return 1.
    s, b, l2 = u*u+v*v, 2*u*v, ell*ell
    return 1+l2*(s+l2)*(2*b*b-l2*s)/(2*(l2*l2+4*b*b)*((u*u-v*v)**2+s*l2))


def matrix(u, v, ell):
    c = np.array([[u, v, 0], [v, u, ell]])
    return np.block([[np.zeros((2, 2)), c], [c.T, np.zeros((3, 3))]])


def direct(x, u, v, ell):
    h = matrix(u, v, ell)
    obs = np.diag([0., 2., 1., 1., 2.])
    final = expm(-1j*x*h)[:, 0]
    assert abs(np.vdot(final, h@final)) < 1e-10
    now = np.vdot(final, obs@final).real
    freq, vec = np.linalg.eigh(h)
    weights = vec[0, :, None]*vec[0, None, :]*(vec.T@obs@vec)
    diff = freq[:, None]-freq[None, :]
    avg = np.sum(weights*np.sinc(diff*x/pi))
    long = np.sum(weights[abs(diff) < 1.e-10])
    return now, avg, long


def short():
    # The two matrix powers are purely real after removing (-i)^j.
    for e in (0, 1, 2, 3):
        h = matrix(1, 1, e).astype(int)
        amps = [[Q(1), Q(0), Q(0), Q(0), Q(0)]]
        for j in range(1, 7):
            amps.append([a/j for a in h@np.array(amps[-1], dtype=object)])
        for k, expected in ((2, 2), (4, -Q(2, 3)), (6, Q(4-2*e*e, 45))):
            c = sum(n*(-1)**(k//2+j)*amps[j][i]*amps[k-j][i]
                    for i, n in enumerate((0, 2, 1, 1, 2)) for j in range(k+1))
            assert c == expected


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    short()
    random = Random(15012026)
    err = 0
    for e in (0., .02, .25, .5, .81, 1., 2., 2.2, 4., 6.):
        for x in (0., .1, pi, 3*pi/2, 20*pi, *(random.random()*20 for _ in range(5))):
            now, avg, long = direct(x, 1., 1., e)
            err = max(err, abs(now-count(x, e)), abs(avg-mean(x, e)),
                      abs(long-limit(1, 1, e)))
    for _ in range(100):
        u, v, e = (random.uniform(.1, 3) for _ in range(3))
        _, _, long = direct(2., u, v, e)
        err = max(err, abs(long-limit(u, v, e)))
        assert (long > 1) == (e**2 < 8*u*u*v*v/(u*u+v*v))
    assert err < 2e-11
    print('200 matrix comparisons, largest absolute error', err)
    assert limit(Q(1), Q(1), Q(1)) == Q(43, 34)
    for x in (pi, 1.5*pi, 20*pi):
        print('exposure, fraction, uniform mean', x, count(x, 1)/2, mean(x, 1)/2)
    # Check the joint limit for nearly equal donors with a distinct
    # diagonalization of the five-state matrix.
    x = 1.e5
    for d in (0., 1., 2., 6.):
        for tau in (0., .5, 1., 3., 6.):
            h = matrix(1+d/(2*x), 1-d/(2*x), tau/x)
            freq, vec = np.linalg.eigh(h)
            weights = vec[0, :, None]*vec[0, None, :]*(vec.T@np.diag([0., 2., 1., 1., 2.])@vec)
            avg = np.sum(weights*np.sinc((freq[:, None]-freq[None, :])*x/pi))/2
            slow = sqrt(d*d+tau*tau/2)
            target = .5+tau*tau/(16*slow**2)*(1-sinc(2*slow)) if slow else .5
            assert abs(avg-target) < 1.e-5
    lo, hi = pi, 1.5*pi
    for _ in range(55):
        mid = (lo+hi)/2
        if mid*cos(mid) < sin(mid):
            lo = mid
        else:
            hi = mid
    best = (5-cos(mid))/8
    assert .65215 < best < .65216
    print('Optimal scaled argument, limiting mean', mid, best)
    for tau in (.01, 1., 3*pi/(2*sqrt(2)), 5., 10.):
        x = 1.e6
        actual = mean(x, tau/x)/2
        target = (5-sinc(sqrt(2)*tau))/8
        assert abs(actual-target) < 1.e-6
        print('scaled duration, numerical, limit', tau, actual, target)


if __name__ == '__main__':
    main()
