"""Fixed-density cube benchmarks and independent flux calculation."""
from fractions import Fraction as Q
from itertools import product

import numpy as np


def contrast(m, width):
    return Q(m, width)**3 - (1-Q(width, 3*m)+Q(1, 3*width*m))**3


def direct(m, width, f, common_b):
    # Enumerate all pairs of 3D donor and channel coordinates.
    q = np.array(list(product(range(m), repeat=3)))
    r = np.array(list(product(range(width), repeat=3)))
    spread = (q[:, None, :]-r[None, :, :]+width-1)
    spread = np.ravel_multi_index(spread.transpose(2, 0, 1), (m+width-1,)*3)
    fixed = np.broadcast_to(np.arange(width**3), spread.shape)
    k, p = (fixed, spread) if common_b else (spread, fixed)
    boson = np.bincount(k.ravel())*f/width**3
    fermion = np.bincount(p.ravel())*f/width**3
    assert abs(f*m**3-boson.sum()) < 1e-11
    assert abs(f*m**3-fermion.sum()) < 1e-11
    exact = ((boson@boson-fermion@fermion)/(f*m**3)-1)/3

    # Extract the linear coefficient in the rate along the initial tangent
    # by differencing the gain and inverse terms at opposite displacements.
    # The cubic terms cancel identically in the net flux.
    def flux(tau):
        a = f*(1-tau)
        b, c = tau*boson[k], tau*fermion[p]
        return (a*(1+b)*(1-c)-(1-a)*b*c).mean()/f
    closure = (flux(.125)-flux(-.125))/.5
    return exact, closure


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for m, width in ((2, 1), (3, 3), (4, 2), (6, 3), (7, 5), (8, 4), (12, 6)):
        gap = contrast(m, width)
        for sign in (1, -1):
            for f in (Q(1, 8), Q(1, 4), Q(1)):
                value = (sign*f*gap-1)/3
                got = direct(m, width, float(f), sign == 1)
                np.testing.assert_allclose(got, [float(value), 1.5*float(value)],
                                           atol=2e-12, rtol=0)
    gap = 8-Q(5, 6)**3
    assert 1/gap == Q(216, 1603)
    assert (gap/4-1)/3 == Q(739, 2592)
    assert (-gap/4-1)/3 == -Q(2467, 2592)
    print('42 cube comparisons passed. Limiting contrast and sign threshold', gap, 1/gap)
    for m in (2, 4, 8, 16, 32, 64, 128):
        d = contrast(m, m//2)
        print('m and coefficients per filled donor', m, float((d/4-1)/3), float((-d/4-1)/3))
