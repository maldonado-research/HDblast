"""Direct time and two-daughter quadrature of the finite-window toy model.

Run with python3 -I -B window_verify.py. Requires NumPy and SciPy.
The cutoff and quadrature comparisons are numerical checks only.
"""
from functools import lru_cache
from math import expm1, log, pi, sqrt

import numpy as np
from scipy.special import roots_legendre

E = .5
Q = E*sqrt(.9996)
U = 2*expm1(.001/2)/(20*5.1e-7)


@lru_cache(maxsize=16)
def rule(order):
    x, weight = roots_legendre(order)
    return (x+1)/2, weight/2


def daughters(s, gap, order):
    """At fixed total energy integrate dk, with gap = s-Q kept separately."""
    x, weight = rule(order)
    # Use p=min(k,r) and log p on [gap/2,s/2] to resolve soft daughters.
    logratio = np.log(s/gap)[:, None]
    p = gap[:, None]/2 * np.exp(logratio*x)
    other = s[:, None]-p
    number = np.zeros_like(s)
    inverse = np.zeros_like(s)
    for k, r in ((p, other), (other, p)):
        pz = (Q*Q+r*r-k*k)/(2*Q)
        value = (r+pz)*p*logratio*weight
        number += np.sum(value, axis=1)
        inverse += np.sum(value*(1/k+1/r), axis=1)
    return number, inverse


def pulse(v, order):
    # Center the clock and exploit reflection about the pulse midpoint.
    # Twice the half-interval integral is a real cosine integral.
    x, w = rule(order)
    return np.cos(np.outer(v, x/2)) @ (w*np.cos(pi*x/2)**2)


def integrate(panels, outer, inner, clock):
    x, w = rule(outer)
    # z=U(s-Q). Integrate the initial logarithmic singularity on z=x^6,
    # then use uniform panels of length 2*pi in z.
    grid = 1+2*pi*(np.arange(panels)[:, None]+x)
    z = np.r_[x**6, grid.ravel()]
    weights = np.r_[6*w*x**5, 2*pi*np.tile(w, panels)]
    total = np.zeros(3)
    for start in range(0, len(z), 256):
        sl = slice(start, start+256)
        gap = z[sl]/U
        s = Q+gap
        # L(s-E) ds = amplitude^2 dz / (2*pi*mean(b^2)).
        a = pulse(z[sl]+U*(Q-E), clock)
        measure = weights[sl]*a*a/(2*pi*(3/8))
        num, inv = daughters(s, gap, inner)
        total += [measure@num, measure@(s*num), measure@inv]
    local, local_inv = daughters(np.array([E]), np.array([E-Q]), inner)
    assert abs(local[0]/(Q*(E+Q)/2)-1) < 2e-12
    exact = 2/Q*log((E+Q)/(E-Q))
    assert abs(local_inv[0]/local[0]/exact-1) < 2e-12
    n, energy, inverse = total
    return np.array([n/local[0], energy/n, inverse/n, inverse/n/exact])


def main():
    print('U, U(E-Q), local inverse moment', U, U*(E-Q), 2/Q*log((E+Q)/(E-Q)))
    print('panels   count/local   mean energy   mean inverse sum   inverse/local')
    previous = None
    for params in [(128, 14, 48, 190), (256, 18, 64, 300), (512, 24, 80, 540),
                   (1024, 30, 96, 980)]:
        result = integrate(*params)
        print(params[0], *[f'{v:.13g}' for v in result])
        if previous is not None:
            error = np.max(abs(result/previous-1))
            print('Maximum relative change', error)
        previous = result
    assert error < 1e-10
    reference = [.5159580508018, .5302354995901, 15.67467285029, .4253881325442]
    np.testing.assert_allclose(result, reference, rtol=1e-6, atol=0.)
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
