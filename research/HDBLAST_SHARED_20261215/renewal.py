"""Independent drain hitting-time calculation. Run python3 -I -B renewal.py.

The only external dependency is NumPy. Arrays are indexed from count zero.
The formulas are exact in the stated model. Arithmetic here is floating point.
"""
from math import exp, pi, sin, sqrt

import numpy as np


def rates(f, s, r):
    """Success probabilities for the two geometric failure counts."""
    c = (1-f)*r*s
    spread = sqrt((r-s)**2 + 2*c*(2-r-s) + c*c)
    high = min(1., (r+s-c+spread)/2)
    low = f*r*s/high
    assert 0 < low <= high+2e-15 and high <= 1
    return low, high


def tails(f, s, N=1000):
    """Return Pr(m_N >= k), Pr(j_N >= k) for k=0,...,N at angle pi/64.

    j is the number of filled sinks. m counts the shared boson occupation.
    Products of waiting-time generating functions are truncated at degree N.
    """
    if not (0 <= f <= 1 and 0 <= s <= 1 and isinstance(N, int) and N >= 0):
        raise ValueError('Probabilities in [0,1] and an integer N>=0 required')
    boson = np.zeros(N+1)
    drain = np.zeros(N+1)
    boson[0] = drain[0] = 1.
    if f == 0 or N == 0:
        return boson, drain
    if s == 0:
        boson[1] = f*(1-(1-sin(pi/64)**2)**N)
        return boson, drain
    powers = np.arange(N)
    coeff = np.array([1.])
    for k in range(1, min(N, 4095)+1):
        r = sin(pi*sqrt(k)/64)**2
        lo, hi = rates(f, s, r)
        # coeff[n] = Pr(T_k = k+n), so the compulsory one-step delay
        # at every level is accounted for in the index, not the polynomial.
        size = N-k+1
        coeff = coeff[:size]
        for p in (lo, hi):
            poly = p*(1-p)**powers[:size]
            coeff = np.convolve(coeff, poly)[:size]
        drain[k] = coeff.sum()
        boson[k] = drain[k]+(1-s)*(coeff[-1]/s)
        if drain[k] == 0.:
            break
    return boson, drain


def marginal(f, s, N=1000):
    """Return the boson PMF and the filled-sink PMF in that order."""
    m, j = tails(f, s, N)
    return -np.diff(m, append=0.), -np.diff(j, append=0.)


def trap_moments(M, f, s):
    """Mean and variance of f*T_(M-1)/M^2 for angle pi/sqrt(M)."""
    k = np.arange(1, M, dtype=float)
    # Evaluate near the last level using pi*(1-sqrt(k/M)).
    r = np.sin(pi*((M-k)/M)/(1+np.sqrt(k/M)))**2
    mean = 1/r+1/s-1
    var = (1-r)/r**2+(1-s)/s**2
    return mean.sum()/M**2, (f*var+(1-f)*mean**2).sum()/float(M)**4


def main():
    N = 1000
    counts = np.arange(N+1)
    r = sin(pi/64)**2
    print('f s mean_m variance_m mean_j mean_lepton Pr(m=0)')
    previous = {}
    for f in (.5, 1.):
        earlier = None
        for s in (0., .001, .01, .1, 1.):
            m, j = tails(f, s, N)
            b, d = -np.diff(m, append=0.), -np.diff(j, append=0.)
            assert min(b.min(), d.min()) >= -1e-13
            assert np.all(m >= j) and np.all(j[:-1]+1e-13 >= m[1:])
            np.testing.assert_allclose([b.sum(), d.sum()], 1, rtol=0, atol=1e-13)
            one = tails(f, s, 1)
            np.testing.assert_allclose([x[1] for x in one], [f*r, f*r*s],
                                       rtol=0, atol=1e-14)
            if earlier is not None:
                assert np.all(m+1e-13 >= earlier)
            if s in previous:
                assert np.all(m+1e-13 >= previous[s])
            earlier = previous[s] = m
            mean, filled = b@counts, d@counts
            var = b@((counts-mean)**2)
            if f == 1 or s == 1:
                np.testing.assert_allclose(b[0], (1-f*r)**N, rtol=1e-12)
            print(f, s, *[f'{x:.12g}' for x in (mean, var, filled, mean-filled, b[0])])
    print('M scaled_mean scaled_variance at f=1/2, s=0.01')
    for M in (4096, 65536, 1048576):
        mu, var = trap_moments(M, .5, .01)
        print(M, f'{mu:.12g}', f'{var:.12g}')
    assert abs(mu-2/3) < .0002 and abs(var-8/45) < 2e-6


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
