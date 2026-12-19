"""Independent sum over S^3 harmonics in normal momentum. Requires SciPy and NumPy."""
from math import exp, floor, fsum, hypot, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

e = 1.8
f_star = .17837454171008
eps = .01


def quadrature(order, cut):
    # Distance from the minimum allowed normal momentum in each harmonic.
    t, w = roots_legendre(order)
    edges = (0.,.01,.1,1.,5.,15.,35.,cut)
    pairs = [(a+(b-a)*(1+t)/2, w*(b-a)/2) for a,b in zip(edges,edges[1:])]
    return tuple(np.concatenate(items) for items in zip(*pairs))


def trial(X, order, cut):
    nodes, weights = quadrature(order, cut)
    K0 = eps/(18*e**3*f_star*X)
    scale = K0/(pi**2/6)
    # Dropped points lie at x>=cut, where D(e X x) <= (1+e X)^3 x^3.
    poly = cut**4+4*cut**3+12*cut**2+24*cut+24
    omitted = scale*(1+e*X)**3*exp(-cut)*poly/(1-exp(-cut))
    assert omitted < 1e-16

    def integrals(eta, force=False):
        assert 0 <= eta <= 1
        # The unique n=1 mode is radial and integrated analytically.
        if eta == 0:
            return K0, 0.
        last = floor(hypot(1., e*X*eta*cut))
        power, deficit = [K0], []
        for first in range(2,last+1,512):
            n = np.arange(first,min(last+1,first+512),dtype=float)[:,None]
            a2 = (n*n-1)/(e*X)**2
            q = np.sqrt(a2*(1-eta**2))/eta + nodes
            x = np.sqrt(a2+q*q)
            flux = (n*n*weights)*q/np.expm1(x)
            power.append(scale*float(flux.sum()))
            if force:
                deficit.append(scale*float(np.sum(flux*(a2/(x*(x+q))))))
        return fsum(power), fsum(deficit)

    capacity = integrals(1.)[0]
    if capacity < 1:
        print("Insufficient capacity",X,capacity)
        return (capacity,)
    if K0 >= 1:
        return capacity,0.,0.,0.
    eta = brentq(lambda r: integrals(r)[0]-1.,0.,1.,xtol=2e-15,rtol=2e-15)
    power, shortfall = integrals(eta,True)
    assert abs(power-1) < 2e-13
    mean = shortfall/power
    assert 0 < mean < eta*eta/(1+sqrt(1-eta*eta))
    assert integrals(eta-1e-8)[0] < 1 < integrals(eta+1e-8)[0]
    return capacity, eta, mean, 1-mean


def check(order, cut):
    result = []
    print("Gauss order",order,"cut",cut)
    print("X, total capacity, limiting sine, relative force deficit, force ratio")
    for X in (10,30,100,300):
        row = trial(X,order,cut)
        print(X,*(f"{v:.14g}" for v in row))
        result.extend(row)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    coarse, fine = check(20,60.), check(32,75.)
    error = max(abs(x-y)/max(1.,abs(y)) for x,y in zip(coarse,fine,strict=True))
    print("maximum scaled step change",error)
    assert error < 1e-11
