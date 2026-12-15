"""Initial visible energy coefficient and frozen-rate controls for first.md."""
from math import exp, expm1, pi, sqrt

import numpy as np
from scipy.linalg import expm

N, qi, mu, g = 160, 20, .01, 5.1e-7
beta, hidden = 1.4773856488888, .00035474112295445
k = sqrt(1-4*mu**2)
s = -expm1(-beta*400*(1-hidden)/(k*k*qi))
tc = (90/(106.75*pi**2)*N*beta/(24*pi**2))**.25


def sample(spread, eta):
    blocks = [1+spread*np.linspace(-.5,.5,b) for b in (54,53,53)]
    mean = 1+spread**2*sum(b*(b+1)/(12*(b-1)) for b in (54,53,53))/N
    c = k**3*s*eta*mu**2*mean/(beta*g*qi)
    direct = 0.
    for r in blocks:
        h = np.hypot(.5*k,mu*r)
        widths = eta*mu**2*r**2/h
        direct += h@widths
    np.testing.assert_allclose(c,k**3*s*direct/(N*beta*g*qi),rtol=1e-14,atol=0)
    print('spread, width, n^2 coefficient, sqrt(n) coefficient',spread,eta,c,tc*c**.25)
    return c, blocks


def frozen():
    # Integrate the power of successively injected cells with frozen cold
    # coefficients. This checks the leading geometry and factor of two.
    coefficient, blocks = sample(1e-4,1e-4)
    totals = np.zeros(4)
    times = 10.**np.arange(-2,-6,-1)
    for r in blocks:
        h = np.hypot(.5*k,mu*r)
        rates = 1e-4*mu**2*r**2/h
        x = np.sqrt(np.outer(rates,rates))*2*np.sqrt(np.outer(h,h))/(h[:,None]+h)
        drift = np.triu(x,1)+.5*np.diag(rates)
        p = x*np.minimum.outer(h,h)
        gen = (drift+1j*np.diag(h-h[0]))/(g*qi)
        nodes, weights = np.polynomial.legendre.leggauss(10)
        for w, y in zip(weights/2,(nodes+1)/2,strict=True):
            for j,t in enumerate(times):
                u = expm(-gen*t*y)
                totals[j] += w*(1-y)*np.trace(p@u@u.conj().T).real
    estimates = totals*2*k**3*s/(N*beta*g*qi)
    residual = abs(estimates/coefficient-1)
    print('Frozen relative errors', residual)
    assert all(residual[1:] < .12*residual[:-1])
    assert residual[-1] < 1e-6
    assert s > .99999999999 and 1.477 < beta < 1.478


def checks():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    frozen()
    for gap in (0,1e-8,.1):
        for rate in (1e-6,1e-4):
            sample(gap,rate)

def cubic():
    # Raw V expansion and a comparison with fully independent widths.
    c, blocks = sample(1e-4,1e-4)
    powers = np.zeros(2)
    w = 0.
    for r in blocks:
        h = np.hypot(.5*k,mu*r)
        rates = 1e-4*mu**2*r**2/h
        x = np.sqrt(np.outer(rates,rates))*2*np.sqrt(np.outer(h,h))/(h[:,None]+h)
        w += h@rates
        for j,matrix in enumerate((x, np.diag(rates))):
            p = matrix*np.minimum.outer(h,h)
            powers[j] += np.trace(p@matrix)
        # The cross terms in the full contraction are pairwise nonnegative.
        assert abs(np.trace(p@np.diag(rates)) - h@(rates*rates)) < 1e-22
    j0 = 400*(1-hidden)
    qlog = -2+j0/800
    tau = beta*j0/(k*k*qi)
    mean_weight = sum(2*np.hypot(.5*k,mu*r).sum() for r in blocks)/N
    slog = exp(-tau)*tau*(-k**3*s*mean_weight/(beta*j0)-3-qlog)/s
    alpha = powers/w
    correction = (5-2*qlog+slog-alpha/(g*qi))/3
    print("Alpha / H",alpha/(g*qi),"relative cubic",correction,
          "absolute difference",c*(correction[0]-correction[1]))
    assert 53 < alpha[0]/alpha[1] < 54
    assert correction[0] < correction[1]


if __name__ == '__main__':
    checks()
    cubic()
