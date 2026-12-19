"""Optimal joint angular and frequency filter for a four-space continuum.

Integrate angles analytically, then frequency by Gauss-Legendre quadrature.
The returned power is a fraction of the ideal outgoing hemisphere.
Requires Python 3.12, NumPy and SciPy.
"""
from math import asin, exp, expm1, fsum, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, root
from scipy.special import roots_legendre, zeta

DELTA = .01
NORM = 24*zeta(5.)
F_STAR = .17837454171008
COEFF = 8*zeta(5.)/(3*pi*pi*F_STAR)
CASES = (1.25, 2., 4.13796790411)


def ratio(x):
    """Full-port entropy times temperature divided by energy."""
    log_gap = log(-expm1(-x)) if x < .5 else log1p(-exp(-x))
    return 1-expm1(x)*log_gap/x


def angle(d):
    """Energy and mean deficit for all modes with 1-cos(theta) <= d."""
    if d <= 0:
        return 0., 0.
    d = min(1., d)
    v = sqrt(d*(2-d))
    weight = v**3
    if v < .25:
        # Integrate the positive series for 1-sqrt(1-v^2) termwise.
        term = .5*v*v
        mean = 0.
        for n in range(1,16):
            mean += 3*term/(2*n+3)
            term *= v*v*(2*n-1)/(2*n+2)
    else:
        mean = 1-3*(asin(v)-v*(1-d)*(1-2*v*v))/(8*weight)
    return weight, mean


def spectral(x):
    return x**4/(expm1(x)*NORM)


def cone_only():
    d = brentq(lambda d: angle(d)[1]-DELTA, DELTA, .2, xtol=1e-15)
    f, mean = angle(d)
    assert abs(mean-DELTA) < 1e-14
    return d, f


def rule(n):
    """y^2 = log(x0/x), smoothing the edge of the cone at x0."""
    t, w = roots_legendre(n)
    edges = (0., .25, .5, 1., 1.5, 2., 3., 4., 6.)
    return tuple((left+(right-left)*(1+t_i)/2, w_i*(right-left)/2)
                 for left,right in zip(edges,edges[1:])
                 for t_i,w_i in zip(t,w,strict=True))


def integrate(params, goal, nodes):
    x0, slope = params
    r0 = ratio(x0)
    values = []
    for y, dy in nodes:
        x = x0*exp(-y*y)
        r = ratio(x)
        weight, deficit = angle(slope*(r-r0))
        en = 2*y*x*spectral(x)*weight*dy
        values.append((en, en*(r-goal), en*(deficit-DELTA)))
    return tuple(fsum(column) for column in zip(*values,strict=True))


def solve(goal, nodes):
    if goal == 1.25:
        d, f = cone_only()
        return 0., 0., 1/(d-DELTA), f

    def residual(params):
        power, entropy, force = integrate(params,goal,nodes)
        return entropy/power, force/(DELTA*power)

    guess = (1.5, .04) if goal == 2. else (.09, .03)
    fit = root(residual, guess, tol=1e-12)
    assert max(abs(t) for t in fit.fun) < 1e-11
    x0, slope = fit.x
    assert 0 < x0 < 2 and slope > 0
    offset = (goal-ratio(x0))*slope
    lam = 1/(offset-DELTA)
    beta = lam*slope
    assert 0 < lam < 200 and 0 < beta < 10
    power, entropy, force = integrate(fit.x,goal,nodes)
    dual = power+beta*entropy-lam*force
    assert abs(dual/power-1) < 1e-11 and power > 1e-10
    return x0, beta, lam, power


def rectangular(goal):
    """Best independent angular and frequency thresholds."""
    _, cone_fraction = cone_only()
    if goal == 1.25:
        return cone_fraction

    def integrate_to(edge, moment):
        return quad(lambda x: spectral(x)*moment(x),0,edge,
                    epsabs=1e-20, epsrel=1e-12)[0]

    def excess(edge):
        return integrate_to(edge,ratio)/integrate_to(edge,lambda x:1.)-goal

    cutoff = brentq(excess,.001,10.,xtol=1e-15)
    return cone_fraction*integrate_to(cutoff,lambda x:1.)


def tests():
    assert abs(angle(1)[1]-(1-3*pi/16)) < 1e-14
    for d in (.00001,.01,.02,.1,.9,1.):
        w, deficit = angle(d)
        vmax = sqrt(d*(2-d))
        raw = quad(lambda v: 3*v**4/(1+sqrt(1-v*v)),0,vmax,
                   epsabs=1e-22, epsrel=1e-12)[0]
        assert abs(raw/(w*deficit)-1) < 1e-12
    assert abs(quad(spectral,0,80,epsabs=1e-13,epsrel=1e-13)[0]-1) < 1e-12
    assert abs(quad(lambda x:spectral(x)*ratio(x),0,80,
                    epsabs=1e-13,epsrel=1e-13)[0]-1.25) < 1e-12
    print("Hemispheric coefficient",COEFF)
    print("C, x0 (0 for unbounded), beta, lambda, power fraction, rectangular,")
    print("improvement factor, minimum epsilon X^2 at J*, X at epsilon=.01")
    worst = 0.
    for goal in CASES:
        a,b = (solve(goal,rule(n)) for n in (20,40))
        change = max(abs(x-y)/abs(y) for x,y in zip(a,b,strict=True) if y)
        worst = max(worst,change)
        f = b[-1]
        rect = rectangular(goal)
        assert 0 < rect <= f < 1
        threshold = 1/(COEFF*f)
        print(*(f"{v:.13g}" for v in (goal,*b,rect,f/rect,threshold,sqrt(100*threshold))))
    print("largest relative change",worst)
    assert worst < 1e-10


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    tests()
