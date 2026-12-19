"""Continuous angular ports during cooling. Change integration variable to shadow price.
Python 3.12, NumPy and SciPy. All energies are per emitter area.
"""
from math import pi, sqrt
import numpy as np
from scipy.optimize import root
from numpy.polynomial.legendre import leggauss

e, f, delta = 1.8, .17837454171008, .01
g = 3*sqrt(1+e*e)/e-e/sqrt(1+e*e)
sigma = (g-sqrt(g*g-32*f))/16
time = .65-.5049094070254845
q, store = .024014565043684, .03957850769/2
length = q+store
norm = 24*1.03692775514337


def nodes(n):
    x,w = leggauss(n)
    return .5*(1+x), .5*w


def solve(n,m,k):
    t,wt = nodes(n)
    d = t*t
    weights = 6*wt*d*np.sqrt(2-d)*(1-d)/norm
    s,ws = nodes(m)
    z,wz = nodes(k)

    def moments(p,B):
        # Select all frequencies below the boundary r(x)=(1+B*(D-delta))/p.
        target = (1+B*(d-delta))/p[...,None]
        assert target.min() > 1.1
        h = 1-target
        for _ in range(12):
            x = np.exp(h)
            u = -np.expm1(-x)
            r = -np.log(u)*np.expm1(x)/x
            dr = r*(x/u-1)-1
            h -= (1+r-target)/dr
        assert np.max(abs(1+r-target)) < 2e-13
        E = x**5*np.sum(wz*z**4/np.expm1(x[...,None]*z),axis=-1)
        S = (5*E-x**4*np.log(u))*.25
        power = E @ weights
        heat = S @ weights
        loss = E @ (weights*d)
        value = p*heat-power+B*(delta*power-loss)
        assert np.min(value)>0
        return value,power,heat,loss,x[...,0]

    def trial(params,report=False):
        lo,hi,B = params
        assert 0 < lo < hi < 1 and B>0
        p = np.r_[lo,lo+(hi-lo)*s,hi]
        H,F,S,D,x = moments(p,B)
        U = sigma*(H[0]/H)**.4
        assert np.all(np.diff(U)<0) and np.all(S>F)
        jac = .4*U*S/H
        def integral(a):
            return (hi-lo)*(ws @ (a*jac)[1:-1])
        total = integral(F/S)
        deficit = integral(D/S)
        if report:
            dual = (integral(p)-q)/H[0]
            primal = integral((sigma/U)**2.5/S)
            assert abs(dual/primal-1)<1e-10
            bound = dual/(time*norm/(9*pi*pi))
            print('sigma, q, terminal store, deficit/q',sigma,total,sigma-U[-1]-total,deficit/total)
            print('p/a endpoints, b/a, 1/a, dual time, primal time, epsilon X^2')
            print(*(f'{v:.14g}' for v in (lo,hi,B,H[0],dual,primal,bound)))
            print('endpoint entropy ratios',*(S/F)[[0,-1]],'force deficits',*(D/F)[[0,-1]])
            return np.array([lo,hi,B,H[0],dual,primal,bound])
        return [(sigma-U[-1])/length-1,total/q-1,deficit/(delta*q)-1]

    sol = root(trial,(.572,.633,13.6),tol=1e-12)
    assert max(abs(v) for v in sol.fun)<1e-11
    return trial(sol.x,True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    a,b = solve(48,16,16), solve(96,32,32)
    print('Maximum relative change',max(abs(a/b-1)))
    assert max(abs(a/b-1))<1e-8
