"""Numerical illustrations of short.md using direct unitary dynamics."""
from math import pi, exp, sin, cos
import numpy as np
from scipy.integrate import solve_ivp, quad
from numpy.polynomial.legendre import leggauss

mu, q, a, T = .28611890789888017, .303, .08, 8.


def local_count(h):
    def integrand(s):
        phase = s*pi/T
        field = abs(4*pi/T*a*h*sin(phase)**3*cos(phase))
        return field**2*exp(-pi*mu**2/field) if field else 0.
    return q**2/(2*pi**3)*quad(integrand,0,T,epsabs=1e-27,epsrel=1e-12)[0]


def direct_count(h, order, limit, rtol):
    nodes, weights = leggauss(order)
    r, u = np.meshgrid(limit*(nodes+1)/2, nodes)
    w = np.outer(weights, weights)*r**2*limit/2
    k = (r*u).ravel()
    omega = np.sqrt(mu**2+r.ravel()**2)
    diag = k/omega
    off = np.sqrt(1-diag**2)
    initial = np.stack([np.zeros(k.size, dtype=complex),np.ones(k.size, dtype=complex)])

    def rhs(s,state):
        perturb = a*h*sin(s*pi/T)**4
        d = omega + perturb*diag
        b = perturb*off
        x,y = state.reshape(2,-1)
        return -1j*np.concatenate([d*x+b*y,b*x-d*y])

    solution = solve_ivp(rhs,(0,T),initial.ravel(),method='DOP853',rtol=rtol,atol=rtol*1e-3,t_eval=[T])
    assert solution.success
    xp, xm = solution.y[:,0].reshape(2,-1)
    assert np.max(abs(abs(xp)**2+abs(xm)**2-1)) < 1000*rtol
    measure = (q/pi)**2*w.ravel()*abs(xp)**2
    return np.array([sum(measure),sum(omega*measure)])


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    table = {(1.,.36): (6.14147e-6, 2.37315e-6, 910.24),
             (1.,4.): (1.74290e-5, 9.37445e-6, 2583.20),
             (.5,.36): (1.55583e-6, 6.01122e-7, 655891.),
             (.5,4.): (4.38053e-6, 2.34754e-6, 1846704.)}
    for h in (1.,.5):
        loc = local_count(h)
        for radius in (.36, 4.):
            first = direct_count(h,32,radius,2e-10)
            second = direct_count(h,48,radius,1e-11)
            assert np.allclose(first,second,rtol=1e-7,atol=1e-20)
            n, energy = second
            assert n>1.215e-6*h*h and energy>3.475e-7*h*h
            assert np.allclose([n,energy,n/loc],table[h,radius],rtol=6e-6,atol=0.)
            print('h, K, n, D, local estimate, ratio', h, radius,*(f'{x:.10g}' for x in (n,energy,loc,n/loc)))


if __name__=='__main__':
    main()
