"""Post-ramp test with two nonlinear wave evolutions. Python, NumPy, SciPy."""
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bondi

if not __debug__:
    raise SystemExit("Enable assertions")

e = 1.8
reserve = 5.e-6


def original(n, cells, steps, edge=2., end=.2):
    """Retain Bondi p evolution, with a smaller time step on shrinking grids."""
    x = np.linspace(0., 1., cells+1)
    z = np.zeros(cells+4)
    z[0], z[2] = edge, 8.
    times = np.linspace(0., end, steps+1)
    dt = end/steps
    out = []

    def rate(t, state):
        return bondi.evaluate(t, state, x, n*n-1, False)

    for i, t in enumerate(times):
        k1, data = rate(t, z)
        out.append([t, *data[:4], data[4]])
        if i == steps:
            break
        k2 = rate(t+dt/2, z+dt*k1/2)[0]
        k3 = rate(t+dt/2, z+dt*k2/2)[0]
        k4 = rate(t+dt, z+dt*k3)[0]
        z += dt*(k1+2*k2+2*k3+k4)/6
    return np.array(out).T


def operators(order):
    # Differentiate and integrate nodal polynomials on the unit interval.
    z = -np.cos(np.arange(order+1)*pi/order)
    v = cheb.chebvander(z, order)
    co = np.linalg.inv(v)
    deriv = 2*v[:,:-1] @ cheb.chebder(co)
    total = cheb.chebvander(z, order+1) @ cheb.chebint(co, lbnd=-1)/2
    x = (1+z)/2
    total[0,:] = 0.
    assert max(abs(deriv@(x**5)-5*x**4)) < 1.e-11
    assert max(abs(total@(x**5)-x**6/6)) < 1.e-12
    return x, deriv, total


def collocate(n, order, edge=2.2, end=.2, max_step=.001):
    """Unscaled field on Chebyshev nodes, radial mass equation, DOP853."""
    x, deriv, total = operators(order)
    lam = n*n-1
    A = sqrt(1+e*e)
    g = 3*A/e-e/A
    sigma0 = (A-sqrt(A*A-8/(e*e)))/(2*e)

    def evaluate(t, state, reading=False):
        t0 = min(.1, t)
        ramp = np.sin(5*pi*t0)**2
        age = t-t0/2-np.sin(10*pi*t0)/(20*pi)
        sigma = 1/(8/g+(1/sigma0-8/g)*np.exp(g*age))
        J0 = sigma*(g-8*sigma)
        b = A-2*e*sigma
        wallmass = e**2*(1+e**2-b**2)
        width, psi = state[0]-e, state[1:]
        assert width > 0
        r = e+width*x
        pr = (deriv@psi)/width
        factor = np.exp(width*(total@(2*r*pr**2)))
        a = factor/b
        radial = 2*r*factor*((r*r+r**4)*pr**2+lam*psi**2)
        mass = (wallmass+width*(total@radial))/factor
        H = a*(1+r**2-mass/r**2)
        assert min(H)>0
        L = b*pr[0]
        if reading:
            P = ramp*J0 + (L**2-lam*(psi[0]/e)**2)/2
            return e*(J0-P)/(6*b), psi[0], L, state[0]
        incoming = (1.5*H*r*pr-a*lam*psi)/np.sqrt(r)
        edgewave = e**1.5*np.sqrt(L**2+4*ramp*J0)
        velocity = ((edgewave+width*(total@incoming))/r**1.5
                    +(H-x*H[-1])*pr)/2
        return np.r_[-H[-1]/2, velocity]

    z = np.zeros(order+2)
    z[0] = edge
    history = []
    for start, stop in [(0,.1),(.1,end)]:
        sol = solve_ivp(evaluate, (start,stop), z, method="DOP853", rtol=1.e-12,
                        atol=1.e-15, max_step=max_step, dense_output=True)
        assert sol.success
        z = sol.y[:,-1]
        times = np.linspace(start,stop,1001)
        if start:
            times = times[1:]
        for t, state in zip(times,sol.sol(times).T):
            history.append([t,*evaluate(t,state,True)])
    return np.array(history).T


def roots(data):
    t, v = data[:2]
    return tuple(CubicSpline(t,v-target).roots(extrapolate=False)
                 for target in (reserve,0.))


def report(data, n):
    t,v,y,L,R = data[:5]
    print("End, V(end), min V, trace, L, R", t[-1], v[-1], min(v), y[-1], L[-1], R[-1])
    hits = roots(data)
    if n == 3:
        assert all(len(r)==1 for r in hits)
        print("Reserve and zero crossings", *(r[0] for r in hits))
        assert .19627 < hits[0][0] < .19628 < .19738 < hits[1][0] < .19739
    else:
        assert all(len(r)==0 for r in hits) and min(v) > .00023
    return np.array([r[0] for r in hits if len(r)])


def checks():
    for n in (3,4):
        print("Index",n)
        a = collocate(n, 8)
        b = collocate(n, 16, max_step=.0005)
        hits = report(b,n)
        assert np.max(abs(a[1:]-b[1:])) < 1.e-9
        # Isolate the angular and radial-gradient terms that set the force.
        t,v,y,L,R = b
        for i in (1000,1500,1950,2000):
            speed = bondi.drive(t[i])[0]
            radial = 1.5*speed/e
            ratio = -L[i]/y[i]
            print("Age, spreading, profile, ratio, V", t[i], radial,
                  ratio-radial, ratio, v[i])
        assert (ratio**2 > (n*n-1)/e**2) == (n==3)
        errors = []
        for cells in (64,128,256):
            print("Inward grid cells",cells)
            data = original(n,cells,20*cells)
            other = report(data,n)
            mass = np.max(abs(data[5]))
            print("Maximum null mass discrepancy",mass)
            errors.append(abs(data[1,-1]-v[-1]))
            assert mass < 2.e-8
            assert min(data[4]) > 1.81
            if n == 3:
                assert max(abs(other-hits)) < 2.e-8
        print("Absolute endpoint differences",*errors)
        assert all(3.7 < i/j < 4.3 for i,j in zip(errors,errors[1:]))
        assert errors[-1] < 3.e-12
        # A larger null cone and a shorter run, aligned at the ramp break.
        if n == 3:
            probe = original(3,128,1980,edge=2.1,end=.198)
            other = report(probe,3)
            assert min(probe[4]) > 1.88 and max(abs(other-hits)) < 3.e-8
            assert abs(probe[1,-1]-v[1980]) < 1.e-10


if __name__ == '__main__':
    checks()
