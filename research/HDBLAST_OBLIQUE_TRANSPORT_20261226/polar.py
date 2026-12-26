"""Independent polar-coordinate check of outgoing angular transport.
Run python3 -IB polar.py with NumPy and SciPy. See polar.md for conventions.
"""
from math import sqrt, exp
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from scipy.optimize import brentq

e, M, T = 1.8, 8., 9/8
A = sqrt(1+e*e)
g = 3*A/e-e/A
open_age = 3.671418026706
close_age = open_age+1


@lru_cache(None)
def nodes(n):
    x, w = roots_legendre(n)
    return (x+1)/2, w/2


def label(m, c):
    fe = A*A-m/(e*e)
    sigma = (A-sqrt(fe))/(2*e)
    force = sigma*(g-8*sigma)
    W = c/(4*e**3*fe*force)
    h = (1-c*c)*e*e/fe
    return fe, sigma, W, h


def initial_delay(c, n, inverse_a):
    # Vacuum optical time between r=e and the reference arrival, minus that of a radial ray.
    h = label(M,c)[3]
    u,w = nodes(n)
    z = inverse_a+(1/e-inverse_a)*u
    v = np.sqrt(1-h*(1+z*z-M*z**4))
    return (1/e-inverse_a)*h*(w @ (1/(v*(1+v))))


def inverse(m,z,c,n,alpha,dc=0.):
    fe, sigma, start, h = label(m,c)
    u,w = nodes(n)
    x = z+(1/e-z)*u
    v = np.sqrt(1-h*(1+x*x-m*x**4))
    power = 4*e**3*sqrt(fe)*sigma*(g-8*sigma)
    dh = h/(e*e*fe)+2*e*e*c*c*dc/(fe*power*alpha)
    integrand = (dh-h*h*x**4)/(v*v*v)
    W = start/alpha - (1/e-z)/2*(w @ integrand)
    assert W>0
    return W


def radial_arrival(n,step):
    u,w = nodes(n)
    z = .5+(1/e-.5)*u
    delay = (1/e-.5)*(w @ (1/(1+z*z-M*z**4)))
    def drift(s,y):
        a = 2*exp(s)
        D = 1+1/a**2-M/a**4
        return [(1-T/sqrt(T*T-D))/(a*D)]
    def hit(s,y):
        return y[0]
    hit.terminal = True
    sol = solve_ivp(drift,(0,1),[delay],events=hit,method='DOP853',
                    rtol=2e-13,atol=2e-15,max_step=step)
    assert sol.status==1
    return .5*exp(-sol.t_events[0][0])


def integrate(c,n,step,matched=False,own_age=False,direction=None,corners=()):
    """Integrate with s=log(a/a0) and the acceleration equation for H."""
    alpha = c if matched else 1.
    if direction is not None:
        assert matched and c==direction(0.)[0]
    z0 = radial_arrival(n,step)
    assert abs(z0-.40539201703575862)<2e-13
    _,_,_,h = label(M,c)

    def before(s, y):
        t, lag = y
        z = z0*exp(-s)
        D = 1+z*z-M*z**4
        H = sqrt(T*T-D)
        v = sqrt(1-h*D)
        return 1/H, -z*(T/H-1/v)/D

    def front(s,y):
        return y[1]
    front.terminal = True
    cfg = dict(method='DOP853',rtol=2e-13,atol=2e-15,max_step=step)
    first = solve_ivp(before,(0,1),[0.,initial_delay(c,n,z0)],events=front,**cfg)
    assert first.status==1
    sf = first.t_events[0][0]
    tf = first.y_events[0][0,0]
    zf = z0*exp(-sf)
    Hf = sqrt(T*T-1-zf**2+M*zf**4)

    def through(s, y):
        t,m,Y,H,heat,work,flux,clock = y
        z = z0*exp(-s)
        S = T+Y*z**4
        D = 1+z*z-m*z**4
        cosine,dc = (c,0.) if direction is None else direction(clock)
        fe,sigma,_,h = label(m,cosine)
        W = inverse(m,z,cosine,n,cosine if matched else alpha,dc)
        v = sqrt(1-h*D)
        beta = H/S
        gamma = S/sqrt(D)
        assert W>0 and 0<beta<v<=1
        rho = z**5/(4*D*v*W)
        # Lorentz transformation of both incoming faces.
        Q = 2*rho*gamma**2*(v-beta)*(1-v*beta)
        pressure = 2*rho*(gamma*(v-beta))**2
        dm = -(1-beta/v)*gamma*z/(sqrt(D)*W)
        redshift = sqrt(fe/D)*z*gamma*(1-v*beta)
        assert abs(Q/(-dm*redshift*z**3/(2*sqrt(fe)))-1)<5e-14
        source_clock = -dm*c/(4*e**3*sqrt(fe)*sigma*(g-8*sigma)*alpha)
        dH = -4*S*Y*z**4+z*z-2*m*z**4-pressure
        return np.array([1.,dm,Q/z**4,dH,Q/z**3,H*z*Y,Q,source_clock])/H

    def age(target):
        def event(s,y):
            return y[0]-target
        event.terminal = True
        return event

    y = [tf,M,0.,Hf,0.,0.,0.,0.]
    start = sf
    result = [tf,1/zf]
    gaps = []

    def corner(target):
        def event(s,y):
            return y[7]-target
        event.terminal = True
        return event

    pending = list(corners)
    def next_part(s0,y0,target):
        events = [age(target)]
        if pending:
            events.append(corner(pending[0]))
        part = solve_ivp(through,(s0,5),y0,events=events,**cfg)
        assert part.status==1
        stop = bool(len(part.t_events[0]))
        if not stop:
            pending.pop(0)
        return part,stop

    for target in (open_age,close_age):
        if own_age:
            target += tf
        y[6] = 0.
        while True:
            part,stop = next_part(start,y,target)
            start = part.t[-1]
            y = part.y[:,-1].copy()
            z = z0*np.exp(-part.t)
            t,m,Y,H,heat,work,flux,clock = part.y
            err = H**2-(T+Y*z**4)**2+1+z*z-m*z**4
            u = g/(8+(g/label(M,c)[1]-8)*np.exp(g*clock*alpha/c))
            mass = e**2*(A**2-(A-2*e*u)**2)
            gaps.append([np.max(abs(err)),np.max(abs(z*Y-heat+work)),
                         np.max(abs(mass-m))])
            if stop:
                break
        result.extend([1/z[-1],Y[-1],m[-1],clock[-1],Y[-1]*z[-1]**4])
    result.append(y[6]/(close_age-open_age))
    return np.array(result), np.max(gaps,axis=0)


def survey(n,step):
    """Report common-clock and receipt-clock comparisons plus two numerical roots."""
    ref = integrate(1.,n,step)[0]
    assert abs(ref[-1]/8.39788543331e-7-1)<1e-9
    results = []
    gaps = []

    def run(c,matched,own=False):
        state,errors = integrate(c,n,step,matched,own)
        gaps.append(errors)
        return state

    print("matched power, c, contact age and radius, opening and closing (a,Y,m,u,density),"
          " mean flux, two common-clock ratios, two receipt-clock ratios")
    for matched in (False,True):
        root = brentq(lambda c:run(c,matched)[-1]/ref[-1]-1.0568242627433,
                      .95,.99,xtol=1e-14)
        for c in (1.,.99,.95,root):
            state = run(c,matched)
            shifted = run(c,matched,True)
            ratios = (state[-1]/ref[-1],state[-2]/ref[-2],
                      shifted[-1]/ref[-1],shifted[-2]/ref[-2])
            if c<1:
                assert ratios[0]>1>ratios[2]
            if c==root:
                assert abs(ratios[0]-1.0568242627433)<1e-10
            row = np.array([c,*state,*ratios])
            results.append(row)
            print(matched,*(f'{v:.14g}' for v in row))
    worst = np.max(gaps,axis=0)
    print("maximum errors in constraint, work and mass",*worst)
    assert max(worst)<1e-10
    return np.array(results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    low,high = survey(16,1/24),survey(32,1/48)
    change = np.max(abs(low-high)/np.maximum(abs(high),1e-10))
    print("maximum scaled change",change)
    assert change<1e-9
