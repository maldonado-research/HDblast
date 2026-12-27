"""Quadrature illustration of the stationary fits. Neither proof nor a time evolution."""
from math import exp, sqrt
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre, zeta
from scipy.integrate import quad

if not __debug__:
    raise SystemExit("Enable assertions")

e, ref, N, I = 1.8, .10278215, 1300000, 24*zeta(5.)
A = np.hypot(1, e)
g = 3*A/e-e/A
Si = (A-sqrt(A*A-8/e**2))/(2*e)
poles = np.exp(1j*np.pi*(.5+(np.arange(12)+.5)/12))


def shell(s):
    sig = g/(8+(g/Si-8)*exp(g*(s-.05)))
    J = sig*(g-8*sig)
    f = 1.01*J/(800*(sig/ref)**2.5)
    def deficit(v):
        q = 1e-8+f*(v+(v**(1/3)+1-(1-v)**(1/3))/8)
        b = q**(2/3)
        return b/(1+sqrt(1-b))
    d = quad(deficit,0,1,epsabs=2e-15,epsrel=1e-12)[0]
    return sig, J, f, d, e*J*d/(6*(A-2*e*sig))


def mesh(knots, order):
    pts, weights = roots_legendre(order)
    edges = np.sort(np.asarray(knots))
    step = np.diff(edges)[:,None]/2
    return ((pts+1)*step+edges[:-1,None]).ravel(), (weights*step).ravel()


def delay(x):
    return np.sum((-poles.real)/abs(1j*x[...,None]-poles)**2,axis=-1)


def verify_two_port():
    # Independent polynomial derivative, including both outgoing channels.
    u = np.geomspace(.01,80,200)
    den = np.poly(poles)
    for beta in (.003,.6,.83,.995,1.):
        a = (1-beta)**(1/24)
        z = 1j*u
        base = np.polyval(den,z)
        r = np.polyval(den,a*z)/base
        r2 = -np.polyval(den,-a*z)/base
        t = sqrt(beta)*z**12/base
        assert np.max(abs(abs(r)**2+abs(t)**2-1))<1e-10
        assert np.max(abs(r.conj()*t+t.conj()*r2))<1e-10
        rate = np.polyval(np.polyder(den),z)/base
        dr = a*np.polyval(np.polyder(den),a*z)/base-r*rate
        dt = t*(12/z-rate)
        value = -(r.conj()*dr+t.conj()*dt)
        expected = delay(u)-(1-abs(t)**2)*a*delay(a*u)
        assert np.max(abs(value-expected))<1e-9
        dr2 = a*np.polyval(np.polyder(den),-a*z)/base-r2*rate
        reverse = -(r2.conj()*dr2+t.conj()*dt)
        assert np.max(abs(value+reverse-2*delay(u)))<1e-9
        assert np.min(reverse.real-delay(u))>-1e-10
        assert np.min(expected)>-1e-10 and np.max(expected-beta*delay(u))<1e-10


def loops(w):
    P = 1-.9999*np.exp(-2e-10j*w)
    def row(T):
        m = 1/(1+1j*(w-1000)*T/2.5)
        g = abs(1+2.5*m+(30.25-27.5*m)*P)**(-2)
        return g, g*(T*abs(m)**2+2e-10*abs(5.5-5*m)**2)
    g1, E1 = row(.00016)
    g2, E2 = row(.00032)
    return g1*g2, .5*((1+g1)*E2+(1+g2)*E1)


def fit(s, crossed, order, discrete=False, params=None, uncut=False):
    sig, J, f, d, Vstar = shell(s)
    def evaluate(r,b):
        Q = r*f
        theta = 1e6*sqrt((sig-Vstar-2*b*J/3)/ref)
        scaling = 800*(theta/1e6)**5*Q/J
        y_old = ((1.25*f+1e-8)/Q)**(1/3)
        y_wide = (2*f/Q)**(1/3)
        y, dy = mesh([0,.06,.2,.4,.65,.85,1,1.3,1.6,2,3,6,
                      11,Q**(-1/3),y_old,y_wide],order)
        M = e*theta*Q**(1/3)
        u = 1/y
        W = 1/(1+y**24)
        p = y**2*Q**(2/3)
        D = p/(1+np.sqrt(1-p))
        def integrate(n, dn):
            n = n[:,None]
            a = np.sqrt(n*n-1)/M
            x = a*u
            hot = x*np.exp(-x)/(-np.expm1(-x))
            measure = 3*n*n*dn[:,None]*dy*hot*a*u*u/(I*M**3)
            G, E = loops(theta*x) if crossed else (1.,0.)
            return np.stack(((measure*G*W).sum(0), (measure/(theta*a)).sum(0),
                             (measure*E*W).sum(0)))
        if discrete:
            total = np.zeros((3,len(y)))
            for start in range(2,N+1,2048):
                n = np.arange(start,min(N+1,start+2048),dtype=float)
                total += integrate(n,np.ones_like(n))
        else:
            knots = [1.5,.001*N,.005*N,.04*N,.2*N,.6*N,N+.5]
            if uncut:
                assert not crossed
                knots.extend([3e6,6e6,12e6,25e6,50e6,1e8,2e8])
            total = integrate(*mesh(knots,order))
        out, load, row = total
        beta = 1/(scaling*out.sum())
        assert 0<beta<1
        a = (1-beta)**(1/24)
        phi = delay(u)
        cost = beta*phi if crossed else phi-(1-beta*W)*a*delay(a*u)
        Esel, Erow = scaling*(cost@load), scaling*beta*row.sum()
        out = out/out.sum()
        reverse = scaling*((2*phi-cost)@load) if not crossed else 0.
        return np.array([r,b,beta,out[y>y_old].sum(),out[y>y_wide].sum(),
                         Esel,Erow,reverse,out@D/d-1,Esel+Erow-b])
    if params is not None:
        return evaluate(*params)
    def at(b):
        r = brentq(lambda r:evaluate(r,b)[-2],1.06,1.40,xtol=1e-12)
        return evaluate(r,b)
    return at(brentq(lambda b:at(b)[-1],0,.00023,xtol=1e-14))


if __name__=="__main__":
    verify_two_port()
    print("s design Q/f B/J beta outside_old outside_2f selector/J rows/J reversed_selector_over_J_or_zero force_residual_in_d_units stock_residual_per_J")
    for s in (.10001,.3,.52):
        for crossed,uncut in ((False,False),(True,False),(False,True)):
            lo,hi = (fit(s,crossed,k,uncut=uncut) for k in (12,24))
            print(s, 'uncut' if uncut else 'crossed' if crossed else 'two-port',*(f'{v:.10g}' for v in hi),flush=True)
            assert np.max(abs(hi-lo))<1e-6
            assert hi[1]<(.000176 if uncut else .000201) and hi[3]>.024 and hi[4]<.013
            assert abs(hi[-2])<1e-10 and abs(hi[-1])<1e-12
            if uncut and s==.10001:
                assert hi[7]>.001
            if '--discrete' in sys.argv and s==.10001 and not uncut:
                check = fit(s,crossed,12,True,hi[:2])
                print('Discrete check, largest absolute change',np.max(abs(check-hi)),flush=True)
                assert np.max(abs(check-hi))<1e-6
