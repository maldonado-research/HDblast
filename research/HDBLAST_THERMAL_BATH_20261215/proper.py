"""Independent proper-time evolution of charge density and fluid energy."""
from math import sqrt
from scipy.integrate import solve_ivp
import numpy as np
import history


def evolve(B,tp,method='DOP853'):
    z0,u0,w0,A0=B.state(tp)
    H0=history.hubble(z0,u0,w0)
    Q0=B.g/(3*H0)
    m=B.m
    # n0/F/sqrt(rho_unit) = (2/3) * sqrt(3 Q0 w0)
    coeff=1.5/sqrt(3*Q0*w0)
    def expansion(Y):
        z,u,w,t,n=Y
        H=history.hubble(z,u,w)
        gamma=H*9/4*(n/coeff)**2/w
        return H,gamma
    def rhs(T,Y):
        z,u,w,t,n=Y
        H,gamma=expansion(Y)
        return -m*u,m*z-(3*H+gamma)*u,gamma*u*u-4*H*w,H,gamma*coeff*u-3*H*n
    def stop(T,Y):
        z,u,w,t,n=Y
        return z*z-2*(u*u+w)
    stop.terminal=True;stop.direction=-1
    def event(T,Y):
        z,u,w,t,n=Y
        H,gamma=expansion(Y)
        return .75*n*u/(coeff*w)-1
    val=solve_ivp(rhs,(0,20000),[z0,u0,w0,0,1],rtol=2e-12,atol=[1e-16,1e-16,1e-20,1e-12,1e-16],method=method,events=[stop,event],max_step=1.)
    assert val.status==1 and val.y[1:].min()>=0
    at=val.y[:,-1]
    H,gamma=expansion(at)
    G=lambda Y:Y[4]**2*(w0/Y[2])**1.5
    emax=max([1,G(at)]+[G(Y) for Y in val.y_events[1]])
    assert np.max([G(v) for v in val.y.T])<=emax+1e-11
    return [at[3],emax,gamma/B.g,at[2],G(at),at[4],val.t[-1],H,event(0,at)+1],[Y[3] for Y in val.y_events[1]]
