"""Transfer to curvature via the backward linear response. All k in inverse Mpc."""
from math import exp, expm1, log, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from history import MPL, HC, PIVOT, TARGET, hubble, theta

def kernel(B,length,k=PIVOT,start=5.,stop=.001,strict=False):
    """Adjoint in proper time. stop=0 selects the late radiation readout."""
    m,g=B.m,B.g
    ell=MPL*length/HC
    mode=B.logk(length,k)
    t0=B.clock(mode,start)
    ts=B.clock(mode,1.)
    tf=B.clock(mode,stop) if stop else B.cut
    z,u,w,A=B.state(tf)
    H=hubble(z,u,w)
    r=H/(u*u+4*w/3)
    def rhs(t,state):
        f,p,d,q=state[:4]
        z,u,w,A=B.state(t)
        H=hubble(z,u,w)
        wave=exp(mode-A)
        # Negative transpose of the flat-gauge evolution operator.
        lapse=u*f+(m*z-(3*H+g)*u)*p+(g*u*u-4*H*w)*d-4*w*q/3
        expansion=-u*p-4*w*d/3
        source=3*(u*lapse-m*z*expansion)/H
        kinetic=f-(3*H+g)*p+2*g*u*d+3*u*expansion/H
        density=-4*H*d-q/3+3*expansion/H
        momentum=wave*wave*d-3*H*q-3*lapse/H
        # Integrate per-log stochastic power without the common ell**(-3/2).
        noise=g*wave**3*theta(w)/(6*pi*pi)
        return [(wave*wave+m*m)*p+g*u*q-source,-kinetic,-density,-momentum,
                -noise*(p-u*d)**2,-noise*p*p,-noise*(u*d)**2]
    sol=solve_ivp(rhs,(tf,t0),[r*u,0.,0.,-r,0.,0.,0.],method='DOP853',
                  rtol=2e-11 if strict else 2e-9,atol=2e-16 if strict else 2e-14)
    assert sol.success
    f,p,d,q,noise,na,nb=sol.y[:,-1]
    z,u,w,A=B.state(t0)
    H=hubble(z,u,w)
    wave=H*start
    # Leading finite-time positive-frequency field and derivative convention.
    vac=wave**2*((f-H*p)**2+(wave*p)**2)/(24*pi*pi)
    # Two optional equilibrium fluid susceptibilities at initialization.
    bath=w*theta(w)*(wave**3*d*d+wave*q*q/3)/(3*pi*pi)
    zstar,ustar,wstar,Astar=B.state(ts)
    Hstar=hubble(zstar,ustar,wstar)
    temperature=theta(wstar)*sqrt(ell)
    occupation=1/expm1(wave/(theta(w)*sqrt(ell)))
    assert 0<noise and 0<vac and wstar>0
    fields=dict(vacuum=vac/ell**2,kicks=noise/ell**1.5,
                bath=bath/ell**1.5,field_extra=2*occupation*vac/ell**2,
                uncorrelated_ratio=(na+nb)/noise,initial_kL=wave,
                initial_k_over_T=wave/(theta(w)*sqrt(ell)),
                T_over_H=temperature/Hstar,Q=g/(3*Hstar),H=Hstar,
                remaining=B.log_end-Astar,
                tensor=2*(Hstar/ell)**2/pi**2)
    return fields

def total(result,thermal=False):
    power=result['vacuum']+result['kicks']
    if thermal:
        power+=result['bath']+result['field_extra']
    return power

def evaluate(B,L,start=5.,thermal=False,step=.1,strict=False):
    def band(delta):
        weights=kernel(B,L,PIVOT*exp(delta),start=start,strict=strict)
        return total(weights,thermal)
    center=kernel(B,L,start=start,strict=strict)
    A=total(center,thermal)
    lo,hi=band(-step),band(step)
    return dict(L_m=L,K=B.K(L),start=start,thermal=int(thermal),As=A,
                ns=1+log(hi/lo)/(2*step),r=center['tensor']/A,
                cut_GeV=B.temp/sqrt(MPL*L/HC)) | center

def calibrate(B,start=5.,thermal=False):
    assert B.m==.02
    def objective(x):
        return log(total(kernel(B,exp(x),start=start),thermal)/TARGET)
    return exp(brentq(objective,log(1e-31),log(1e-25),xtol=2e-10))
