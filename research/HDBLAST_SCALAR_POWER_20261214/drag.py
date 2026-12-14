"""Consistency checks on a trial T^3 drag at the pivot. No refit of the background."""
from math import pi, sqrt, isclose
from history import MPL, HC, DOF, hubble, theta

def test(B,fit):
    L=fit['L_m']
    t=B.clock(B.logk(L),1.)
    z,u,w,_=B.state(t)
    H=hubble(z,u,w)
    rate=B.g
    X=fit['T_over_H']
    T=theta(w)*MPL/sqrt(MPL*L/HC)
    assert isclose(T*L/(HC*H),X,rel_tol=1.e-10)
    kappa=1.e-5
    f=T*sqrt(kappa*X*H/rate)
    bias=sqrt(6)*MPL*abs(u)*HC/(L*f*T)
    supply=rate*u*u/(H*w)
    assert isclose(bias*bias,pi**2*DOF/30*supply/(kappa*X),rel_tol=1.e-10)
    return dict(m=B.m,g=rate,L_m=L,thermal=fit['thermal'],T_GeV=T,T_over_H=X,
                heating=supply,f_GeV=f,f_over_T=f/T,bias=bias,
                kappa_for_point_one=kappa*(bias/.1)**2,
                gamma_at_cut=rate*(fit['cut_GeV']/T)**3,
                stored_heat_ratio=(X/(X+2))**2)
