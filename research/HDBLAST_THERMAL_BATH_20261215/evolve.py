"""Constant microscopic parameters with dynamic energy and charge.
A homogeneous extrapolation of instantaneous constitutive relations only.
"""
from math import exp, log, sqrt, pi
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from refit import read, History, hubble
from persistence import G
from exit_test import NU
import proper


def integrate(B, length, strict):
    base=B.clock(B.logk(length),1.)
    z0,u0,w0,A0=B.state(base)
    H0=hubble(z0,u0,w0)
    Q0=B.g/(3*H0)
    def fields(y):
        z,u,lw,lq=y[:4]
        w=w0*exp(lw)
        Q=Q0*exp(lq)
        return z,u,w,Q,hubble(z,u,w)
    def rate(N,y):
        z,u,w,Q,H=fields(y)
        x=sqrt(3*Q)*u/(2*sqrt(w))
        return -B.m*u/H,B.m*z/H-3*(1+Q)*u,4*(x*x-1),-2*(2*x-1)*(x-1),3*(x-1)**2
    def end(N,y):
        z,u,w,Q,H=fields(y)
        return z*z-2*u*u-2*w
    def stationary(N,y):
        z,u,w,Q,H=fields(y)
        return sqrt(3*Q)*u/(2*sqrt(w))-1
    end.terminal=True
    sol=solve_ivp(rate,(0,150),(z0,u0,0,0,0),events=(end,stationary),
                  dense_output=True,method='DOP853',max_step=.03 if strict else .1,
                  rtol=3e-12 if strict else 1e-10,atol=1e-14 if strict else 1e-12)
    assert sol.success and sol.status==1
    z,u,w,Q,H=fields(sol.y[:,-1])
    # G/G0 = (Q/Q0)*sqrt(w0/w). Check endpoints and all resolved extrema.
    def Grel(N):
        a,b=sol.sol(N)[2:4]
        return exp(b-.5*a)
    where=[0.,sol.t[-1],*sol.t_events[1]]
    assert min(sol.y[1])>0
    peak=max(map(Grel,where))
    assert max(map(Grel,sol.t))<=peak+1.e-9
    def qlimit():
        return brentq(lambda t:G(t)/G(1)-1/peak,0,1)
    tmin=1/(1+6*Q0+sqrt(24*Q0+36*Q0*Q0))
    N=sol.t[-1]
    deficit=sol.y[4,-1]
    error=sol.y[3]+.25*sol.y[2]+sol.y[4]
    assert max(abs(error))<1.e-10 and deficit>0
    eps=(3*u*u+4*w)/H**2
    assert abs(eps-1)<1e-8
    # Sudden conversion of only the scalar into ordinary visible radiation.
    scalar=.5*(z*z+u*u)
    delta=NU*w/scalar
    _,_,wc,Ac=B.state(B.cut)
    log_shift=Ac-A0-N+.25*log(wc/scalar)
    if strict:
        independent,_=proper.evolve(B,base)
        for first,second in zip([N,peak,3*H*Q/B.g,w,Grel(N)],independent[:5],strict=True):
            assert abs(first/second-1)<1.e-8
    return dict(g=B.g,delta_exit=delta,new_k_mpc=.05*exp(log_shift),
                log_radius_loss=log_shift,dissipation_integral=deficit,Q0=Q0,remaining_old=B.log_end-A0,remaining=N,
                H_end=H,w_end=w,drag_end_ratio=3*H*Q/B.g,Q_end=Q,
                G_peak_ratio=peak,G_end_ratio=Grel(N),
                charge_lower=tmin,charge_upper=qlimit())


def run():
    inputs={r['g']:History(r) for r in read('match')
            if r['m']==.02 and r['case']=='0-16384' and r['n']==7}
    data=[]
    for c in read('calibration'):
        if c['case']!='0-16384' or c['n']!=7 or c['start']!=5:
            continue
        a,b=[integrate(inputs[c['g']],c['L_m'],strict) for strict in (False,True)]
        for k in a:
            assert abs(a[k]/b[k]-1)<1.e-7, (k,a,b)
        data.append(dict(thermal=int(c['thermal']))|b)
    return data
