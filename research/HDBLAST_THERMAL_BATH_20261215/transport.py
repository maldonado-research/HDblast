"""Compare a fluctuation requirement at one epoch with the available drag later."""
from math import sqrt, isclose
from scipy.optimize import brentq
from persistence import G, weight
from refit import History, read, hubble


def at(B, pivot, left):
    z,u,w,A=B.state(pivot)
    Q=B.g/(3*hubble(z,u,w))
    tmin=1/(1+6*Q+sqrt(24*Q+36*Q*Q))
    qmin=lambda t: (1-t)**2/(12*t*(1+t))
    assert isclose(qmin(tmin),Q,rel_tol=1e-10)
    # Interrogate the background while acceleration still holds.
    time=brentq(lambda tt:B.state(tt)[3]-B.log_end+left,pivot,B.end)
    ratio=weight(B,time)/weight(B,pivot)
    assert 0<ratio<1
    tmax=brentq(lambda x:G(x)-ratio*G(1.),0.,1.)
    cap=G(tmax)/G(tmin)
    deficit=max(0.,1-sqrt(Q/qmin(tmax)))
    assert (deficit>0)==(cap<1)
    # Check the same variance inequality via the 2-by-2 covariance determinant.
    vS=(1-tmax)**2/(4*tmax*(1+tmax))
    vY=3*Q/4
    assert abs(max(0.,1-2*sqrt(vY/vS))-deficit)<1e-10
    z1,u1,w1,_=B.state(time)
    return dict(left=left,Q=Q,t_min=tmin,t_max=tmax,capacity=cap,
                eps=(3*u1*u1+4*w1)/hubble(z1,u1,w1)**2,
                supply=B.g*u*u/(hubble(z,u,w)*w),
                supply_later=B.g*u1*u1/(hubble(z1,u1,w1)*w1),
                weight_ratio=ratio,transport=deficit)


def run():
    histories={}
    data=[]
    for r in read('match'):
        if r['m']==.02:
            histories[r['case'],r['n'],r['g']]=History(r)
    for r in read('calibration'):
        B=histories[r['case'],r['n'],r['g']]
        pivot=B.clock(B.logk(r['L_m']),1.)
        for left in (10.,5.):
            info=at(B,pivot,left)
            assert abs(info['Q']/r['Q']-1)<1.e-8
            data.append({k:r[k] for k in ('case','g','n','start','thermal')} | info)
    assert len(data)==96 and all(0<r['transport']<1 and r['capacity']<1 for r in data)
    return data
