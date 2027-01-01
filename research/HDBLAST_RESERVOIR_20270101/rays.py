"""First returns of thermal rays in the planar limit, linear order in emissivity."""
from math import exp, inf
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre

sys.path.insert(0,str(Path(__file__).resolve().parent))
from feedback import START, TAU, BAND, run, loss


def cone(v):
    return -np.expm1(1.5*np.log1p(-v*v))


def rays(method,order):
    track=[]
    _,status,err,out=run(TAU,tight=True,method=method,track=track)
    assert err<1e-9 and status=='slow'
    path=track[-1]
    end=out['cut'][0]
    na,ha,_,m,_,_,ra,_=path(START)
    z0=.5*exp(-na)
    assert z0**2<1e-54 and m*z0**4<1e-108
    nodes,weights=roots_legendre(order)

    def interval(a):
        return a+(end-a)*(1+nodes)/2, weights*((end-a)/2)

    def wall(t):
        n,H=path(t)[:2]
        gamma=np.sqrt(1+H*H)
        Z=np.exp(na-n)
        return Z,H/gamma,gamma,Z*gamma

    sol=solve_ivp(lambda t,_:[wall(t)[3]],(START,end),[0.],
                  method='DOP853',rtol=2e-13,atol=1e-14,max_step=.15,dense_output=True)
    assert sol.success
    eta=sol.sol

    # Differences of two trajectory samples lose accuracy for grazing rays.
    # Average the speed locally in conformal time on short chords.
    small,wt=roots_legendre(8)

    def kernel(e):
        r,dw=interval(e)
        ze,ve,ge,_=wall(e)
        zr,vr,gr,dt=wall(r)
        diff=eta(r)[0]-eta(e)[0]
        vbar=(ze-zr)/diff
        for j in np.flatnonzero(r-e<.2):
            _,speeds,_,rate=wall(e+(r[j]-e)*(small+1)/2)
            diff[j]=(r[j]-e)*(wt @ rate)/2
            vbar[j]=((wt*rate) @ speeds)/(wt @ rate)
        a=(ve-vbar)/(1-ve*vbar)
        b=(vbar-vr)/(1-vr*vbar)
        assert np.all(a>0) and np.all(b>0)
        ratio=gr*(1-vr*vbar)/(ge*(1-ve*vbar))
        np.testing.assert_allclose(ratio,np.sqrt((1-a*a)/(1-b*b)),rtol=2e-12)
        da=(1-ve*ve)*(vbar-vr)*dt/(diff*(1-ve*vbar)**2)
        df=dw*da*3*a*np.sqrt(1-a*a)
        vmax=(ze-wall(end)[0])/(eta(end)[0]-eta(e)[0])
        limit=(ve-vmax)/(1-ve*vmax)
        assert abs(df.sum()-cone(limit))<2e-9
        return np.array([1.,cone(limit),df@ratio,df@(ratio*b)])

    te,we=interval(START)
    k=np.array([kernel(e) for e in te])
    start=kernel(START)[1]
    print(method,'order',order,'opening cone',start)
    values=[start]
    for cutoff in (inf,BAND):
        factor=[]
        for e in te:
            n,_,_,_,_,_,r,_=path(e)
            factor.append(exp(4*(n-na))*loss(1.,cutoff,r)/ra)
        emission,launched,returned,normal=(we*factor) @ k
        assert 0<normal<returned<launched<emission
        if cutoff==inf:
            assert abs(emission-4*3.82320667)<1e-6
        result=[emission,launched/emission,returned/emission,normal/returned]
        print('cutoff, dE/deps, launch fraction, comoving return fraction, P/F',cutoff,*result)
        values+=result
    return values


if __name__=='__main__':
    np.testing.assert_allclose(rays('LSODA',36),rays('Radau',64),rtol=1e-6,atol=1e-11)
