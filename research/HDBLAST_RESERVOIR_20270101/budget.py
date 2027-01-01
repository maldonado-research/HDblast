"""Minimize initial kinetic determinant subject to both a signal and an energy bound."""
import csv
from math import inf
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import least_squares, root

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import bound as b
from transfer import spectral

goals=(10000.,5000.,1000.,500.,200.,100.,80.)


def terms(x,k,l,I,r):
    t,mu,q=x
    L=mu+q*(1+b.D/r)
    w=np.clip((l/2+b.beta*t*k+q*b.D/r)/L,0,1)
    a=1-w
    return np.stack([k*w,w*w,(w*w+b.D*a*a/r)/2,k*a,b.X**3*abs(I-b.B*a)**2,
                     b.beta*k*k/L,l*w],axis=-1)


def composite(order):
    v,cold,hot=spectral(b.H,b.tau,b.X,b.T,order)
    _,k,l,I,r=map(np.array,zip(*(b.integrands(x) for x in v)))
    M=np.c_[cold,hot]
    def solve(x):
        return np.sum(M[:,:,None]*terms(x,k,l,I[:,None],r),axis=(0,1))
    return solve


def adaptive(x):
    def fun(v):
        M,*args=b.integrands(v)
        return M @ terms(x,*args)
    cuts=sorted(set([0.,b.h,10.,b.T,b.lam,4*b.lam,x[1]/(x[2]*b.D),inf]))
    value=np.zeros(7)
    for lo,hi in zip(cuts,cuts[1:]):
        part,err=quad_vec(fun,lo,hi,epsabs=2e-12,epsrel=1e-12)
        assert err<1e-7
        value+=part
    return value


def constraints(x,goal,integrate):
    delta,W,E,shift,noise,*_=integrate(x)
    A=b.A-shift
    S=(A-b.X**2*b.B)**2+(b.X*A)**2+noise
    return np.array([delta-x[0],S-b.target,E/goal-1])


def rows():
    grid=composite(128)
    x=[.263,.0764,8e-6]
    for goal in goals:
        x=least_squares(constraints,x,args=(goal,grid),bounds=(1e-10,10.),
                        x_scale='jac',gtol=1e-12,xtol=1e-12,ftol=1e-12).x
        refined=root(constraints,x,args=(goal,adaptive),tol=1e-10)
        assert refined.success
        x=refined.x
        t,mu,q=x
        assert mu+b.C>0 and q>0 and mu+q>0
        delta,W,E,shift,noise,curvature,linear=adaptive(x)
        S=b.s1+b.beta*delta**2+linear+b.C*W
        assert 0<curvature<1
        np.testing.assert_allclose(constraints(x,goal,adaptive),0.,atol=1e-9)
        np.testing.assert_allclose(S,b.target,rtol=1e-9)
        np.testing.assert_allclose(grid(x),adaptive(x),rtol=4e-4,atol=2e-7)
        yield dict(energy_limit=goal,t=t,mu=mu,q=q,curvature=curvature,
                   kinetic_det=1+b.D*W,W=W,variance=S,energy=E)


if __name__=='__main__':
    data=list(rows())
    path=HERE/'budget.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(data)
    with path.open(newline='') as f:
        for row,saved in zip(data,csv.DictReader(f),strict=True):
            assert row.keys()==saved.keys()
            np.testing.assert_allclose(list(row.values()),[float(saved[k]) for k in row],rtol=5e-7)
            print('Budget {energy_limit:.0f}, minimum determinant {kinetic_det:.6f}, '
                  'curvature ratio {curvature:.6f}'.format(**row))
