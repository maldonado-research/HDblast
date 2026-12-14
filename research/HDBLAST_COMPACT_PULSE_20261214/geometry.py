"""Independent landing and derivative checks on the time-dependent histories."""
from math import exp, sqrt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

def estimate(geo,L,n):
    # All times are relative to the common launch epoch.
    a=geo.antiderivative()
    I=lambda x:a(x)[...,3]-a(0.)[3]
    u,g=roots_legendre(n)
    u=(1+u)/2
    g=g/2
    x=L*u
    j=I(x)
    m=g@np.expm1(-j)
    s=g@np.expm1(j)
    # (U/L)^2 - 1 without subtracting two nearly equal times.
    delta=4*g@np.sinh(j/2)**2+m*s
    excess=L*delta/(sqrt(1+delta)+1)
    ratio=(1+s)/(1+m)
    target=ratio*x*(np.exp(-I(x[:,None]*u))@g)
    z=x.copy()
    for _ in range(4):
        z+=(target-z*(np.exp(I(z[:,None]*u))@g))*np.exp(-I(z))
    assert np.all(x<=z) and np.all(z<L)
    width=z-x
    data=geo(x[:,None]+width[:,None]*u)
    k=6*data[...,2]*data[...,0]**2-1
    correction=width**2/4*(k@(g*(1-u)))
    return excess,excess-L*sqrt(ratio)*g@(np.exp(-j)*correction)

def run(w,line):
    rays=w.load('slopes',w.PAST)
    rows=[]
    for case in ('0-16384','1-16384'):
        for R in [-.3,.3]:
            nodes=np.linspace(-.001,.107,1025)
            geo=CubicSpline(nodes,w.bg.background(line,case,R,nodes,geometry=True),extrapolate=False)
            U,_,_,_,H=geo(0.)
            data=[]
            for j,q in enumerate([3/235,23/235]):
                f,logb,_,v=rays.shoot(geo,0.,q)
                L,Lstar,jac=v
                K=((35*Lstar-19*L+jac)*U-9*H)/35
                def diff(h):
                    p=rays.shoot(geo,h,q,f)
                    m=rays.shoot(geo,-h,q,f)
                    return np.array([p[1]-m[1],rays.shoot(geo,h,q)[1]-rays.shoot(geo,-h,q)[1],
                                     m[2]-p[2]])/(2*h)
                check=(4*diff(q*.001)-diff(q*.002))/3
                assert np.all(abs(v-check)<[2e-10,2e-10,4e-8])
                before,after=estimate(geo,f,48)
                assert max(abs(np.array([before,after])-estimate(geo,f,24)))<1e-17
                gain=q-f
                # Allow a separate floor for the double precision shooting comparison.
                assert abs(after-gain)<.0032*.034**2*f**7+3e-15
                assert 0<before-after<.0077*.034**2*f**5
                data.append((exp(logb),K))
                rows.append(dict(case=case,R=R,receiver=['near','far'][j],gain=gain,
                                 fifth=before,seventh=after,b=exp(logb),drift=K))
            (bn,kn),(bf,kf)=data
            for row in rows[-2:]:
                row.update(D_ppm=1e6*(1-bf/bn),D_slope_ppm=1e6*bf/bn*(kn-kf))
    return rows
