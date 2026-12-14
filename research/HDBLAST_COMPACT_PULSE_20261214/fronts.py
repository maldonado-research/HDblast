"""Angular reach at two observation clocks for two independent launch epochs."""
from fractions import Fraction as F
from math import ceil, floor, exp, sinh
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

START=(F(0),F('.030'))
END=(F('.056'),F('.096'))
CORNERS=[(e,f) for e in START for f in END]

def cross(x):
    return (x[1]-x[0])-(x[3]-x[2])

def gain(table,group,e,f):
    """Fixed-endpoint version of the interval moment calculation."""
    L=f-e
    i=int(e/table.D_MIN)
    j=int(f/table.D_MIN)
    assert i==int(e/table.D_MAX) and j==int(f/table.D_MAX)
    cuts=[(e,e)]+[(n*table.D_MIN,n*table.D_MAX) for n in range(i+1,j+1)]+[(f,f)]
    wlo=[y[0]-x[1] for x,y in zip(cuts,cuts[1:])]
    whi=[y[1]-x[0] for x,y in zip(cuts,cuts[1:])]
    panels=[group[34+n,35+n] for n in range(i,j+1)]
    a,b=table.band(group[34,39],'A')
    lo=[max(a,table.band(row,'A')[0]) for row in panels]
    hi=[min(b,table.band(row,'A')[1]) for row in panels]
    assert all(a<=u<=v<=b for u,v in zip(lo,hi))
    v,t=table.moments(wlo,lo)
    V,T=table.moments(whi,hi)
    upper=(V+T/(1-(b*L)**2/30))/(2*L)
    lower=(v+t)/(2*L+upper)-F('.0077')*b*b*L**5
    assert 0<lower<upper
    return lower,upper

def bounds(table):
    rows=[]
    for key,group in table.archive().items():
        corners=[gain(table,group,e,f) for e,f in CORNERS]
        low=cross([v[i] for v,i in zip(corners,[1,0,0,1])])
        high=cross([v[i] for v,i in zip(corners,[0,1,1,0])])
        assert 0<low<high
        row=dict(zip(table.KEY,key))
        row.update(minimum=floor(low*10**15),maximum=ceil(high*10**15))
        rows.append(row)
    return rows

def run(w,line,geometry,bands):
    rays=w.load('slopes',w.PAST)
    rows=[]
    for case in ('0-16384','1-16384'):
        for R in [-.3,.3]:
            nodes=np.linspace(-.001,.107,1025)
            values=w.bg.background(line,case,R,nodes,geometry=True)
            geo=CubicSpline(nodes,values,extrapolate=False)
            def solve(e,f):
                lam=.5*geo(e)[3]*(f-e)
                for _ in range(7):
                    p,_=rays.propagate(geo,e,f,lam,False)
                    if abs(p[0])<1e-16:
                        break
                    lam-=p[0]/(exp(p[1])*p[3])
                else:
                    raise AssertionError('shooting failed')
                k=sinh(lam)*sinh(-p[1])/p[3]
                assert .0000148*(f-e)<k<.00030*(f-e)
                return p[2],k
            def integral(n):
                u,g=roots_legendre(n)
                es=.015*(1+u)
                fs=.076+.020*u
                return .015*.020*sum(g[i]*g[j]*solve(e,f)[1]
                    for i,e in enumerate(es) for j,f in enumerate(fs))
            val=integral(6)
            assert abs(val-integral(4))<5e-16
            hits=[]; estimates=[]
            for e,f in CORNERS:
                e,f=float(e),float(f)
                hits.append(solve(e,f)[0])
                shifted=CubicSpline(nodes-e,values,extrapolate=False)
                estimates.append(geometry.estimate(shifted,f-e,48)[1])
            actual=cross(hits)
            shell=cross(estimates)
            assert abs(actual-val)<3e-15
            assert abs(actual-shell)<sum(.0032*.034**2*float(f-e)**7 for e,f in CORNERS)+3e-15
            matching=[r for r in bands if r['case']==case and float(r['R_min'])<=R<=float(r['R_max'])]
            assert len(matching)==2
            assert all(r['minimum']<=actual*1e15<=r['maximum'] for r in matching)
            rows.append(dict(case=case,R=R,theta11=hits[0],theta12=hits[1],
                             theta21=hits[2],theta22=hits[3],contrast=actual,
                             via_jacobi=val,via_shell=shell))
    return rows
