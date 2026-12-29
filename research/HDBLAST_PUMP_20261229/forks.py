"""Moment evolution on a common unforced geometry. Compare at identical radius."""
import csv
from pathlib import Path
import os
import sys
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

root = Path(__file__).resolve().parent


def read(file):
    with (root/file).open() as f:
        return list(csv.DictReader(f))


def moments(z,n,w):
    shift=(w*w-n*n)/(w+n)
    d=1-abs(z)**2
    N=abs(shift+(w+n)*z)**2/(4*w*n*d)
    a=(w/n)*(z.real+abs(z)**2)/d+shift/(2*n)-N
    c=-z.imag/d
    np.testing.assert_allclose(a*a+c*c,N*(1+N),atol=1.e-13)
    return N,a,c


def thermal(n,w,E):
    def N(t):
        return np.exp(-t*w)/(-np.expm1(-t*w))
    beta=brentq(lambda t: (n*n*w)@N(t)-E,1.e-6,100.,xtol=1.e-14)
    return beta,N(beta)


def fork(row,z):
    x,p,g,E,H,L=map(float,(row[k] for k in ('x','p','g','E','H','eta')))
    n=np.arange(1.,len(z)+1)
    w=np.sqrt(n*n+(g*x)**2)
    N,a,c=moments(z,n,w)
    zero=n*0.
    r=np.sqrt(N*(1+N))*np.sign(x*p)
    b,F=thermal(n,w,E)
    cases={'original':(N,a,c),'max':(N,r,zero),'min':(N,-r,zero),
           'inverted':(N,-a,-c),'dephased':(N,zero,zero),'Gibbs':(F,zero,zero),
           'vacuum':(zero,zero,zero),'quiet':(thermal(n,n,H)[1],zero,zero)}
    for name,(nu,A,C) in cases.items():
        x0,p0=x,p
        if name=='quiet':
            x0=p0=0.
        if name=='vacuum':
            p0=np.copysign(np.sqrt(2*H-x*x),p)
        y=np.r_[x0,p0,nu,A,C]

        def facts(y):
            x,p=y[:2]
            nu,a,c=y[2:].reshape(3,-1)
            w2=n*n+(g*x)**2
            w=np.sqrt(w2)
            D=(n*n/w)@(nu+a)
            return x,p,nu,a,c,w2,w,D

        def rhs(t,y):
            x,p,nu,a,c,w2,w,D=facts(y)
            h=g*g*x*p/w2
            return np.r_[p,-x*(1+g*g*D),h*a,2*w*c+h*(nu+.5),-2*w*a]

        def values(y):
            x,p,nu,a,c,_,w,D=facts(y)
            E=(n*n*w)@nu
            return E,g*g*x*p*D,abs(E+.5*(x*x+p*p)-H),nu*(nu+1)-a*a-c*c

        E0,J0,h0,i0=values(y)
        sol=solve_ivp(rhs,(0.,L),y,method='DOP853',rtol=3.e-11,atol=1.e-16,
                      max_step=.6/n[-1])
        assert sol.success
        last=sol.y[:,-1]
        E4,J4,h4,i4=values(last)
        assert max(h0,h4)<1.e-8 and max(abs(i4-i0))<1.e-10
        if name=='original':
            np.testing.assert_allclose([*last[:2],E4],
                 [float(row['end_'+k]) for k in ('x','p','E')],atol=2.e-6,rtol=2.e-6)
        yield dict(run=row['run'],state=name,H=H,E0=E0,J0=J0,E4=E4,x4=last[0],p4=last[1],
                   J4=J4,hdef=max(h0,h4),idef=max(abs(i4-i0)))


def generate():
    raw=read('modes.csv')
    for row in read('start.csv'):
        z=np.array([complex(float(t['re']),float(t['im'])) for t in raw if t['run']==row['run']])
        assert len(z)==int(row['M'])
        yield from fork(row,z)


if __name__=='__main__':
    rows=list(generate())
    if '--write' in sys.argv:
        with (root/'forks.csv').open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    else:
        for r,t in zip(rows,read('forks.csv'),strict=True):
            for k,v in r.items():
                if isinstance(v,str):
                    assert t[k]==v
                else:
                    np.testing.assert_allclose(v,float(t[k]),atol=1.e-10,rtol=1.e-9)
    print('Post-drive comparisons',len(rows))
