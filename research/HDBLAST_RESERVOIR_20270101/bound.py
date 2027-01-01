"""Global determinant minimum at one boundary, verified via a dual inequality."""
import csv
from math import pi, sqrt, inf
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad_vec
from scipy.special import roots_legendre

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from transfer import project, results

with (HERE/'thresholds.csv').open(newline='') as fp:
    example, = (row for row in csv.DictReader(fp)
                if float(row['X'])==2 and float(row['tau'])==.00343)
H,tau,T,X,target=(float(example[key]) for key in ['H','tau','T_over_H','X','required'])
h,kappa,beta,D=1.5,1/(H*tau),1+X**2,(1+X**2)/X**3
lam,g=kappa-h,np.array([10.,.05])/H
A,b,c=project(H,tau,X)
B,A1=sum(b),A-g.sum()*c
C,coef=X**3*B**2,beta*A1-X*X*B
s1=results(H,tau,X,T,1,96)['variance']
n=np.arange(0,2*len(b),2)
terms=(n+2*h)*b
U=sum(abs(terms)/(n+h))


def integrands(v):
    I=np.sum(terms/(n+h-1j*v))
    thermal=np.array([1.,1/np.tanh(v/(2*T))])
    measure=2/pi*g*kappa**2*v*thermal/((v*v+h*h)*(v*v+lam*lam))
    k=I.imag/thermal
    linear=2*coef*k-2*X**3*B*(B-I.real)
    return measure,k,linear,I,thermal/v


def solve(order):
    # Piecewise quadrature split explicitly at changes of the active set.
    nodes,weights=roots_legendre(order)
    breaks=[0.,h,10.,T,lam,4*lam]
    def pieces(t):
        def slope(v):
            _,k,linear,_,_=integrands(v)
            return linear+2*beta*t*k
        probes=np.geomspace(1e-6,1e6,96)
        values=np.array([slope(v) for v in probes])
        cuts=breaks.copy()
        for j,p in zip(*np.where(values[:-1]*values[1:]<0)):
            cuts.append(brentq(lambda v:slope(v)[p],probes[j],probes[j+1]))
        cuts=np.unique(cuts)
        half=np.diff(cuts)[:,None]/2
        v=np.r_[(cuts[:-1,None]+half*(1+nodes)).ravel(),2*cuts[-1]/(nodes+1)]
        dv=np.r_[(half*weights).ravel(),2*cuts[-1]*weights/(nodes+1)**2]
        M,k,l,_,_=map(np.array,zip(*(integrands(x) for x in v)))
        M*=dv[:,None]
        p=np.maximum(0.,l+2*beta*t*k)
        mu=(M*k*p).sum()/(2*t)
        w=p/(2*mu)
        W=(M*w*w).sum()
        return s1+(M*w*l).sum()+beta*t*t+C*W-target,mu,W
    t=brentq(lambda t:pieces(t)[0],.24,.29,xtol=1e-14)
    _,mu,W=pieces(t)
    return t,mu,W


def verify():
    t,mu,W=solve(96)
    np.testing.assert_allclose([t,mu,W],solve(48),rtol=1e-8)
    # Closed upper bound for w using |Re I|<=U and |Im I|<=U/2.
    cap=((abs(coef)+beta*t)*U+2*X**3*B*(U-B))/(2*mu)
    assert B>0 and cap<1
    def integrand(v):
        M,k,l,I,r=integrands(v)
        w=np.maximum(l+2*beta*t*k,0)/(2*mu)
        a=1-w
        return M @ np.stack([k*k,k*w,w*w,k*a,
                              X**3*abs(I-B*a)**2,(w*w+D*a*a/r)/2],axis=1)
    cuts=[0.,h,10.,T,lam,4*lam,inf]
    vals=np.zeros(6)
    for lo,hi in zip(cuts,cuts[1:]):
        part,err=quad_vec(integrand,lo,hi,epsabs=1e-12,epsrel=1e-13)
        assert err<1e-8
        vals+=part
    kk,tw,Ww,offset,noise,E=vals
    s=(A-offset-X**2*B)**2+X**2*(A-offset)**2+noise
    np.testing.assert_allclose([tw,Ww,s],[t,W,target],rtol=1e-9)
    assert mu>beta*kk
    print('t, mu, beta||k||^2, w bound',t,mu,beta*kk,cap)
    print('W, determinant, S, E',W,1+D*W,s,E)
    print('S(1), slope, intercept',s1,mu+C,s-(mu+C)*W)
    print('S upper at det=2',s+(mu+C)*(1/D-W))
    a,b1,c1=[float(example[k]) for k in ['s2','s1','s0']]
    alpha=brentq(lambda x:(a*x+b1)*x+c1-target,0,1)
    print('Best common crossing',alpha,results(H,tau,X,T,alpha,96))


if __name__=='__main__':
    verify()
