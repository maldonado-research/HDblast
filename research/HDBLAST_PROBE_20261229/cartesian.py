"""Independent Cartesian axis splitting check for one quartic mixing operator."""
import csv
from math import comb, exp, lgamma, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

ROOT = Path(__file__).resolve().parent
dims = {'adapt':(12,9,9), 'full':(18,14,16), 'large':(16,12,12), 'three':(12,9,9)}
with (ROOT/'moments.csv').open() as src:
    expected = {(r['run'],r['stage'],int(r['n'])): (int(r['n'])*float(r['Q'])+float(r['P'])/int(r['n'])-1)/2
                for r in csv.DictReader(src)}


def matmul(a,v,axis):
    return np.moveaxis(np.tensordot(a,v,axes=(1,axis)),0,axis)


def poch(d,k):
    """Coefficient of z**k in (1-z)**(-d/2)."""
    if d == 0:
        return float(k == 0)
    return exp(lgamma(k+d/2)-lgamma(d/2)-lgamma(k+1))


def local(n,tag):
    d=n*n
    m=dims[tag][n-1]
    f=sqrt(n*n+.21*10**2) if tag=='three' else sqrt(n*sqrt(n*n+9*10**2))
    k=np.arange(m)
    _,V=eigh_tridiagonal((2*k+d/2)/f,np.sqrt(k[1:]*(k[:-1]+d/2))/f)
    # Extract a named Cartesian oscillator from n=1 and 3 and two from n=2.
    # All other oscillators form their own radial singlet.
    side=2*m+2
    w=np.zeros((side,side if n==2 else 1,m,m))
    for j in range(m):
        for a in range(j+1):
            for b in range(j+1-a if n==2 else 1):
                h=j-a-b
                w[2*a,2*b,h,j]=sqrt(poch(1,a)*poch(1,b)*poch(d-1-(n==2),h)/poch(d,j))
    w=w@V
    def gram(y):
        b=y.reshape(-1,m)
        return b.T@b
    assert np.allclose(gram(w),np.eye(m),rtol=1.e-12,atol=1.e-12)
    b=np.diag(np.sqrt(np.arange(1,side)),1)
    a=.5*((sqrt(n/f)+sqrt(f/n))*b+(sqrt(n/f)-sqrt(f/n))*b.T)
    minus=matmul(a,w,0)
    plus=matmul(a.T,w,0)
    number=gram(minus)
    assert np.allclose(gram(plus)-number,np.eye(m),rtol=1.e-11,atol=1.e-11)
    if n==2:
        # Each of nine traceless tensors has same norm on singlets as T12=T21=1/sqrt(2).
        minus=matmul(a,minus,1)
        plus=matmul(a.T,plus,1)
    ann_squared=plus.reshape(-1,m).T@minus.reshape(-1,m)
    return number,gram(minus),gram(plus),ann_squared,ann_squared.T


def calculate(tag,b,code,data):
    key=f'B10b{b}_{tag}'
    data=data.reshape(-1,*dims[tag])
    mats=[local(n,tag) for n in (1,2,3)]
    def avg(*indices):
        u=data
        for n,i in enumerate(indices):
            if i is not None:
                u=matmul(mats[n][i],u,n+1)
        r=np.vdot(data,u)
        if 3 in indices: return r
        assert abs(r.imag)<1.e-10
        return r.real
    occ=(avg(0),avg(None,0),avg(None,None,0))
    for n,x in enumerate(occ,1):
        assert abs(x-expected[key+'_150','pulse' if code=='p' else 'ground',n])<1.e-9
    f=18*avg(2,1,2)
    r=18*avg(1,2,1)
    uncorrelated_groups=18*(avg(2)*avg(None,1)*avg(None,None,2)-avg(1)*avg(None,2)*avg(None,None,1))
    x,y,z=occ
    thermal=18*((1+x)*y*y*(1+z)-x*(1+y)**2*z)
    cr=18*avg(4,3,4)
    assert abs(cr)**2<=f*r+1.e-9
    odd=f+r+2*cr.real
    assert odd>=0.
    return dict(forward=f,reverse=r,independent=uncorrelated_groups,product_thermal=thermal,
                cross_re=cr.real,cross_im=cr.imag,odd=odd)
