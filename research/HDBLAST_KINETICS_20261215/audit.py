"""Numerical stress test of directed bounds. See spectrum.md."""
from pathlib import Path
import runpy
from array import array
import numpy as np
from scipy.special import exp1
from scipy.interpolate import CubicSpline
from fractions import Fraction as F
ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Enable assertions')
v = runpy.run_path(str(ROOT/'volterra_check.py'))
check = runpy.run_path(str(ROOT/'enclosure.py'))
snap = []


def save(*xs):
    snap.append(np.array([x/(10**24) for x in xs]))


low, high = check['kernel']()
S=10**24
k_lo=(1-np.sqrt(.9996))/4
k_hi=(1+np.sqrt(.9996))/4
def observed(fn):
    zvals=array('d')
    vals=array('d')
    def wrapper(z):
        a=fn(z)
        zvals.append(z/S)
        vals.append(a/S)
        return a
    return wrapper,zvals,vals
L,Z0,V0=observed(low)
H,Z1,V1=observed(high)
size=1024
b0,b1,d0,d1=check['bound'](size,L,H,save)
assert b0*F('.54')**4>F('.004695')**4
assert (F('.541')*d1)**4<F('.03621')**4*b0**3
for (zvals,vals,sign) in ((Z0,V0,1),(Z1,V1,-1)):
    z=np.array(zvals)
    vals=np.array(vals)
    zero=z==0
    y=np.where(zero,1.,z)
    exact=np.where(zero,np.log(k_hi/k_lo),exp1(y/k_hi)-exp1(y/k_lo))/(k_hi-k_lo)
    margin=sign*(exact-vals)
    print('kernel count, min margin, max margin',len(z),min(margin),max(margin))
    assert margin.min()>0 and len(zvals)==size**2//2 + (size//2 if sign<0 else -size//2)
n=np.linspace(0,.01,2*size+1)
rate=v['rate'](n)
births=v['BirthIntegral'](n,96)
slopes=np.zeros_like(n)
for _ in range(28):
    optical=CubicSpline(n,slopes).antiderivative()
    slopes=rate*births.moments(optical)
R,N,U=births.moments(optical,True)
I=8*v['C']*(-np.expm1(-n)-n*np.exp(-n))
D=I-N
B=v['C']*n**2-U
w=np.array(snap).T
for j,name,x in ((0,'slope starts',slopes[0:-1:2]), (0,'slope mids',slopes[1::2]), (0,'slope ends',slopes[2::2]), (2,'optical',optical(n)[2::2]),(4,'D',D[2::2]),(6,'B',B[2::2]),(8,'I',I[2::2])):
    r=np.minimum(x-w[j],w[j+1]-x)
    print(name,'min margin',r.min(),'idx',np.argmin(r),'violations',sum(r<0))
    assert r.min()>=0
