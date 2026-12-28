"""Independent transfer matrices on the sampled background."""
from math import sqrt
import numpy as np
from scipy.interpolate import CubicHermiteSpline


def potential(data, coupling=1., threshold=.0055):
    R,t,k=(data[name] for name in ('R','phase','k'))
    f=np.stack([data[key] for key in 'abcd'])
    v=np.stack([data['v'+key] for key in 'abcd'])
    excess=np.maximum((f*f).sum(axis=0)/threshold**2-1,0.)
    W=coupling**2*R**2*excess**3
    derivative=2*k*R*W+6*coupling**2*R**3*excess**2*(v*f).sum(axis=0)/threshold**2
    assert W[0]==W[-1]==0
    return CubicHermiteSpline(t,W,derivative,extrapolate=False)


def evolve(V,modes=512,refine=1):
    """Fourth order commutator-free Gauss product acting on q and p."""
    n=np.arange(1.,modes+1)
    q=1/np.sqrt(2*n)
    p=-1j*n*q
    x=V.x
    t=(x[:-1,None]+np.diff(x)[:,None]*np.arange(refine)/refine).ravel()
    h=np.diff(np.r_[t,x[-1]])
    early=V(t+h*(.5-sqrt(3)/6))
    late=V(t+h*(.5+sqrt(3)/6))
    avg=(early+late)/2
    offset=(early-late)/sqrt(3)
    for dt,v,w in zip(h/2,avg+offset,avg-offset):
        for a in (v,w):
            freq=np.sqrt(n*n+a)
            c=np.cos(freq*dt)
            s=np.sin(freq*dt)
            q,p=c*q+(s/freq)*p,c*p-(s*freq)*q
    assert max(abs((q*p.conj()-p*q.conj())-1j))<1.e-8
    return abs((n*q-1j*p)/np.sqrt(2*n))**2
