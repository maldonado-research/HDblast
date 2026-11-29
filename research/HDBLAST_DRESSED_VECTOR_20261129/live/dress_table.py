"""Finite-mass spin-one partial-wave table for two elastic prescriptions."""
import argparse
import json
from pathlib import Path

import numpy as np

MASS = 8300.
M = 1./MASS
WIDTH = 0.035
G2 = 12.*np.pi*WIDTH
PAIRS = [(0,0),(0,1),(0,3),(1,1),(1,2)]


def matrix(a,b,c,d,e):
    return np.array([[a,b,-b,c],[b,d,e,-b],[-b,e,d,b],[c,-b,b,a]])


def moments(r):
    if r < .1:
        # Integrals of 1, u, u^2 over 1+r*u, evaluated by their convergent series.
        acc = np.zeros(3)
        for k in range(17,-1,-1):
            acc = 1./(k+np.arange(1,4))-r*acc
        return tuple(acc)
    i0 = np.log1p(r)/r
    i1 = (1.-i0)/r
    return i0, i1, (.5-i1)/r


def coefficients(x):
    """Five complex components of C=48*pi*(a_dressed-a_additive)/(g^2*beta*x)."""
    if x <= 2*M:
        return np.zeros((2,5),dtype=complex)
    s=x*x
    r=(x-2*M)*(x+2*M)
    beta=np.sqrt(r)/x
    f0,f1,f2=moments(r)
    m2=M*M
    b=beta*G2/(16*np.pi)*matrix(
        (2*s-4*m2)*f0+(-4*s+4*m2)*f1+8*m2*f2,
        -2*np.sqrt(2)*M*x*(f1-f2),4*m2*(f1-2*f2),
        2*(s-2*m2)*(f0-2*f1+f2),-4*m2*f2)
    v=np.array([-M/x,1/np.sqrt(2),-1/np.sqrt(2),M/x])/np.sqrt(1+2*m2/s)
    d=(s-1)/(WIDTH*(s+2*m2)*beta)
    l=-1/(d+1j)
    vals,vecs=np.linalg.eigh(b)
    cayley=vals/(1-1j*vals)
    # Subtract B and the isolated pole algebraically before floating-point evaluation.
    bg_delta=(vecs*(1j*vals*cayley))@vecs.T
    norm=np.hypot(1,vals)
    phase_minus_one=-vals**2/(norm*(norm+1))+1j*vals/norm
    duv=vecs@(phase_minus_one*(vecs.T@v))
    def outer_update(delta):
        prod=np.outer(v,delta)
        return prod+prod.T+np.outer(delta,delta)
    phase_delta=bg_delta+l*outer_update(duv)
    rv=vecs@((1j*cayley)*(vecs.T@v))
    h=v@rv
    mu=-1/(d+1j*(1+h))
    k_delta=bg_delta+mu*outer_update(rv)+(1j*h*mu*l)*np.outer(v,v)
    scale=48*np.pi/(G2*beta*x)
    return scale*np.array([[a[i,j] for i,j in PAIRS] for a in (phase_delta,k_delta)])


def frobenius(c):
    return np.sqrt(np.sum(abs(c)**2*np.array([2,8,2,2,2]),axis=-1))


def nodes(refine):
    # Resolve the narrow resonance and the velocity onset separately from the outer log mesh.
    return np.unique(np.r_[2*M,(2*M)*(1+np.geomspace(1.e-10,.2,20*refine)),
        np.geomspace(2*M,256.,850*refine),np.linspace(.80,1.2,610*refine),1.,256.])


def build(output,refine):
    xs=nodes(refine)
    cs=np.array([coefficients(x) for x in xs])
    # Table columns x, phase pairs (re,im), K pairs (re,im) in the order in PAIRS.
    table=np.column_stack([xs,cs.copy().view(float).reshape(len(xs),20)])
    np.savetxt(output,table,fmt='%.17g')
    return xs,cs


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,required=True)
    cli.add_argument('--refine',type=int,default=2,choices=(1,2,4))
    args=cli.parse_args()
    xs,cs=build(args.output,args.refine)
    print('nodes',len(xs),'norm ceilings (phase,K)',frobenius(cs).max(axis=0))
