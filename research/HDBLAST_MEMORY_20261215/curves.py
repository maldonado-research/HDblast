"""Regenerate the finite time comparison in the interactive report."""
from pathlib import Path
import json
from runpy import run_path
import numpy as np
from scipy.linalg import eigh
d=run_path(str(Path(__file__).resolve().parents[1]/"HDBLAST_TRANSFER_20261215/grid.py"))
g,c,s=d['graph']("B")
E,N,z=d['measurements']("B",1.)
obs=np.array([N[1],E[1:].sum(axis=0),E[0,0]-E[0],z])
def evo(A,W,t):
 A=A*np.minimum.outer(W,W)
 G=(A-np.diag(A.sum(0)))/np.sqrt(np.outer(W,W))
 lam,U=eigh(G)
 B=(U[0,:,None]*np.exp(lam[:,None]*t))
 return np.sqrt(W[:,None]/W[0])*(U@B)
def calc(d0,L,t):
 w=np.rint(d0*((20-z)/20)**2).astype(int)
 h=(c+L*s).toarray()
 b=2*h*h/(1+4*h*h)
 q=evo(b,w,t)
 p=np.zeros_like(q)
 mprev=0
 for m in sorted(set(w[w<=d0])):
  ix=w>=m
  a=b[np.ix_(ix,ix)]
  p[ix]+=evo(a,np.ones(ix.sum()),t)*(m-mprev)/d0
  mprev=m
 return np.array([obs@p,obs@q])
def curves():
    times=np.arange(641)/80.
    data={}
    for n in [16,64,400]:
        y=calc(n,1,times)-calc(n,0,times)
        assert np.max(abs(y[:,1,:]-y[:,2,:]-y[:,3,:]))<1.e-10
        assert y[0,1,310]>.011 and y[1,1,310]<-.009
        clean=y.transpose(0,2,1).round(10)
        clean[abs(clean)<1.e-11]=0
        data[str(n)]=dict(zip(['aligned','fresh'],clean.tolist()))
    return data


if __name__=='__main__':
    print(json.dumps(curves(),separators=(',',':')))
