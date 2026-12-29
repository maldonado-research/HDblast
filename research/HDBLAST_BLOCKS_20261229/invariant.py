"""Rotation-invariant polynomial representation of 2+2 <-> 1+3."""
from collections import Counter, defaultdict
from functools import lru_cache
from math import lgamma, log, exp, sqrt

import numpy as np
from scipy.sparse import csr_matrix

cache=lru_cache(None)


@cache
def basis(b,c,j=0):
    # Indices 0,1,2 represent tr(C^2),tr(C^3),tr(C^4).
    # Indices 3..6 represent b.C^k.b at k=0..3.
    if b<0 or c<0 or b%2:
        return ()
    if j==7:
        return ((),) if b==c==0 else ()
    x,y=(0,j+2) if j<3 else (2,j-3)
    return tuple((j,)*m+t for m in range(1+(b//2 if x else c//y))
                 for t in basis(b-m*x,c-m*y,j+1))


@cache
def moment(q,p):
    # Wick mean over b then C. q,p contain powers, not invariant indices.
    if 1 in p:
        return 0.
    if 0 in p:
        return 4*moment(q,p[1:])
    def avg(u,v):
        return moment(tuple(sorted(u)),tuple(sorted(v)))
    if q:
        n,*r=q
        return avg(r,p+(n,))+2*sum(avg(r[:i]+r[i+1:]+[n+k],p) for i,k in enumerate(r))
    if not p:
        return 1.
    n,*r=p
    a=sum(avg((),r+[k,n-2-k]) for k in range(n-1))/2
    a+=(n-1)*avg((),r+[n-2])/4
    for i,k in enumerate(r):
        t=r[:i]+r[i+1:]
        a+=k*(avg((),t+[n+k-2])-avg((),t+[n-1,k-1])/4)
    return a


def wick(s):
    return moment(tuple(i-3 for i in s if i>=3),tuple(i+2 for i in s if i<3))


@cache
def reduce_q(k):
    if k<4:
        return (((k+3,),1.),)
    return tuple((a+x,u*v) for a,u,d in (((0,),.5,2),((1,),1/3,3),((2,),.25,4),((0,0),-.125,4))
                 for x,v in reduce_q(k-d))


@cache
def pair(s,up):
    ans=defaultdict(float)
    def add(t,x):
        ans[tuple(sorted(t))]+=x
    for i,h in enumerate(s):
        r=s[:i]+s[i+1:]
        if up:
            if h<3:
                continue
            l=h-3
            if l:
                add(r+(l-1,),2)
            for j,k in enumerate(r):
                if k>=3:
                    for t,w in reduce_q(l+k-2):
                        add(r[:j]+r[j+1:]+t,4*w)
        elif h<3:
            j=h+2
            add(r+(j+2,),j)
            if j>2:
                add(r+(3,j-3),-j/4)
        else:
            j=h-3
            for l in range(j):
                add(r+(3+l,j+2-l),1)
            if j:
                add(r+(3,j+2),-j/4)
    return tuple((k,v) for k,v in ans.items() if v)


def scale(t,d):
    # Norm of a radial power, smoothly continued to odd t.
    return exp((t*log(2)+lgamma(1+t/2)+lgamma((d+t)/2)-lgamma(d/2))/2)


def build(N,E):
    groups={}
    index={}
    norm={}
    coords=[]
    for a in range(N+1):
        c=E-2*N+a
        b=N-a-c
        start=len(coords)
        for s in basis(b,c):
            index[a,s]=len(coords)
            coords.append((a,s))
        if len(coords)>start:
            groups[a]=slice(start,len(coords))
            norm[a]=scale(b,4)*scale(c,9)
    initial=sorted(k for k in groups if k%2==0)
    shape=(len(coords),len(initial))
    L=np.zeros(shape)
    R=np.zeros(shape)
    for j,a in enumerate(initial):
        sl=groups[a]
        c=E-2*N+a
        b=N-a-c
        phase=(-1)**(a//2)
        R[index[a,(0,)*(c//2)+(3,)*(b//2)],j]=phase
        L[sl,j]=[phase*wick(s)/wick((0,)*(c//2)+(3,)*(b//2)) for k,s in coords[sl]]
    assert np.allclose(L.T@R,np.eye(len(initial)),rtol=0,atol=2.e-12)
    ii,jj,xx=[],[],[]
    for i,(a,s) in enumerate(coords):
        for jump in (1,-1):
            if a+jump<0:
                continue
            for t,w in pair(s,jump>0):
                ii.append(index[a+jump,t])
                jj.append(i)
                xx.append(jump*sqrt(max(a,a+jump))*norm[a+jump]/norm[a]*w)
    K=csr_matrix((xx,(ii,jj)),shape=(len(coords),len(coords)))
    return K,L,R,initial,groups
