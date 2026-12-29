"""Reduced boson annihilators on S^3. All SU(2) labels are twice the spin."""
from math import sqrt, factorial as f
from functools import lru_cache
from collections import defaultdict
from itertools import product
import numpy as np
import scipy.sparse as sp
cache=lru_cache(None)
zero=(0,0,0)
sing=(0,0)


@cache
def spins(a,b):
    return range(abs(a-b),a+b+1,2)


@cache
def cg(a,b,c,m,n):
    if c not in spins(a,b) or abs(m+n)>c or abs(m)>a or abs(n)>b:
        return 0.
    u,v,w=(a+b-c)//2,(a-b+c)//2,(-a+b+c)//2
    k,l=(a-m)//2,(b+n)//2
    d=(c+m+n)//2
    p=(c+1)*f(u)*f(v)*f(w)/f(u+v+w+1)
    p*=f(k)*f(a-k)*f(l)*f(b-l)*f(d)*f(c-d)
    return sqrt(p)*sum((-1)**z/(f(z)*f(u-z)*f(k-z)*f(l-z)*f(v-k+z)*f(w-l+z))
                       for z in range(max(0,k-v,l-w),min(u,k,l)+1))


@cache
def swap(z,j,h,a,b,c):
    # ((z,j)a,h)c against ((z,h)b,j)c at maximum magnetic number.
    s=0.
    for m in range(-j,j+1,2):
        for n in range(-h,h+1,2):
            r=c-m-n
            if abs(r)<=z:
                s+=cg(z,j,a,r,m)*cg(a,h,c,r+m,n)*cg(z,h,b,r,n)*cg(b,j,c,r+n,m)
    return 0. if abs(s)<2.e-14 else s


@cache
def lower(t,j):
    assert t[j-1]>0
    return tuple(x-(j==i) for i,x in enumerate(t,1))


@cache
def multiplicity(t):
    if t==zero:
        return {sing:1}
    h=next(i for i,x in enumerate(t,1) if x)
    m=defaultdict(int)
    for (a,b),d in multiplicity(lower(t,h)).items():
        for p in spins(a,h):
            for q in spins(b,h):
                m[p,q]+=d
    # If there are h bosons of the chosen species, symmetrize via the symmetric
    # power character, not a tensor power.
    if t[h-1]==1:
        return dict(m)
    u=list(t)
    u[h-1]=0
    m.clear()
    for (a,b),d in multiplicity(tuple(u)).items():
        for (r,s),n in symmetric(h,t[h-1]).items():
            for p in spins(a,r):
                for q in spins(b,s):
                    m[p,q]+=d*n
    return dict(m)


@cache
def symmetric(j,n):
    w=[defaultdict(int) for _ in range(n+1)]
    w[0][0,0]=1
    for x,y in product(range(-j,j+1,2),repeat=2):
        for k in range(n):
            for (a,b),m in w[k].items():
                w[k+1][a+x,b+y]+=m
    a=w[-1]
    out={}
    for p,q in product(range(j*n%2,j*n+1,2),repeat=2):
        d=a[p,q]-a[p+2,q]-a[p,q+2]+a[p+2,q+2]
        if d:
            assert d>0
            out[p,q]=d
    return out


@cache
def channels(t,L,j):
    m=multiplicity(lower(t,j))
    pos={}
    k=0
    for a in spins(L[0],j):
        for b in spins(L[1],j):
            if (a,b) in m:
                n=m[a,b]
                pos[a,b]=slice(k,k+n)
                k+=n
    return pos,k


@cache
def chosen(t):
    return next(i for i,x in enumerate(t,1) if x)


def gram(t,L,j,h):
    # Remove j after creating h. Rows index j parents, columns h parents.
    row,m=channels(t,L,j)
    col,n=channels(t,L,h)
    G=np.eye(m,n) if j==h else np.zeros((m,n))
    u,v=lower(t,h),lower(t,j)
    if not u[j-1]:
        return G
    for a,ca in col.items():
        X=ann(u,a,j)
        for b,rb in row.items():
            Y=ann(v,b,h)
            for z in X.keys() & Y.keys():
                w=swap(z[0],j,h,a[0],b[0],L[0])*swap(z[1],j,h,a[1],b[1],L[1])
                if w:
                    G[rb,ca]+=w*(Y[z].T@X[z])
    return G


@cache
def parents(t,L):
    h=chosen(t)
    d=multiplicity(t)[L]
    G=gram(t,L,h,h)
    assert abs(G-G.T).max()<1.e-9
    if G.shape[0]==d:
        assert abs(G-t[h-1]*np.eye(d)).max()<1.e-8
        return np.eye(d)*sqrt(t[h-1])
    val,Q=np.linalg.eigh(G)
    assert abs(val[-d:]-t[h-1]).max()<1.e-8 and abs(val[:-d]).max()<1.e-8
    return Q[:,-d:]*sqrt(t[h-1])


@cache
def ann(t,L,j):
    h=chosen(t)
    X=parents(t,L)
    if h!=j:
        X=(gram(t,L,j,h)@X)/t[h-1]
    assert abs(X.T@X-t[j-1]*np.eye(X.shape[1])).max()<1.e-8,(t,L,j)
    return {b:X[rb] for b,rb in channels(t,L,j)[0].items()}


@cache
def radial(t):
    if t==zero:
        return np.ones(1)
    h=chosen(t)
    n=t[h-1]
    assert n%2==0
    u=lower(t,h)
    r=radial(lower(u,h))
    x=ann(t,sing,h)[h,h].T@(ann(u,(h,h),h)[sing].T@r)
    v=x*(h+1)/sqrt(n*(n+(h+1)**2-2))
    assert abs(v@v-1)<1.e-9
    return v


def dimensions(K,M):
    sectors={}
    dim=0
    for e in range(K+1):
        for d in range(e//4+1 if M==4 else 1):
            for c in range((e-4*d)//3+1):
                for b in range((e-4*d-3*c)//2+1):
                    x=e-4*d-3*c-2*b
                    t=b,c,d
                    for (a,l),m in multiplicity(t).items():
                        if a==l:
                            sectors[x,t,a]=slice(dim,dim+m)
                            dim+=m
    return sectors,dim


if __name__=='__main__':
    for K in [16,20,24,26,28,30]:
        sec,d=dimensions(K,4)
        print(K,d,len(sec),max(s.stop-s.start for s in sec.values()),
              sum(s.stop-s.start for (x,t,a),s in sec.items() if a==0 and (x+sum(t))%2==0))
    for j in range(1,4):
        for n in range(1,6):
            t=tuple(n*(j==i) for i in range(1,4))
            for L in multiplicity(t):
                ann(t,L,j)
    print('single level tests passed')


def north(K,M=4):
    # Only sectors reachable in up to eight removals from the target symmetry class.
    sec,dim=dimensions(K,M)
    starts={s:r for s,r in sec.items() if s[2]==0 and (s[0]+sum(s[1]))%2==0}
    ind=np.concatenate([np.arange(k.start,k.stop) for k in starts.values()])
    E=np.zeros(dim,dtype=int)
    for (x,t,l),r in sec.items():
        E[r]=x+sum(k*n for k,n in enumerate(t,2))
    layers=[set(starts)]
    for _ in range(8):
        layer=set()
        for x,t,l in layers[-1]:
            if x:
                layer.add((x-1,t,l))
            for j,m in enumerate(t,1):
                if m:
                    for b in spins(l,j):
                        key=x,lower(t,j),b
                        if key in sec:
                            layer.add(key)
        layers.append(layer)
    keys=set.union(*layers[:-1])
    D=[]
    for j in range(M):
        vals=[]
        for x,t,l in sorted(keys):
            u=sec[x,t,l]
            if j==0:
                if x>0:
                    v=sec[x-1,t,l]
                    vals.append((v.start,u.start,sp.eye(u.stop-u.start,format="coo")*sqrt(x/2)))
            elif t[j-1]:
                for (p,q),a in ann(t,(l,l),j).items():
                    if p==q:
                        v=sec[x,lower(t,j),p]
                        vals.append((v.start,u.start,sp.coo_matrix(a*sqrt((l+1)/(2*(p+1))))))
        if not vals:
            continue
        A=sp.coo_matrix((np.concatenate([a.data for i,k,a in vals]),
            (np.concatenate([i+a.row for i,k,a in vals]),np.concatenate([k+a.col for i,k,a in vals]))),
            shape=(dim,dim)).tocsr()
        A.data[abs(A.data)<1.e-13]=0.
        A.eliminate_zeros()
        D.append(A)
    labels={}
    i=0
    for (x,t,l),r in starts.items():
        labels[x,*t]=slice(i,i+r.stop-r.start)
        i+=r.stop-r.start
    return D,ind,E,labels


def project(K,M=4,verbose=False):
    D,ind,E,labels=north(K,M)
    if verbose:
        print('Cut',K,'singlets',len(ind),'north',len(E),'nnz',sum(d.nnz for d in D),flush=True)
    I=sp.csr_matrix((np.ones(len(ind)),(ind,np.arange(len(ind)))),shape=(len(E),len(ind)))
    A=sum(D)
    P=[I]
    for _ in range(4):
        P.append(A@P[-1])
    W=P[0].T@P[4]+4*(P[1].T@P[3])
    W=(W+W.T+6*(P[2].T@P[2])).tocsr()
    W.data[abs(W.data)<1.e-11]=0
    W.eliminate_zeros()
    return E[ind],W,labels,(D,E,P)
