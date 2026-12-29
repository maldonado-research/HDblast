"""Free-energy Galerkin matrix for the three-level, local, normal-ordered quartic."""
from collections import defaultdict
from functools import lru_cache
from math import factorial, sqrt
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'HDBLAST_BLOCKS_20261229'))
from invariant import basis,wick,scale
cache=lru_cache(None)
# Creators: level 1 denoted a. Other indices are p2,p3,p4,q0,q1,q2,q3.
P=((4,(),.25),(2,(3,),.75),(2,(0,),.5),(1,(4,),1.),(1,(1,),1/3),
   (0,(3,3),.125),(0,(0,3),.125),(0,(5,),.5),(0,(0,0),.025),(0,(2,),.1))
LP=((2,(),9.),(0,(3,),4.5),(0,(0,),3.))


@cache
def terms(k,q=False):
    if (q and k<4) or (not q and 2<=k<=4):
        return (((k+3 if q else k-2,),1.),)
    if k==0:
        return (((),4.),)
    if k==1:
        return ()
    return tuple((a+x,u*v) for a,u,d in (((0,),.5,2),((1,),1/3,3),((2,),.25,4),((0,0),-.125,4))
                 for x,v in terms(k-d,q))


@cache
def lap(s):
    # Half the flat 13-dimensional Laplacian.
    out=defaultdict(float)
    def add(m,p=(),q=()):
        def push(x,u,v):
            if not u and not v:
                out[tuple(sorted(x))]+=m*coef[0]
                return
            w=u or v
            for t,f in terms(w[0],not u):
                old=coef[0]
                coef[0]*=f
                push(x+t,u[1:] if u else (),v if u else v[1:])
                coef[0]=old
        coef=[1.]
        push(rest,p,q)
    for i,h in enumerate(s):
        rest=s[:i]+s[i+1:]
        if h<3:
            j=h+2
            for k in range(j-1):
                add(j/4,(k,j-2-k))
            add(j*(j-1)/8,(j-2,))
        else:
            j=h-3
            add(1,(j,))
            for k in range(j-1):
                add((j-1-k)/2,(k,),(j-2-k,))
                add((j-1-k)/4,(),(j-2,))
        for l in range(i+1,len(s)):
            rest=s[:i]+s[i+1:l]+s[l+1:]
            g=s[l]
            if g<3:
                j,k=h+2,g+2
                add(j*k,(j+k-2,))
                add(-j*k/4,(j-1,k-1))
            elif h<3:
                j,k=h+2,g-3
                if k:
                    add(j*k,(),(j+k-2,))
                    add(-j*k/4,(j-1,),(k-1,))
            else:
                j,k=h-3,g-3
                add(4,(),(j+k,))
                for u in range(j):
                    for v in range(k):
                        add(1,(),(u+v,j+k-2-u-v))
                if j*k:
                    add(-j*k/4,(),(j-1,k-1))
    return tuple((k,v) for k,v in out.items() if abs(v)>1.e-13)


def index_at(cap,angular=False):
    labels=[]
    groups={}
    for e in range(0,cap+1,1 if angular else 2):
        for c in range(e//3+1):
            for b in range(0,(e-3*c)//2+1,2):
                x=e-3*c-2*b
                if (angular and x) or (not angular and (x+b+c)%2):
                    continue
                s=basis(b,c)
                if s:
                    groups[x,b,c]=slice(len(labels),len(labels)+len(s))
                    labels.extend((x,t) for t in s)
    return labels,groups


def matrices(labels,terms_list,dtype=float):
    ids={v:j for j,v in enumerate(labels)}
    n=len(labels)
    for mult in (None,*terms_list):
        ii,jj,v=[],[],[]
        for j,(x,s) in enumerate(labels):
            if mult is None:
                for t,w in lap(s):
                    ii.append(ids[x,t]);jj.append(j);v.append(w)
                if x>=2:
                    ii.append(ids[x-2,s]);jj.append(j);v.append(x*(x-1)/2)
            else:
                for k,t,w in mult:
                    i=ids.get((x+k,tuple(sorted(s+t))))
                    if i is not None:
                        ii.append(i);jj.append(j);v.append(w)
        yield sp.csr_matrix((np.array(v,dtype=dtype),(ii,jj)),shape=(n,n))


def angular_gram(cap):
    labels,g=index_at(cap+13,True)
    deg=(2,3,4,2,3,4,5)
    L,*mats=matrices(labels,[[(0,(h,),1)] for h in range(7)],np.longdouble)
    # Adjoint of multiplication by a degree-k creator polynomial.
    ind={t:i for i,(x,t) in enumerate(labels)}
    lowers=[]
    n=sum(u.stop-u.start for (a,b,c),u in g.items() if 2*b+3*c<=cap)
    for M,k in zip(mats,deg):
        D=M
        for j in range(k):
            D=(L@D-D@L)/(j+1)
        lowers.append(D[:n,:n].tocsr())
    grams={}
    for (x,b,c),u in g.items():
        if u.start>=n:
            break
        if b+c==0:
            grams[b,c]=np.ones((1,1))
            continue
        rows=[]
        parts={}
        for _,t in labels[u]:
            h=t[0]
            d=b-2*(h>=3)
            z=c-(h+2 if h<3 else h-3)
            v=g[0,d,z]
            if h not in parts:
                parts[h]=grams[d,z]@lowers[h][v,u].toarray()
            rows.append(parts[h][ind[t[1:]]-v.start])
        G=np.array(rows,dtype=np.longdouble)
        assert abs(G-G.T).max()<5.e-13*abs(G).max(),(b,c)
        grams[b,c]=(G+G.T)*.5
    return grams


def build(cut,verbose=False):
    top=cut+12
    grams=angular_gram(top)
    factors={}
    cond=0.
    for (b,c),G in grams.items():
        states=basis(b,c)
        order=sorted(range(len(states)),key=lambda j:any(i not in (0,3) for i in states[j]))
        F=np.array(G[np.ix_(order,order)],dtype=float)
        U=np.linalg.cholesky(F).T[:,np.argsort(order)]
        cond=max(cond,np.linalg.cond(U))
        if c%2==0:
            j=order[0]
            assert abs(U[0,j]/(scale(b,4)*scale(c,9))-1)<1.e-11
            assert np.allclose(U[0]/U[0,j],[wick(s)/wick(states[j]) for s in states],rtol=1.e-10,atol=1.e-13)
        factors[b,c]=U,np.linalg.inv(U)
    labels,groups=index_at(top)
    L,M,A=matrices(labels,[P,LP],np.longdouble)
    D=L@M-M@L
    W1=D-A
    W2=(L@D-D@L)/2-(L@A-A@L)+27*sp.eye(len(labels))
    H=[]
    fs=[];gs=[]
    for (x,b,c),u in groups.items():
        U,T=factors[b,c]
        scale1=sqrt(factorial(x))
        fs.append(U*scale1);gs.append(T/scale1)
        H.extend([x+2*b+3*c]*(u.stop-u.start))
    H=np.array(H)
    n=np.searchsorted(H,cut,side='right')
    O=sp.block_diag(fs,format='csr')
    I=sp.block_diag(gs,format='csr')
    def convert(W):
        # Columns originate below the cut, temporary creators fit below cut+12.
        w=W[:,:n].tocsr()
        w.data[abs(w.data)<1.e-10]=0
        w.eliminate_zeros()
        return ((O@w)@I[:n,:n]).astype(float).tocsr()
    D=convert(M+W1)
    B=convert(W2)
    S=B[:n]
    asym=abs(S-S.T).max()
    assert asym<1.e-6,(cut,cond,asym)
    V=D[:n]+D[:n].T+(S+S.T)*.5
    leak=D[n:]+B[n:]
    for Z in V,leak:
        Z.data[abs(Z.data)<1.e-11]=0
        Z.eliminate_zeros()
    idx={key:u.start for key,u in groups.items() if u.start<n and key[2]%2==0}
    j=idx[0,2,0]
    if verbose:
        print('E',cut,'dimension',n,'nnz',V.nnz,'cond',cond,'asym',asym,
              'checks',V[j,j],(V[:,j].power(2)).sum(),flush=True)
    assert abs(V[j,j]-3)<1.e-10 and abs(V[:,j].power(2).sum()-288)<1.e-9
    return H[:n],V,leak,idx
