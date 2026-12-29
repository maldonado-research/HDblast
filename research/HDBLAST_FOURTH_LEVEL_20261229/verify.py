"""Independent comparisons for the reduced angular calculation and its error estimator."""
import sys,csv
from pathlib import Path
from math import sqrt
from itertools import product
import numpy as np
import scipy.sparse as sp
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from coupling import project,radial
from omission import tails
from four import target
from clock import beta,image
from vertex import build


def close(x,y):
    np.testing.assert_allclose(x,y,atol=3.e-9,rtol=2.e-10)


def point(cut):
    # Independent four-oscillator ladder through the highest outgoing energy.
    top=cut+16
    labels=sorted([v for v in product(*(range(top//n+1) for n in range(1,5)))
                   if sum(n*k for n,k in enumerate(v,1))<=top],
                  key=lambda v:sum(n*k for n,k in enumerate(v,1)))
    ix={v:i for i,v in enumerate(labels)}
    en=np.array([sum(n*k for n,k in enumerate(v,1)) for v in labels])
    b=np.count_nonzero(en<=cut)
    D=[]
    for j in range(4):
        rows,cols,data=[],[],[]
        for i,v in enumerate(labels):
            if v[j]:
                rows.append(ix[v[:j]+(v[j]-1,)+v[j+1:]])
                cols.append(i)
                data.append(sqrt(v[j]*(j+1)/2))
        D.append(sp.csr_matrix((data,(rows,cols)),shape=(len(labels),)*2))
    X=sum(D)
    field=X+X.T
    I=sp.eye(len(labels),format="csr")[:,:b]
    Q=field@(field@I)
    Z=field@(field@Q)-30*Q+75*I
    parts=[d[:b,:b] for d in D]
    P=[sp.eye(b,format="csr")]
    for _ in range(4):
        P.append(sum(parts)@P[-1])
    for c in [-1,cut,cut+1,cut+9]:
        G=tails((parts,en[:b],P),en[:b],c,even=False)
        A=Z[en>c]
        close((G-A.T@A).toarray(),0)
        U=Z[(en>c)&(en%2==0)]
        G=tails((parts,en[:b],P),en[:b],c)
        close((G-U.T@U).toarray(),0)
    print('Point quartic and omitted-energy Gram checked for',b,'states')


def old_model():
    k=20
    H,V,id4,d=project(k,4)
    E,A,_,idx=build(k)
    z=[j for t,u in id4.items() if t[3]==0 for j in range(u.start,u.stop)]
    W=V[z][:,z]
    assert len(z)==len(E)
    close(np.linalg.eigvalsh(A.toarray()),np.linalg.eigvalsh(W.toarray()))
    R=np.zeros((len(H),len(idx)))
    for j,(x,b,c) in enumerate(idx):
        R[id4[x,b,c,0],j]=radial((b,c,0))
    # Matrix comparisons independent of choice of basis in each multiplicity space.
    U=np.eye(len(E))[:,list(idx.values())]
    Q=R[z]
    for i in range(5):
        close(U.T@(A@U),Q.T@(W@Q))
        U=A@U/100
        Q=W@Q/100
    print('Three-level restriction agrees with the independent polynomial model')
    # Exactly k fourth-level creations at one vertex. Restrict columns so all outputs fit.
    low=[j for j,t in enumerate(idx) if sum(n*x for n,x in enumerate(t,1))<=k-16]
    r=R[:,low]
    powers=np.array([list(idx)[j] for j in low])
    mats=[]
    for n,t in enumerate(powers.T,1):
        u=np.arange(9)
        v=2*np.sqrt((u[:-1]+1)*(u[:-1]+n*n/2))
        B=(np.diag(4*u+n*n)+np.diag(v,1)+np.diag(v,-1))/(2*n)
        mats.append([np.linalg.matrix_power(B,i)[np.ix_(t//2,t//2)] for i in range(5)])
    for k4 in range(5):
        exact=sum(float(g)*mats[0][a]*mats[1][b]*mats[2][c]
                  for (a,b,c),g in image(4,k4).items())
        block=(V@r)[[j for t,u in id4.items() if t[3]==k4 for j in range(u.start,u.stop)]]
        close(block.T@block,exact)
    mask=np.zeros(len(H),bool)
    for t,u in id4.items():
        mask[u]=bool(t[1]%2)
    # Vacuum odd-event weight by energy transfer, versus the time-dependent radial code.
    for row in csv.DictReader((root/'odd.csv').open()):
        T=float(row['T'])
        Z=V[:,0].toarray().ravel()
        prob=sum(abs(beta(int(h//2),T)*v)**2 for h,v in zip(H[mask],Z[mask]))
        close(prob,float(row["vacuum"]))
    print('Each fourth-level channel, including the independent vacuum response, matched')
    # Actual leakage cannot exceed the point bound on arbitrary superpositions.
    for edge in [10,12,14]:
        energy,vertex,labels,state=project(edge,4)
        G=tails(state,energy,edge,20)
        # Cached bases at the first energies are common to the two cuts.
        Z=V[len(energy):,:len(energy)]
        close(V[:len(energy),:len(energy)].toarray(),vertex.toarray())
        assert np.linalg.eigvalsh((G-Z.T@Z).toarray()).min()>-1.e-8
    print('Omitted-energy form dominates explicit higher-cut transition matrices')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    point(10)
    old_model()
