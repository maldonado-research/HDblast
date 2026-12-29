"""Upper bound for leakage into all omitted occupations from a single north pole."""
from math import factorial,comb
import numpy as np
import scipy.sparse as sp


def tails(d,H,cut,edge=None,verbose=False,even=True):
    D,E,P=d
    A=sum(D)
    # A_ij[a] = D^i D(z)^j coefficient at z^a, with singlet columns.
    S={}
    limit=2 if even and cut==max(H) and cut%2==0 and len(D)==4 else 4
    for j,Z in enumerate(P):
        Z=Z.tocoo()
        freq=H[Z.col]-E[Z.row]
        for a in range(j,j*len(D)+1):
            mask=freq==a
            if mask.any():
                v=sp.csr_matrix((Z.data[mask],(Z.row[mask],Z.col[mask])),shape=Z.shape)
                for i in range(limit+1):
                    if i:
                        v=A@v
                    if v.nnz:
                        S.setdefault((i,j),{})[a]=v
    if verbose:
        print('number of terms',sum(map(len,S.values())),'stored',sum(z.nnz for A in S.values() for z in A.values()),flush=True)
    result=sp.csr_matrix((len(H),len(H)))
    F=np.arange(len(D)+1)*.5
    for k in range(5):
        r=4-k
        poly=np.polynomial.polynomial.polypow(F,k)
        lookup={}
        # i, m are the independent annihilation counts on the two incoming states.
        # The other factors are creations, of which k contract across the cut.
        for i in range(min(limit,r)+1):
            for m in range(i,min(limit,r)+1):
                if (i,r-m) not in S or (m,r-i) not in S:
                    continue
                weight=comb(4,k)**2*factorial(k)*comb(r,i)*comb(r,m)
                X,Y=S[i,r-m],S[m,r-i]
                tmp=sp.csr_matrix(result.shape)
                # A residual of energy E and annihilations of energies a,b
                # contribute to output energy E+a+b+contracted energy.
                for a,U in X.items():
                    for b,V in Y.items():
                        if i==m and a>b:
                            continue
                        h=a+b
                        if h not in lookup:
                            u=np.arange(int(max(H))+1)
                            w=np.zeros(len(u))
                            for l,p in enumerate(poly):
                                out=u+h+l
                                mask=out>cut
                                if even:
                                    mask&=(out%2==0)
                                if edge is not None:
                                    mask&=(out<=edge)
                                w[mask]+=p
                            lookup[h]=w[E]
                        w=lookup[h]
                        if w.any():
                            Z=U.T@V.multiply(w[:,None])
                            tmp+=Z if i==m and a==b else Z+Z.T
                result+=weight*tmp
    return ((result+result.T)*.5).tocsr()
