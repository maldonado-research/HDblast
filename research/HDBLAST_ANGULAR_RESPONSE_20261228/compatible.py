"""Certify a degree-four partner to a complete degree-seven harmonic map.

Use Python 3.12 and NumPy with assertions enabled. The numerical matrix
inverse only suggests integer entries. Integer checks certify the bounds.
See compatible.md for the representation theory and existence argument.
"""
from functools import cache
from fractions import Fraction as Q
from math import factorial as fac, isqrt, prod
from pathlib import Path
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions')

PREC = 1 << 64
DEC = 10**15
JGRID = 1 << 24
BGRID = 1 << 20


def phase(i):
    return 1 if i%2==0 else -1


@cache
def couple(n, m, k):
    """Clebsch-Gordan coefficients in ascending weights as signed squares.

    Spins a,b,c have dimensions n,m,k. Indices i,j,t count weights up from
    the lowest. Thus i=a+m_a, j=b+m_b, t=c+m_c. Store sign and square.
    """
    h = (n+m-k-1)//2  # a+b-c
    assert 2*h == n+m-k-1 and 0 <= h < min(n,m)
    delta = Q(k*fac(h)*fac(n-1-h)*fac(m-1-h), fac(n+m-1-h))
    table = []
    for i in range(n):
        for j in range(m):
            t = i+j-h
            if not 0 <= t < k:
                continue
            weights = (i,n-1-i,j,m-1-j,t,k-1-t)
            scale = delta * prod(map(fac,weights))
            total = Q(0)
            for z in range(h+1):
                args = (z,h-z,n-1-i-z,j-z,i-h+z,m-1-j-h+z)
                if min(args) >= 0:
                    total += Q(phase(z), prod(map(fac,args)))
            if total:
                table.append((i,j,t,1 if total>0 else -1,scale*total**2))
    for t in range(k):
        assert sum(p[4] for p in table if p[2]==t)==1
    return table


@cache
def basis(n,m):
    """Rows of the unitary real-structure basis, recording i^p/sqrt(d)."""
    assert (n+m)%2==0
    rows = [[] for _ in range(n*m)]
    for r in range((n*m+1)//2):
        i,j = divmod(r,m)
        rc = n*m-1-r
        p = (i+j)%2
        if r==rc:
            rows[r] = [(2*r,p,1)]
        else:
            rows[r] = [(2*r,0,2),(2*r+1,1,2)]
            rows[rc] = [(2*r,2*p,2),(2*r+1,2*p+3,2)]
    return rows


def block(n,m,k,l):
    """Real Clebsch-Gordan block rounded termwise toward zero."""
    U,V,P = basis(n,n),basis(m,m),basis(k,l)
    T = np.zeros((k*l,n*n,m*m),dtype=object)
    for i,a,t,sg,p in couple(n,m,k):
        for j,b,u,sh,q in couple(n,m,l):
            for row,pr,dr in U[i*n+j]:
                for col,pc,dc in V[a*m+b]:
                    for d,pd,dd in P[t*l+u]:
                        arg = pd-pr-pc
                        if arg%2:
                            continue  # imaginary parts cancel in the real basis
                        square = p*q/(dr*dc*dd)
                        v = isqrt((square.numerator*PREC**2)//square.denominator)
                        T[d,row,col] += sg*sh*phase(arg//2)*v
    return T


def maps():
    # Each pair records dimensions, not spins. The spin differences must
    # exceed two. For the symmetric Gram matrix only the even swaps enter.
    pairs = [(4,10),(4,12),(6,12),(10,4),(12,4),(12,6)]
    T = np.concatenate([block(8,5,k,l) for k,l in pairs])
    G = np.concatenate([block(5,5,1,9),block(5,5,9,1)])
    assert T.shape==(320,64,25) and G.shape==(18,25,25)
    assert np.all(G==G.transpose(0,2,1))
    return T,G


def squared(M):
    return sum(int(t)**2 for t in M.flat)


def propose(J):
    """Return a dyadic right inverse candidate. This step need not be trusted."""
    Jf = np.asarray(J,dtype=float)/JGRID
    sol = np.linalg.lstsq(Jf,np.eye(len(Jf)),rcond=None)[0]
    return np.rint(sol*BGRID).astype(np.int64).astype(object)


def verify():
    table = Path(__file__).with_name('coefficients.txt').read_text().splitlines()
    coeff = [Q(t)*DEC for t in table]
    assert len(coeff)==338 and all(t.denominator==1 for t in coeff)
    x = np.array([int(t) for t in coeff],dtype=object)
    assert squared(x)<36*DEC**2
    T,G = maps()
    A = (x[:320]@T.reshape(320,-1)).reshape(64,25)
    E = (x[320:]@G.reshape(18,-1)).reshape(25,25)
    D = PREC*DEC
    err = A.T@A - D*E - D**2*np.eye(25,dtype=object)
    assert squared(err)*10**22 < D**4
    print('Approximate-basis Gram residual < 1e-11')

    # Floor the derivative at the exact rational centre of the rounded maps.
    M = A.T@T
    jac = np.concatenate([M+M.transpose(0,2,1),-D*G])
    i,j = np.triu_indices(25)
    J = (JGRID*jac[:,i,j].T)//(D*PREC)
    assert J.shape==(325,338)
    B = propose(J)
    assert B.shape==(338,325)
    assert squared(B)<10**6*BGRID**2
    print('Proposed inverse has Frobenius norm < 1000')
    H = BGRID*JGRID
    discrepancy = J@B - H*np.eye(325,dtype=object)
    assert squared(discrepancy)*16 < H**2
    print('Quantized inverse residual < 1/4')

    # Exact upper bounds for the unrounded maps, their derivative and the
    # contraction radii. See compatible.md.
    delta = Q(1024*8,PREC)
    assert delta < Q(1,10**14)
    error = Q(1,10**11) + (12+6*delta)*6*delta + 6*delta
    assert error < Q(1,10**10)
    change = 2*(6*delta + (6+6*delta)*delta) + delta
    assert change < Q(1,10**12)
    assert 332**2 >= 325*338
    assert Q(1,4)+1000*(Q(332,JGRID)+change) < Q(1,2)
    radius = Q(1,10**6)
    assert 2000*(error+radius**2)<radius and 4000*radius<1
    print('Exact partner exists within Euclidean distance 1e-6 of the supplied coefficients')


if __name__=='__main__':
    verify()
