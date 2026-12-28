"""Independent floating checks of the degree-four and degree-seven patterns."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan

sys.path.insert(0,str(Path(__file__).resolve().parent))
from compatible import PREC, maps


def coupling(n,m,k):
    """Get the coefficients from SymPy instead of the factorial sum."""
    a,b,c = (Rational(v-1,2) for v in (n,m,k))
    C = np.zeros((k,n,m))
    for i in range(n):
        for j in range(m):
            t = int(i-a+j-b+c)
            if 0<=t<k:
                C[t,i,j] = float(clebsch_gordan(a,b,c,i-a,j-b,t-c))
    return C


def basis(n,m):
    """Real basis by the conjugation matrix in ascending weight order."""
    size = n*m
    flip = np.diag([(-1)**(i+j) for i in range(n) for j in range(m)])[::-1]
    eye = np.eye(size)
    columns = []
    for j in range((size+1)//2):
        for v in (eye[:,j]+flip[:,j],1j*(eye[:,j]-flip[:,j])):
            if np.linalg.norm(v)>0:
                columns.append(v/np.linalg.norm(v))
    return np.array(columns).T


def independent(n,m):
    out = []
    for k in range(abs(n-m)+1,n+m,2):
        for l in range(abs(n-m)+1,n+m,2):
            if abs(k-l)<6:
                continue
            left,right = coupling(n,m,k),coupling(n,m,l)
            q = np.einsum('aik,bjl->abijkl',left,right).reshape(k*l,n*n,m*m)
            p = basis(k,l).T
            u,v = basis(n,n),basis(m,m)
            block = np.einsum('ba,aij,ik,jl->bkl',p,q,u.conj(),v.conj(),optimize=True)
            assert np.linalg.norm(block.imag)<1e-12
            if n==m and np.linalg.norm(block+block.transpose(0,2,1))<1e-12:
                continue
            out.append(block.real)
    return np.concatenate(out)


def jets(n,point):
    """SU(2) matrix elements and their geodesic derivatives on a unit S^3."""
    indices = np.arange(1,n)
    raise_op = np.diag(np.sqrt(indices*(n-indices)),k=-1)
    gen = np.stack([1j*(raise_op+raise_op.T),raise_op-raise_op.T,
                    1j*np.diag(2*np.arange(n)-n+1)])
    dual = np.diag((-1.)**np.arange(n))[:,::-1]
    psi = expm(np.tensordot(point,gen,axes=1))@dual/np.sqrt(n)
    chart = basis(n,n).conj().T
    def real(mat):
        arr = chart@mat.ravel()
        assert np.linalg.norm(arr.imag)<1e-12
        return arr.real
    val = real(psi)
    grad = np.array([real(a@psi) for a in gen])
    hess = np.array([real((a@b+b@a)@psi/2) for a in gen for b in gen])
    assert np.linalg.norm(hess[::4].sum(axis=0)+(n*n-1)*val)<1e-11
    return val,grad,hess


if __name__=='__main__':
    T,G = maps()
    M,U = independent(8,5),independent(5,5)
    assert np.linalg.norm(M-T.astype(float)/float(PREC))<1e-12
    assert np.linalg.norm(U-G.astype(float)/float(PREC))<1e-12
    print('All 338 basis directions agree with independent spin coupling')
    centre = np.loadtxt(Path(__file__).with_name('coefficients.txt'))
    A = np.einsum('d,dij->ij',centre[:320],M)
    E = np.einsum('d,dij->ij',centre[320:],U)
    assert np.linalg.norm(A.T@A-E-np.eye(25))<1.e-12
    worst = 0.
    points = [np.zeros(3), *np.random.default_rng(53).normal(size=(64,3))]
    for point in points:
        n,dn,ddn = jets(8,point)
        y,dy,ddy = jets(5,point)
        x,dx,ddx = A@y,dy@A.T,ddy@A.T
        errors = (x@x-1,n@n-1,n@x,dn@x,dx@n,ddn@x,ddx@n,dn@dx.T,
                  dx@dx.T-8*np.eye(3),dn@dn.T-21*np.eye(3))
        worst = max(worst,max(np.linalg.norm(e) for e in errors))
    print('Maximum sampled norm error at',len(points),'points',worst)
    assert worst<1.e-11
