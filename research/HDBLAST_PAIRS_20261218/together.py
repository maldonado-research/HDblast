"""Both donors mobile. Product quadratures and parity matching adapted from the independent chain study."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import roots_chebyu
from scipy.linalg import eigh
from moments import cubic_rule
M, L, DELTA = 20., 9.7, .125
from scipy.sparse.linalg import LinearOperator,gmres
from time import perf_counter


def spectrum(J,m,n,cubic=False):
    if cubic:
        energy,weight=cubic_rule(n)
    else:
        x,w=roots_chebyu(n)
        energy,weight=2*(1+x),w*2/np.pi
    c,wc=roots_chebyu(m)
    env=65/8+2*c
    v=np.r_[np.sqrt(63/64),np.sqrt(wc/(4*np.pi*env))]
    assert abs(v@v-1)<2.e-12
    R=2*np.outer(v,v)-np.eye(m+1)
    X=np.zeros((n+1,n+1))
    X[0,1:]=X[1:,0]=np.sqrt(weight)
    d=(np.r_[0.,J*energy-DELTA][:,None]+np.r_[0.,env][None,:]).ravel()
    h,U=eigh(np.diag(d)+np.kron(X,R))
    return d,h,U,U.T


def slab(E, spec):
    """Reflection and transmission matrices, batched over spectator states."""
    d, h, U, W = spec
    k = np.sqrt(20 * (E - d[:, None] - d[None, :]) + 0j)
    q = np.sqrt(20 * (E - d[:, None] - h[None, :]) + 0j)
    t = np.tan(q * (L / 2))

    a = np.arange(len(h))
    def S(f, ix):
        D = (U * f[:, None, :]) @ W
        D[:, a, a] -= 1j*k[ix]
        out = np.linalg.inv(D) * (-2j*k[ix,None,:])
        out[:,a,a] -= 1
        return out

    R = np.empty((len(h),)*3,complex)
    T = np.empty_like(R)
    for i in range(0,len(h),12):
        ix=slice(i,i+12)
        plus,minus=S(-q[ix]*t[ix],ix), S(q[ix]/t[ix],ix)
        R[ix],T[ix]=(plus+minus)*.5,(plus-minus)*.5
    return k,R,T


def multiply(A, x):
    return (A @ x[..., None])[..., 0]


def solve(sl, gap, rtol=3e-12):
    """Reflection with exchange reduces the two incident directions to two solves."""
    k, R, T = sl
    source = np.zeros_like(k)
    source[0, 0] = 1
    g = multiply(T, source)
    r = multiply(R, source)
    phi = np.exp(1j * k * gap)

    def step(sign):
        def op(x):
            z = x.reshape(k.shape)
            return (z - sign * multiply(R, phi * z.T)).ravel()

        it = []
        M = LinearOperator((k.size, k.size), matvec=op, dtype=complex)
        x, flag = gmres(
            M,
            g.ravel(),
            restart=100,
            maxiter=24,
            rtol=rtol,
            callback=it.append,
            callback_type="pr_norm",
        )
        if flag:
            raise ValueError((gap, len(it), it[-1]))
        y = sign * phi * x.reshape(k.shape).T
        return r + multiply(T, y), len(it)

    a, na = step(1)
    b, nb = step(-1)

    return (a+b)/2, ((a-b)/2).T, max(na,nb)

def run(J,m,n,E=5.,gaps=(0.,.25,1.,5.),cubic=False,energy=False):
    scale = J*(3 if cubic else 1)
    assert scale>=.0615 and 4.999<=E<=5.001 and E>8*scale-2*DELTA
    spec=spectrum(J,m,n,cubic)
    sl=slab(E,spec)
    kin=spec[0][::m+1].copy()
    kin[1:]+=DELTA
    k=sl[0][::m+1,::m+1].real
    assert (k>0).all()
    def probs(y):
        v=abs(y[::m+1,::m+1])**2*k/k[0,0]
        # Row B, column A.
        return [v[0,0],sum(v[0,1:]),sum(v[1:,0]),v[1:,1:].sum()],v
    for gap in gaps:
        r,t,steps=solve(sl,gap)
        left,vr=probs(r)
        right,vt=probs(t)
        out=left+right
        defect=abs(sum(out)-1)
        print(m,n,gap,steps,defect,*out,flush=True)
        assert defect<2.e-9
        if energy:
            v=vr+vt
            ea,eb=v.sum(axis=0)@kin,v.sum(axis=1)@kin
            drop=DELTA*(v[1:,:].sum()+v[:,1:].sum())
            recoil=(v*(k**2/M-E)).sum()
            assert abs(recoil+ea+eb-drop)<2.e-12
            out.extend((ea,eb,drop,recoil))
        yield gap,np.array(out)


if __name__=='__main__':
    for m,n in ((8,6),(10,8),(14,10),(17,12)):
        start=perf_counter()
        data=dict(run(.08,m,n))
        print("Timing",perf_counter()-start)
