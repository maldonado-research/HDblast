"""An energy conserving register for the one populated oscillator control."""
from pathlib import Path
import sys
import math
import numpy as np
from scipy.linalg import eigh_tridiagonal
sys.path.insert(0, str(Path(__file__).resolve().parent))
from triplets import transform, one_homogeneous, UNIT
from rates import root, rows, save_check

NMAX = 8192


def matrices(M,L,z):
    """Even register k=3,4,...,NMAX. Return diagonal and lower diagonal."""
    j = np.arange(4,(3*M+1)//2+1)
    g = np.array([one_homogeneous(int(x),M) for x in j],float)
    a = np.array([L*transform(3,float(x*L)) for x in np.arange(3,j[-1]+1)])
    J = a*np.exp(-1j*L*np.arange(3,j[-1]+1))
    # Upper transfer costs 2j, lower costs 2(j-1).
    A = J[1:]
    B = z.conjugate()*J[:-1]
    w = 2*g/(3*UNIT**2*(1-abs(z)**2))
    d = np.zeros(NMAX-2)
    f = np.zeros(NMAX-3,complex)
    d[1:len(j)+1] = w*abs(A)**2
    d[:len(j)] += w*abs(B)**2
    f[:len(j)] = w*A.conj()*B
    return d.cumsum(), f.cumsum()


def test(d,f,ratio):
    # Inertia of the shifted Jacobi matrix via leading principal minors.
    # The first lost positive pivot identifies the shortest register.
    target = (ratio-1)/(ratio+1)
    h = abs(f)/np.sqrt(d[1:]*d[:-1])
    pivot = target
    for i,a in enumerate(h):
        pivot = target-a*a/pivot
        if pivot<=0:
            break
    else:
        raise ValueError("insufficient search range")
    n = i+2

    def top(k):
        if k<=1:
            return 0.
        return eigh_tridiagonal(np.zeros(k),h[:k-1],select='i',
                                select_range=(k-1,k-1),eigvals_only=True)[0]

    before = top(n-1)
    eig,vec = eigh_tridiagonal(np.zeros(n),h[:n-1],select='i',select_range=(n-1,n-1))
    assert before < target <= eig[0] < 1.
    v = vec[:,0]/np.sqrt(d[:n])
    # Undo phase gauge to minimize D(z) and maximize D(-z) at fixed v.
    c = v*np.r_[1.,np.cumprod(-f[:n-1]/abs(f[:n-1]))]
    c /= np.linalg.norm(c)
    incoherent = d[:n]@abs(c)**2
    cross = 2*(f[:n-1]@(c[1:].conj()*c[:-1])).real
    assert math.isclose(-cross/incoherent,eig[0],rel_tol=3e-13)
    return c, dict(cap=2*(n+2),prior_visibility=before,visibility=eig[0],
                optimal_mean_energy=2*np.arange(3,n+3)@abs(c)**2,
                stationary=incoherent,original=incoherent+cross,flipped=incoherent-cross,
                ratio=(incoherent-cross)/(incoherent+cross))



def match(d,f,a,b):
    # Optimize flipped response y with original x in [.9a,1.1a].
    # A negative support gap at the preceding cap excludes its entire rectangle.
    def check(n):
        def line(w):
            val,v = eigh_tridiagonal((1+w)*d[:n],(1-w)*abs(f[:n-1]),
                                      select="i",select_range=(n-1,n-1))
            x = d[:n]@(v[:,0]**2)-2*abs(f[:n-1])@(v[1:,0]*v[:-1,0])
            return x/a, val[0], v[:,0]

        x,h,c = line(0.)
        w = 0.
        if x<.9 or x>1.1:
            lo,hi = (0.,1.) if x<.9 else (-1.e4,0.)
            target = .900001 if x<.9 else 1.099999
            for _ in range(52):
                w = .5*(lo+hi)
                x,h,c = line(w)
                if x<target:
                    lo=w
                else:
                    hi=w
        y = (h-w*x*a)/b
        # Include dark input states with zero response.
        gap = (max(h,0.)-.9*b-w*(.9 if w>=0 else 1.1)*a)/b
        return gap,w,x,y,c

    lo, hi = 1, 512
    while hi-lo>1:
        mid=(lo+hi)//2
        if check(mid)[0]<0:
            lo=mid
        else:
            hi=mid
    gap,w,_,_,_ = check(lo)
    _,wc,x,y,c = check(hi)
    assert gap < -1.e-9 and .9 < x < 1.1 and .9 < y < 1.1
    # Check a feasible state including complex phases on its amplitudes.
    v = c*np.r_[1.,np.cumprod(-f[:hi-1]/abs(f[:hi-1]))]
    norm = d[:hi]@abs(v)**2
    off = 2*(f[:hi-1]@(v[1:].conj()*v[:-1])).real
    assert np.allclose([(norm+off)/a,(norm-off)/b],[x,y],rtol=1e-10,atol=1e-12)
    return v, dict(match_cap=2*(hi+2),excluded_w=w,excluded_gap=gap,
                witness_w=wc,original_fraction=x,flipped_fraction=y,
                witness_energy=2*np.arange(3,hi+3)@abs(v)**2)


def main():
    data=[]
    states=[]
    for row in rows(root/"triplets.csv"):
        grid,src,case = (row[k] for k in ("grid","src","case"))
        M = int(grid.split('_')[1])
        z = complex(float(row["z1_real"]),float(row["z1_imag"]))
        d,f = matrices(M,float(row["eta"]),z)
        assert np.all(d>0)
        a,b = [float(row[k]) for k in ("control_original","control_flipped")]
        assert np.allclose([d[-1]+2*f[-1].real,d[-1]-2*f[-1].real],[a,b],rtol=1e-11,atol=1e-14)
        c,q = test(d,f,b/a)
        v,m = match(d,f,a,b)
        for goal,vec in (('ratio',c),('match',v)):
            if vec[-1].real<0:
                vec = -vec
            for k,t in enumerate(vec):
                states.append(dict(grid=grid,src=src,case=case,goal=goal,
                                   energy=6+2*k,re=t.real,im=t.imag))
        assert q["ratio"] >= b/a and q["optimal_mean_energy"]<=q["cap"]
        # An in-phase uniform register. Once both sums saturate only the edges matter.
        weight = d.cumsum()
        cross = np.r_[0.,2*f.real.cumsum()]
        n = np.arange(1,len(d)+1)
        da,db = (weight+cross)/n,(weight-cross)/n
        within = np.maximum(abs(da/a-1),abs(db/b-1))
        valid = np.flatnonzero(within<=.1)
        k = valid[0] if len(valid) else -1
        data.append(dict(grid=grid,src=src,case=case,external_ratio=b/a,
                         **q,**m,uniform_cap=0 if k<0 else 2*(k+3),uniform_max_error=within[k]))
    save_check("battery.csv",data)
    if '--write' in sys.argv:
        save_check("register.csv",states)


if __name__=="__main__":
    main()
