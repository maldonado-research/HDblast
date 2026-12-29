"""Finite-window odd response with all frequency signs, and an empty-field control."""
from pathlib import Path
import sys
from functools import lru_cache
from decimal import Decimal, localcontext
import math
import numpy as np
from scipy.special import spherical_jn
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rates import histories, save_check, rows, root, unit


def transform(x):
    """I(2j)/L at x=jL. Use negative times relative to the final free readout."""
    a = np.abs(x)
    return np.exp(-1j*x)*105*spherical_jn(3,a)/np.where(a==0,1.,a)**3 + (a==0)


def minimum(L):
    # Use the convergent Taylor series at high precision for a cancelling denominator.
    with localcontext() as ctx:
        ctx.prec = 55
        x = Decimal(str(L))
        si = sum((-1)**i*x**(2*i+1)/math.factorial(2*i+1) for i in range(30))
        co = sum((-1)**i*x**(2*i)/math.factorial(2*i) for i in range(30))
        J = si-x*co-x*x*si/3
        D = float(16*x*si/J)
    assert 720/L**3*(1-(L/math.pi)**2) <= D <= 720/L**3-480/(7*L)
    return math.pi*D/(32*72*unit**2)


@lru_cache(None)
def multiplicities(M):
    # Pair sum s has j copies of each eligible character of dimension j before clipping.
    # Tabulate ordered level quadruples, weighted by their singlet multiplicity.
    out = np.zeros(2*M+1,dtype=np.int64)
    for j in range(1,2*M):
        s = np.arange(j+1,2*M+1,2)
        w = np.minimum(j,2*M+1-s)
        add = np.convolve(w,w)
        out[j+1:j+1+len(add)] += add
    j = np.arange(len(out))
    exact = j*j*(j*j-1)//12
    assert np.all(out <= exact) and np.array_equal(out[:M+2], exact[:M+2])
    return out


def control(L,M):
    count = multiplicities(M)
    j = np.arange(len(count))
    p = count*abs(L*transform(j*L))**2/(6*unit**2)
    return p.sum(), 2*j@p


def continuum(L):
    # Integrals of squared derivatives for 140 s³(1−s)³.
    from numpy.polynomial import Polynomial
    f = Polynomial([0.,0.,0.,140.,-420.,420.,-140.])
    norm = lambda i: (f.deriv(i)**2).integ()(1.)
    exact = math.pi*(norm(2)/L**3-4*norm(1)/L)/(32*72*unit**2)
    j = np.arange(1.,200001)
    p = (j**4-j**2)*abs(L*transform(j*L))**2/(72*unit**2)
    work = 2*j@p
    floor = minimum(L)
    assert floor < exact and abs(p.sum()/exact-1) < 2.e-9
    assert work >= 2*math.pi/L*exact
    # |105 j_3(x)/x³| ≤ 106/x⁴ for x ≥ 3000. Tail dominated by an integral.
    assert j[-1]*L > 3000
    tail = 106**2/(72*unit**2*L**6*j[-1]**2)
    return dict(infimum=floor,work_floor=2*math.pi/L*floor,
                continuum_p=exact,work_partial=work,work_tail=tail)


def response(z,L,cuts):
    # One homogeneous leg. The remaining three angular indices must form a singlet.
    # 2 ≤ b ≤ c ≤ d, d ≤ b+c−1 and b+c+d odd. Group by d.
    M = len(z)
    u = np.r_[0.,1/np.sqrt(1-abs(z)**2)]
    v = u*np.r_[0.,z.conj()]
    kernel = transform(np.arange(-4*M,4*M+1)*L/2)
    heads = np.zeros((4,M+1))
    b0,c0 = np.triu_indices(M-1)
    by_c = np.argsort(c0,kind="stable")
    b0,c0 = b0[by_c]+2,c0[by_c]+2
    for d in range(3,M+1):
        b,c = b0[:d*(d-1)//2],c0[:d*(d-1)//2]
        good = (b+c>d) & ((b+c+d)%2==1)
        b,c = b[good],c[good]
        w = np.where(b==d,1,np.where((b==c)|(c==d),3,6))
        # Precontract legs 1,d and sum four assignments of signs on b,c.
        k = np.arange(-2*d,2*d+1)
        pair = (u[1]*u[d]*kernel[4*M+k+1+d] + v[1]*v[d]*kernel[4*M+k-1-d]
                + u[1]*v[d]*kernel[4*M+k+1-d] + v[1]*u[d]*kernel[4*M+k-1+d])
        a = (u[b]*u[c]*pair[2*d+b+c] + v[b]*v[c]*pair[2*d-b-c]
             + u[b]*v[c]*pair[2*d+b-c] + v[b]*u[c]*pair[2*d-b+c])
        vac = kernel[4*M+1+b+c+d]
        r = np.where(1+d==b+c, u[1]*u[d]*v[b]*v[c]+v[1]*v[d]*u[b]*u[c], 0.)
        heads[:,d] = [np.sum(w*abs(x)**2) for x in (a,vac,r,a-r)]
    out = heads.cumsum(axis=1)*(2/3)*(L/unit)**2
    for m in cuts:
        yield dict(cutoff=m,odd_full=out[0,m],odd_vacuum=out[1,m],
                   odd_resonant=out[2,m],odd_without_resonance=out[3,m])


def main():
    allrows = []
    inputs = [row for row in rows(root/"rates.csv")]
    for grid,src,case,r,L,z in histories():
        data = continuum(L)
        saved, = [a for a in inputs if (a["grid"],a["src"],a["case"])==(grid,src,case)]
        for q in response(z,L,[m for m in [32,64,128,256,512] if m<=len(z)]):
            p,work = control(L,q["cutoff"])
            assert q["odd_vacuum"] <= p <= data["continuum_p"]
            assert work < data["work_partial"]+data["work_tail"]
            allrows.append(dict(grid=grid,src=src,case=case,eta=L,**q,vacuum_p=p,vacuum_work=work,**data))
        assert np.isclose(q["odd_resonant"],float(saved["unit_curvature"]),atol=1e-16,rtol=1e-11)
        print(src,case,q["odd_full"],q["odd_vacuum"],data["infimum"],flush=True)
    save_check("switching.csv",allrows)


if __name__=="__main__":
    main()
