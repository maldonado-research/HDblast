"""Half-line Fourier moments for finite-duration pair emission. See moments.md."""
import argparse
import csv
from functools import cache
from math import pi, sqrt, log, exp, expm1
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
MU, G, QI = .01, 5.1e-7, 20.
K = sqrt(1-4*MU**2)
HEADER = ('eta horizon age_ratio count pair_energy parent_energy excess '
          'energy_ratio log_coefficient slope_ratio').split()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


@cache
def grid(n):
    u,w = roots_legendre(n)
    return (1+u)/2,w/2


def profile(r,p,U,span,L,order=14):
    # First axis = birth, second = fractional conformal time, last = helicity.
    def quantities(r):
        m = MU*(U-span*(1-r))**2
        om = np.hypot(p,m)
        delta = m*m/(om+p)
        return m,om,delta
    m,om,delta = quantities(r)
    h = np.stack((np.sqrt((om+p)/om), np.sqrt(delta/om)),axis=-1)
    mom = 2*MU*span*(U-span*(1-r))
    deriv = p*m*mom/(2*om**3)
    hp = np.stack((-deriv,deriv),axis=-1)/h
    x,w = grid(order)
    phase = np.zeros_like(m)
    for u,b in zip(x,w):
        phase += b*quantities(r*u)[2]
    phase *= L*r
    wave = np.exp(1j*phase)
    gate = np.sin(pi*r)**2
    gate_deriv = pi*np.sin(2*pi*r)
    a = h*(wave*gate)[...,None]
    d = ((L*delta)[...,None]*a -
         1j*wave[...,None]*(hp*gate[...,None]+h*gate_deriv[...,None]))
    return a,d


def setup(ratios,U,d):
    span = d*np.asarray(ratios)[:,None]
    p = K/2*(U-span)**2
    L = 2*span/(G*QI)
    return p,span,L


def hilbert(ratios,U,d,order):
    """Positive-frequency moments, evaluated with different time grids."""
    p,span,L = setup(ratios,U,d)
    r,v = grid(order)
    s,w = grid(order+1)
    a,b = profile(r,p,U,span,L)
    c,e = profile(s,p,U,span,L)
    # Antisymmetric numerator cancels the principal-value pole. Disjoint grids.
    proj = np.outer(v,w)/(r[:,None]-s[None,:])/(4*pi)
    def positive(f,g,h,j):
        diag = np.sum((f.conj()*g).real*v[None,:,None],axis=1)/2
        x = np.einsum('ij,bih,bjh->bh',proj,f.conj(),j)
        y = np.einsum('ij,bih,bjh->bh',proj,g,h.conj())
        return diag-(x-y).imag
    return np.stack((positive(a,a,c,c),positive(a,b,c,e),positive(b,b,e,e)),axis=1)


def fourier(lam,U,d,n):
    """Independent frequency sum with zero padding and endpoint correction."""
    p,span,L = setup([lam],U,d)
    r = np.arange(n)/n
    a = profile(r,p,U,span,L,order=20)[0][0]
    pad = 32
    b = abs(np.fft.fft(a,n=n*pad,axis=0)[:n*pad//2+1]/n)**2
    # Composite trapezoidal rule with three Richardson extrapolations.
    t = (2*pi/pad)*np.arange(len(b))[:,None]
    def integrate(z):
        def trap(k):
            return (np.sum(z[::k],axis=0)-(z[0]+z[-1])/2)*(k/pad)
        # 2 pi normalization cancels frequency step.
        q = np.array([trap(k) for k in (1,2,4,8)])
        for factor in (4,16,64):
            q = (factor*q[:-1]-q[1:])/(factor-1)
        return q[0]
    return np.array([integrate(b*t**j) for j in range(3)])


def batch(x,U,d,eta,beta,order):
    # Return number, energy and readout parent energy per unit log age ratio.
    p,span,L = (arr.ravel() for arr in setup(x,U,d))
    omega = np.hypot(p,MU*U**2)
    mom = hilbert(x,U,d,order)
    assert np.all(mom>0)
    assert np.all(mom[:,0]*mom[:,2]>=mom[:,1]**2)
    m0,m1,m2 = mom.transpose(1,0,2)
    count = m1.sum(axis=1)+2*p*L*m0[:,1]
    shifted = m2.sum(axis=1)/L+2*p*m1[:,1]
    energy = p*count+shifted
    weight = 2*eta*K**3*d*(U-span)**5*x/beta
    return np.stack((count,energy,omega*count),axis=1)*weight[:,None]


def totals(T,eta,beta,order,n):
    d = expm1(T/2)
    U = 1+d
    r,w = grid(n)
    # Unsuppressed contribution from each full decade of age.
    t = np.concatenate([10.**(-k-r) for k in range(8)])
    flat = batch(t,U,d,eta,beta,order).reshape(8,n,3)
    decades = np.einsum('kij,i->kj',flat,w)*log(10)
    complete = np.vstack((np.zeros(3),np.cumsum(decades,axis=0)))
    # Younger births with amplitude L/Lstar. Residual measure r^2 dlog r.
    t = np.concatenate([r*10.**(-k) for k in range(9)])
    core = batch(t,U,d,eta,beta,order).reshape(9,n,3)
    return complete+np.einsum('kij,i->kj',core,w*r)


def solve(root):
    seeds = read(root/'HDBLAST_SEQUENCE_20261215'/'late.csv')
    seed, = [r for r in seeds if [r[k] for k in 'case stretch drag q0 start model'.split()]
             == ['0-16384','1','0.3','0.333333333333','20','sweep']]
    beta = float(seed['beta'])
    cases = read(root/'HDBLAST_PLASMA_20261215'/'duration.csv')
    assert len(cases)==4
    rows = []
    for row in cases:
        eta,T = float(row['eta']),float(row['horizon'])
        U,d = exp(T/2),expm1(T/2)
        h = hilbert([1,.5,.01,0],U,d,32)
        # Parseval at zero age for each real helicity profile after rescaling.
        assert abs(h[3,2].sum()-pi**2/2) < 1e-12
        assert abs(h[3,0].sum()-3/8) < 1e-12
        err = 0.
        for k,lam in enumerate((1,.5,.01)):
            direct = fourier(lam,U,d,4096)
            err = max(err,np.max(np.abs(direct/h[k]-1)))
        assert err < 1e-9
        low = totals(T,eta,beta,20,12)
        full = totals(T,eta,beta,32,20)
        refine = np.max(abs(low/full-1))
        assert refine < 1e-10
        coeff = eta*G*QI*K**3*U**5*pi**2/(2*beta)
        for k,(N,E,R) in enumerate(full):
            slope = (E-full[k-1,1])/(log(10)*coeff) if k else 0.
            assert E>R>0 and N>0
            rows.append([eta,T,10.**(-k),N,E,R,E-R,E/R,coeff,slope])
        assert abs(slope-1)<.00014
        print('Width, FFT difference, refinement, final slope ratio',eta,err,refine,slope)
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=HERE.parent)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    rows = solve(args.source)
    dest = HERE/'moments.csv'
    if args.write:
        with dest.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(HEADER)
            w.writerows([[format(z,'.13g') for z in row] for row in rows])
    saved = read(dest)
    assert list(saved[0])==HEADER and len(saved)==len(rows)==36
    expected = [[float(r[k]) for k in HEADER] for r in saved]
    np.testing.assert_allclose(expected,rows,rtol=2e-8,atol=0)
    print('Verified 36 pair moment comparisons')


if __name__=='__main__':
    main()
