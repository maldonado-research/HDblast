"""Static pair probability and work. See static.md for the projection and tail bounds."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, pi, sqrt
from pathlib import Path

from mpmath import mp
import numpy as np
from scipy.special import roots_legendre, spherical_jn

HERE = Path(__file__).resolve().parent
NAMES = ('speed gap_time ramp_ratio norm derivative first count work '
         'work_ratio energy_ratio energy_floor count_tail work_tail').split()
U = 8192.


def grid(a,b,n,size=4):
    """Panelled Gauss-Legendre rule with width at most size."""
    z,w = roots_legendre(n)
    count = int(np.ceil((b-a)/size))
    dx = (b-a)/count
    return (a+dx*(np.arange(count)[:,None]+(1+z)/2)).ravel(),np.tile(w*dx/2,count)


def mul(p,q):
    return list(np.convolve(np.asarray(p,dtype=object),np.asarray(q,dtype=object)))


def value(p,x):
    result = F(0)
    for c in reversed(p):
        result = result*x+c
    return result


def product(lam):
    """Each interval carries a polynomial in r with rational coefficients."""
    cut = sorted({F(0), F(1), min(F(1),1/lam), max(F(0),1-1/lam)})
    def ramp(t):
        if value(t,mid)>=1:
            return [F(1)]
        return mul(mul(t,t),[3-2*t[0],-2*t[1]])
    for a,b in zip(cut,cut[1:]):
        mid = (a+b)/2
        yield a,b,mul(ramp([F(0),lam]),ramp([lam,-lam]))


def convert(x):
    return mp.mpf(x.numerator)/x.denominator


def smooth(lam):
    """Exact polynomial moments, log integral and two Fourier evaluations."""
    panels, jumps = [], {}
    S,D = F(0),F(0)
    for a,b,p in product(lam):
        def integrate(poly):
            return sum(c*(b**(i+1)-a**(i+1))/(i+1) for i,c in enumerate(poly))
        S += integrate(mul(p,p))
        q = p
        for j in range(len(p)):
            if j==1:
                D += integrate(mul(q,q))
            for x,sign in [(a,1),(b,-1)]:
                jumps[x,j] = jumps.get((x,j),0)+sign*value(q,x)
            q = [c*i for i,c in enumerate(q) if i]
        local = [p[-1]]
        for c in reversed(p[:-1]):
            local = mul(local,[(a+b)/2,(b-a)/2])
            local[0] += c
        coefs = np.array([float(x) for x in local])
        panels.append((float((a+b)/2),float((b-a)/2),
                       np.polynomial.legendre.poly2leg(coefs)))
    jumps = [(x,j,c) for (x,j),c in jumps.items() if c]
    assert all(j>=2 for _,j,_ in jumps)
    if lam>=2:
        assert D==12*lam/5 and S==1-F(44,35)/lam
    with mp.workdps(60):
        def primitive(n,x):
            if x==0:
                return mp.mpf(0)
            return x**n*(mp.log(abs(x))-mp.harmonic(n))/factorial(n)
        M = -mp.fsum((-1)**j*convert(c*e)*primitive(j+k,convert(x-y))
                     for x,j,c in jumps for y,k,e in jumps)
    def power(u):
        # Regular at zero by construction. u is nonnegative.
        total = np.zeros_like(u,dtype=complex)
        for mid,half,coefs in panels:
            t = u*half
            series = sum(c*(-1j)**j*spherical_jn(j,t) for j,c in enumerate(coefs))
            total += 2*half*np.exp(-1j*u*mid)*series
        return abs(total)**2
    def tail(u):
        return abs(sum(float(c)*np.exp(-1j*u*float(x))/(1j*u)**(j+1)
                       for x,j,c in jumps))**2
    C = sum(float(abs(c))*U**(2-j) for x,j,c in jumps)
    return float(S),float(D),float(M),power,tail,C


def hann():
    with mp.workdps(50):
        x = 2*mp.pi
        M = mp.pi**2*(mp.si(x)/x+2*(mp.euler+mp.log(x)-mp.ci(x))/x**2)
    def power(u):
        r = u/(2*pi)
        return (.5*np.sinc(r)+.25*(np.sinc(r-1)+np.sinc(r+1)))**2
    def tail(u):
        return 16*pi**4*np.sin(u/2)**2/(u**2*(u**2-4*pi**2)**2)
    return 3/8,pi**2/2,float(M),power,tail,4*pi**2/(1-(2*pi/U)**2)


def compute(lam):
    S,D,M,power,tail,C = smooth(lam) if lam else hann()
    assert 0<M<=pi*sqrt(S*D) and D>=pi**2*S
    # Independent high-frequency power formula from derivative jumps.
    u,w = grid(16,U,16)
    np.testing.assert_allclose(power(u[:200]),tail(u[:200]),rtol=1e-7,atol=2e-20)
    high = tail(u)
    top = np.array([w @ (u**j*high) for j in range(3)])
    r,q = grid(0,16,20)
    low = power(r)
    numeric = top + np.array([q @ (r**j*low) for j in range(3)])
    total = np.array([pi*S,M,pi*D])
    residual = total-numeric
    trunc = C*C/((5-np.arange(3))*U**(5-np.arange(3)))
    assert np.all(abs(residual)<=trunc+1e-11*total)
    for speed in (0.,sqrt(.9996)):
        for Z in (.01,1.,3.,8.,30.):
            A = (1+speed)*Z
            for n in (12,24):
                t,h = grid(0,Z,n)
                spectral = power(t)
                below = np.array([h @ (t**j*spectral) for j in range(3)])
                count = (A*(total[0]+below[0])+M-below[1])/(2*pi)
                work = (total[2]+below[2]+A*(M-below[1]))/(2*pi)
                if n==12:
                    coarse = [count,work]
            np.testing.assert_allclose([count,work],coarse,rtol=5e-12,atol=0)
            # Direct integration of the original shifted density on [-Z,U].
            y,w = grid(-Z,16,18)
            low = w*power(abs(y))*(y+A)
            direct = np.array([low.sum()+top[1]+A*top[0],low@y+top[2]+A*top[1]])/(2*pi)
            bounds = (trunc[1:]+A*trunc[:2])/(2*pi)
            assert np.all(abs([count,work]-direct)<=bounds+1e-11*direct)
            ratio = work/D
            energy = 1+(1-speed)*work/(Z*count)
            floor = 1+(1-speed)*pi*pi/(Z*(2*A+pi))
            assert .5<ratio<1+speed/2 and energy>floor
            if speed and not lam and Z in (3.,8.):
                assert ratio>1.03
            if speed and lam==F(3,2) and Z==8.:
                assert ratio>1.06
            yield (speed,Z,float(lam),S,D,M,count,work,ratio,energy,floor,*bounds)


def check_threshold():
    """Sign of the Hann correction at successive extrema with speed 1/3."""
    *_,tail,C = hann()
    for phase,sign in ((pi/2,1),(3*pi/2,-1)):
        Z = 40*pi+phase
        u,w = grid(Z,U,16)
        correction = w @ (u*(4*Z/3-u)*tail(u))
        # U exceeds 4Z/3, so the discarded integrand has magnitude <= C^2/u^4.
        assert sign*correction>C*C/(3*U**3)


def main(write):
    check_threshold()
    rows = [r for shape in [0,F(1,2),F(1),F(3,2),F(2),F(4),F(8)] for r in compute(shape)]
    path = HERE/'static.csv'
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(NAMES)
            w.writerows([[format(v,'.13g') for v in r] for r in rows])
    with path.open() as f:
        saved = list(csv.DictReader(f))
    assert len(saved)==len(rows)==70 and list(saved[0])==NAMES
    np.testing.assert_allclose([[float(r[k]) for k in NAMES] for r in saved],rows,
                               rtol=1e-10,atol=0)
    print('Checked',len(rows),'static pair-energy comparisons')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
