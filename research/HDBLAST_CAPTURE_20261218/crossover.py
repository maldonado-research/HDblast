"""Near the second pole threshold. Run with assertions enabled."""
import csv
from math import pi, sqrt, sin, isclose
from pathlib import Path
import sys
import warnings

from scipy.integrate import quad, IntegrationWarning
from scipy.optimize import brentq
from scipy.special import ellipkm1, erfcx
sys.path.insert(0, str(Path(__file__).resolve().parent))
from width import boundary, A, B, a, d, c, W0

b = 2*W0-1
D = 2*d*c/(sqrt(a)*B**2)


def below(y):
    """W(-y), doing two of the three angular integrals analytically."""
    def kernel(t):
        u=1.5*y/a+sin(t/2)**2
        return ellipkm1(u*(2+u)/(1+u)**2)/(1+u)
    # Resolve the rounded logarithmic endpoint explicitly.
    point=min(pi/2, 12*sqrt(y/a))
    val,err=quad(kernel,0,pi,points=[point],limit=300,epsabs=5.e-13,epsrel=5.e-13)
    assert err<1.e-10
    return 3/pi**2*val


def reduced(x,h,lam):
    scale=D**2*h**4/A
    edge=((b+1)*d+sqrt((b-1)**2*d*d+4*b*h*h))/(2*b)
    dq=lam*scale
    q=edge+dq
    z=x*scale/A
    p0=d-b*edge
    w=boundary(z/a) if x>0 else below(-z)
    # Subtract F_eff(0,q2)=0 analytically. Values of q2 near d make
    # direct subtraction of d and q unnecessarily ill-conditioned.
    dp=-b*dq-z*(1-q*w/a)-2*q*(w-W0)
    return (-dq-z*(1+q*w/a)+h*h*dp/(p0*(p0+dp)))/scale


def universal(lam):
    # Total mass in u=sqrt(x) plus an atom below the band.
    root=(sqrt(1+4*lam)-1)/2 if lam>0 else 0
    pole=2*root/(1+2*root)
    value,err=quad(lambda u:2*u*u/(pi*((u*u+lam)**2+u*u)),0,float('inf'),
                   epsabs=1.e-12,epsrel=1.e-12)
    assert abs(value+pole-1)<1.e-11 and err<1.e-10
    return root,pole


def critical(tau):
    # Independent real and imaginary integrals with oscillatory quadrature.
    def weight(x):
        return 1/(pi*sqrt(x)*(x+1)) if x>0 else 0.
    def piece(w):
        v,e=quad(weight,0,float('inf'),weight=w,wvar=tau,limlst=250,
                 limit=400,epsabs=2.e-10)
        assert e<2e-9
        return v
    z=piece('cos')-1j*piece('sin')
    assert abs(z-erfcx((1j*tau)**.5))<1.e-8
    return abs(z/A)**2


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    warnings.simplefilter("error",IntegrationWarning)
    for lam in [-10,-1,-.01,0,.01,1,10]:
        universal(lam)
    for tau in [.1,1,10,100]:
        print('scaled time and critical donor probability',tau,critical(tau))

    rows=[]
    for lam in [-1,0,1]:
        s,mass=universal(lam)
        for j in range(5):
            h=.0025/2**j
            discrepancy=0.
            for x in [.1,.5,1.,2.,10.]:
                target=sqrt(x)/(pi*((x+lam)**2+x))
                actual=(1/reduced(x,h,lam)).imag/pi
                discrepancy=max(discrepancy,abs(actual/target-1))
            assert discrepancy<.02
            binding=residue=0.
            if lam>0:
                r=brentq(lambda t:reduced(-t*t,h,lam),.5*s,2*s,xtol=1e-13)
                binding=r*r
                eps=1.e-3*binding
                residue=2*eps/(reduced(-binding-eps,h,lam)-reduced(-binding+eps,h,lam))
                assert abs(residue-mass)<.01
            row=[lam,h,D**2*h**4/A,discrepancy,binding,residue]
            print(*row)
            rows.append(row)
        assert discrepancy<1e-4
        if lam>0:
            assert abs(binding-s*s)<1e-5 and abs(residue-mass)<1e-5
    table=Path(__file__).with_suffix('.csv')
    if sys.argv[1:]==['--write']:
        with table.open('w') as f:
            out=csv.writer(f,lineterminator='\n')
            out.writerow('lambda h q_scale max_relative_density_error depth_scaled odd_mass_scaled'.split())
            out.writerows(rows)
    else:
        assert not sys.argv[1:]
        with table.open() as f:
            saved=list(csv.reader(f))[1:]
        assert len(saved)==len(rows)
        for row,ref in zip(rows,saved):
            assert len(row)==len(ref)
            assert all(isclose(x,float(y),rel_tol=1.e-6,abs_tol=5.e-8)
                       for x,y in zip(row,ref))


if __name__=='__main__':
    main()
