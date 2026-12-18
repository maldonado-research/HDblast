"""Boundary values of the simple cubic resolvent and narrowing odd peak."""
from math import pi, sqrt, sin, asin, isclose, log, atan
import csv
from pathlib import Path
import sys
import warnings
from scipy.integrate import quad, IntegrationWarning
from scipy.optimize import brentq
from scipy.special import ellipkm1, roots_legendre

a,d = .48,.125
W0 = 1.516386059151978
c = 3*sqrt(6)/(2*pi)
A,B = 1+d*W0/a, 2*d*(W0-1)
alpha = 1/(A*B)
C = c*sqrt(alpha/a)*(alpha*d/a+2*d/B**2)
gamma = C/A


def boundary(e):
    """W at physical energy E=a*e, from the upper half-plane."""
    assert 0<=e<1/3
    # Integrate the square-lattice formula over the third angle.
    t = 2*asin(sqrt(1.5*e))
    def kernel(k,imag):
        # u=s-1. Product form gives the correct sign very near the logarithm.
        u=sin((k+t)/2)*sin((k-t)/2)
        if u<=0:
            return ellipkm1((1+u)**2) if imag else ellipkm1(-u*(2+u))
        return 0. if imag else ellipkm1(u*(2+u)/(1+u)**2)/(1+u)

    def part(lo,hi,imag):
        if lo==hi:
            return 0.
        value,err=quad(kernel,lo,hi,args=(imag,),epsabs=2e-11,epsrel=2e-11,limit=180)
        assert err<1.e-9
        return value
    return 3/pi**2*complex(part(0,t,False)+part(t,pi,False),part(0,t,True))


def inverse(E,h):
    w=boundary(E/a)
    return -E*(1+d*w/a)-h*h/(d-E-d*((2-E/a)*w-1))


def profile(E,h):
    return (1/inverse(E,h)).imag/pi


def test(h):
    # Locate the dispersive zero and measure widths relative to its height.
    # This definition need not coincide with the finite-h maximum.
    y = alpha*h*h
    r = brentq(lambda E: inverse(E,h).real, .9*y,1.1*y,xtol=y*1.e-13)
    z = gamma*h**3
    level=profile(r,h)/2
    left,right=(brentq(lambda E:profile(E,h)-level,*sorted([r,r+sign*2*z]),
                       xtol=y*1.e-13) for sign in [-1,1])
    # Three half-widths of the asymptotic line shape on each side.
    nodes, weights=roots_legendre(72)
    m=3*z*sum(w*profile(y+3*z*x,h) for x,w in zip(nodes,weights))
    return [h,r,r/y, (right-left)/2, (right-left)/(2*z),
            m, m/(2*atan(3)/(pi*A))]


def main():
    warnings.simplefilter("error",IntegrationWarning)
    assert abs(boundary(0)-W0)<1e-10
    print('A B alpha C gamma', A,B,alpha,C,gamma)
    rows=[test(.0025/2**j) for j in range(5)]
    for r in rows:
        print(*r)
    exponents=[log(u[3]/v[3],2) for u,v in zip(rows,rows[1:])]
    print('Width exponents',*exponents)
    assert abs(exponents[-1]-3)<.001
    assert all(abs(rows[-1][idx]-1)<1e-4 for idx in [2,4,6])
    if sys.argv[1:]==['--write']:
        with open('width.csv','w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow('split E0 E0_ratio halfwidth width_ratio peak_mass mass_ratio'.split())
            w.writerows(rows)
    else:
        assert len(sys.argv)==1
        with Path(__file__).with_suffix('.csv').open() as f:
            table=list(csv.reader(f))[1:]
        assert len(rows)==len(table)
        for row,ref in zip(rows,table):
            assert len(row)==len(ref)
            assert all(isclose(x,float(y),rel_tol=1e-7) for x,y in zip(row,ref))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
