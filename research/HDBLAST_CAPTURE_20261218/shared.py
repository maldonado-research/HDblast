"""Shared cubic pair field with one excitation. Energies in model units."""
from fractions import Fraction as Q
from math import factorial, exp, isclose, sqrt
from pathlib import Path
import csv
import sys

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0e
sys.path.insert(0, str(Path(__file__).resolve().parent))
import watson

A = Q('0.48')
D = Q('0.125')
G2 = A*D
ERR = Q('0.00125')
a,d,g2 = map(float,(A,D,G2))


def path_prob(r):
    m = sum(factorial(2*r)//(factorial(i)*factorial(j)*factorial(r-i-j))**2
            for i in range(r+1) for j in range(r+1-i))
    return Q(m,6**(2*r))


def exact():
    watson.verify_algebra()
    low,high = watson.enclosure()
    assert watson.LOWER <= low < high <= watson.UPPER
    assert 2*A-D-ERR>D*(2*high-1)
    z = 1/(1+D*high/A)
    assert z*z>Q('.51394')
    # Lower bound on the magnitude y of the surviving even-like bound pole.
    y=Q('.047')
    x=y/A
    L=sum(path_prob(k)/(1+x)**(2*k+1) for k in range(14))
    assert D+y-D*((2+x)*L-1)<0
    # Odd/even donor amplitude ratio, then upper bound on bound-pole residue.
    ratio=ERR/(y+D*x*L)
    residue=1/(1+(D+y-ERR)**2/G2)
    upper=ratio**2*residue**2
    assert upper<Q('.00023')
    assert 2*z-1-100*ERR>0 and (2*z-1-100*ERR)**2>Q('.095')
    print('Exact tolerances: odd survival at matching > 0.51394,',
          'at detuning < 0.00023, finite-time lower bound > 0.095 through 100.')
    print('Upper bound',float(upper),'finite-time lower bound',float((2*z-1-100*ERR)**2))


def integral(x,k):
    # W and -W' from a scaled modified Bessel transform.
    assert x>0 or k==0
    value,error=quad(lambda t: (1. if k==0 else t)*exp(-x*t)*i0e(t/3.)**3,
                     0.,float('inf'),epsabs=3.e-13,epsrel=3.e-13,limit=400)
    assert error < 1e-10 * max(1,abs(value))
    return value


def poles(split, W):
    def entries(y):
        x=y/a
        w=integral(x,0) if y else W
        return (d+y-d*((2+x)*w-1), y+d*x*w)

    def ev(y):
        p,m=entries(y)
        return (p+m)/2 - sqrt(((p-m)/2)**2+split**2)
    y=brentq(ev,0,1,xtol=1e-15)
    p,m=entries(y)
    q=-split/m
    assert abs(p+q*split)<2e-12
    x=y/a
    w,b=integral(x,0),integral(x,1)
    plus=(2+x)*b-w
    minus=w-x*b
    assert plus>0 and minus>0
    Z=1/(1+(d/a)*(plus+q*q*minus)/(1+q*q))
    # Total donor survival for an initially odd or even donor.
    odd=Z*Z*q*q/(1+q*q)
    even=Z*Z/(1+q*q)
    edge=0. if split else 1/(1+(d/a)*W)
    return [-y, Z, q, edge, odd+edge*edge, even]


def main():
    exact()
    W=integral(0,0)
    assert abs(W-float(watson.UPPER))<1e-11
    print('Watson integral',W)
    y=brentq(lambda t:d+t-d*(integral(t/a,0) if t else W),0.,1.,xtol=1e-15)
    separate=1/(1+(d/a)*integral(y/a,1))
    print('Independent energy, Z, survival',-y,separate,separate**2)
    rows=[]
    for split in [0.,.0000125,.000125,.00125]:
        result=poles(split,W)
        print('Shared',split,*result)
        rows.append([split,*result])
    assert rows[-1][-2] < .00023
    assert abs(rows[0][-2]-.51394743938)<1e-10
    assert abs(rows[0][-1]-.32790290982)<1e-10
    assert abs(separate**2-.36038073231)<1e-10
    if len(sys.argv)>1:
        assert sys.argv[1:]==['--write']
        with open('shared.csv','w') as f:
            out=csv.writer(f,lineterminator='\n')
            out.writerow('half_split energy Z odd_even_ratio edge_Z odd_survival even_survival'.split())
            out.writerows(rows)
    else:
        with Path(__file__).with_suffix('.csv').open() as f:
            saved=list(csv.reader(f))[1:]
        assert len(saved)==len(rows)
        for ref,row in zip(saved,rows):
            assert len(ref)==len(row)
            assert all(isclose(float(x),v,abs_tol=2e-12,rel_tol=1e-10) for x,v in zip(ref,row))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
