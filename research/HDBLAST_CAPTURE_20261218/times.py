"""Exact finite-time donor probabilities by return moments and a Taylor remainder."""
from fractions import Fraction as Q
from math import factorial
import sys
from pathlib import Path

L, N = 2400,320
G2 = 6*L**2//100
D = L//8 - 6*L*2//25
assert L%800==0 and G2==345600 and D==-852


def walks():
    c = [0]*(N+2)
    c[0],c[2]=1,6
    for i in range(2,N//2+1):
        a=2*(2*i-1)*(10*i*i-10*i+3)
        b=36*(i-1)*(2*i-1)*(2*i-3)
        c[2*i],r=divmod(a*c[2*i-2]-b*c[2*i-4],i**3)
        assert r==0 and c[2*i]%6==0
    return c


def moments(split):
    assert split in (0,3)
    count=walks()
    plus,minus=[0],[1]
    p,m=[],[]
    for n in range(N):
        factor=G2*(-192)**n
        p.append(factor*(count[n]+count[n+1]//6))
        m.append(factor*(count[n]-count[n+1]//6))
        x,y=plus[n],minus[n]
        plus.append(D*x+split*y+sum(p[k]*plus[n-1-k] for k in range(n)))
        minus.append(D*y+split*x+sum(m[k]*minus[n-1-k] for k in range(n)))
    return plus,minus


def estimate(t,pair):
    assert 0<=t<=100
    den = 1
    num = 0
    for vec in pair:
        # Horner iteration for the two real components of exp(-it(H-a)).
        re,im,den=vec[-1],0,1
        for j in range(N,0,-1):
            den *= L*j
            re,im = vec[j-1]*den+t*im,-t*re
        num+=re**2+im**2
    value=Q(num,den**2)
    err=Q(73**(N+1),factorial(N+1))
    assert 3*err<Q(1,10**50)
    return value,3*err


def interval(z):
    unit=10**15
    def fmt(q):
        return f"{q//unit}.{q%unit:015d}"
    x,r=z
    return fmt(max(0,((x-r)*unit)//1)),fmt(min(unit,-((-(x+r)*unit)//1)))


def main():
    p,q=moments(0),moments(3)
    rows=['time,matched_lower,matched_upper,split_lower,split_upper']
    for t in range(101):
        a,b=estimate(t,p),estimate(t,q)
        assert b[0]-b[1]>Q('.095')
        rows.append(','.join([str(t),*interval(a),*interval(b)]))
        if t%20==0:
            print(rows[-1])
    out='\n'.join(rows)+'\n'
    if sys.argv[1:]==['--write']:
        Path('times.csv').write_text(out)
    else:
        assert not sys.argv[1:]
        assert Path(__file__).with_suffix('.csv').read_text()==out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
