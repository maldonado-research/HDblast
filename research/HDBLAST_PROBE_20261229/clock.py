"""Conditional time and energy budgets for a flux-free radiation wall.
All inequalities in this file use the decimal entries of results.csv.
"""
import csv
from math import isqrt
from fractions import Fraction as Q
from pathlib import Path
import sys

root=Path(__file__).resolve().parent
scale=10**12


def sqrt_up(a):
    return Q(isqrt(int(a*scale**2))+1,scale)


def horizon(m,c,count=4096):
    # k²=17/64-x²+(m+9c/4)x⁴+c²x⁸ decreases on 0<x≤1/4 here.
    assert m>0 and c>0 and m<272
    b=m+9*c/4
    assert 4*b/16+8*c*c/4096<2
    den=4*count
    # Common positive denominator for the entire k² polynomial on the grid.
    h=64*b.denominator*c.denominator**2
    d=h*den**8
    A=17*(d//64)
    B=d//den**2
    C=int(b*(d//den**4))
    E=int(c*c*h)
    total=0
    for j in range(count+1):
        k2=A-B*j*j+C*j**4+E*j**8
        t=isqrt((d*scale**2)//k2)
        if j==0:
            first=t
        total+=t
    return Q(total-t,scale*den),Q(total-first+count,scale*den)


def analyze(r):
    f=lambda name:Q(r[name])
    c=f('rho4')*256
    budget=10000*c
    lo,hi=horizon(f('m4'),c)
    assert Q(45,100)<lo<hi<Q(51,100)
    # Upper bound for every nonincreasing coupling in the boxed finite model.
    D=sum(n*n for n in range(1,int(r['M'])+1))
    a=D*f('g')/2
    e=f('H')+f('G')
    boxed=e+a*f('L')
    assert boxed<budget
    caps=[]
    for T in (Q(15,100),Q(4,10)):
        # Conditional canonical estimate, assuming the given initial moments.
        z=a*T/2
        worst=Q(0)
        for init,x2 in [(e,f('Y2')),(f('G'),f('Y20'))]:
            top=z+sqrt_up(z*z+1+2*(init+a*sqrt_up(x2)))
            worst=max(worst,(top*top-1)/2)
        caps.append(worst)
    assert caps[0]<budget
    def down(x):
        return int(x*10**7)/10**7
    def up(x):
        return (int(x*10**7)+1)/10**7
    return dict(run=r['run'],horizon_low=down(lo),horizon_high=up(hi),
                budget=down(budget),box_max=up(boxed),short_max=up(caps[0]),
                slow_max=up(caps[1]),margin=down(budget-boxed))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    with (root/'results.csv').open() as f:
        rows=[analyze(r) for r in csv.DictReader(f)]
    fn=root/'clock.csv'
    if '--write' in sys.argv:
        with fn.open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with fn.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            assert {k:str(v) for k,v in a.items()}==b
    print(len(rows),'clock checks',min(x['horizon_low'] for x in rows),
          max(x['horizon_high'] for x in rows),'min margin',min(x['margin'] for x in rows))
