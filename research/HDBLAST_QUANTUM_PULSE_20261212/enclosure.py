"""Outward rational bounds for the prolate-coordinate Sauter energy integral."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path
import json

PI_LO, PI_HI = F('3.1415926'), F('3.1415927')
Q = F('.303')
MU_LO, MU_HI = F('.28611890'), F('.28611891')
SCALE = 10**30
STEPS = 28


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def ceildiv(n,d):
    return (n+d-1)//d


def exponential(x, lower):
    """Enclose exp(-x) with scaled integers and directed rounding."""
    need(x>=0,'exponential domain')
    n=1<<STEPS
    if lower:
        v=max(0,SCALE-ceildiv(x.numerator*SCALE,n*x.denominator))
        for _ in range(STEPS):
            v=v*v//SCALE
    else:
        v=ceildiv(SCALE*n*x.denominator,n*x.denominator+x.numerator)
        for _ in range(STEPS):
            v=ceildiv(v*v,SCALE)
    return F(v,SCALE)


def start(t,z,lower):
    """Upper y endpoint for a lower bound on the integral and conversely."""
    m=MU_HI if lower else MU_LO
    c=m*m/(1-z*z)
    rad=1+c/t**2
    r=isqrt((rad.numerator*SCALE**2)//rad.denominator)
    if not lower:
        r+=1
    y=c/(1+F(r,SCALE))
    return F((ceildiv if lower else intdiv)(y.numerator*10**15,y.denominator),10**15)


def intdiv(n,d):
    return n//d


def moment_sum(y,z,a,b,lower,per_time):
    rate=2*(PI_HI if lower else PI_LO)
    e=exponential(rate*y,lower)
    m0=e/rate
    m1=(e*y+m0)/rate
    m2=(e*y*y+2*m1)/rate
    m3=(e*y**3+3*m2)/rate
    p,q=(a,b) if lower else (b,a)
    if per_time:
        return p*(1-z**2)*m0+(3-z**2)*m1/q+3*m2/q**3+m3/q**5
    return p*p*(1-z**2)*m0+(3-z**2)*m1+3*m2/q**2+m3/q**4


def box(a,b,n,lower,per_time=False):
    """Monotone rectangles in z and exact exponential moments in y."""
    total=0
    for i in range(1,n) if lower else range(n):
        z=F(i,n)
        y=start(b if lower else a,z,lower)
        term=moment_sum(y,z,a,b,lower,per_time)
        if lower:
            for x in (1+z,1-z):
                term*=1-exponential(2*PI_LO*a*a*x,False)
            total+=term.numerator*SCALE//term.denominator
        else:
            total+=ceildiv(term.numerator*SCALE,term.denominator)
    return 4*Q**2*F(total,n*SCALE)/(PI_HI if lower else PI_LO)**2


def prove():
    base=run_path(str(Path(__file__).resolve().with_name('bound.py')))
    base['prove']()
    # mu^4 = m^4 L² / (q² 6 M4² 2r*).
    length=F('50e-6')/F('1.973269804e-16')
    m=F('.000511')
    mu4=m**4*length**2/(Q**2*6*F('2.435e18')**2*F('2e-25'))
    need(MU_LO**4<mu4<MU_HI**4 and m*560>MU_HI,'input scales')
    # All durations compared to maximal integrated conductivity.
    c=F('.000503')
    z=F('1.238')
    need((2*PI_HI*F('.4'))**2*(F('.287')**2+F('.4')**2)<z*z,'short scale')
    short=4*Q**2/PI_HI**4*exponential(z,True)*(1+z+z*z/3)/F('.4')
    broad=F('.00221')*F('2.5')
    middle=min(box(F(i,40),F(i+1,40),48,True,True) for i in range(16,100))
    need(min(short,middle,broad)>F('10.5')*c,'all-width work ratio')
    # Small T via log convexity. Intermediate T via full angular interval.
    small=8*Q**2/PI_LO**4/(1-2*PI_HI/F(25))
    need(2*PI_HI<25 and small<1,'fast switch')
    def coarse(a,b):
        return 4*Q**2/PI_LO**2*moment_sum(F(0),F(0),a,b,False,False)
    first=coarse(F('.2'),F(1))
    second=box(F(1),F(15),64,False)
    third=box(F(15),F('18.97'),8192,False)
    fourth=box(F('18.974'),F('19.02'),8192,True)
    need(max(first,second,third)<1<fourth,'peak bracket')
    return {'lower_bounds_R_over_max_reference':[float(r/c) for r in (short,middle,broad)],
            'peak_upper_bounds':[float(r) for r in (small,first,second,third)],
            'peak_lower_on_18_974_to_19_02':float(fourth)}


if __name__=='__main__':
    print(json.dumps(prove(),indent=2))
