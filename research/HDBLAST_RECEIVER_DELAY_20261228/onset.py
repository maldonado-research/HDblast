"""Enclose the early expansion coefficients using the decimal calibration exactly."""
from csv import reader
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions")

path = Path(__file__).resolve().parents[1]/'HDBLAST_AUTONOMOUS_SOURCE_20261228'/'material.csv'
with path.open() as stream:
    rows = reader(stream)
    assert next(rows) == ['chi','V','D1','D2','B1','B2']
    x,V,D1,D2,B1,B2 = zip(*[[F(t) for t in row] for row in rows])
assert len(x)==523 and x[0]==0 and D1[0]==D2[0]==B1[0]==B2[0]==0
h = [b-a for a,b in zip(x,x[1:])]
assert min(h)>0


def derivative(y):
    """Not-a-knot spline. Eliminate endpoint second derivatives, then certify residual."""
    slope=[(b-a)/d for a,b,d in zip(y,y[1:],h)]
    rhs=[6*(b-a) for a,b in zip(slope,slope[1:])]
    low=h[:-1].copy()
    high=h[1:].copy()
    diag=[2*(a+b) for a,b in zip(low,high)]
    for i,edge,neighbor in [(0,low,high),(-1,high,low)]:
        r=edge[i]/neighbor[i]
        diag[i]+=edge[i]*(1+r)
        neighbor[i]-=edge[i]*r
        edge[i]=F(0)
    gap=min(b-abs(a)-abs(c) for a,b,c in zip(low,diag,high))
    assert gap>0
    # The floating solve only proposes a vector of exact dyadic rationals.
    d=list(map(float,diag))
    z=list(map(float,rhs))
    for i in range(1,len(d)):
        m=float(low[i])/d[i-1]
        d[i]-=m*float(high[i-1])
        z[i]-=m*z[i-1]
    z[-1]/=d[-1]
    for i in reversed(range(len(z)-1)):
        z[i]=(z[i]-float(high[i])*z[i+1])/d[i]
    v=[F(0)]+list(map(F,z))+[F(0)]
    error=max(abs(a*v[i]+b*v[i+1]+c*v[i+2]-t)
              for i,(a,b,c,t) in enumerate(zip(low,diag,high,rhs)))/gap
    ratio=h[0]/h[1]
    center=slope[0]-h[0]*((3+2*ratio)*v[1]-2*ratio*v[2])/6
    radius=h[0]*(3+4*ratio)*error/6
    assert radius<F(1,10**12)
    return center,radius


def root(y):
    d=10**22
    z=isqrt(y.numerator*d*d//y.denominator)
    return F(z,d),F(z+1,d)


e=F(9,5)
T=F(9,8)
g=F(3,10**6)
klo,khi=root(F(33,64))
b2=1+e*e-8/e**2
blo,bhi=root(b2)
alo,ahi=root(1+e*e)
C4lo=16*(T+klo)**4/b2**2
C4hi=16*(T+khi)**4/b2**2
derivs=[(derivative(d),derivative(b)) for d,b in [(D1,B1),(D2,B2)]]


def onset(kappa,eta,seed):
    lower=upper=F(0)
    for (d,ed),(b,eb) in derivs:
        v=abs(b+kappa*d)
        err=eb+kappa*ed
        assert v>err
        lower+=(v-err)**2
        upper+=(v+err)**2
    # The initial clock adjustment uses 0 <= sin(seed)^2 <= seed^2.
    speed2lo=(alo-bhi)/e-2*(V[0]+g)
    speed2hi=(ahi-blo)/e-2*(V[0]+g*(1-F(28,63)*seed**2))
    assert speed2lo>0
    factor=(1+eta**2)*e**3/12
    return factor*speed2lo*lower/C4hi,factor*speed2hi*upper/C4lo


a,b=onset(0,F('0.00175'),F('3.16e-9'))
c,d=onset(200,F('0.05'),F('1e-12'))
assert F('.3870219872')<a<=b<F('.3870219873')
assert F('.3876747108')<c<=d<F('.3876747109')
lo=root(c*(1+F('0.00175')**2)/b-1)[0]
hi=root(d*(1+F('0.00175')**2)/a-1)[1]
assert F('.04') < lo < hi < F('.042')
print('Cubic expansion deficit factors',float(a),float(c))
print('Required magnitude in A to match B at onset',float(lo),float(hi))

# Minimax mismatch after allowing either reflection amplitude to vary.
a0,a1=onset(0,F(0),F('3.16e-9'))
b0,b1=onset(200,F(0),F('1e-12'))
assert F('.00031286094') < a0-b1 <= a1-b0 < F('.00031286095')
assert a1<c and 2*a0>d
assert F('.00062572188') < 2*(a0-b1) <= 2*(a1-b0) < F('.00062572190')
optlo=root(F('.05')**2*b0/a1)[0]
opthi=root(F('.05')**2*b1/a0)[1]
assert F('.04997')<optlo<opthi<F('.04999')
print('Incident factors',float(a0),float(b0))
print('Least worst discrepancy and required amplitude in A',float(a0-b1),float(optlo))
print('Remaining total uptake discrepancy at equal expansion',float(2*(a0-b1)))
