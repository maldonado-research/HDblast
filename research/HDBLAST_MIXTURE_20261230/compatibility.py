"""Check the local stiff-fluid compatibility polynomial on printed wall derivatives."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from pathlib import Path
import sys


def polynomial(R, k, sigma, phi, V, N, X, Y, lam):
    """X and Y are the UU and Un components of the scalar Hessian."""
    v = n = vn = angular = st = sh = hess = 0
    for f,t,r,x,y,l in zip(phi,V,N,X,Y,lam,strict=True):
        m = l/R**2
        w = sigma*r-k*t
        z = x-3*w+m*f
        t0, r0 = t-k*f, r-sigma*f
        v += t*t
        n += r*r
        vn += t*r
        angular += m*f*f
        st += t*x-r*y-m*f*t0
        sh += t*y-r*z-m*f*r0
        hess += (x*x-2*y*y+z*z+2*m*(r0*r0-t0*t0)
                 +m*(l-2)*f*f/R**2-2*m*f*w+3*w*w)
    s = (v-n-angular)/2
    assert s>0
    ric = 8*s+6*(v*v+n*n-2*vn*vn+angular*angular/3)
    mix = hess+ric+3*(-k*st+sigma*sh)  # 4 s_uv
    b = 2*(sigma**2-k**2)-F(4,3)-(v-n)+(mix/s-(st**2-sh**2)/s**2)/6
    plus = -(k+sigma)**2-(v+n+2*vn)/2-(k+sigma)*(st+sh)/(4*s)
    minus = -(k-sigma)**2-(v+n-2*vn)/2-(k-sigma)*(st-sh)/(4*s)
    return plus,b,minus,2*s/(v+n+2*vn),(v+n-2*vn)/(2*s)


def control():
    # A single radial massless scalar with timelike gradient is itself a stiff fluid.
    for v,n,x,y in [(3,2,1,0),(5,-3,2,10),(-7,2,3,-1),(4,0,3,2)]:
        p,b,m,lo,hi = polynomial(F(4),F(1,2),F(9,8),[F(0)],[F(v)],[F(n)],[F(x)],[F(y)],[0])
        z = F(v-n,v+n)
        assert lo==hi==z and (p*z+b)*z+m==0


def check(row):
    R,k,rho,pressure = [F(row[x]) for x in ('R','k','rho','pressure')]
    sigma = F(9,8)+rho
    a = sigma-3*(rho+pressure)
    phi,V,N,dv,dn = [[F(row[name+str(i)]) for i in range(4)]
                      for name in ('phi','v','n','dv','dn')]
    X = [u-a*w for u,w in zip(dv,N)]
    Y = [u-a*w for u,w in zip(dn,V)]
    p,b,m,lo,hi = polynomial(R,k,sigma,phi,V,N,X,Y,[63,63,35,35])
    assert 4<=R<=F(19,4) and p<0 and 0<lo<=hi
    # A concave quadratic on a closed interval takes its minimum at an endpoint.
    lower = min((p*z+b)*z+m for z in (lo,hi))
    assert isinstance(lower,F) and lower>148
    return lower


def main(path):
    control()
    groups = defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f):
            groups[row['run']].append(check(row))
    assert len(groups)==6 and sum(map(len,groups.values()))==5732
    print('run nodes minimum')
    for run,values in sorted(groups.items()):
        print(run,len(values),format(float(min(values)),'.9g'))


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>2:
        raise SystemExit('python3 -IB compatibility.py [jets.csv]')
    main(Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).with_name('jets.csv'))
