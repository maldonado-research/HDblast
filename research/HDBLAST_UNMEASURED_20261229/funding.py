"""Bound the clock draw of a smooth M=3 pulse, including the rise and fall."""
from collections import Counter,defaultdict
from math import factorial as fac, sqrt,prod,fsum
from fractions import Fraction as F
from pathlib import Path
from cmath import exp
from itertools import product
import csv,sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from kick import one,probe,potential,adjusted,radial,load,mean,multi


def monomials():
    for n,w in [(0,27),(2,-18),(4,1)]:
        for i in range(n+1):
            for j in range(n-i+1):
                p=i,j,n-i-j
                yield p,w*fac(n)//prod(map(fac,p))


def square(same=False):
    out=Counter()
    for (a,v),(b,w) in product(monomials(),repeat=2):
        if any((i+j)%2 for i,j in zip(a,b)):
            continue
        powers=tuple((i+j)//2 for i,j in zip(a,b))
        for cross in product(*(range(i%2,min(i,j)+1,2) for i,j in zip(a,b))):
            ids=[n for n,h in enumerate(cross,1) for _ in range(h)]
            # Pair equal-level factors at two points, or at a common point for Jensen.
            ang=F(1) if same else F(multi(*(ids+[1]*(4-len(ids)))),prod(ids))
            for i,j,k in zip(a,b,cross):
                r,s=(i-k)//2,(j-k)//2
                ang*=fac(i)*fac(j)//(2**(r+s)*fac(r)*fac(s)*fac(k))
            out[powers]+=v*w*ang
    return adjusted(out)


def coefficients(poly,c):
    y=Counter()
    for p,m in poly.items():
        for h,v in c[p].items():
            y[h]+=float(m)*v
    return y


def upper(y,t):
    # Piecewise linear interpolation with the exact Fourier curvature majorant.
    step=t/512
    def f(x):
        return fsum((1 if h==0 else 2)*(v*exp(2j*h*x)).real for h,v in y.items())
    return max(f(i*step) for i in range(513))+step**2*sum(h*h*abs(v) for h,v in y.items())


def limits(e,L,U,T,theta,w):
    top=2.1875*theta/T
    def at(i):
        a=i/1000
        g=140*(a*(1-a))**3
        G=a**4*(35-84*a+70*a*a-20*a**3)
        return top*(54+max(w,0)+2*L*U*T*(a-G/g))+e*(2.1875/g-1),a
    return min(at(i) for i in range(1,501))


def compute():
    V=potential()
    A=square()
    J=square(True)
    def vacuum(poly):
        return sum(v*prod(F(radial(n*n,l),(2*n)**l) for n,l in enumerate(p,1)) for p,v in poly.items())
    assert vacuum(V)==0 and vacuum(J)==24*3**4
    assert vacuum(A)==F(3,2)*sum(multi(*s) for s in product(range(1,4),repeat=4))
    moments=defaultdict(lambda:defaultdict(dict))
    for r in load(root/'kick_moments.csv'):
        key=r['run'],r['stage']
        p=tuple(int(r[k]) for k in ('i','j','k'))
        moments[key][p][int(r['h'])]=complex(float(r['real']),float(r['imag']))
    budget={r['run']:float(r['budget']) for r in load(probe/'clock.csv')}
    energy={(r['run'][:-4],r['stage']):(float(r['K']),float(r['free']))
            for r in load(probe/'release.csv') if r['run'].endswith('_150')}
    for r in load(root/'free.csv'):
        key=r['run'],r['stage']
        c=moments[key]
        c[one]={0:1}
        K,e=energy[key]
        assert abs(e-float(r['E']))<1.e-7
        L=sqrt(float(r['L2']))
        credit=budget[key[0]]-K-e
        for s in [0,.04,.15,.21,.36]:
            assert mean(V,c,s)**2<=mean(A,c,s)<=mean(J,c,s)
        for T in [.15,.30]:
            U=sqrt(upper(coefficients(A,c),.36-T/2))
            w=upper(coefficients(V,c),.36-T)
            for area in [.005,.015,.03]:
                draw,split=limits(e,L,U,T,area,w)
                yield dict(run=key[0],stage=key[1],T=T,area=area,E=e,L=L,U=U,w=w,
                           split=split,draw=draw,credit=credit,margin=credit-draw)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rows=list(compute())
    f=root/'funding.csv'
    if '--write' in sys.argv:
        with f.open('w') as out:
            wr=csv.DictWriter(out,rows[0],lineterminator='\n')
            wr.writeheader()
            wr.writerows(rows)
    for r,s in zip(rows,load(f),strict=True):
        for k,v in r.items():
            assert str(v)==s[k] or abs(v-float(s[k]))<1.e-8
    print(len(rows),'clock checks, smallest margin',min(r['margin'] for r in rows))
