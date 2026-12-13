"""Rational upper comparisons and energy bounds in window.md."""
from fractions import Fraction as F
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Keep assertions enabled")

onset=runpy.run_path(str(Path(__file__).with_name("onset.py")))
S,h,t0=onset["S"],onset["h0"],onset["t0"]
E=F('1e-21')
x0=F('3.85e-18')
w0=x0*851
c12=F('5.65e-9')
B=F('1.08')*c12


def ceil(x):
    return -((-x.numerator)//x.denominator)


def earliest(upper):
    unit=10**40
    x,w=ceil(unit*x0),ceil(unit*(w0+E))
    hits={}
    for i,value in enumerate(upper,1):
        u,v=h*B,F(value*h,S)
        z=u*v
        assert 0<z<F('.012')
        # Geometric tail bounds, starting at degree two in z.
        d=1+z/2+z**2/(24*(1-z/30))
        off=1+z/6+z**2/(120*(1-z/42))
        x,w=ceil(d*x+off*u*w),ceil(d*w+off*v*x)
        for k in (9,8,7):
            if w>=unit//10**k:
                hits.setdefault(k,t0+(i-1)*h)
        if len(hits)==3:
            break
    return [hits[k] for k in (9,8,7)]


def margins():
    r=F('.000079')
    alpha=F('.0000782')
    assert B<alpha**2
    assert alpha*40000>3 and F('2.718')**6>400
    assert alpha*F(401,399)<r
    L=F('.000148')
    assert F('1.87')*r<L
    H=F('1e-7')
    assert (H+E)*r<F('7.91e-12')
    M,rho=onset['M'],onset['rho']
    for h0,target in ((20,'3.8e-8'),(600,'3.25e-8'),(1000,'2.8e-8'),(5000,'1.5e-9')):
        q=L*h0
        # Odd-order Taylor polynomial for exp(-q).
        dec=1-q+q**2/2-q**3/6+q**4/24-q**5/120
        lb=(1/M-1)*H+F('.6999999')*((H+E)*dec-E)-F('1.01e-19')
        assert lb>F(target)
    assert (1/M-rho)/M>F('.1749')
    for H in (F('1e-7'),F('1e-8'),F('1e-9')):
        loss=F('4.5e-15')*w0
        assert F('.08745')*(H**2-w0**2)-loss>F('.0874')*H**2
        assert F('.54')*(H+E)**2+loss<F('.5401')*H**2
        assert F('.3889')**2/2>F('.0756')
        assert F('.3889')**2/2/F('.5401')>F('.14')


if __name__=='__main__':
    margins()
    for name,case in onset['data']['inputs'].items():
        lower,upper,_=onset['bins'](case)
        assert min(lower[(200000-t0)//h:])>S
        early=earliest(upper)
        assert all(t>=d for t,d in zip(early,(198000,224000,249000)))
        print(name,'first hit is later than',early)
