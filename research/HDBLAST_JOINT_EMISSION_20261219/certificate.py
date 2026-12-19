"""Upper bounds for all spectral, angular and state cells of junction.md.
Pure Python 3.12. Exact rational arithmetic, integer square roots and
correctly rounded Decimal exp and ln with outward padding.
"""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as R
from math import isqrt
from pathlib import Path

unit = 10**12
steps = 512
panels = 512
star = R('0.10278215185262488')
qmax = R('0.024014565043684')
end = qmax+R('0.03957850769')/2
clock = R('0.145090593')
power = 4484
H = R(13,10**6)


def ceiling(x):
    return -(-x.numerator//x.denominator)


def upper_root(x):
    return R(isqrt(int(x*unit**2))+1,unit)


def constants():
    # Machin formula with lower and upper alternating-series truncations.
    def arctan(n,k):
        return sum(R((-1)**i,n**(2*i+1)*(2*i+1)) for i in range(k))
    pi_lo = 16*arctan(5,8)-4*arctan(239,3)
    lower = sum(R(1,k**5) for k in range(1,41))
    upper = lower+R(1,4*40**4)
    assert lower>R('1.03692')
    assert 16000*8*upper/(3*pi_lo**2)<power
    assert upper_root(1+R(9,5)**2)<R('2.059127')


def spectrum():
    # In a cell [u,v] bound r(x) by r(u) and x^4 n(x) by x^3 u n(u).
    with localcontext() as ctx:
        ctx.prec = 48
        for i in range(1,4*panels):
            u = R(i,panels)
            v = R(i+1,panels)
            x = Decimal(i)/panels  # exact dyadic endpoint
            assert R(x)==u
            gap = R(x.exp().next_minus())-1
            # t log(1+1/t) is increasing. Use both sides of the exp enclosure.
            top = R(x.exp().next_plus())-1
            val = (1+Decimal(1)/(x.exp().next_minus()-1)).next_plus()
            assert R(val)>=1+1/gap and gap>0
            ratio = 1+top*R(val.ln().next_plus())/u
            weight = (v**4-u**4)*u/(4*gap)
            yield ceiling(ratio*unit), ceiling(weight*unit)


def angular(w,m,bins):
    # Integer upper sum. Each entry is rounded up on the unit grid.
    c = R('.82')+m
    assert c>R(5,4)*w and 0<w<1 and 0<=m<1
    a = int(w*unit)
    b = int(c*unit)
    assert R(a,unit)==w and R(b,unit)==c
    total = 0
    for ratio,weight in bins:
        z = (a*ratio+unit-1)//unit-b
        if z<=0:
            continue
        total += weight*z*z*(isqrt(z*unit)+1)
    raw = R(total,unit**4)+R(2000,3*panels**4)
    factor = R(2)/(18-m)
    return raw*R(2,5)*factor*upper_root(factor)/(24*R('1.03692'))


def geometry(y):
    e = R('1.8')
    A = upper_root(1+e*e)
    lo = A-R(1,unit)
    g = 3*A/e-e/A
    q = min(y,qmax)
    sigma = star-q
    force = sigma*(g-8*sigma)-6*(lo-2*e*sigma)*(y-q)/e
    u = 1-y/star
    return u*u*upper_root(u), force


def verify():
    constants()
    bins = list(spectrum())
    with Path(__file__).with_name("prices.csv").open() as f:
        table = [(R(x),R(m)) for x,m in csv.reader(f)]
    assert len(table)==steps
    residuals = []
    for i,(w,m) in enumerate(table):
        A,G = geometry(end*i/steps)
        bound = A*angular(w,m,bins)+m*G/power
        residuals.append(H-bound)
    lower = (end*sum(w for w,m in table)/steps-qmax)/H
    print('Maximum residual excess, index',float(-min(residuals)),residuals.index(min(residuals)))
    print('Duration lower bound and allowed duration in scaled units',float(lower),float(power*clock))
    assert min(residuals)>0 and lower>power*clock
    print('All state cells passed. The stipulated task excludes epsilon X^2 <= 16000.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify()
