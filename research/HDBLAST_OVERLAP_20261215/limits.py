"""Exact sufficient tests for the 99% visible threshold. Standard library only."""
import argparse
import csv
from fractions import Fraction as F
from math import ceil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N, qi = 160, 20
mu, g, f = F('.01'), F('5.1e-7'), F(157, N)
k2, k0 = 1-4*mu**2, F('.99979')
b0, b1 = F('1.477'), F('1.478')
spreads = (1, 2, 3, 4, 5, 6, 8, 10, 12)
caps = ('0', '0.1', '1', '4', '16')
small = F('1e-4')
rho = F('.59')


def drift(delta):
    ratio = (2+delta)/(2-delta)
    return F('.02') + F('8.25')*(ratio-1)


def constants():
    with (ROOT.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv').open() as stream:
        row, = [r for r in csv.DictReader(stream) if
                tuple(r[k] for k in ('case','drag','stretch','q0','start','model'))
                == ('0-16384','0.3','1','0.333333333333','20','sweep')]
    assert 399 < 400*(1-F(row['hidden_start'])) < 400
    assert b0 < F(row['beta']) < b1 and k0**2 < k2
    c = {0:F(3,5), 1:-1, 2:F(4,15), 4:F(3,25), 6:F(1,14)}
    x = F('.85')
    value = sum(v*x**i for i,v in c.items())
    slope = sum(i*v*x**(i-1) for i,v in c.items() if i)
    assert min(value-slope*x, value+slope*(1-x)) > 0
    for delta, r, coeff in [(F('.1'), F('.62'), F('.00515')),
                            (small, rho, F('.0049'))]:
        ratio = (2+delta)/(2-delta)
        assert F(54,156)*ratio < r*r
        assert (1+delta/2)**3*(1-delta/2) > 1
        assert r*k2*mu**2/(5*N*b0*g*qi) < coeff
    assert 2*f*(399-4) > 775
    assert 10*399 - (F(10**4-1,4)-9)/(3*b0) > 58**2


def field():
    # t=a^(3/2), monotone decay through t=64. Round upper endpoints up.
    multiplier = 1+F(caps[-1])/5
    pre = 1-f+(drift(small)+multiplier*rho*mu**2*small*256/(k0*g*qi))/N
    assert pre < F('.025')
    J, dt = F(400), F(1,16)
    for i in range(1008):
        t = 1+dt*i
        z = b1*J/(k2*qi*t)
        p = F(1)
        for j in range(6, 1, -1):
            p = 1+z*p/j
        rate = 2*k0*F('.95')*p/(3*qi*(1+z*p))
        J = F(ceil(10**6*J/(1+dt*rate)),10**6)
    assert t+dt == 64 and J < 105
    volume = 2*(16**3-1)/(3*N*b0)
    assert 2*f*(399-105)-volume*drift(small) > 576
    rate = 3*rho*mu*volume/(2*g)
    assert rate < 200520 and rate/(2*qi) < 5013
    assert qi**2/16 >= mu*576
    assert 24**2 == 576 and 24**3-20**3 == 5824
    print('Incoming occupation ceiling, J(16) ceiling, mass coefficient',
          float(pre),float(J),float(rate))


def floor_excludes(u, a):
    if u <= 0:
        return False
    spare = (4*a)**2-(mu*a*u)**2
    return spare <= 0 or F(3,8)**6*(3*b0/(2*f))**2*u**8 >= spare**3


def G(a, cut=None):
    x = a if cut is None else min(a,cut)
    return 3*x**5-5*x**3+2+5*(x*x-1)*(a**3-x**3)


def refined(v, at10, a):
    return v if a <= 10 else at10+F(20,58)*(v-at10)


def tests(delta, cap, a):
    assert 0 < delta <= F('.1') and a >= 1 and 0 <= cap <= 16
    k = 1+cap/5
    v = 2*(a**3-1)/(3*N*b0)
    u = 775 - k*F('.00515')*delta*refined(G(a),G(10),a)-v*drift(delta)
    ok = ['all'] if floor_excludes(u,a) else []
    if delta <= small and a >= 16:
        u = 576-k*F('.0049')*delta*refined(G(a,16),G(10),a)
        if floor_excludes(u,a):
            ok.append('momentum')
        u = 576-k*5013*delta*refined(a*a-1,99,a)
        if floor_excludes(u,a):
            ok.append('mass')
        if (2005200*k*delta)**2*a**3 <= 5824**2:
            ok.append('feedback')
    return ok


def table():
    # The all-shell inequality covers the interval before the early-shell tests apply.
    assert 'all' in tests(small,F(caps[-1]),16)
    for j in spreads:
        d = F(1,10**j)
        for cap in caps:
            b = F(cap)
            lo, hi = 1, 2
            while tests(d,b,hi):
                lo,hi = hi,hi*2
            while hi-lo > 1:
                mid = (hi+lo)//2
                if tests(d,b,mid):
                    lo = mid
                else:
                    hi = mid
            assert tests(d,b,lo) and not tests(d,b,lo+1)
            yield [f'1e-{j}',cap,str(lo),tests(d,b,lo)[-1]]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    constants()
    field()
    rows = [['spread','cap','excluded_through','test'],*table()]
    path = ROOT/'limits.csv'
    if args.write:
        with path.open('w',newline='') as stream:
            csv.writer(stream,lineterminator='\n').writerows(rows)
    with path.open(newline='') as stream:
        assert list(csv.reader(stream)) == rows and len(rows)==46
    print('Verified', len(rows)-1, 'expansion tests')
