"""Rational bounds, two numerical root solves and a work fluctuation test."""
from fractions import Fraction as F
from pathlib import Path
import runpy
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent


def certify():
    """Bounds independent of all ODE grids. See reservoir.md."""
    th = runpy.run_path(str(HERE/'threshold.py'))
    th['base_check']()
    pi, upper_pi = th['PI_LO'], F('3.14160')

    def angle(q, n):
        return sum(F((-1)**j, q**(2*j+1)*(2*j+1)) for j in range(n))
    assert 16*angle(5, 9)-4*angle(239, 2) < upper_pi
    assert 2*F('.0005')/(20*F('5.1e-7')) > 98
    U, Q, E = (th[k] for k in ['U', 'Q_LO', 'E'])
    assert E**2-F('.01')**2 < F('.4999')**2
    a, g = F('.02'), F('.015')
    v, u = F('.9998'), F('1.041')
    assert v < 2*Q/(E+Q) and (2*Q+2*a)/(E+Q) < u
    assert (2*E+2*a)/(E+E) < u
    norm = F('.0815')
    assert 2*a*u/(2*pi) < norm**2
    assert (g*norm*U/2)**2/2 < F('.00181')
    var = F(1, 12)-1/(2*upper_pi**2)
    assert 1-(F('.0274')*U)**2*var/2-F('.00181') > F('.87')
    l = v*F('.75')
    assert F('.87')**2 > F('.75')
    m0 = a*F(11, 8)
    m1lo, m1hi = [a*a*(F(17, 16)-1/p**2) for p in (pi, upper_pi)]
    left, right = F('.0125')+th['DELTA'], F('.0155')+F('.0001')
    plus = lambda D, m1: m1-D*m0+D*D/2
    low = l*plus(left, m1lo)-u*left**2/2
    high = u*plus(right, m1hi)-l*right**2/2
    assert low > F('.000005') and high < -F('.000010')
    yield_floor = 98*l*m0/(3*upper_pi)
    assert yield_floor > F('.21')
    slope = U*((F(1,4)-1/upper_pi**2)) + g*norm*U**2/4
    assert slope < 18
    for D in (F('.0126'), F('.015601')):
        assert -l*m0+36*u*(m1hi-D*m0+D**2) < F('-.012')
    spread = l*a**3/(12*u*m0)
    assert spread > F('.0000174')
    print("Endpoint signs, Y floor, conditional second moment floor",
          *(float(x) for x in (low, high, yield_floor, spread)))


def solve():
    source = runpy.run_path(str(HERE/'evolution.py'))
    check = runpy.run_path(str(HERE/'independent.py'))['check']
    for i, g in enumerate((.005, .015)):
        def dop(w):
            return source['integrate'](64, .04, g, True, w)

        def split(w, n=96, steps=128):
            vals, norm, energy = check(n, steps, .04, w)
            assert norm < 2e-11 and energy < 1e-11
            return vals[2+i]

        def zero(method):
            return brentq(lambda w: method(w)[3], .0125, .0155, xtol=2e-16, rtol=1e-15)

        a, b, c = [zero(method) for method in (dop, split, lambda w: split(w, 48, 32))]
        assert max(abs(a-b), abs(b-c)) < 2e-12
        row, cross = dop(a), split(b)
        assert abs(row[0]-cross[0]) < 1e-12 and max(abs(row[1]), abs(cross[1])) < 2e-12
        np.testing.assert_allclose([a, row[0]],
                                   [[.01392153996559, .00026097196381],
                                    [.01392154221620, .00234710319213]][i], rtol=0, atol=2e-12)
        y = row[0]/(g*g*3*source['U']/8)
        assert y > .21
        print("g, two gap estimates, P, Y, |work/P|", g, a, b, row[0], y, abs(row[3]))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certify()
    solve()
