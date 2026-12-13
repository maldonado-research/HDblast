"""Additional margins for sensitivity.md. Run after history.py and its dependencies."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit('Keep assertions enabled')


def exp_bounds(x):
    terms = [x**i/factorial(i) for i in range(24)]
    return sum(terms), sum(terms)+terms[-1]*x/(24-x)


def check():
    pi_lo, pi_hi, q = F('3.141'), F('3.142'), F('.303')
    lo, hi = F('.28611'), F('.28612')
    assert exp_bounds(F('1.2513'))[1] < 1/hi
    assert exp_bounds(F('1.2514'))[0] > 1/lo
    delta_min, delta_max = F('.001939'), F('.001942')
    assert q**2*F('1.2513')/(6*pi_hi**2) > delta_min
    assert q**2*F('1.2514')/(6*pi_lo**2) < delta_max
    assert F('2.72')**15 < 4*10**6 < 25*10**9 < F('2.718')**24
    assert q**2*15/(6*pi_hi**2)+delta_min > F('.023')
    assert q**2*24/(6*pi_lo**2)+delta_max < F('.04')
    assert 1+F('.001722')-delta_max > F('.9997')
    assert 851*F('3.85e-18')+F('4e-20') < F('.9997')*F('3.3e-15')
    assert F('.00164')-delta_max == F('-.000302')
    assert F('.00182')-delta_min == F('-.000119')
    print('Contact-mass reference, work ratio between -0.000302 and -0.000119.')


if __name__ == '__main__':
    check()
