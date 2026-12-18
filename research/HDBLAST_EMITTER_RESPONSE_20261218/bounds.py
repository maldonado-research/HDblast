"""Exact rational checks on the inequalities in layer.md and angular.md.

Python 3.12+, no dependencies. Square roots are bracketed with integer sqrt.
The analytic monotonicity and first-exit arguments are in the accompanying text.
"""
from fractions import Fraction as Q
from math import isqrt


def bracket(x):
    assert x > 0
    scale = 10**25
    k = isqrt((x.numerator*scale**2)//x.denominator)
    lo, hi = Q(k, scale), Q(k+1, scale)
    assert lo**2 <= x < hi**2
    return lo, hi


def main():
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    e, width, w, face = map(Q, ('1.8', '.02', '.01', '.0103'))
    left, right = e-width, e+width
    A, Ahi = bracket(1+e**2)
    D, _ = bracket(1+e**2-8/e**2)
    # Derivative of the numerator of U'. The minimum of -f' is at right.
    _, edge = bracket(1+right**2)
    slope = (3+4*right**2)/(right**2*(1+right**2)*edge)
    assert slope > Q('.5477')
    assert slope-Q('.75')/left > Q('.126')
    initial = w**2/(2*A*e**3)
    radial = Q('.126')*width**2/(2*right**3)
    assert 1+right**2+face**2 < Q('2.08')**2
    kinetic = face**2/(2*Q('2.08')*right**3)
    assert initial < Q('4.17e-6') < Q('4.18e-6') < radial
    assert kinetic > Q('4.23e-6')
    print('Excess upper bound and radial, velocity lower bounds',
          *(f'{float(x):.12g}' for x in (initial, radial, kinetic)))

    assert Q('.491') < e**3/(e**3+right**3)
    assert e**3/(e**3+left**3) < Q('.509')
    assert (Ahi-D)/(2*e) < Q('.203')
    assert Q('.203')*(e/left)**6 < Q('.218')
    assert (3+2*e**2)/(e*Ahi)-8*Q('.218')-Q('.009') > Q('.797')
    assert 1+left**2 > (Q('1.24')+2*right*Q('.218'))**2
    assert 3*(1+e**2)*Q('.28038')**2 < 1
    print('Fraction, stress, flux, branch and transverse pressure bounds passed')

    W = 3/e**2+1/(1+e**2)
    low, high = 3*A/(4*e), 3*Ahi/(4*e)
    assert Q('1.3540987389') < W/high <= W/low < Q('1.3540987390')
    assert W-high > W/5
    dl, dh = bracket(W-high)[0], bracket(W-low)[1]
    tlo, thi = 2*dl/(2*W-low), 2*dh/(2*W-high)
    mlo, mhi = low/(4*dh), high/(4*dl)
    assert Q('.75217391131') < tlo <= thi < Q('.75217391132')
    assert Q('.38914697775') < mlo <= mhi < Q('.38914697776')
    print('h=1 optimal T, m, reciprocal m (rounded)',
          *(f'{float(x):.11g}' for x in (tlo,mlo,1/mlo)))

    # Families attaining the first two branches, using exact rational parameters.
    # In each tuple compare coefficients of (s+b)(s^2+2ms+K)
    # against s^3+u s^2+W s+u d. Includes the triple root.
    for d, W, u, b, m, K in (
        (1, 3, 2, 1, Q(1,2), 2),
        (1, 5, 3, 1, 1, 3),
        (2, 14, 6, 2, 2, 6),
        (3, 27, 9, 3, 3, 9),
    ):
        assert (b+2*m, K+2*m*b, K*b) == (u, W, u*d)
        assert b >= m and K >= m**2
    print('Four exact optimal cubic factorizations passed')


if __name__ == '__main__':
    main()
