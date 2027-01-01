"""Rational checks for a single thermal continuum. Run python3 -IB cone.py."""
from fractions import Fraction as F


H_LO, H_HI = map(F, ('.12886025', '.12886034'))
R_LO, R_HI = map(F, ('.00826830', '.00826831'))  # opening radiation density
B_LO, B_HI = map(F, ('.1901646', '.1901648'))
HC, Y0 = F('.01'), F('.123')
S, Y1 = F('3.5862'), F('.12849')
W_LO, W_HI = F('.989'), F('1.001')
BUDGET = F('.0016995')
EPS = F('1e-48')


def retaining():
    # Provisional ranges imply a cap on radius, elapsed time and curvature.
    assert H_HI < F('.129')
    duration = (F('3.592')**2-1)/(2*Y0)
    assert HC*F('3.592')**2 > H_HI and duration < 49
    assert duration*F('1e-52') < EPS
    d = (R_LO*W_LO)**2/(2*H_HI)
    assert H_HI-d*(1-S**-4) < HC*S*S
    assert 399**4*W_LO > 397**4

    # Earlier all-visit estimates apply under the provisional ranges.
    assert F('.095') + F('.2381') < 1
    assert F('1.0072')**2*(1-F('.11810')**2) > 1
    q = 4*B_HI*W_HI**2*BUDGET/Y0
    assert q < F('.01054') and 1-q > W_LO and 1+F('.0072')*q < W_HI
    y = H_LO-(R_HI*W_HI)**2/(2*Y0)-R_HI*q-EPS
    assert y > Y1 > Y0
    floor = (1+B_HI*BUDGET/Y1)**-4
    assert floor > F('.9900019')

    # Bounds on the Planck-weighted power fraction, including angular tails.
    f = F('.000657')
    assert f*(S-1) < BUDGET
    assert F('.08693')**3 < f
    assert F('.08')**3 + F('.000145') == f
    # Alternative low-frequency passband with nonzero leakage above the band.
    assert F(75, 397)**4*(S**5-1)/480 + F('.000045')*(S-1) < BUDGET
    print('Upper Q, lower y, lower W', float(q), float(y), float(floor))


def losing():
    # No returning power if all emission has sin(theta) <= .99.
    assert 1-F('.99')**2 > F('.129')**2
    # Under the contrary assumption W_c >= .99, Q <= .01 on every prefix.
    y = H_LO-R_HI**2/(2*Y0)-R_HI*F('.01')-EPS
    s = F('3.5845')
    assert y > Y1 > HC*s*s
    d = (R_LO*F('.99'))**2/(2*H_HI)
    j = (s-1)/H_HI + d*(s-1-(1-s**-3)/3)/H_HI**2
    assert j > F('20.0919')
    ceiling = (1+B_LO*F('.087')**3*j)**-4
    assert ceiling < F('.99')
    # sin(5 degrees) lies between .087 and .99 using the elementary pi bounds.
    lo, hi = F(314, 100*36), F(22, 7*36)
    assert F('.087') < lo-hi**3/6 < hi < F('.99')
    print('Lower integral and contradictory upper W', float(j), float(ceiling))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    retaining()
    losing()
