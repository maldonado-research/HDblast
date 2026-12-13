"""Exact rational margins for the short-window excitation bound in low.md."""
from fractions import Fraction as F
from math import isqrt


def root_box(x):
    scale = 10**12
    y = isqrt(x.numerator * scale**2 // x.denominator)
    assert y*y <= x*scale**2 < (y+1)**2
    return F(y, scale), F(y+1, scale)


def exp_box(x):
    # Positive series and a geometric tail beyond the term of order 100.
    assert 0 < x < 101
    term = total = F(1)
    for n in range(1, 101):
        term *= x/n
        total += term
    return total, total + term*x/(101-x)


def radial(r, m, L, lower):
    w0, w1 = root_box(r*r + m*m)
    if lower:
        assert exp_box(L)[1] < (r+w0)/m
        z = r/w0
        pi = F('3.141593')
    else:
        assert exp_box(L)[0] > (r+w1)/m
        z = r/w1
        pi = F('3.141592')
    # The polynomial -z + z^3/6 decreases on [0,1].
    assert 0 < z <= 1
    return F('.303')**2/(3*pi**2) * (L-z+z**3/6)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    m0, m1 = F('.28'), F('.287')
    vmax = F('4e-7')
    assert 13*F('1.1e-7')**2 + F('1.9e-11')**2 < vmax**2
    eps = F('.00041')
    assert (1000+2/m0)*vmax < eps
    kappa = F('.303')**2/(2*F('3.141592')**2)
    j = F('.005')
    assert F("1.22")**2+m1**2 < F("1.254")**2
    assert F("1.254")*F("5e-19") == F("6.27e-19")
    assert kappa/(12*m0**2) < j
    rows = [
        # Canonical radius, ramp time, lower and upper asinh, radial brackets,
        # coefficient of (projection floor)^2, excitation floor.
        (1, 2, '1.724001', '1.748414', '.002863', '.002934', '.000594', '6.27e-19'),
        (4000000, 1, '17.143225', '17.167918', '.05057', '.05065', '.01207', '1.27e-17'),
        (100000000, 1, '20.362100', '20.386794', '.06055', '.06064', '.01448', '1.52e-17'),
    ]
    for k,d,ll,lh,bl,bh,coeff,floor in rows:
        r = k-F('.22')
        assert F(bl) < radial(r-F('.001'), m1, F(ll), True)
        assert radial(r, m0, F(lh), False) < F(bh)
        g2 = 20-F(4*d,3)
        denominator = F(bh)*g2 + j*(F(2,d)+2*eps+g2*eps**2)
        assert (F(bl)*(20-d)/2)**2 / (20*denominator) > F(coeff)
        assert F(coeff)*F('3.25e-8')**2 > F(floor)
        print('Canonical radius', k, 'mean raw excitation above', floor)


if __name__ == '__main__':
    main()
