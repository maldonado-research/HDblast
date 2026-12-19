"""Exact margins for the one-switch pressure comparison. Python standard library.

The starting ranges are from HDBLAST_LATE_RECEPTION_20261219, radial.md and
concavity.md. Only the extra elementary inequalities in reduction.md are tested.
"""
from fractions import Fraction as Q
from math import factorial


def exp_upper(z):
    # At term n+1 the tail is bounded by a geometric series.
    n = 17
    assert 0 < z < n+2
    return (sum(z**j/factorial(j) for j in range(n+1))
            + z**(n+1)/factorial(n+1)/(1-z/(n+2)))


def main():
    e = Q('1.8')
    Al, Ah = Q('2.059126'), Q('2.059127')
    assert Al**2 < 1+e*e < Ah**2
    AC = 1+2*e*e
    Cl, Ch = AC/Ah, AC/Al
    b, B = Q('1.689'), Q('1.865')
    assert B*B < AC < 4*b*b
    # g=(A-b)(4b-C)/e decreases. w=g/(6b) also decreases.
    assert 8*b > 4*Ah+Ch
    assert 4*b > Ch
    assert (Ah-b)*(4*b-Cl)/e < Q('.643')
    assert (Al-B)*(4*B-Ch)/(6*e*B) > Q('.034')
    assert (Ah-b)/(2*e) < Q('.103')
    assert (Al-Q('1.690'))*(4*b-Ch)/(2*e**2) > Q('.177')
    # For fixed alpha the pressure is decreasing in b.
    assert (AC/b**2-1)/(6*e) < 1/(2*e)
    assert Q('.643')*B/(2*e*Q('.034')) < 10
    assert ((4*Al+Cl)*b-2*AC)/e > 2 and ((4*Ah+Ch)*B-2*AC)/e < Q('3.99')
    # Bound the negative contribution from D_xi in the fastest rise.
    assert Q('.177')*6*b*b/Q('.643')*2 > 2*B*B*Q('.643')/(16*e)
    assert 2*Q('.643') < Q('3.99')

    assert (AC/b**2-1)/3 < Q('.541')
    assert Q('.541')*Q('1.88')*Q('.643')/(2*e*Q('.034')) < Q('5.35')
    assert (Cl/B-1)/3 > Q('.56')**2

    # Geometry for positive and negative parts.
    z,x,h = map(Q, ('.134','1.622','.497'))
    eps = Q('.00105')
    clock = Q('.167')
    assert h*h < Q('1.125')**2-1-z*z and x <= Q('1.125')+h
    assert Q('4.48')-12*clock > e**2*(1+e**2-B**2)
    assert z/(x*h) < clock
    assert 2+1/x < Q('2.63') and 4*h > 1 and 16*z*z < 1
    arg = Q('2.63')*z**2/(2*h)
    assert arg < 1 and z**4/(h*(1-arg)) < eps
    # Convex secant bounds for exp, uniform on [0,clock].
    def slope(a):
        return (exp_upper(Q(a)*clock)-1)/clock
    assert slope(eps) < Q('.002')
    assert slope(Q('.643')+eps) < Q('.69')
    assert Q('.69')*Q('.103')/Q('.034') < Q('2.1')
    assert slope(Q('3.99')+eps) < Q('5.68')
    assert Q('5.68')+Q('.002') < Q('5.70')
    assert 1-Q('5.70')*clock > Q('.048')
    assert Q('.25')*Q('.048')-5*eps >= Q('.006')
    print('Source, geometry and rate margins passed')
    print('Minimum retained depletion coefficient', 1-Q('5.70')*clock)
    print('Minimum log-cap coefficient', Q('.25')*Q('.048')-5*eps)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
