"""Rational checks for the constants in concavity.md. Standard library."""
from fractions import Fraction as Q
from math import factorial


def exp_bounds(t):
    # t > 0. All consecutive term ratios in the tail are at most t/(n+2).
    n = 16
    assert 0 < t < n+2
    partial = sum(t**i/factorial(i) for i in range(n+1))
    return partial, partial + t**(n+1)/factorial(n+1)/(1-t/(n+2))


def source():
    # Prior clock enclosures and the exact saturated emitter trajectory.
    e = Q('1.8')
    a0, a1 = Q('2.059126'), Q('2.059127')
    b0, b1 = Q('1.330738'), Q('1.330739')
    assert a0**2 < 1+e**2 < a1**2
    assert b0**2 < 1+e**2-8/e**2 < b1**2
    g0, g1 = 3*a0/e-e/a0, 3*a1/e-e/a1
    s0, s1 = (a0-b1)/(2*e), (a1-b0)/(2*e)
    assert g0 > 8*s1 > 8*s0 > 0
    lo = exp_bounds(g0*Q('.5049'))[0]
    hi = exp_bounds(g1*Q('.505'))[1]
    lower = g0/(8+(g1/s0-8)*hi)
    upper = g1/(8+(g0/s1-8)*lo)
    d, D = Q('1.689'), Q('1.88')
    assert d < a0-2*e*upper < a1-2*e*lower < Q('1.690')
    assert e**2*(1+e**2-Q('1.690')**2) > Q('4.48')
    assert Q('.133')*Q('7.47206707') < 1 < Q('.134')*Q('7.47206705')

    # L_mu increasing with b, so L is decreasing with b up to b=A.
    c0, c1 = 2*a0-1/a0, 2*a1-1/a1
    assert 32*d > 3*(4*a1+c1)
    assert (16*d*d-3*(4*a1+c1)*d+2*a0*c0)/e > Q('.25')
    assert 2*e*d*d*(a1-d)*(4*d-c0) < 12

    # The lower mass bound implies b < D even at arbitrarily late age.
    z, x, h = Q('.134'), Q('1.588'), Q('.463')
    assert Q('4.48')-12*z/(x*h) > Q('2.292') > e**2*(1+e**2-D*D)
    assert 2*e*D*D*(a0-D)*(4*D-c1) > Q('8.85')
    assert (16*D*D-3*(4*a0+c0)*D+2*a1*c1)/e < Q('2.54')
    assert (32-3*(4*a1+c1)/d)/(2*e**3) > Q('.936')
    print('Saturated start, late mass and power derivative bounds passed')


def geometry():
    z, x, h, H = Q('.134'), Q('1.588'), Q('.463'), Q('.719')
    eps, decay = Q('.00105'), Q('.0051')
    assert 2*eps/(4*h-2*H) < decay
    assert 2+1/x < Q('2.63') and 12/(2*x) < 4
    # Entries of the Hessian of H with respect to log(a), x and -xi.
    assert 16*z**2 < 1
    assert (2+8*8*z*z)/x < 2
    assert 1/x**2 < Q('.4')
    assert 2*12/x < 16
    assert (1+z*z)/x**3 < Q('.26')
    assert 12/(2*x*x) < Q('2.4')
    assert 12*Q('2.54')/(2*x) < Q('9.6')
    # Nonlinear terms in the sum of the first two variation equations.
    assert (2+Q('.8')+4)*eps**2 < Q('.00001')
    assert Q('9.6')+2*(16+Q('2.4'))*eps+(Q('.26')+4)*decay**2 < 10

    # Gronwall with exp(y) <= 1/(1-y). The small system closes uniformly.
    i2, i4 = z**2/(2*h), z**4/(4*h)
    y = Q('2.63')*i2
    assert y < 1
    a, b = Q('.00075'), Q('.0019')
    c, d = Q('.183'), Q('.001051')
    assert 4*i4/(1-y) < a
    assert (10*i4+Q('.00001')*i2)/(1-y) < b
    assert z/(x*h) < c and 2*c*eps**2+eps < d
    assert a*c < 1
    assert (b+a*d)/(1-a*c) < Q('.002')
    assert (d+b*c)/(1-a*c) < Q('.0015')

    # Derivatives of the cap weighted by a^d, 0 <= d <= 4.
    assert 5*eps < Q('.25')
    second = (Q('2.54')**2-Q('8.85')*Q('.936')
              +5*Q('.002')+2*eps**2+Q('2.54')*Q('.0015'))
    assert second < Q('-1.8')
    print('Geometry and integral estimates passed')
    print('Upper bound on the second derivative divided by E m^2', second)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    source()
    geometry()
