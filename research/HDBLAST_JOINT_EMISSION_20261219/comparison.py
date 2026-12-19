"""Rational margins for the joint pressure and entropy comparison.

Uses the clock and background enclosures from HDBLAST_SOURCE_PRESSURE_20261219.
Standard library only. Assertions must be enabled.
"""
from fractions import Fraction as Q
from math import factorial


def exp_bounds(x):
    n = 17
    assert 0 < x < n+2
    lower = sum(x**j/factorial(j) for j in range(n+1))
    upper = lower + x**(n+1)/factorial(n+1)/(1-x/(n+2))
    return lower, upper


def main():
    e = Q('1.8')
    b0, b1 = Q('1.689'), Q('1.865')
    amin, amax = Q('2.059126'), Q('2.059127')
    ac = 1+2*e**2
    cmin, cmax = ac/amax, ac/amin
    assert amin**2 < 1+e**2 < amax**2
    assert ac == Q('7.48')
    assert 4*b0**2 > ac
    assert 3*amax/e-e/amax < Q('2.56')
    assert Q('2.56')*Q('.103')/(2*Q('.177')) < 1

    # Clock bounds from s>2, s<2.34, z(s)<.134, H>.497, x>1.622.
    t1 = Q('3.671418026706')
    assert t1-2 < Q('1.672') and t1-Q('2.34') > Q('1.27')
    h = Q('.497')
    k0 = Q('.134')/Q('1.622')
    prep, window = Q('.094'), Q('.035')
    assert k0*(1-1/exp_bounds(h*Q('1.672'))[1])/h < prep
    assert k0*(1-1/exp_bounds(h)[1])/(h*exp_bounds(h*Q('1.27'))[0]) < window
    b2_prep, bp = Q('3.206'), Q('1.791')
    assert 1+e**2-(Q('4.48')-12*prep)/e**2 < b2_prep < bp**2
    assert (amin-bp)/(2*e) > Q('.074')
    assert (amin-bp)*(4*bp-cmax)/(6*e*bp) > Q('.048')
    assert (amax-b0)*(4*b0-cmin)/(6*e*b0) < Q('.064')
    assert (amax-b0)/(2*e) < Q('.103')
    assert Q('.103')-Q('.074') == Q('.029')

    # Comparison of the magnitude of the entropy descent rate at fixed alpha.
    assert (4*b1-cmin)/(6*b1) < Q('.35')
    assert 1+cmax/((4*b0-cmax)*(1-Q('.35'))) < 3
    log_slope = Q('3.734')
    assert 2*Q('.643')*4*b0**2/(4*b0**2-ac) < log_slope
    eps = Q('.00105')
    arg = (log_slope+eps)*prep
    slope = (exp_bounds(arg)[1]-1)/arg
    assert slope*(log_slope+eps) < Q('4.5')
    assert slope*Q('.643') < Q('.78')
    assert (exp_bounds((Q('.643')+eps)*prep)[1]-1)/prep < Q('.69')
    assert Q('.643')*b1/(2*e*Q('.048')) < 10

    # Accumulated fraction gap at and before the turn.
    growth, rise = Q('2.97'), Q('9.4')
    assert (4*b2_prep-ac)/e < growth
    assert (7*b1**2-ac)/e < rise
    amp = exp_bounds(growth*prep)[1]
    for eta in (0,1):  # affine maximum at an endpoint
        cost = Q('.69')*(Q('.029')+Q('.064')*(1-eta))/Q('.048')
        assert (cost+Q('4.5')*eta)*amp < Q('6.6')
    assert Q('10.78')*amp < 15
    assert Q('5.70') < Q('6.6')

    # Loss of the running positive maximum and remaining cap advantage.
    loss = Q('6.6')*(prep+(exp_bounds(rise*window)[1]-1)/rise)
    assert 1-loss > Q('.10')
    assert Q('.25')*Q('.10')-5*eps > Q('.019')
    print("Joint comparison margins passed")
    print("Retained fraction exceeds 0.10, log-cap coefficient exceeds 0.019")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
