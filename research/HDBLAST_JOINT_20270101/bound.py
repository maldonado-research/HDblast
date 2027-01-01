"""Rational comparisons for bound.md. Only the printed diagnostics use floats."""
from fractions import Fraction as Q
from math import factorial


def atan_bounds(q):
    # The alternating series for atan(1/q) after four and five terms.
    low = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(4))
    return low, low+Q(1, 9*q**9)


def check():
    # Machin's identity and a positive partial sum for exp(1.594).
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = Q('3.14159'), Q('3.14160')
    assert pi_lo < 16*a-4*d < 16*b-4*c < pi_hi
    log_hi = Q('1.594')
    lag, temp = Q('.035'), 112
    assert sum(log_hi**i/factorial(i) for i in range(11)) > 1+lag*temp

    start, cut = Q('.12886'), Q('.01')
    z2, residual, bulk = Q('1e-52'), Q('1e-9'), Q('4.5e-7')
    r0, r1 = Q('.00826'), Q('.00827')
    assert (r0+residual)*(2+r0+residual)+bulk < start**2
    assert r1*(2+r1) > start**2+z2
    S = Q('1.00831')
    assert 1+(start**2+z2)/2 < S

    ell, g = Q('4244281.461733577'), Q('106.75')
    assert 90*ell**2*(cut**2+z2) < temp**4*pi_lo**2*g
    j = temp*(Q(1, 4)+pi_hi*log_hi)/(72*pi_lo**3*ell**2*lag**4*cut)
    cap = Q('9.758e-7')
    assert j < cap
    print('Upper comparison for J/H per unit multiplier', float(j))

    epsilon = 2*S*residual/cut
    s2 = Q('12.9')
    assert 0 < epsilon < cut
    assert (start-epsilon)/(cut-epsilon) < s2

    # noise.md. Maximum of the loss in local clamped force variance.
    floor, tau, log_cap = Q(111), Q('.00343'), Q('1.587')
    q = lag*floor
    assert sum(log_cap**i/factorial(i) for i in range(12)) > 1+q
    loss=(1+30*(tau*floor)**2)*(Q(1,4)+pi_hi*log_cap)/(24*(1+Q(1,32))*q**4)
    assert loss < Q('.00497')
    assert start**2+z2<Q('.017')
    print('Local clamped force variance ratio exceeds', float(1-loss))
    for multiplier, w_low, share_low in (
        (Q(1), Q('.99511'), Q('.99503')),
        (Q(3, 2), Q('.99267'), Q('.99257')),
        (Q(2), Q('.99022'), Q('.99011')),
    ):
        rate = multiplier*cap
        V = max(bulk, S*rate/2)+2*S*residual
        W = 1-rate*(s2**2-1)/(4*r0)
        share = 1-V/cut**2-(cut**2+z2)/4
        min_twice_r=cut**2-V-cut**4/4
        assert 90*ell**2*min_twice_r > floor**4*pi_hi**2*g
        assert W > w_low > Q('.99')
        assert share > share_low > Q('.99')
        print('Multiplier, V upper, W lower, 2r/E lower',
              multiplier, float(V), float(W), float(share))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
