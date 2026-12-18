"""Rational comparisons for one escaping chain plus a freely separating spectator."""
from fractions import Fraction as Q


def verify():
    L, delta, q = Q('9.7'), Q('0.125'), Q('.31')
    u = Q('.068')
    assert Q('3.1415') / 2 > q*L/2
    assert Q('3.1416') / 2 - q*L/2 < u
    assert q*(1-u*u/2)/u > Q('4.5')
    for value, floor in (('.0584','4.999'), ('.05945','5'), ('.0605','5.001')):
        j, energy = Q(value), Q(floor)
        def f(c):
            return c*(c-delta)-(1-j*c)**2
        cutoff = 6-energy+q*q/20
        assert 2*j < delta and cutoff > 1
        assert f(cutoff)<0<f(Q('1.006'))
        assert j*Q('1.006') < 1
        assert 20*(Q('1.006')-q*q/20) < Q('4.5')**2
        print('At J =', value, 'the lower edge lies strictly below', floor)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
