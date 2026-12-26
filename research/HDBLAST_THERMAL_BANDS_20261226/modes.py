"""Exact rational bounds for modes.md. Standard library only."""
from fractions import Fraction as Q
from math import factorial


def check():
    h = Q(1,2000)  # upper bound for the mesh
    i4 = 24*(1+Q(1,32)+Q(1,64))
    i3,i2,i1 = 8,3,2

    def tail(k):
        # Integral from 23 to infinity of z^k exp(-z). Use exp(1)>8/3.
        return Q(3,8)**23*sum(Q(factorial(k)*23**j,factorial(j)) for j in range(k+1))

    low = (Q(1,5)+h)**4
    loss = 24*h+h*h*(i2+2*h)+low+2*tail(4)
    assert loss < Q('.014') and 1-loss/24>Q('.9994')
    top = (i4+24*h + 4*h*(i3+6*h) + 6*h*h*(i2+2*h)
           + 5*h**3*(i1+h))
    single = h*(24+4*h*6+6*h*h*2+5*h**3)
    assert top < Q('25.2') and single < Q('.0121')
    extra = 6-6*h-h*(2+2*h)-low-tail(3)
    assert extra>Q('5.99') and extra/top > Q('.237')

    # Required power divided by continuum. Constants are source inputs.
    alpha = Q('.24')
    assert 1-Q(5,2)*alpha>0
    assert (1-Q('.0027'))**5 * (Q('1.01')*Q('.998'))**2>1
    assert Q(1,2)/Q('1.01')*24>11
    assert Q('.237')*(1-single/11)>Q('.236')
    assert Q('.70')+Q('.006')-30*(1-Q('.0071')) < 0
    print('Retained harmonic power > 0.9994 of continuum, demand < 0.998.')
    print('Extra local entropy ratio > 0.236 for launch fraction at least one half.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
