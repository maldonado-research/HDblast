"""Check the constants in general.md for the archived decimal launch."""
from fractions import Fraction as F
from math import isqrt


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def lo(x):
    scale = 10**30
    return F(isqrt(x*scale**2//1), scale)


def hi(x):
    return lo(x)+F(1,10**30)


def certify():
    a0, E0 = F('4.7'), F('0.9781151496823585')
    R0 = F('.999')*a0
    beta = a0**2/(4*E0)+E0/R0**2
    velocity_hi = hi(beta**2-1-R0**2)
    minimum_J0 = 2*E0*(beta-velocity_hi)
    kappa = F('.16866')
    check(minimum_J0>0 and (1-kappa)*minimum_J0**2>E0**2*(1+a0**2),
          'Feedback weight')
    m = F('9.38861968')
    B_hi = beta+velocity_hi-2*E0/R0**2
    check(a0**2-F(3,2)*E0*B_hi>m, 'Mass floor')

    height = F('.01272')
    k = height*(2+height)
    cap = 1/(4*k)
    check((cap-m)/2<F('.18816'), 'Weighted loss integral')
    d_lo = lo((1+lo(1+12*k*m))/(6*k))
    d_hi = hi((1+hi(1+12*k*m))/(6*k))
    loss = (d_hi-m/d_hi-k*d_lo**3)/2
    incident = a0**2*(lo(1+a0**2-cap/a0**2)-a0)
    check(incident>F('1.303') and 0<loss<F('.042681')
          and loss/incident<F('.03276'), 'Weighted loss fraction')
    print('Feedback weight and weighted loss constants verified.')


if __name__ == '__main__':
    certify()
