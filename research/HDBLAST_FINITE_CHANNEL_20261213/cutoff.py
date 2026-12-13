"""Rational checks on the two finite oscillator prescriptions in cutoff.md."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')


def exp_lower(x):
    return sum(x**n / factorial(n) for n in range(20))


def atan_bounds(x):
    even = sum((-1)**i * x**(2*i+1) / (2*i+1) for i in range(7))
    return even - x**15 / 15, even


def check():
    # Machin's identity and alternating arctangent bounds.
    pi = F('3.141')
    assert pi < 16*atan_bounds(F(1,5))[0] - 4*atan_bounds(F(1,239))[1]
    assert exp_lower(F('.694')) > 2 and exp_lower(F('2.303')) > 10

    a = F('.94')
    S = 9 / a
    Dmin, Dmax, z = F('1.5'), F(10), F(2)
    M, U, N0 = 6400, F('.2'), 10**13
    assert S < 10 and S + Dmax < 20 and 6*Dmin < S < 7*Dmin
    assert z*(1+2*6)*U/a**4 < 7
    assert 2*151*5 + (151**2 + 2*F('.03'))*U + 17 + F('4e-9') < 6088
    assert 6088 + 7 + F('1e-6') < M

    targets = {13:'7e-7', 14:'7.2e-8', 15:'7.7e-9', 16:'8.2e-10',
               17:'8.6e-11', 18:'9.1e-12', 19:'1e-12', 20:'1.1e-13',
               21:'1.1e-14'}
    for j, target in targets.items():
        N = 10**j
        log_upper = F('.694') + j * F('2.303')
        # The extra endpoint inertia is included for the lifted projection.
        coeff = z/(a**4*N) * (20*(F(3,4) + 2*log_upper/pi) + Dmax/pi**2)
        assert coeff*M < F(target)
        if N == N0:
            assert coeff < 1 and (6088+7)/(1-coeff) < M
        print('N >=', N, 'force error below', target)

    # Parseval tail and residual kinetic energy, scaled by N.
    assert z*Dmax/pi**2 * (U**2 + 20*10*M**2/N0) < F('.09')
    assert z*Dmax*U**2/(2*pi**2) < F('.09')
    assert F('.09')/(N0*a**4) < F('1.2e-14')
    print('Checked force, derivative closure and energy errors through time 9.')


if __name__ == '__main__':
    check()
