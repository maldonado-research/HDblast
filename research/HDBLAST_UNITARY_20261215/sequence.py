"""Exact rational bounds for a shared clock traversing separate sites."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
import runpy


def sqrt_down(x):
    scale = 10**22
    return F(isqrt(int(x*scale**2)), scale)


def sqrt_up(x):
    return sqrt_down(x) + F(1, 10**22)


def moment(n, order, probability):
    # Ordinary powers from factorial moments via Stirling numbers.
    s = [1]
    for j in range(1, order+1):
        s = [0]+[s[i-1]+(i*s[i] if i < j else 0) for i in range(1, j+1)]
    return sum(comb(n, j)*factorial(j)*c*probability**j for j, c in enumerate(s))


def check(n, K, norm_limit, success_floor, var_floor):
    pi, U = F('3.14160'), F('98.064')
    b, a, v = F('.0274'), F('.061'), F('.001223')
    g = F('.015')
    h1 = b*a+v
    h2 = (b+v)*h1+v*pi/98
    h3 = (b+v)*h2+2*v*pi*h1/98+2*v*(pi/98)**2
    c1, c2, c3 = map(F, ['.010753', '.00019270', '.000004424'])
    p0 = F('.00177')
    assert (g*49)**2*F('.75')*F('.9998')*F('.0275')/(2*pi) > p0
    M1, M2, M3 = [b**j*sqrt_up(moment(n, 2*j, a*a)) for j in [1, 2, 3]]
    d1 = M1+h1
    d2 = M2+2*M1*h1+h2
    d3 = M3+3*M2*h1+3*M1*h2+h3
    C = c3+3*c2*d1+3*c1*d2+d3
    error = F(8, 27*K*K)*(n+4)*U*C
    assert error < F(norm_limit)
    delta = 2*error*M1+(n*b+v)*error**2
    margin = n*(g*49)**2*F('.000005')/(2*pi)-delta
    assert margin > F('1.8e-7')*n
    tail = 2*K*F(2*5**5, 6**6*K**5)*C*C
    gain = n*p0*F('.0000174') - tail - 2*error*(c2+2*c1*M1+M2)
    assert gain > F(var_floor)
    at_least_one = sqrt_down(1-(1-p0)**n)-error
    each = sqrt_down(p0)-error
    assert at_least_one > 0 and at_least_one**2 > F(success_floor)
    assert each > 0 and each**2 > F('.00172')
    print(n, K, 'state error, sign margin, variance gain, any, each',
          *(f'{float(t):.8g}' for t in (error, margin, gain, at_least_one**2, each**2)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    runpy.run_path(str(Path(__file__).resolve().with_name('autonomous.py')))['main']()
    check(10, 8, '.000221', '.0175', '1e-7')
    check(100, 32, '.000426', '.162', '1.7e-6')
    check(1000, 500, '.000526', '.828', '8.7e-6')
