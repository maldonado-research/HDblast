"""Exact scalar checks for confinement of both internal chains.

Python 3, standard library. No floating-point threshold decisions.
See mobile_bounds.md for the operator argument.
"""
from fractions import Fraction as F

DELTA = F(1, 8)
L = F('9.7')
SHIFT = F('.00391')
E_MAX = F('5.001')
BAND_BOTTOM = F(49, 8)
# J, upper bound on C, lower bound on eta, upper decay ratio, first tail site
ROWS = (
    ('.0615', '1.002901', '.000009', '.99701', 3278),
    ('.062', '1.002430', '.000480', '.97833', 404),
    ('.08', '.985760', '.017150', '.87734', 62),
)


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def pi_lower():
    # Machin's identity and alternating arctan series on (0,1).
    x = F(1, 5)
    part = x - x**3 / 3 + x**5 / 5 - x**7 / 7
    require(16 * part - F(4, 239) > F('3.1415'), 'pi lower bound')
    return F('3.1415')


def check_slab(pi):
    q_hi, k_lo, a_lo = F('.27965'), F('4.13'), F('1.556')
    require(q_hi**2 > 20 * SHIFT, 'oscillatory rate')
    require(k_lo**2 < 20 * (F('.985') - DELTA - SHIFT), 'exterior rate')
    require(a_lo**2 < 20 * (DELTA - SHIFT), 'orthogonal rate')
    u = F('.361')
    require(pi - q_hi * (L + 1/k_lo) > u, 'phase margin')
    require(q_hi / (u + u**3/3) < F('.743'), 'negative trace penalty')
    require(2*a_lo*L > 30, 'orthogonal length')
    require(1 + 30 + F(30**2, 2) + F(30**3, 6) > 1999, 'exponential lower bound')
    require(a_lo * F('.999') > F('1.55'), 'positive trace penalty')
    require(F('1.55') < k_lo, 'gap propagation')
    require(2*F('1.55') - F('2.293') * F('1.35') > 0, 'trace sum')


def check_row(hop, upper, margin, ratio, first, pi):
    lower = F('.985')

    def polynomial(c):
        return c * (c - DELTA) - (1 - hop*c)**2

    require(0 < hop < 1 and lower > 2*DELTA, 'root regime')
    require(polynomial(lower) < 0 < polynomial(upper), 'active root')
    r = hop * upper
    require(r < 1, 'normalizable active state')
    p = upper**2 / (1 - r**2 + upper**2)
    if 2*hop >= DELTA:
        weight = F(1, 2)
    else:
        t = F('.017')
        require(DELTA / (2*hop) - 1 < t - t**3 / 6, 'sine cutoff')
        weight = F(1, 2) + 2*t/pi
    require(p * weight / (1-r)**4 < F('.35'), 'overlap bound')
    require(BAND_BOTTOM - DELTA - upper + SHIFT - E_MAX >= margin > 0,
            'energy margin')
    require(0 < ratio < 1 and ratio + 1/ratio < 2 + margin, 'decay')
    require(2 * ratio**(2*first) < F(1, 10**6) * (1-ratio**2),
            'uniform two-chain probability bound')


def certify():
    pi = pi_lower()
    check_slab(pi)
    for j, c, eta, decay, first in ROWS:
        check_row(F(j), F(c), F(eta), F(decay), first, pi)
        print(f'J >= {j}   eta > {eta}   ratio < {decay}   tail from {first} < 1e-6')


if __name__ == '__main__':
    certify()
