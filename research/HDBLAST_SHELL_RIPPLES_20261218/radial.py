"""Two equilibrium radii. Bound the monopole and the quadrupole separately."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enclose import box, slopes


def coefficients(e, mass):
    d = box(1+e**2-mass/e**2).root()
    a, c = (e+mass/e**3)*box(1)/d, d/e
    ap = 1-3*mass/e**4-a*a
    cp = c*(a-c)
    return box(1)/d, ap/d, cp/d, a, c


def between(x, left, right):
    assert box(F(left)).hi < x.lo <= x.hi < box(F(right)).lo, x


def radial(e):
    outer, inner = coefficients(e, 8), coefficients(e, 0)
    B, D, H, da, dc = [p-m for p, m in zip(outer, inner, strict=True)]
    sigma, p = -dc/2, (da+2*dc)/6
    assert B.lo > 0 and H.lo > 0 and sigma.lo > p.hi > 0
    # dSigma/dr = -[c'/sqrt(f)]/2 = -3(Sigma+p)/e.
    error = -H/2+3*(sigma+p)/e
    assert error.lo <= 0 <= error.hi
    critical = -(D+2*H)/(3*H)
    def squared(C):
        return -(D+(2+3*C)*H)/B
    rate = squared(1)
    print('Radius', e, 'Sigma', sigma, 'w', p/sigma)
    print('Critical slope', critical, 'radial exponent squared at C=1', rate)
    if e == F(9, 5):
        between(critical, '1.01049963', '1.01049964')
        between(rate, '0.12599866', '0.12599867')
    else:
        assert e == F(181, 100)
        between(critical, '0.97675274', '0.97675275')
        between(rate, '-0.28000821', '-0.28000820')
        assert squared(F(98, 100)).hi < 0


def main():
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    radial(F(9, 5))
    e = F(181, 100)
    radial(e)
    left, right = F('0.2747658731'), F('0.2747658733')
    low, high = slopes(left, e), slopes(F(4), e)
    near = slopes(right, e)[1]
    print('At 1.81, s=0.2747658731, slopes 0 and 1', *low)
    print('At 1.81, s=4, slopes 0 and 1', *high)
    print('At 1.81, s=0.2747658733, slope 1', near)
    assert all(v.lo > 0 for v in low) and all(v.hi < 0 for v in high)
    assert near.hi < 0
    print('Every slope from 0.98 through 1 gives radial oscillation and quadrupole growth.')


if __name__ == '__main__':
    main()
