"""Exact time estimates for interconversion of two distinguishable daughters.

Run python3 -I -B redistribution.py. Uses only standard library modules.
See scattering.md for graphs and error derivation.
"""
from fractions import Fraction as F
from math import factorial as fac


def graphs(n, case):
    """Absolute bound per initial donor, including ordered time volume."""
    assert n >= 3 and case in ('B', 'F')
    total = 0
    for i in range(1, n-1):
        for j in range(1, n-i):
            k = i+j
            ell = n-k
            if case == 'B':
                weight = F(16**(k-2), 8)*F(729, 64)**(ell-1)
            else:
                weight = F(16**(k-1)*64**(ell-1), 2)
            total += weight*fac(j+ell)*fac(i+ell)
    return 4**n*total


def check_constants():
    ba, bw, bd = F(27, 8), F(729, 64), F(21, 4)**3
    assert ba*bw*64 < 50**2
    assert 3/ba < 1
    assert max(3/bw, F(64, 243), 3/bd) == F(64, 243)
    assert bw*bw*243*bd < 2140**2
    assert bw*bw*243*bd*F(64, 243)**2 < 564**2
    assert 50+564 == 614
    assert bw*bw*ba*bd < 252**2 and ba*bw*3 < 11**2
    assert max(3/ba, 216/bw, 64/ba, 3/bd) < 19
    assert (252+11)*19 < 5000
    # L1 bound on the 1D mixed transform. pi > 3, sqrt(6) > 12/5.
    assert F(4, 3)+64/(6*F(12, 5)) < 6
    assert 6**3 == 216


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_constants()
    for case, t, root, scale in [('B', F(1, 2500), 2140, 1228),
                                  ('F', F(1, 40000), 252, 10000)]:
        low = sum(graphs(n, case)*t**(2*n-6) for n in range(4, 61))
        ratio = (scale*t)**2
        assert ratio < 1
        high = F(8*root, scale)*ratio**61/(1-ratio)/t**6
        assert low < F('0.004067') and high < F(1, 10**15)
        assert F(1, 180)-low-high > F('0.0014')
        assert F(1, 36)-low-high > F('0.0237')
        print(case, 'time', t, 'absolute remainder / t^6 up to 120 vertices',
              float(low), 'above 120', float(high))


if __name__ == '__main__':
    main()
