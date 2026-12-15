"""Exact inequalities in the six-mode count for all nonnegative gaps."""
from fractions import Fraction as F
from itertools import permutations


def determinant(a):
    total = 0
    for p in permutations(range(len(a))):
        term = (-1)**sum(p[i] > p[j] for j in range(len(a)) for i in range(j))
        for i, j in enumerate(p):
            term *= a[i][j]
        total += term
    return total


def certify():
    ell, b = F(97, 10), -F(1124, 1000)
    pi_lo, pi_hi = F(31415926, 10**7), F(31415927, 10**7)
    lo, hi = F(160312, 10000), F(160313, 10000)
    assert lo*lo < 257 < hi*hi
    d0 = -(3+lo)/16  # upper bound for bottom of potential in slab
    assert d0 + (3*pi_hi/ell)**2/20 < -F(1126, 1000)
    assert 20*(-F(1, 4)-b) > 4**2
    q0, q1 = F(1144, 1000), F(1145, 1000)
    assert q0*q0 < 20*(b-d0) < 20*(b+(3+hi)/16) < q1*q1
    x = F(112, 1000)
    assert 0 < q0*ell-7*pi_hi/2 < q1*ell-7*pi_lo/2 < x
    t = x/(1-x*x/2)  # tan(x) bounded using sin(x)<=x, cos(x)>=1-x²/2
    assert t*q1/4 < 1 and q1*(t+q1/4)/(1-t*q1/4) < F(1, 2)
    # Other slab levels give positive logarithmic derivatives.
    assert 20*(-(1+hi)/16-b) > F(109, 100)**2
    assert 20*((lo-3)/16-b) > F(62, 10)**2
    assert 2*F(109, 100)*ell > 20 and 2*F(62, 10)*ell > 20
    assert F(99, 100)*F(109, 100) > 1 and F(99, 100)*F(62, 10) > 6
    assert 1+20+20**2//2 > 199  # tanh(10)>0.99
    assert 4*F(1, 2)/(2+F(1, 2)) > F(1, 2)  # 4 tanh(1/4) by exp(1/2)>=1.5

    for root in (lo, hi):
        # Matrix lower bound affine in 1/sqrt(257). Test both endpoints.
        h = [[F(6*(i == j)) for j in range(4)] for i in range(4)]
        for spectator, weight in enumerate((F(5), F(13, 2))):
            i, j = spectator, spectator+2
            h[i][i] -= weight*(1-1/root)/2
            h[j][j] -= weight*(1+1/root)/2
            h[i][j] = h[j][i] = -weight*8/root
        for sign in (-1, 1):
            swap = [0, 2, 1, 3]
            a = [[h[i][j]+8*((i == j)-sign*(swap[i] == j)) for j in range(4)]
                 for i in range(4)]
            for size in range(1, 5):
                assert determinant([row[:size] for row in a[:size]]) > 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certify()
    print("Checked six-mode bounds for all gaps.")
