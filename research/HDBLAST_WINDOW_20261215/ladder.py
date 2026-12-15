"""Integer certificate for the three-dimensional m=4 one-boson ladder.

Run python3 -I -B ladder.py. See ladder.md for the error analysis.
All assertions use integers or rational numbers. The printed decimal
diagnostics play no role in the sign tests.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

D = 64
S = 2**96
WEIGHT = [comb(D, n)*3**(D-n) for n in range(D+1)]
DEN = 4**D
CURVATURE = 568
TOL = F(1, 10**15)
ZERO = (F('0.8291704005'), F('0.8291704007'))
ISOLATED = (F('0.8853452628'), F('0.8853452630'))


def links(n):
    # Lower approximations to (j+1)*sqrt(n-j), in units of 1/S.
    sq = [(j+1)**2*(n-j) for j in range(n)]
    assert all(x < 203**2 for x in sq)
    return [0]+[isqrt(x*S*S) for x in sq]+[0]


def budgets():
    assert sum(WEIGHT) == DEN
    moments = [F(sum(w*n**j for n, w in enumerate(WEIGHT)), DEN)
               for j in range(1, 4)]
    assert moments == [16, 268, 4678]
    m1, m2, m3 = moments
    assert CURVATURE == 2*(m1+m2)
    assert (m2-2*m1)/3 - F(38, 6)*m3*F(3, 64)**2 > 0
    for h, degree, radius in [(F(1, 512), 22, 1), (F(1, 64), 48, 7)]:
        assert h*406 < radius
        # Local errors from rounding the matrix, truncating the exponential,
        # and flooring intermediate terms. See the proof for the norm bounds.
        cost = (F(4, S) + F(2*radius**(degree+1), factorial(degree+1))
                + F(9*degree*3**radius, S))
        assert 121*cost < 1
        assert 3*D*121*cost < TOL


def advance(x, g, h):
    assert 0 < h <= F(1, 64)
    degree = 22 if h <= F(1, 512) else 48
    # Left and right entries of the real antisymmetric ladder generator.
    left = [a*h.numerator for a in g[:-1]]
    right = [a*h.numerator for a in g[1:]]
    divisor = h.denominator*S
    y, term = x.copy(), x
    for j in range(1, degree+1):
        den = divisor*j
        term = [(a*p-b*q)//den for a, p, b, q in
                zip(left, [0]+term, right, term[1:]+[0])]
        y = [a+b for a, b in zip(y, term)]
    return y


def excess(states, t):
    total = sum(w*sum(j*z*z for j, z in enumerate(x))
                for w, x in zip(WEIGHT, states))
    return F(total, DEN*S*S)-16*t*t


def main():
    budgets()
    field = [links(n) for n in range(D+1)]
    states = [[S]+[0]*n for n in range(D+1)]
    t, a = F(0), F(0)
    minimum, largest = F(1000), F(-1000)
    steps = [F(1, 512)]*64+[F(1, 64)]*56
    assert len(steps) == 120
    roots, isolated = [], []
    for h in steps:
        if t == F(53, 64):
            for target in ZERO:
                probe = [advance(x, g, target-t) for x, g in zip(states, field)]
                roots.append(excess(probe, target))
        if t == F(56, 64):
            for target in ISOLATED:
                probe = [advance(x, g, target-t) for x, g in zip(states, field)]
                # 16 sin^2(t) = 8 (1-cos(2t)). Use Taylor through degree 29.
                c = sum((-1)**j*(2*target)**(2*j)/factorial(2*j) for j in range(15))
                assert 8*(2*target)**30/factorial(30) < TOL
                isolated.append(excess(probe, target)+16*target**2-8*(1-c))
        states = [advance(x, g, h) for x, g in zip(states, field)]
        b = excess(states, t+h)
        if F(3, 64) <= t < F(3, 4):
            margin = min(a, b)-TOL-CURVATURE*h*h/8
            assert margin > 0
            minimum = min(minimum, margin)
        if t >= F(3, 4):
            slope = (b-a+2*TOL)/h+CURVATURE*h
            assert slope < -26
            largest = max(largest, slope)
        t, a = t+h, b
        if t in (F(1, 8), F(1, 2), F(3, 4), F(1)):
            print('time, mean count, excess', float(t), float(b+16*t*t), float(b))
    assert t == 1 and len(roots) == 2
    assert roots[0] > TOL and roots[1] < -TOL
    assert len(isolated) == 2 and isolated[0] > 2*TOL and isolated[1] < -2*TOL
    print('Isolated comparison root', *(float(x) for x in ISOLATED))
    print('Isolated endpoint excess estimates', *(float(x) for x in isolated))
    print('Minimum chord margin', float(minimum))
    print('Largest late derivative upper bound', float(largest))
    print('Root bracket', *(float(x) for x in ZERO))
    print('Endpoint excess estimates', *(float(x) for x in roots))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
