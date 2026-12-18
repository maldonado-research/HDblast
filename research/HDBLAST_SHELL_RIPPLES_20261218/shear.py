"""Nonzero displacement of the vacuum quadrupole at dp/dSigma=1.

Run python3 -I -B shear.py alongside enclose.py. The first two matching
rows at xi=0 have columns (phi+,psi+) and -(phi-,psi-). If their minor
never vanishes, a nontrivial mode must have xi != 0. Its spatial curvature
shear is proportional to xi times the nonzero trace-free harmonic Hessian.
"""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enclose import Box, E, L, ORDER, Poly, RHO, SCALE, box, side, system, det

LEFT, RIGHT = F('0.6207356933'), F('0.6207356935')


def hull(x, y):
    return Box(min(box(x).lo, box(y).lo), max(box(x).hi, box(y).hi))


def advance(x, h, outer, initial, E, LEFT, RIGHT):
    """The series step of enclose.py with interval matrix coefficients."""
    t = Poly(x, h)
    Q, low = system(t, LEFT, outer, E)
    other, high = system(t, RIGHT, outer, E)
    assert Q.p == other.p
    shift = int(bool(x))
    if x:
        Q = t*Q
        low, high = (tuple(h*p for p in row) for row in (low, high))
    # Q is independent of s. Every B coefficient is affine in s^2.
    # Enclose before the recurrence, including its initial matrix solve.
    degree = max(len(Q.p)-1, max(len(p.p) for p in low+high)-1+shift)
    B = [tuple(hull(p[j], q[j]) for p, q in zip(low, high, strict=True))
         for j in range(degree+1)]

    def norm(j):
        a, b, c, d = (value.radius() for value in B[j])
        return F(max(a+b, c+d), SCALE)

    # Uniform infinity-norm induction after ORDER, valid for every s.
    floor = Q[0] - (0 if x else norm(0)/(ORDER+1))
    bound = sum((abs(Q[j])+norm(j-shift)/(ORDER+1))/RHO**j
                for j in range(1, degree+1))
    assert 0 < bound < floor and degree <= ORDER
    terms = [initial]
    for n in range(1, ORDER+1):
        u = v = box(0)
        for j in range(1, min(n, degree)+1):
            a, b, c, d = B[j-shift]
            r = (n-j)*Q[j]
            y, z = terms[n-j]
            u += (a-r)*y+b*z
            v += c*y+(d-r)*z
        den = n*Q[0]
        if x:
            terms.append((u/den, v/den))
        else:
            a, b, c, d = B[0]
            den_a, den_d = den-a, den-d
            determinant = den_a*den_d-b*c
            assert determinant.lo > 0
            terms.append(((den_d*u+b*v)/determinant, (c*u+den_a*v)/determinant))
    amplitude = max(v.radius() for pair in terms[-degree:] for v in pair)
    tail = -((-amplitude*RHO)//(1-RHO))
    return tuple(sum(column)+Box(-tail, tail) for column in zip(*terms))


def induced(outer, E=E, LEFT=LEFT, RIGHT=RIGHT):
    g = 8/E**2 if outer else F(0)
    fe = 1+E**2-g

    def start(s):
        p = s*s*fe/L
        return (L-3)*(1+p)/(1+3*p) if outer else F(1)

    # The exterior initial ratio decreases in s^2. Clearing its denominator
    # gives a null-vector identity of degree <=2 in s^2, checked at 3 points.
    for s in (LEFT, (LEFT+RIGHT)/2, RIGHT):
        _, matrix = system(Poly(0), s, outer, E)
        a, b, c, d = (entry[0] for entry in matrix)
        assert a+b*start(s) == c+d*start(s) == 0
    data = box(1), hull(start(LEFT), start(RIGHT))
    x = F(0)
    while x < 1:
        h = min(F(1, 32) if not x else x/7, 1-x)
        data = advance(x, h, outer, data, E, LEFT, RIGHT)
        x += h
    psi, X = data
    C, H = L+3*(2*g-1), (E**2+g)/fe
    R = hull(LEFT**2, RIGHT**2)*E**2/L
    phi = 3*(H+3*R)*X/C - (2+3*R-12*g/C)*psi
    return phi, psi


def main():
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    assert 0 < LEFT < RIGHT and L == 8
    plus, minus = induced(True), induced(False)
    minor = minus[0]*plus[1] - plus[0]*minus[1]
    assert box(F('-2.382859')).hi < minor.lo <= minor.hi < box(F('-2.382835')).lo
    # Regression test using the original point solver and the gain 2+3*1.
    for s, sign in ((LEFT, 1), (RIGHT, -1)):
        out, ko = side(s, True)
        inside, ki = side(s, False)
        for whole, point in zip(plus+minus, out[:2]+inside[:2], strict=True):
            assert whole.lo <= point.lo <= point.hi <= whole.hi
        assert (sign*det(out, ko, inside, ki, 5)).lo > 0
    print('Induced metric minor on the full root bracket', minor)
    second = F('1.81'), F('0.2747658731'), F('0.2747658733')
    plus, minus = induced(True, *second), induced(False, *second)
    minor = minus[0]*plus[1] - plus[0]*minus[1]
    assert box(F('-1.941722')).hi < minor.lo <= minor.hi < box(F('-1.941716')).lo
    print('Induced metric minor at 1.81 on its narrow bracket', minor)
    print('Endpoint signs passed. Every quadrupole root in the bracket has nonzero displacement.')


if __name__ == '__main__':
    main()
