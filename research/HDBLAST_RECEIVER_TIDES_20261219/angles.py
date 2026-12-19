"""Exact three-sphere streaming, angular moments and short-time coefficients."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def moment(a, b, c):
    """Normalized solid-angle integral of n1^a n2^b n3^c."""
    if a % 2 or b % 2 or c % 2:
        return F(0)
    odd = lambda n: prod(range(1, n+1, 2))
    return F(odd(a-1)*odd(b-1)*odd(c-1), odd(a+b+c+1))


def exact_tensor():
    # In a tangent orthonormal basis at one point, write the general
    # quadratic harmonic Q as a 3x3 block T, cross column v, and Y.
    # Along a great circle x'=n and n'=-x, with radius one.
    x = (0, 0, 0, 1)
    ids = range(3)
    for i, j in product(range(4), repeat=2):
        Q = [[int(a == i and b == j)+int(a == j and b == i)
              for b in range(4)] for a in range(4)]
        trace = sum(Q[k][k] for k in range(4))
        for k in range(4):
            Q[k][k] -= F(trace, 4)
        def q(u, v):
            return dot(u, [dot(row, v) for row in Q])

        Y = q(x, x)
        grad = [2*Q[k][3] for k in ids]
        mat = [[2*Q[k][l]+F(2, 3)*Y*(k == l) for l in ids] for k in ids]
        assert sum(mat[k][k] for k in ids) == 0
        for a, b in product(range(-2, 3), repeat=2):
            t = 1+a*a+b*b
            n = (F(2*a, t), F(2*b, t), F(1-a*a-b*b, t), 0)
            assert dot(n, n) == 1 and dot(n, x) == 0
            A = 2*q(x, n)
            C = 2*q(n, n)+F(2, 3)*Y
            assert C == dot(n[:3], [dot(row, n[:3]) for row in mat])
            assert 2*(q(n, n)-Y) == C-F(8, 3)*Y
            assert -4*q(n, x)+F(2, 3)*A == -F(4, 3)*A

        def avg(*indices):
            return moment(*(indices.count(k) for k in ids))
        def intensity(*indices):
            # Unit density, momentum potential and stress coefficient, r=1.
            return (Y*avg(*indices)+sum(grad[k]*avg(k, *indices) for k in ids)
                    +F(5, 2)*sum(mat[k][l]*avg(k, l, *indices)
                                  for k, l in product(ids, repeat=2)))

        assert intensity() == Y
        for k in ids:
            assert 3*intensity(k) == grad[k]
            for l in ids:
                assert 3*intensity(k, l) == Y*(k == l)+mat[k][l]
    print("Exact great-circle and moment tests passed on the quadratic basis.")


def leading_terms():
    # Coefficients after extracting s1 and setting the initial radius to 1.
    m2 = -F(1, 2)
    pi3 = -F(2, 5)*m2/3
    assert -4*(m2+3*pi3) == F(6, 5)
    assert -3*pi3/2 == -F(1, 10)
    assert -2*(-pi3/4) == F(1, 30)
    L = 8
    pressure = 2*(L-3)*pi3/12
    density = L*pressure/15
    curvature = 4*(L-3)*L*pi3/12
    assert density == F(L*(L-3), 1350) == curvature/30
    print("First deposition, shear, relaxation and curvature factors passed.")


if __name__ == '__main__':
    exact_tensor()
    leading_terms()
