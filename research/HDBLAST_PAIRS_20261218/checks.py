"""Arithmetic excerpt from the independent-chain comparison forms.

All fixed-point matrices represent integers divided by SCALE. Direction -1
gives a lower form and direction +1 an upper form. See residual.md.
"""
from fractions import Fraction as F

L = F(97, 10)
DELTA = F(1, 8)
SCALE = 1 << 146
STEPS = 37


def check(statement):
    if not statement:
        raise ArithmeticError('Unverified channel bound')


def add(x, y):
    return [[a+b for a, b in zip(row, col)] for row, col in zip(x, y)]


def block(x, y, z):
    # All blocks here are symmetric.
    return [a+b for a, b in zip(x, y)] + [b+c for b, c in zip(y, z)]


def rounded(a, direction):
    n = len(a)
    return [[int((v*SCALE)//1) + (direction*n if i == j else 0)
             for j, v in enumerate(row)] for i, row in enumerate(a)]


def eliminate(a, k, direction):
    """One-sided inertia bound with a reduced form for the last variables."""
    # Only the upper triangle enters. Directed error is added at every pivot.
    n, count = len(a), 0
    a = [row[:] for row in a]
    for i in range(k):
        r = a[i]
        p = r[i]
        check(p != 0)
        count += p < 0
        for j in range(i+1, n):
            row, v = a[j], r[j]
            if v:
                for m in range(j, n):
                    row[m] -= (v*r[m])//p
            row[j] += direction*(n-i)
    return count, [[a[min(i,j)][max(i,j)] for j in range(k, n)] for i in range(k, n)]


def segment(w, length, direction):
    """Chain identical microscopic intervals by doubling the length."""
    size = len(w)
    s = length / 2**STEPS
    bound = max(sum(map(abs, row)) for row in w)
    check(0 < s and bound*s*s < 1)
    diag, off = [], []
    for i, row in enumerate(w):
        diag.append([s*v/3 + ((1/s + direction * bound**2 * s**3)
                              if i == j else 0) for j, v in enumerate(row)])
        off.append([s*v/6 - (1/s if i == j else 0) for j, v in enumerate(row)])
    whole = rounded(block(diag, off, diag), direction)
    x = [r[:size] for r in whole[:size]]
    y = [r[size:] for r in whole[:size]]
    zeros = [[0]*size for _ in range(size)]
    count = 0
    for _ in range(STEPS):
        middle = block(add(x, x), y, zeros)
        neg, y = eliminate(middle, size, direction)
        count = 2*count + neg
        x = add(x, y)
    return count, x, y


def index(matrix, direction):
    return eliminate(matrix, len(matrix), direction)[0]
