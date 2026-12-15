"""Rational comparison forms for the independent-chain channel count.

All fixed-point matrices represent integers divided by SCALE. Direction -1
gives a lower form and direction +1 an upper form. See channels.md.
"""
import csv
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache

L = F(97, 10)
DELTA = F(1, 8)
COUPLING = F(1)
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


def potential(n, occupations, slab, beta, direction):
    check(0 <= COUPLING <= 1)
    labels = [(j, a) for j in range(n) for a in occupations]
    result = []
    for j, a in labels:
        row = []
        for k, b in labels:
            v = F(0)
            if j == k and a == b:
                v = F(65 if j else 1, 8) - DELTA*a.bit_count() - beta
                if j == n-1 and direction < 0:
                    v -= F(1, 5)
            if abs(j-k) == 1 and a == b:
                v = F(1)
            if j == k and slab == 'A' and a ^ b == 2:
                v = -COUPLING
            if j == k and slab == 'B' and a ^ b == 1:
                v = COUPLING * (1 if j == 0 else -1)
            row.append(20*v)
        check(sum(map(abs, row)) <= 260)
        result.append(row)
    return result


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


@lru_cache(maxsize=32)
def assemble(n, slab, beta, length, direction, ratio=F(1)):
    """Treat invariant occupation sectors separately."""
    groups = {'A': [(0, 2), (1, 3)], 'B': [(0, 1), (2, 3)],
              'free': [(0,), (1,), (2,), (3,)]}[slab]
    a = [[0]*(4*n) for _ in range(4*n)]
    b = [[0]*(4*n) for _ in range(4*n)]
    count = 0
    for group in groups:
        indices = [4*j+i for j in range(n) for i in group]
        w = potential(n, group, slab, beta, direction)
        if ratio != 1:
            w = [[x*ratio for x in r] for r in w]
        neg, x, y = segment(w, length, direction)
        count += neg
        for i, r in enumerate(indices):
            for k, c in enumerate(indices):
                a[r][c] = x[i][k]
                b[r][c] = y[i][k]
    return count, a, b


def face(n, slab, beta, direction):
    check(0 <= DELTA <= F(1, 8) and beta < -F(11, 10))
    neg, x, y = assemble(n, 'free', beta, L, direction)
    check(neg == 0)
    if direction < 0:
        extra, outer = eliminate(block(x, y, x), 4*n, direction)
        check(extra == 0)
    else:
        outer = x
    count, x, y = assemble(n, slab, beta, L, direction)
    extra, matrix = eliminate(block(add(outer, x), y, x), 4*n, direction)
    return count+extra, matrix


def index(matrix, direction):
    return eliminate(matrix, len(matrix), direction)[0]


def compare(n, energy, gap, direction, ratio=F(1)):
    beta = energy - F(49, 8)
    check(0 <= DELTA <= F(1, 8) and beta < -F(11, 10))
    check(0 <= gap and ratio > 0)
    i, a = face(n, 'A', beta, direction)
    j, b = face(n, 'B', beta, direction)
    if gap == 0:
        return i+j+index(add(a, b), direction)
    k, x, y = assemble(n, 'free', beta, gap, direction, ratio)
    return i+j+k+index(block(add(a, x), y, add(b, x)), direction)


def cap(n, values, sign):
    """The sign multiplies the comparison matrix before downward rounding."""
    result = [[F(4*sign*(i == j)) for j in range(4*n)] for i in range(4*n)]
    for j, v in enumerate(values):
        check(abs(v) < 4)
        g = [F(-1, 8)**k * (1, F(106445, 100000))[a//2] * (a % 2 == j)
             for k in range(n) for a in range(4)]
        t = sign*(v-4)/sum(x*x for x in g)
        for i in range(4*n):
            for k in range(4*n):
                result[i][k] += t*g[i]*g[k]
    return rounded(result, -1)


def uniform(n, beta, vals):
    check(20*(-F(1, 4)-beta) > 16)
    check(20*(F(49, 8)-F(5, 4)-beta-5) > 16)
    i, a = face(n, 'A', beta, -1)
    j, b = face(n, 'B', beta, -1)
    left = i + index(add(a, cap(n, vals, -1)), -1)
    right = j + index(add(b, cap(n, vals, 1)), -1)
    # Lower bound 4*tanh(1/5) using exp(2/5) > 1+2/5+(2/5)^2/2.
    t = F(4)*F(12, 25)/(2 + F(12, 25))
    shifted = [(x+t)/(1+x*t/16) for x in vals]
    far = j + index(add(b, cap(n, shifted, 1)), -1)
    return left, right, far


def transition(energy, center):
    """Certify whole gap intervals, leaving a 2e-7 wide unresolved strip."""
    n, beta = 6, energy-F(49, 8)
    start, stop = F('.002'), F('.05')
    # A constant trial across the gap gives an upper form at all d <= start.
    i, a = face(n, 'A', beta, 1)
    j, b = face(n, 'B', beta, 1)
    w = potential(n, list(range(4)), 'free', beta, 1)
    trial = rounded([[start*x for x in row] for row in w], 1)
    check(i+j+index(add(add(a, b), trial), 1) == 6)
    for direction in (-1, 1):
        nodes = [center - direction*F(1, 10**7)*2**j for j in range(19)]
        check(start < nodes[0] < stop)
        cuts = [x for x in nodes if start < x < stop]
        cuts.append(start if direction > 0 else stop)
        cuts.sort()
        for lo, hi in zip(cuts, cuts[1:]):
            if direction < 0:
                check(compare(n, energy, hi, -1, lo/hi) == 5)
            else:
                check(compare(n, energy, lo, 1, hi/lo) == 6)


def certify():
    check(DELTA == F(1, 8) and COUPLING == 1)
    pi_hi = F(22, 7)
    check(F('16.03')**2 < 257)
    check(F('15.53')**2 < 1 + 256*F(31, 32)**2)
    for root, m in [(F('16.03'), 3), (F('15.53'), 2)]:
        check(-(3+root)/16 + (pi_hi*m/L)**2/20 < -F('1.126'))
    check(uniform(5, -F('1.126'), [F('1.10'), F('-.22')]) == (3, 2, 2))
    check(uniform(5, -F('1.124'), [F('1.08'), F('-.45')]) == (3, 3, 2))
    transition(F(5), F('.0038695'))
    transition(F('5.001'), F('.0260225'))
    print('Verified uniform counts and both gap brackets.')
    with Path(__file__).with_name('levels.csv').open(newline='') as f:
        reader = csv.reader(f)
        check(next(reader) == ['gap', 'e1', 'e2', 'e3', 'e4', 'e5', 'e6'])
        rows = [[F(x) for x in row] for row in reader]
    check([r[0] for r in rows] == list(map(F, '0 .01 .02 .05 .15 .25 .5 1 2 5 10 20'.split())))
    tol = F('8e-13')
    for gap, *levels in rows:
        check(len(levels) == 6)
        check(all(b-a > 2*tol for a, b in zip(levels, levels[1:])))
        for j, e in enumerate(levels, 1):
            check(compare(8, e-tol, gap, -1) == j-1)
            check(compare(8, e+tol, gap, 1) == j)
    print('Verified all 72 level onsets within 8e-13.')


if __name__ == '__main__':
    certify()
