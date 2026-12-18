"""Directed cubic threshold brackets. Read cubic_edge.md for the comparisons."""
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from checks import L, DELTA, check, segment, add, block, index, eliminate


def moment(power):
    """Contact moment of the simple cubic adjacency matrix."""
    if power % 2:
        return 0
    n = power // 2
    return comb(2*n, n) * sum((comb(n, i) * comb(n-i, j))**2
                              for i in range(n+1) for j in range(n+1-i))


def lanczos(sites):
    """Squared norms of monic orthogonal polynomials in adjacency."""
    mu = tuple(moment(i) for i in range(2*sites+1))
    def product(p, q):
        return sum(x*y*mu[i+j] for i, x in enumerate(p) for j, y in enumerate(q))
    v, norms = [[F(1)]], [F(1)]
    for r in range(1, sites):
        current = [F(0)] + v[-1]
        if r >= 2:
            for i, x in enumerate(v[-2]):
                current[i] -= x*norms[-1]/norms[-2]
        check(all(product(current, p) == 0 for p in v))
        check(product(current, current) > 0)
        v.append(current)
        norms.append(product(current, current))
    return tuple(norms)


NORMS = lanczos(9)
SCALE = 1 << 100
UNITS = 10**13
LOWER = (('4.98', 128382840025), ('4.999', 192826409255),
         ('5', 196273628048), ('5.001', 199726494008),
         ('5.02', 266424113667))


def root_below(value):
    n = isqrt((value*SCALE**2)//1)
    check(n*n <= value*SCALE**2 < (n+1)**2)
    return F(n, SCALE)


def count(energy, j, direction, norms=NORMS):
    check(energy <= F('5.02') and 0 < j <= F('.04') and direction in (-1, 1))
    b = 6 - energy
    n = len(norms)+1
    check(b-DELTA > 6*j)
    def form(active):
        w = [[F(0)]*n for _ in range(n)]
        w[0][0] = 20*b
        for k in range(1, n):
            w[k][k] = 20*(b-DELTA+6*j + direction*2*j/SCALE)
            if k >= 2:
                beta = root_below(norms[k-1]/norms[k-2])
                w[k][k-1] = w[k-1][k] = -20*j*beta
        if active:
            w[0][1] = w[1][0] = F(-20)
        if direction < 0:
            w[-1][-1] -= 20*6*j
        return segment(w, L, direction)
    zero, x, y = form(False)
    check(zero == 0)
    if direction < 0:
        extra, exterior = eliminate(block(x, y, x), n, direction)
        check(extra == 0)
    else:
        exterior = x
    neg, x, y = form(True)
    face = add(x, exterior)
    return neg+index(block(face, y, face), direction)


def search(energy):
    a, d = 1, UNITS//25
    while d-a > 1:
        i = (a+d)//2
        if count(energy, F(i, UNITS), 1) > 0:
            a = i
        else:
            d = i
    return a


def verify(recompute=False):
    for label, a in LOWER:
        energy = F(label)
        if recompute:
            check(search(energy) == a)
        check(count(energy, F(a, UNITS), 1) == 1)
        check(count(energy, F(a+1, UNITS), -1) == 0)
        print(f'E = {label}    0.{a:013d} < J* < 0.{a+1:013d}', flush=True)


if __name__ == '__main__':
    check(sys.argv[1:] in ([], ['--search']))
    verify(bool(sys.argv[1:]))
