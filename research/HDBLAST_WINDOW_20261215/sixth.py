"""Extract the degree-six coefficient on all allowed 3D grids and in the limit.

Run with python3 -I -B sixth.py. See diagrams.md for the polynomial argument.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import runpy

source = runpy.run_path(str(Path(__file__).with_name("diagrams.py")))
axis, graphs = source['axis'], source['graphs']


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def interpolate(values):
    """Newton differences in r, starting at 1. Coefficients in ascending powers."""
    p = [F(0)]*len(values)
    basis = [F(1)]
    for j in range(len(p)):
        for i, c in enumerate(basis):
            p[i] += values[0]*c
        values = [b-a for a, b in zip(values, values[1:])]
        basis = multiply(basis, [-1, F(1, j+1)])  # binom(r-1,j+1)
    return p


def shifted(p, offset):
    return [sum(p[i]*comb(i, j)*offset**(i-j) for i in range(j, len(p)))
            for j in range(len(p))]


def check():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    mult = {c: graphs(3, c) for c in 'BF'}
    keys = set(mult['B']) | set(mult['F'])
    assert len(keys) == 11
    samples = {k: [] for k in keys}
    for r in range(1, 16):
        for k in keys:
            samples[k].append(axis(4*r, *k)*r**13)
    cubes = {}
    for k, v in samples.items():
        p = interpolate(v[:14])
        assert all(shifted(p, r)[0] == y for r, y in enumerate(v, 1))
        cubes[k] = multiply(multiply(p, p), p)
    for case in 'BF':
        result = [sum(t*cubes[k][i]*F(1, 4)**(len(k[2])-1)
                      for k, t in mult[case].items())/720 for i in range(40)]
        print(case, 'limit', result[-1], float(result[-1]))
        pos = 1 if case == 'F' else -1
        print(case, 'sign test after shift', min(pos*x for x in shifted(result, 2)))
        assert all(pos*x > 0 for x in shifted(result, 2))
        assert sum(result) == F(701 if case == 'B' else 2339, 180)
        # Compare with a multiple of (x+2)^39 coefficient by coefficient.
        limits = (F(1, 5), 1) if case == 'B' else (2, 4)
        for c, q in zip(shifted(result, 2), shifted([0]*39+[1], 2)):
            assert limits[0]*q < pos*c < limits[1]*q
        print('All r >= 2 have the same sign as the limit, magnitude between', *limits)
    assert abs(F(2339, 180)) < 13 and abs(F(701, 180)) < 13


if __name__ == '__main__':
    check()
