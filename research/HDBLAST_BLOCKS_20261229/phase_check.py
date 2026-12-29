"""Directed integer checks of the shifted upper and unshifted lower probabilities."""
from collections import defaultdict
import csv
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from itertools import chain
from math import ceil, factorial, floor, isqrt
from pathlib import Path

root = Path(__file__).resolve().parent
unit = 10**40


def read(name):
    with (root/name).open() as f:
        yield from csv.DictReader(f)


def fixed(s):
    p, q = Decimal(s).as_integer_ratio()
    assert unit % q == 0
    return p*(unit//q)


@lru_cache(None)
def probabilities(n,e):
    # Relative d^2 from simultaneous cancellation on each shared edge.
    lo, hi = max(0,2*n-e), (3*n-e)//2
    p = {lo: Fraction(1)}
    for i in range(lo,hi-1,2):
        b,c = 3*n-e-2*i, e-2*n+i
        p[i+2] = p[i]*Fraction((1+i)*(9+c)*(b-2), (2+i)*(2+c)*(b+2))
    s = sum(p.values())
    return {i: x/s for i,x in p.items()}


@lru_cache(None)
def floor_product(n,e,i,j):
    p = probabilities(n,e)
    return isqrt(int(p[i]*p[j]*unit**2))


def sine_lower(n):
    # sin^2(.15 sqrt(10 n-26)) via degree-32 upper bound for cosine.
    z = Fraction(9*(10*n-26),100)
    assert 0<z<16
    return sum((-1)**(j+1)*z**j/factorial(2*j) for j in range(1,17))/2


def check():
    shifted = defaultdict(int)
    linear = defaultdict(int)
    quadratic = defaultdict(int)
    bright = defaultdict(int)
    for r in read('weights.csv'):
        k = (r['run'],r['stage'])
        i,b,c = (int(r[t]) for t in ('t1','t2','t3'))
        n,e = i+b+c, i+2*b+3*c
        p = fixed(r['p'])
        d = floor_product(n,e,i,i)
        shifted[k] += p*d
        if e == n+4 and 4 <= n <= 20:
            bright[k,n] += p*(unit-d-1)
    for r in chain(read('cross.csv'),read('high.csv')):
        k = (r['run'],r['stage'])
        n,e,i,j = (int(r[t]) for t in ('N','E','left','right'))
        x,y = fixed(r['re']), fixed(r['im'])
        d = floor_product(n,e,i,j)
        # The inserted pi/2 cancels the alternating sign of d_i*d_j.
        mix = 2*x*(d + (x < 0))
        shifted[k] += mix
        linear[k] += 2*abs(y)*(d+1)*(j-i)
        quadratic[k] += abs(x)*(d+1)*(j-i)**2
        if e == n+4 and 4 <= n <= 20:
            assert j-i == 2
            bright[k,n] += mix
    rows = {(r['run'],r['stage']):r for r in read('dark.csv') if r['mode']=='shifted'}
    assert len(rows) == len(shifted) == 12
    error = Fraction(3,20)
    for k,d in shifted.items():
        upper = 1-Fraction(d,unit**2)
        robust = upper + (linear[k]*error + quadratic[k]*error**2)/unit**2
        assert all(bright[k,n]>0 for n in range(4,21,2))
        lower = sum(bright[k,n]*sine_lower(n) for n in range(4,21,2))/unit**2
        assert 0<upper<robust<lower
        for x,column in [(upper,'odd_max'),(robust,'odd_max_phase15')]:
            assert abs(x-Fraction(rows[k][column])) < Fraction(1,10**12)
        scale = 10**9
        print(*k,'upper, robust upper, unshifted lower',
              ceil(upper*scale)/scale, ceil(robust*scale)/scale,
              floor(lower*scale)/scale)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    check()
