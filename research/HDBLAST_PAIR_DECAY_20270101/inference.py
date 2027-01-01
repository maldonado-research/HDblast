"""Check the early-return inverse problem with independent rational enclosures."""
from fractions import Fraction as Q
from pathlib import Path
from math import isclose, fsum
import runpy
import csv
import sys

root = Path(__file__).resolve().parent
data = runpy.run_path(str(root/'arrival.py'))
edge, gauss = data['edge'], data['gauss']


def measure(h, n):
    a, b, c = edge(h, 1., n)
    terms = []
    for u, du in gauss(n):
        w, E = u/2, 1-u/2
        t = h*h
        x, y = 1/(w*w+t), 1/(E*E+t)
        terms.append(du*w*E*x*y*(w**3-(a/b)*E**3)*(x+y))
    return a/b, c/(a+b), -2*h*fsum(terms)/(3*b)


def zero(f, a, b):
    fa = f(a)
    assert fa*f(b) < 0
    for _ in range(50):
        x = (a+b)/2
        y = f(x)
        if y == 0:
            return x
        if fa*y < 0:
            b = x
        else:
            a, fa = x, y
    return (a+b)/2


def estimates(n):
    peak = zero(lambda h: measure(h, n)[2], .6, 1.)
    f = lambda h: measure(h, n)[0]-.13
    for label, h in (('lower', zero(f, .5, .7)), ('maximum', peak),
                     ('upper', zero(f, 1., 2.))):
        r, e, slope = measure(h, n)
        yield dict(branch=label, h=h, both_given_any=r, energy_per_hit=e, slope=slope)


def certificate(h, c=Q(13, 100)):
    """Enclose the sign of A-cB. On each interval bound w*E, D and the cubic."""
    t = h*h
    low, high = Q(0), Q(0)
    # Scale each bound outwards to a common fixed denominator before summing.
    scale = 10**18
    for j in range(4096):
        a, b = Q(j, 8192), Q(j+1, 8192)
        u, v = a*(1-a), b*(1-b)
        dmin = (a*a+t)*((1-b)**2+t)
        dmax = (b*b+t)*((1-a)**2+t)
        l, r = a**3-c*(1-a)**3, b**3-c*(1-b)**3
        low += (scale*l*(u/dmax if l >= 0 else v/dmin))//1
        high -= (-scale*r*(v/dmin if r >= 0 else u/dmax))//1
    assert low <= high
    return 1 if low > 0 else -1 if high < 0 else 0


def main():
    assert [certificate(h) for h in (Q(1, 2), Q(4, 5), Q(3, 2))] == [-1, 1, -1]
    fine = list(estimates(80))
    for a, b in zip(estimates(40), fine, strict=True):
        for k in a.keys()-{'branch'}:
            assert abs(a[k]-b[k]) < 1e-12
        print(b)
    assert fine[0]['energy_per_hit'] < fine[-1]['energy_per_hit']
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open('x', newline='') as f:
            out = csv.DictWriter(f, fieldnames=list(fine[0]), lineterminator='\n')
            out.writeheader()
            out.writerows(fine)
    else:
        with (root/'inference.csv').open(newline='') as f:
            old = list(csv.DictReader(f))
        for a, b in zip(fine, old, strict=True):
            assert a.keys() == b.keys() and a['branch'] == b['branch']
            assert all(isclose(a[k], float(b[k]), abs_tol=1e-12) for k in a.keys()-{'branch'})


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
