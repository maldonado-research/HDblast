"""Checks of the constant scattering response. See strength.md."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import cos, factorial, fsum, prod, sin, sqrt


def response(y):
    # Stable small-frequency values of k0 and j0.
    if y < 1:
        k = fsum((-1)**(i+1)*4*(i+1)*y**(2*i)/factorial(2*i+4)
                 for i in range(1, 12))
        a = fsum((-1)**(i+1)*y**(2*i-1)/factorial(2*i+1) for i in range(1, 12))
        return k, a*a
    return 1/6+2*sin(y)/y**3-4*(1-cos(y))/y**4, ((y-sin(y))/y**2)**2


def simpson(f, n):
    assert n % 2 == 0
    return (f(0.)+f(1.)+fsum((4 if i % 2 else 2)*f(i/n)
                               for i in range(1, n)))/(3*n)


def integral(y):
    # The variance kernel on 0 < u < s < 1, using u = s*v.
    n = 600
    k = simpson(lambda s: s*s*(2*s-1)*simpson(
        lambda v: 4*v*sin(y*s*(1-v)/2)**2, n), n)
    j = simpson(lambda s: s*sin(y*(1-s)), n)**2
    return k, j


def convolution(a, b):
    result = defaultdict(int)
    for x, w in a.items():
        for y, v in b.items():
            result[x+y] += w*v
    return result


def axis(m):
    assert m % 4 == 0
    n = {i: F(4*m-16*abs(i), m*m) for i in range(1-m//4, m//4)}
    q = {i: F(1, m) for i in range(-m//2, m//2)}
    w = {i: min(1, 2-F(4*abs(i), 3*m)) for i in range(1-3*m//2, 3*m//2)}
    assert sum(n.values()) == sum(q.values()) == 1
    f = convolution(n, n)
    b = convolution(f, convolution(q, q))
    c = convolution(w, w)
    last = F(3)
    rows = []
    cum_b = cum_f = F(0)
    for r in range(3*m//2+1):
        ub = b[r]+(b[-r] if r else 0)
        uf = f[r]+(f[-r] if r else 0)
        cum_b += ub
        cum_f += uf
        assert cum_b <= cum_f and (r != 0 or cum_b < cum_f)
        z = F(c[r], m)
        assert F(2, 9) <= z <= last and (r != 1 or z < last)
        assert c[-r] == c[r]
        rows.append((float(z), float(ub), float(uf)))
        last = z
    assert cum_b == cum_f == 1
    return rows


def compare(m, coupling):
    # Unit duration, f=1/4. Only sorted triples, including multiplicities.
    rows = axis(m)
    terms = []
    for i, j, l in combinations_with_replacement(range(len(rows)), 3):
        mult = 1 if i == l else 3 if i == j or j == l else 6
        c, b, f = (prod(rows[a][col] for a in (i, j, l)) for col in range(3))
        k, d = response(coupling*sqrt(c))
        terms.append((mult*b*k/(2*c), mult*b*d/c, mult*f*k/(2*c), mult*f*d/c))
    lb, db, lf, df = map(fsum, zip(*terms))
    assert 0 < lf < lb < coupling**2/180
    assert lb > db/5 > 0 and lf > df/5 > 0
    print(m, coupling, *(f'{x:.10g}' for x in (lb, db, lf, df)))


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for y in (.1, .5, 1., 3., 5., 8., 12.):
        k, d = response(y)
        a, b = integral(y)
        assert max(abs(k-a), abs(d-b)) < 2e-9
    print('m, strength, B loss, B redirected, F loss, F redirected')
    for m in (4, 8, 16, 32):
        for strength in (1, 4):
            compare(m, strength)


if __name__ == '__main__':
    main()
