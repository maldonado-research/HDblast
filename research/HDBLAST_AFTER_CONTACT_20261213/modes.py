"""Rational bounds on the low mode and comparisons in modes.md and continuum.md."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit('Enable assertions.')


def expo(x):
    term = sum(x**i/factorial(i) for i in range(32))
    return term, term + 2*x**32/factorial(32)


def check():
    mu, M = F('.28611'), F('.28612')
    c, q = F('5.65e-9'), F('.303')
    al, ah = [q*q/(6*p**2) for p in (F('3.142'),F('3.141'))]
    lo, hi = F('1.94'), F('1.95')
    assert expo(lo)[1] < 2/M and 2/mu < expo(hi)[0]
    assert al*(lo-F(5,6)) > F('.0016')
    tail = 5*ah*M*M/4
    assert tail < F('.001')
    assert ah*(hi-F(5,6)) + tail/10**12 + ah*c*c/(6*mu*mu) < F('.0019')
    assert c*c/(4*mu*mu-c*c) < F('1.1e-16')
    # For K >= 2 K*, use the root and residue bounds from electric.py.
    upper = F('1.32992277e280')
    sig2 = (4*upper**2+3)*F(4,3)
    assert 2*F('2.84e-549')*sig2 < 6*10**12
    print("Checked low-mode dispersion, preparation and high-frequency moment estimates.")


if __name__ == '__main__':
    check()
