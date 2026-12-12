"""Exact comparisons for the cap concentration problem. Python standard library."""
from fractions import Fraction as F
from math import prod
import json

BAND = range(1001, 1050)  # n = ell + 1


def atan_bounds(q):
    terms = [F((-1)**i, q**(2*i+1)*(2*i+1)) for i in range(20)]
    return sum(terms), sum(terms[:-1])


x, y = atan_bounds(5)
z, w = atan_bounds(239)
PI_LO, PI_HI = 16*x-4*w, 16*y-4*z  # Machin's identity


def b(n, j, a):
    """Weight without the common inverse pi."""
    return (2 * (n*n - 1) * n*n * prod(n*n - k*k for k in range(1, j+1))
            * a**(2*j+5) / prod(range(1, 2*j+2, 2))**2)


def envelope(n, a, upper):
    """Entry i multiplies x^(3+2i)."""
    p = [F(0)] * 10
    term = F(1)
    for k in range(7 if upper else 8):
        r = a*a * (F(1, 2) + F(k, 12))
        p[k] += term
        p[k+1] -= term*r
        if (term > 0) == upper:
            p[k+2] += term*r*r/2
        term *= -a*a*(n*n - (k+3)**2)/(2*(k+1)*(7+2*k))
    assert sum(min(c, 0) for c in p[1:]) > -p[0]
    return p


def green(p):
    v = [F(0)]*(len(p)+1)
    for k, c in enumerate(p):
        r = c / ((5+2*k)*(4+2*k)-6)
        v[0] += r
        v[k+1] -= r
    return v


def dot(p, q):
    return sum(c*d/(7+2*i+2*j) for i, c in enumerate(p) for j, d in enumerate(q))


def enclose(a):
    assert 0 < a <= F("0.00146") and (1049*a)**2 < 14
    # Ratios of successive elementary odd upper bounds decrease with j.
    def rough(j):
        return sum(b(n, j, a) for n in BAND) / (PI_LO*(2*j+3)**2*(2*j+5))

    other_j = rough(3)
    even = rough(2)*(1049*a)**2/(PI_LO**2+6)
    lo = [envelope(n, a, False) for n in BAND]
    hi = [envelope(n, a, True) for n in BAND]
    coeffs = [b(n, 2, a) for n in BAND]
    upper = sum(c*dot(green(p), p) for c, p in zip(coeffs, hi))/PI_LO
    source = [sum(c*t for c, t in zip(coeffs, row)) for row in zip(*lo)]
    v = green(source)
    lower = sum(c*dot(v, p)**2 for c, p in zip(coeffs, lo)) / (
        PI_HI*(dot(v, source) + 2*a*a*dot(v, v)))
    assert 0 < max(even, other_j) < lower < upper < F("0.000009452")

    def display(t, up=True):
        scale = 10**14
        units = t*scale
        k = -((-units)//1) if up else units//1
        return f"{k//scale}.{k%scale:014d}"

    return dict(radius=str(a), lower=display(lower, False), upper=display(upper),
                even_upper=display(even), higher_j_upper=display(other_j))


if __name__ == "__main__":
    print(json.dumps([enclose(F(a)) for a in ("0.001", "0.00146")], indent=2))
