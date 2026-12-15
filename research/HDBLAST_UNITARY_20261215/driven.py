"""Continuum work inequalities for the driven example. Run python3 -I -B driven.py."""
from math import factorial

from mpmath import iv

iv.dps = 600
F = iv.mpf
pi = iv.pi
E = F(1) / 2
Q = E * iv.sqrt(F(2499) / 2500)
d = E - Q
U = 2 * (iv.exp(F(1) / 2000) - 1) / (20 * F('5.1e-7'))
a, b = 2 * Q / (E + Q), 1 / (E + Q)   # linear density before taper
lo, hi = -d * U, F(60)
order = 130


def kernel_bound():
    # Integral of (a+b(1+t))^2 cos^(2j)(pi*t/2) on [0,1].
    def moment(j):
        m = a + b
        poly = m*m + m*b + b*b/3
        total = F(factorial(2*j)) / factorial(j)**2 * poly
        for k in range(1, j+1):
            sign = (-1)**k
            cosine = (2*m*b*(sign-1) + 2*b*b*sign) / (k*pi)**2
            total += F(2 * factorial(2*j)) / factorial(j-k) / factorial(j+k) * cosine
        return total / 4**j

    norm = (a*a + a*b + b*b/3 + moment(4)) / (4*pi)
    derivative = (4*pi*pi*(moment(3)-moment(4)) - a*b) / (4*pi)
    bound = iv.sqrt(2*norm) + a/(2*pi)*iv.ln(1+U/4) + iv.sqrt(derivative/2)
    print('kernel bound', float(bound.b))
    assert bound < F('1.84')
    assert (a + 2*b)/(2*pi) < F('.478')


def moments():
    # Integral w^j cos^2(pi*w/2) on [0,1] for even j.
    m, c = [F(1)/2], F(0)
    for j in range(2, 2*order+1, 2):
        c = -j*(1+(j-1)*c)/pi**2
        m.extend([F(0), (F(1)/(j+1)+c)/2])
        assert m[-1] > 0
    return m


def check(g, r):
    assert 98 < U < 99 and lo > -1 and hi < (1-d)*U and 0 < r < hi/U
    assert hi**(order+1) / (2**(order+1)*factorial(order+1)) < F('1e-26')
    m = moments()
    poly = [(-1)**(j//2)*m[j]/(2**j*factorial(j)) for j in range(order+1)]
    # Rho(x) = (1+b*x)/(2*pi), x = u/U. Multiply by x-r.
    tilts = [-r/(2*pi), (1-b*r)/(2*pi*U), b/(2*pi*U**2)]
    ints = [(hi**j-lo**j)/j for j in range(1, 2*order+4)]
    t = [sum(tilts[k]*ints[j+k] for k in range(3)) for j in range(2*order+1)]
    inner = [sum(poly[k]*t[j+k] for k in range(0, order+1, 2)) for j in range(order+1)]
    bare = U * sum(poly[j]*inner[j] for j in range(0, order+1, 2)) - F('1e-20')
    # Coefficient of (i*w)^j in the dual function B. Parity kills odd sums.
    c = [v/(2**j * factorial(j)) for j, v in enumerate(inner)]
    sq = U * sum((-1)**(abs(j-k)//2)*c[j]*c[k]*m[j+k]
                 for j in range(order+1) for k in range(j % 2, order+1, 2))
    tail = 2*pi/U * (2*pi/(1-(2*pi/hi)**2))**2 * (
        1/(3*hi**3) + b/(U*hi**2) + b**2/(U**2*hi))
    dual = iv.sqrt(2*(U/4)**3/3) * (iv.sqrt(sq) + iv.sqrt(tail) + F('1e-20'))
    rate = g*g*F('1.84')
    loss = (r+d) * F('.478') * 2*pi * rate**2 * 2*(U/4)**3/3
    margin = (1-rate*U/4)**2 * bare - 2*rate*dual - loss
    print('g, target, bare, dual, loss, margin', *(float(x.mid) for x in
          (g, r, bare, dual, loss, margin)))
    assert bare > 0 and rate*U/4 < 1 and margin > F('.00020')


if __name__ == '__main__':
    kernel_bound()
    check(F('.005'), F('.0302'))
    check(F('.015'), F('.0300'))
