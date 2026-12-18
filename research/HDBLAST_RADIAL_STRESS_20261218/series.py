"""Exact cubic Taylor check for a radial massless scalar in four spatial dimensions.

Run with Python 3. No data files or third-party dependencies. See series.md.
"""
from fractions import Fraction as F
from math import sqrt


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


# Spatial Laurent polynomials are dictionaries from powers of r to coefficients.
def add(*terms):
    result = {}
    for poly in terms:
        for exponent, value in poly.items():
            result[exponent] = result.get(exponent, 0) + value
    return {j: v for j, v in result.items() if v}


def scale(poly, factor, shift=0):
    return {j+shift: factor*v for j, v in poly.items() if factor*v}


def derivative(poly):
    return {j-1: j*v for j, v in poly.items() if j}


def product(p, q):
    return add(*(scale(p, v, j) for j, v in q.items()))


def integral(poly, weight):
    """Integrate r**weight times poly from r=1 to r=2."""
    total = F(0)
    for j, v in poly.items():
        n = j+weight+1
        require(n > 0, 'nonnegative power after radial weighting')
        total += v*F(2**n-1, n)
    return total


def fields(k, c):
    """Compute ordinary Taylor coefficients through degree three in conformal time."""
    f = {0: F(1)}
    for _ in range(k):
        f = product(f, {0: -2, 1: 3, 2: -1})  # (r-1)(2-r)
    u, w = [scale(f, -1)], [f]
    for n in range(3):
        # The degree-j coefficient of H=c/(1+c eta) is c*(-c)**j.
        hu = add(*(scale(u[n-j], c*(-c)**j) for j in range(n+1)))
        rhs = add(derivative(w[n]), scale(w[n], 3, -1), scale(hu, -3))
        u.append(scale(rhs, F(1, n+1)))
        w.append(scale(derivative(u[n]), F(1, n+1)))
    return u, w


def moment(p, q, weight, n):
    return sum(integral(product(p[j], q[n-j]), weight) for j in range(n+1))


def coefficient(a, b, n):
    """Degree-n coefficient of the product of two time series."""
    return sum(a[j]*b[n-j] for j in range(n+1) if j < len(a) and n-j < len(b))


def verify(k, c):
    require(k >= 10 and c in (0, 1), 'profile and expansion parameters')
    u, w = fields(k, c)
    a2 = [1, 2*c, c*c]
    ac = [c, c*c]
    uu = [moment(u, u, 3, n) for n in range(4)]
    ww = [moment(w, w, 3, n) for n in range(4)]
    uw = [moment(u, w, 3, n) for n in range(4)]
    energy = [(coefficient(a2, uu, n)+coefficient(a2, ww, n))/2 for n in range(4)]
    radial = [-coefficient(a2, uw, n) for n in range(4)]

    # Compare both derivatives with the independently integrated balance laws.
    difference = [moment(u, u, 2, n)-moment(w, w, 2, n) for n in range(3)]
    for n in range(3):
        e_rate = coefficient(ac, ww, n) - 2*coefficient(ac, uu, n)
        p_rate = coefficient(ac, uw, n) + F(3, 2)*coefficient(a2, difference, n)
        require((n+1)*energy[n+1] == e_rate, 'energy rate')
        require((n+1)*radial[n+1] == p_rate, 'signed radial momentum rate')

    # Form P/E by series division, without using the rate identities.
    e0 = energy[0]
    require(e0 > 0 and e0 == radial[0] == ww[0], 'initial outward pulse')
    ratio = []
    for n in range(4):
        ratio.append((radial[n]-sum(energy[j]*ratio[n-j] for j in range(1, n+1)))/e0)
    f2 = product(w[0], w[0])
    m1, m2, m3 = (integral(f2, 3-j)/e0 for j in (1, 2, 3))
    A = c*c+2*c*m1+m2
    B = c**3+c*c*m1+c*m2+m3
    require(ratio == [1, 0, -F(9, 2)*A, F(9, 2)*B], 'cubic ratio')
    require(A > 0, 'positive angle slope')
    if k==10 and c in (0,1):
        require(e0==F(1,1661698668784), 'initial energy')
        require(9*A==(F(258,65) if c==0 else F(1619,65)), 'tabulated slope')
        require(ratio[3]==(F(86,65) if c==0 else F(1403,130)), 'tabulated cubic')
    print(f'k={k} c={c} E0={e0}')
    for name, values in [('E/E0', [x/e0 for x in energy]),
                         ('P/E0', [x/e0 for x in radial]), ('P/E', ratio)]:
        print(name, *(str(x) for x in values))
    print('A', A, 'B', B, 'angle slope squared', 9*A)
    print('Approximate linear and quadratic angle coefficients',
          3*sqrt(A), -3*B/(2*sqrt(A)))


if __name__ == '__main__':
    for c in (0, 1):
        verify(10, c)
