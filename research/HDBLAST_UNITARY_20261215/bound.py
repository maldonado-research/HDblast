"""Continuum pole and survival enclosures. Run python3 -I -B bound.py."""
from math import factorial

from mpmath import iv

iv.dps = 80
F = iv.mpf
E = F(1)/2
Q = E*iv.sqrt(F(2499)/2500)
DELTA = E-Q
A = 2*Q/(2*iv.pi*(E+Q))
B = 1/(2*iv.pi*(E+Q))
ORDER = 40


def moments(e):
    """Integrals of rho(z)/(z+e)^k, k=1 and 2, including the taper."""
    # Split the linear numerator as B*(z+e) + (A-B*e).
    # On the tapered panel x=z-1, J and K integrate x^n divided
    # respectively by x+c and (x+c)^2.
    c = 1+e
    J = iv.ln((1+c)/c)
    K = 1/(c*(1+c))
    t1, t2 = F(0), F(0)
    for n in range(ORDER+1):
        assert J > 0 and K > 0
        if n % 2 == 0:
            coeff = ((-1)**(n//2)*(4+2**n)*iv.pi**n/factorial(n)
                     + (3 if n == 0 else 0))/8
            t1 += coeff*J
            t2 += coeff*K
        J, K = 1/F(n+1)-c*J, J-c*K
    # Denominators on the unit-length panel exceed one.
    error = (2*iv.pi)**(ORDER+1)/factorial(ORDER+1)
    assert error < F('1.6e-17')
    p1 = iv.ln(1+1/e)+t1+F([-1, 1])*error
    p2 = 1/(e*(1+e))+t2+F([-1, 1])*error
    return B*F(11)/8+(A-B*e)*p1, B*p1+(A-B*e)*p2


def checked(label, value, lower, upper):
    assert F(lower) < value < F(upper)
    print(f"  {label} in ({lower}, {upper})")


def check(strength, gap, weight, survival, cost):
    g = F(strength)
    assert strength in ('.005', '.015')
    lo, hi = map(F, gap)
    assert 0 < lo < hi < Q
    i1lo, i2lo = moments(lo)
    i1hi, i2hi = moments(hi)
    assert g*g*i1lo > DELTA+lo
    assert g*g*i1hi < DELTA+hi
    assert i2lo > i2hi > 0
    # Decreasing integrals on the whole bracket.
    z = 1/(1+g*g*F([i2hi.a, i2lo.b]))
    work = 2*(DELTA+F([lo.a, hi.b]))*z**2
    print(f"g={strength}, gap in ({gap[0]}, {gap[1]})")
    checked("bound-state weight", z, *weight)
    checked("limiting parent probability", z**2, *survival)
    checked("limiting switch-off work", work, *cost)
    if g > F('.01'):
        assert z > F('.5')
        checked("all-time lower bound (2Z-1)^2", (2*z-1)**2,
                '.5692741818', '.5692741820')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    # Upper band edge. Bound cos^4(pi(z-1)/2) by (pi(2-z)/2)^4.
    assert A+2*B < F('.478')
    assert F('.015')**2*F('.478')*(1+iv.pi**4/64) < F('.001') < 2-DELTA
    check('.005', ('6.52750895775e-11', '6.52750895776e-11'),
          ('1.640679117e-5', '1.640679118e-5'),
          ('2.691827966e-10', '2.691827967e-10'),
          ('5.38419791e-14', '5.38419793e-14'))
    check('.015', ('.000256346473587', '.000256346473589'),
          ('.87725130280', '.87725130282'),
          ('.7695698482', '.7695698484'),
          ('.000548482397', '.000548482398'))
