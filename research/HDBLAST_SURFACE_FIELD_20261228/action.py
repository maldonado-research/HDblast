"""Rational checks for the common-trace wall in action.md. Python standard library."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def wedge(x, y):
    return sum(x[i]*y[i+1]-x[i+1]*y[i] for i in range(0, len(x), 2))


def check_state(R, k, Z, mu2, x, v, S):
    """Two harmonics, two real copies each. Quantities use both faces except m, J, P and q."""
    g = [F(n, R**2) for n in (63, 63, 35, 35)]
    dx = [a*b for a, b in zip(g, x)]
    D, M, V = dot(x, dx), mu2*dot(x, x), dot(v, v)
    rho = Z*(V+D+M)
    p = Z*(V-D/3-M)
    assert rho >= abs(p)
    n = [u-s for u, s in zip(v, S)]
    B = [2*u-s for u, s in zip(v, S)]
    J = -dot(v, n)
    P = (V+dot(n, n)-D)/2
    assert 4*J == dot(S, S)-dot(B, B)
    assert 4*P == dot(S, S)+dot(B, B)-2*D
    acc = [-f/Z-3*k*u-(mu2+b)*a for f, u, b, a in zip(n, v, g, x)]
    drho = 2*Z*(dot(v, acc)+dot(v, dx)-k*D+mu2*dot(v, x))
    assert drho+3*k*(rho+p) == 2*J
    q = Z*R**3*wedge(x, v)
    dq = Z*R**3*wedge(x, acc)+3*k*q
    assert dq == -R**3*wedge(x, n)
    gap = rho**2-4*(mu2+min(g))*q**2/R**6
    assert gap >= 0
    sigma = F(9, 8)+rho
    m = R**4*(k**2-sigma**2+1+1/R**2)
    dm = -4*R**4*(sigma*J+k*P)
    dk = 1/R**2-2*m/R**4-3*sigma*(rho+p)-2*P
    assert 2*k*dk == 2*sigma*drho+2*k/R**2+(dm-4*k*m)/R**4
    return gap, rho, p


def check_frequency(Z, omega2, w):
    # r = (i*w - a)/(i*w + a) using exact real and imaginary components.
    a, da = Z*(omega2-w*w), -2*Z*w
    d = w*w+a*a
    dd = 2*(w+a*da)
    x, y = (w*w-a*a)/d, 2*a*w/d
    dx, dy = (2*(w-a*da)-x*dd)/d, (2*(a+w*da)-y*dd)/d
    assert x*x+y*y == 1
    delay = y*dx-x*dy
    assert delay == 2*Z*(omega2+w*w)/d > 0
    # Unit sinusoidal input. Recover the cosine and sine components of velocity.
    v2 = ((1+x)**2+y*y)/4
    mean_rho = Z*v2*(1+omega2/(w*w))/2
    assert delay == 4*mean_rho


# Polynomials, constant coefficient first. Synthetic moving data give exact windows.
def mul(*args):
    a = [F(1)]
    for b in args:
        c = [F(0)]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        a = c
    return a


def deriv(p):
    return [j*x for j, x in enumerate(p) if j]


def window(lo, hi, w, R, x, eigen, Z, mass2):
    def value(p, t):
        return sum(y*t**j for j, y in enumerate(p))

    def integral(*args):
        return sum(y*(hi**j-lo**j)/j for j, y in enumerate(mul(*args), 1))

    v = deriv(x)
    r3 = mul(R, R, R)
    # Integrate the prescribed forcing from the pointwise equation.
    a = integral(w, r3, deriv(v))+3*integral(w, R, R, deriv(R), v)
    b = eigen*integral(w, R, x)
    c = integral(w, r3, x)
    lhs = Z*(a+b+mass2*c)
    edge = mul(w, r3, v)
    row = value(edge, hi)-value(edge, lo)-integral(deriv(w), r3, v)+b
    assert Z*row+Z*mass2*c == lhs
    return row, c, lhs


def check_windows():
    R = [F(2), F(2, 3), F(1, 7)]
    x = [F(0), F(0), F(0), F(1), F(-3, 8)]
    w = [F(1), F(-2, 5), F(1, 9)]
    Z, mass2 = F(7, 12), F(11, 4)
    a, b, f = window(F(0), F(1, 2), w, R, x, 35, Z, mass2)
    c, d, g = window(F(1, 2), F(1), w, R, x, 35, Z, mass2)
    det = a*d-b*c
    assert det
    fit, second = (d*f-b*g)/det, (a*g-c*f)/det
    assert fit == Z and second == Z*mass2
    e, h, s = window(F(0), F(1), w, R, x, 63, Z, mass2)
    assert fit*e+second*h == s


rng = Random(17088132)
def vector():
    return [F(rng.randint(-7, 7), rng.randint(1, 8)) for _ in range(4)]


states = 0
for Z, R, mu2, k in product(map(F, ['0.01', '0.5', '3']), map(F, ['2', '3.75', '5']),
                           map(F, ['0', '1.5', '14']), map(F, ['0.3', '1.1'])):
    for _ in range(8):
        check_state(R, k, Z, mu2, vector(), vector(), vector())
        states += 1
    # S=s*t at an initially empty receiver. Check the leading coefficients
    # independently from flux and stress, using v=(s/2Z)*t^2.
    s = vector()
    v2 = [a/(2*Z) for a in s]
    L = Z*dot(v2, v2)
    K = dot(s, s)/3
    assert 4*L == 2*dot(s, v2)
    assert 3*K == 4*Z*L > 0
    for w in map(F, ['0.05', '1', '4', '100']):
        check_frequency(Z, mu2+35/R**2, w)

gap, rho, p = check_state(F(1), F(1, 3), F(1, 2), F(1),
                          [0, 0, 1, 0], [0, 0, 0, 6], [0]*4)
assert gap == 0 and p*108 == 35*rho
check_windows()
print('Energy, normal stress, charge and gravity identities at', states, 'rational states')
print('Sharp charge example, launch coefficients, phase delay and moving windows passed')
