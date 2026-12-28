"""Exact checks for the finite, vacuum-subtracted oscillator feedback. No dependencies."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Enable assertions")


def mode(n, w, x, y):
    """Real and imaginary parts of z. All derivatives here use conformal time."""
    V = w*w-n*n
    d = 1-x*x-y*y
    assert n > 0 and w >= n and d > 0
    dx = -2*n*y - V*(1+x)*y/n
    dy = 2*n*x + V*((1+x)**2-y*y)/(2*n)
    dd = -2*(x*dx+y*dy)
    assert dd == -V*y*d/n
    Q = ((1+x)**2+y*y)/(2*n*d)
    P = n*((1-x)**2+y*y)/(2*d)
    C = -y/d
    assert Q*P-C*C == F(1,4)
    Qp = (((1+x)*dx+y*dy)/n-Q*dd)/d
    Pp = (n*((x-1)*dx+y*dy)-P*dd)/d
    Cp = (-dy-C*dd)/d
    assert Qp == 2*C and Pp == -2*w*w*C and Cp == P-w*w*Q
    E = (P+w*w*Q-w)/2
    N = ((V/(w+n)+(w+n)*x)**2+((w+n)*y)**2)/(4*w*n*d)
    assert E == w*N >= 0
    delta = Q-1/(2*w)
    assert n*n*delta == n/2*(2*(x+x*x+y*y)/d+V/(w*(w+n)))
    assert (w*delta-N)**2 <= N*(N+1)
    return E, delta, Q, Qp, Pp


def check_exchange(n, w, x, y, k):
    E, delta, Q, Qp, Pp = mode(n, w, x, y)
    R, Z, xi = F(5,2), F(1,20), F(3,7)
    V = w*w-n*n
    # At phi=(1,1) and threshold scale 1 the bracket is unity.
    g2 = V/R**2
    phi = (F(1), F(1))
    v = (F(7,5), F(-1,10))
    grad = [6*g2*f for f in phi]
    dotF = sum(a*b for a,b in zip(grad,v))
    dotV = 2*k*V+R**2*dotF
    dotw = dotV/(2*w)
    dotE = ((Pp+w*w*Qp)/R+dotV*Q-dotw)/2
    assert 2*dotE == delta*dotV
    rho = xi*n*n*E/R**4
    p = xi*n*n*(E-V*delta)/(3*R**4)
    drho = xi*n*n*(dotE-4*k*E)/R**4
    acceleration = [-xi*n*n*delta*a/(4*Z*R**2) for a in grad]
    assert acceleration[0]*phi[1] == acceleration[1]*phi[0]
    trace_work = 2*Z*sum(a*b for a,b in zip(acceleration,v))
    assert trace_work+drho+3*k*(rho+p) == 0


def pressure_example(sign):
    n, w = F(3), F(4)
    a, b = F(401,399), sign*F(40,399)
    assert a*a-b*b == 1
    z = ((w+n)*b-(w-n)*a)/((w+n)*a-(w-n)*b)
    E, delta, *_ = mode(n,w,z,F(0))
    ratio = (E-(w*w-n*n)*delta)/(3*E)
    assert E == w*b*b
    assert ratio == (9-sign*7*F(401,40))/48
    return E, ratio


count = 0
for n, shift, i, j, k in product(range(1,5), [0, F(1,7), 1, 8],
                                  range(-4,5), range(-4,5), [F(1,3), F(0)]):
    x,y = F(i,5), F(j,5)
    if x*x+y*y < 1:
        check_exchange(F(n), F(n)+shift, x, y, k)
        count += 1
a, low = pressure_example(1)
b, high = pressure_example(-1)
assert a == b and low < -1 and high > 1
print(count, 'rational mode, covariance, torque and energy-exchange checks passed')
print('Equal energy, different subtracted pressure ratios', low, high)
