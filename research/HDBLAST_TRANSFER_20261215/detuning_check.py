"""Proof inequalities and numerical cross-checks for detuning.md.

Run python3 -I -B detuning_check.py. By default the previous study is a
sibling directory. An explicit previous-study directory is also accepted.
Fractions decide the interval tests. Floating point is used only for
reporting and for the separately labeled finite-state and quadrature tests.
"""
from cmath import exp
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, factorial, fsum, pi, sin
from pathlib import Path
from runpy import run_path
import sys


FILL = Q(1, 4)
ETA = Q(1, 2500)
ORDER = 24
DLO, DHI = Q("6.28318"), Q("6.28319")
PREVIOUS = "HDBLAST_WINDOW_20261215"


def constants():
    # Machin's identity with alternating partial sums.
    def atan_interval(n):
        lo = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(8))
        return lo, lo + Q(1, 17*n**17)
    a, b = atan_interval(5), atan_interval(239)
    assert DLO < 32*a[0]-8*b[1] < 32*a[1]-8*b[0] < DHI < Q(44, 7)
    # Four states, all |epsilon| <= .9.
    e = Q(9, 10)
    assert 1/DHI - e**2/6 > e/DLO**2
    # gapped dispersion and edge multiplier
    M = 10**7
    assert 2*M-DHI > M
    assert 3*DHI**2*Q(7, 2)**2 < 1453 < 2*M-1
    assert Q(1453, 2*M-1) < ETA/4 and 1/(1-ETA/4) < 2
    assert Q(27, 8) < DLO


def coefficient(j):
    """Coefficient of x^(2j) in K from the trigonometric expression."""
    n = 2*j+6
    return Q((-1)**(j+3)*(-n*(n-1)+n*(9+2**(n-1))-8-3*2**n), factorial(n))


def independent_coefficient(j):
    """Integrate the cosine series of the ordered six-variable formula.

    First integrate the two times in [0,r], the time in [0,v] and
    the time in [v,1]. Then integrate in r and v with 0 < r < v < 1.
    """
    n = 2*j
    # Sum the two identical [0,r] factors by their total Taylor degree.
    # Coefficient of z^p in ((exp(z)-1)/z)^2.
    total = Q(0)
    for p in range(n+1):
        first = Q(2**(p+2)-2, factorial(p+2)*(p+3))
        for k in range(n-p+1):
            last = n-p-k
            pair = Q((-1)**(k+last), factorial(k+1)*factorial(last+1))
            integ = Q(1, p+k+5) - Q(1, p+k+last+6)
            total += first*pair*integ
    return -2*(-1)**j*total


def interval(lo, hi, derivative=False):
    """Bernstein bounds in z=x² plus an integral Taylor error."""
    assert 0 <= lo < hi
    d = int(derivative)
    n = ORDER-d
    coeffs = [coefficient(j+d)*((j+1) if d else 1) for j in range(n+1)]
    # Substitute z=lo²+(hi²-lo²)u.
    powers = [sum(coeffs[j]*comb(j, i)*lo**(2*(j-i))*(hi**2-lo**2)**i
                  for j in range(i, n+1)) for i in range(n+1)]
    controls = [sum(powers[i]*Q(comb(j, i), comb(n, i)) for i in range(j+1))
                for j in range(n+1)]
    lower, upper = min(controls), max(controls)
    if d:
        values = [2*x*y for x in (lo, hi) for y in (lower, upper)]
        lower, upper = min(values), max(values)
    power = 2*ORDER+2-d
    err = Q(2**d, 45*factorial(power))*(2*hi)**power
    return lower-err, upper+err


def shape():
    assert coefficient(0) == -Q(1, 45)
    for j in range(ORDER+1):
        assert coefficient(j) == independent_coefficient(j)
    assert DHI*Q(".35") < Q("2.2")
    assert DLO*Q(".40") > Q("2.5")
    assert DLO*Q(".35") > Q("2.19") and DHI*Q(".40") < Q("2.52")
    assert interval(Q(0), Q("2.2"))[1] < -Q(".00117")
    assert interval(Q("2.5"), Q(44, 7))[0] > Q(".0006377")
    assert interval(Q("2.19"), Q("2.52"), True)[0] > Q(".008")
    left, right = Q(".366"), Q(".368")
    assert interval(DLO*left, DHI*left)[1] < -Q(".0000615")
    assert interval(DLO*right, DHI*right)[0] > Q(".0000743")
    print("Exact checks passed for 25 Taylor coefficients, signs and slope")


def budgets(script):
    digest = sha256(script.read_bytes()).hexdigest()
    assert digest == 'bbec94d72554211480049ccf85a12a4844cb1462ab66230a9518cb30b02daad0'
    previous = run_path(str(script))
    previous['check_constants']()
    graph = previous['graphs']
    phase = FILL*2*ETA/15
    assert phase == Q(1, 75000) and 12*phase == Q(".00016")
    for case, g, root, scale, cap, final in (
            ('B', Q(1, 20000), 2140, 1228, Q(".00006353"), Q(".000083")),
            ('F', Q(1, 500000), 252, 10000, Q(".00002203"), Q(".000124"))):
        # Overpay by a factor two on the high-order root as well as edges.
        r = (2*scale*g)**2
        assert 0 < r < 1
        lo = sum(graph(n,case)*g**(2*n-6) for n in range(4,61))
        hi = Q(8*root,scale)*r**61/((1-r)*g**6)
        slope = sum((2*n+6)*graph(n,case)*g**(2*n-6) for n in range(4,61))
        slope += hi*(128+2*r/(1-r))
        assert lo+hi < cap and hi < Q("1e-83") and slope < Q(".001")
        # The errors scale at most as t (phases) and t² (higher orders).
        err = lambda t: phase*t + cap*t*t
        assert -FILL*Q(".00117")+err(1) < -Q(".00020")
        assert FILL*Q(".0006377")-err(1) > Q(".000075")
        assert -FILL*Q(".0000615")+err(Q(".366")) < 0
        assert FILL*Q(".0000743")-err(Q(".368")) > 0
        assert FILL*DLO*Q(".008")-12*phase-Q(".001") > Q(".011")
        assert FILL/DHI**4-err(1) > final
        print(case, 'low, high, derivative bounds', float(lo), float(hi),
              float(slope), 'T=1 gain floor', float(FILL/DHI**4-err(1)))


def evolve(eps, delta, coupling):
    # Direct constant 4x4 propagation in 32 short steps.
    x = (1, 0, 0, 0)
    for _ in range(32):
        v = x
        for k in range(1, 30):
            a, b, c, d = v
            hx = eps*b, eps*(a+c)+delta*b, eps*b+2*delta*c+coupling*d, coupling*c+2*delta*d
            v = tuple(-1j*z/(32*k) for z in hx)
            x = tuple(a+b for a, b in zip(x, v))
    assert abs(sum(abs(z)**2 for z in x)-1) < 2e-13
    a, b, c, d = x
    count = abs(b)**2+2*(abs(c)**2+abs(d)**2)
    interaction = 2*(eps*b.conjugate()*(a+c)+coupling*c.conjugate()*d).real
    assert abs(delta*count+interaction) < 2e-13
    return count


def simpson(f, n=512):
    def item(k):
        return f(k/n)*(1 if k in (0, n) else 2 if k % 2 == 0 else 4)
    return fsum(item(k) for k in range(n+1))/(3*n)


def integral(delta, y):
    def h(t):
        return exp(1j*delta*t)
    def F(t):
        return (h(t)-1)/(1j*delta) if delta else t
    def outer(s):
        q = (h(s)*(2*F(s)-F(1))).conjugate()
        def inner(x):
            u = x*s
            return -4*s*(q*h(u)*F(u)).real*sin(y*(s-u)/2)**2
        return simpson(inner)
    return simpson(outer)


def numerical():
    D = 2*pi
    for y in (.1, 1., 27/8, pi, D):
        expected = (1/D**2 if y == D else
                    sum((2*sin(y/2)/((D+v)*(2*D+v)))**2 for v in (y, -y)))
        actual = integral(D,y)
        assert abs(actual-expected) < 3e-11
        assert .5 <= D**4*expected/y**2 <= 1+1e-12
        print('fourth order', y, expected, actual)
    assert integral(0,1) < 0
    for eps in (.03125, .125, .25, .5, .9):
        base = evolve(eps,D,0)
        freq = (D**2+2*eps**2)**.5
        assert abs(base-4*eps**2*sin(freq/2)**2/freq**2) < 3e-14
        change = evolve(eps,D,D)-base
        lower = eps**4*((1/D-eps**2/6)**2-eps**2/D**4)
        assert change > lower > 0
        print('ladder', eps, 'gain', change, 'lower bound', lower)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    if len(sys.argv)>2:
        raise SystemExit('Usage: detuning_check.py [previous_study_directory]')
    previous_dir = Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parents[1]/PREVIOUS
    constants()
    shape()
    budgets(previous_dir/'redistribution.py')
    numerical()
    print('Checks passed')
