"""Independent exact checks of angular and expansion inequalities.

This replay uses the standard library, rational numbers, exact polynomial
quadrature, and integer powers to avoid floating-point threshold comparisons.
"""
from csv import DictReader
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
from sys import argv

MU, BETA, G = F(1, 100), F(1477, 1000), F(51, 10**8)
N, F_DARK = 160, F(157, 160)
SPREADS = [F(1, 10**i) for i in (1, 2, 3, 4, 5, 6, 8, 10, 12)]
BUDGETS = [F(0), F(1, 10), F(1), F(4), F(16)]


def angle():
    # Truncate arcsin(s)/s AFTER s^8, using nonnegative higher terms.
    # Bernstein coefficient of s^i at position k is C(k,i)/C(8,i).
    bernstein = []
    for k in range(9):
        scaled = sum(F(comb(k, i), comb(8, i))*F(comb(i, i//2), 2**i*(i+1))
                     for i in range(0, k+1, 2))
        bernstein.append(F(8, 5)*scaled-1-F(k, 8))
    assert min(bernstein) == F(1, 350)
    print("Smallest Bernstein coefficient", min(bernstein))


def boole(poly, lo, hi):
    """Integral exact up to degree 5 via the five-point closed rule."""
    step = F(hi-lo, 4)
    return 2*step*sum(w*poly(lo+i*step)
                      for i, w in enumerate((7, 32, 12, 32, 7)))/45


@lru_cache(maxsize=None)
def integrals(a):
    # Integrate in a, with the endpoints 10 (Hubble bound) and 16
    # (early-shell cutoff) inserted before applying polynomial quadrature.
    knots = sorted({1, min(10, a), min(16, a), a})
    all_mom = early_mom = early_mass = F(0)

    def rate(x, z):
        return 15*x*x*(z*z-1)

    for lo, hi in zip(knots[:-1], knots[1:]):
        factor = F(1) if hi <= 10 else F(20, 58)
        all_mom += factor*boole(lambda x: rate(x, x), lo, hi)
        early_mom += factor*boole(lambda x: rate(x, min(x, 16)), lo, hi)
        early_mass += factor*boole(lambda x: 2*x, lo, hi)
    capacity = boole(lambda x: 2*x*x/(N*BETA), 1, a)
    return all_mom, early_mom, early_mass, capacity


def energy_excludes(lower, a):
    # Normalize the dark energy bound by U. Compare the minimum Fermi
    # radius with the radius needed to meet energy 4a. Cube after squaring.
    if lower <= 0:
        return False
    radius_squared = F(16, 9)*((4*a/lower)**2-(MU*a)**2)
    radius_cubed = 3*BETA*lower/(16*F_DARK)
    return radius_cubed**2 >= radius_squared**3


def tests(delta, budget, a):
    assert a >= 1 and 0 < delta <= F(1, 10) and 0 <= budget <= 16
    k = 1+budget/5
    whole, early, mass, volume = integrals(a)
    drift = F(1, 50)+F(33, 4)*delta/(1-delta/2)
    total = 775-volume*drift-F(103, 20000)*k*delta*whole
    ok = [energy_excludes(total, a)]
    if delta <= F(1, 10**4) and a >= 16:
        ok.append(energy_excludes(576-F(49, 10000)*k*delta*early, a))
        ok.append(energy_excludes(576-5013*k*delta*mass, a))
        decrement = 576*24-400*20
        assert decrement == 5824
        ok.append((2005200*k*delta*a)**2*a <= decrement**2)
    return ok


def endpoint(delta, budget):
    # All loss integrals are nondecreasing. For fixed U the required
    # scaled energy D/a is nonincreasing in a. Check the switch at 16.
    if delta <= F(1, 10**4):
        assert tests(delta, budget, 16)[0]
    lo, hi = 1, 2
    assert any(tests(delta, budget, lo))
    while any(tests(delta, budget, hi)):
        lo, hi = hi, hi*2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if any(tests(delta, budget, mid)):
            lo = mid
        else:
            hi = mid
    return lo


def grid():
    return {(d, b): endpoint(d, b) for d in SPREADS for b in BUDGETS}


def field():
    # A second field calculation using a fifth-order exponential lower
    # bound, 1/20 steps in a^(3/2), and rounding upward to multiples of 2^-26.
    u, delta = F(99979, 10**5), F(1, 10**4)
    beta_hi = F(739, 500)
    assert u*u < 1-4*MU**2
    for spread, rho, coeff in ((F(1, 10), F(62, 100), F(103, 20000)),
                               (delta, F(59, 100), F(49, 10000))):
        ratio = (2+spread)/(2-spread)
        for b in (53, 54):
            grid = [F(2*j+1-b, 2*(b-1)) for j in range(b)]
            m2 = sum(x*x for x in grid)/b
            m4 = sum(x**4 for x in grid)/b
            assert 5*m4 < 9*m2*m2 and 4*m2*ratio < rho**2
        assert rho*MU*MU/(100*N*BETA*G) < coeff
    assert 2*F_DARK*(399-4) > 775
    y10 = 399+boole(lambda a: 399-(a**3-1)/(3*BETA), 1, 10)
    assert y10 > 58**2

    # Incoming shell at y <= 16. Maximize integral of 3*a^2/y da.
    ratio_minus_one = 2*delta/(2-delta)
    drift = F(1, 50)+(6+F(9, 4))*ratio_minus_one
    multiplier = F(21, 5)
    rho = F(59, 100)
    crossing = boole(lambda a: 3*a*a, 1, 16)/16
    assert crossing == 256-F(1, 16)
    incoming = (3+drift+multiplier*rho*MU**2*delta*256/(u*G*20))/N
    assert incoming < F(1, 40)

    # p(z)=(Taylor_m(exp(z))-1)/z. Nonnegative coefficients of
    # p^2-p' imply p/(1+zp) is decreasing. Check both orders directly.
    for order in (6, 5):
        poly = [F(1, factorial(j+1)) for j in range(order)]
        diff = [F(0)]*(2*order-1)
        for i, x in enumerate(poly):
            for j, y in enumerate(poly):
                diff[i+j] += x*y
            if i > 0:
                diff[i-1] -= i*x
        assert min(diff) >= 0

    def upper_step(j, t):
        # Use u squared in place of the exact kappa squared.
        z = beta_hi*j/(20*u*u*t)
        p = sum(z**i/factorial(i+1) for i in range(5))
        # Lower Taylor bound on exp(rate/20) includes a quadratic term.
        step = 2*u*F(19, 20)*p/(60*(1+z*p)*20)
        surviving = j/(1+step+step*step/2)
        return F(-((-surviving*2**26)//1), 2**26)

    j = F(400)
    for i in range(1260):
        j = upper_step(j, 1+F(i, 20))
    assert j < 105
    volume = integrals(16)[-1]
    assert 2*F_DARK*(399-105)-volume*drift > 576
    rate = volume*3*rho*MU/(2*G)
    assert rate < 200520 and rate/40 < 5013
    assert 20**2 > 576*MU*16
    assert MU*2005200**2 == 200520**2
    print('Incoming ceiling, independent field ceiling, mass coefficient',
          float(incoming), float(j), float(rate))


def compare(path):
    names = ('all', 'momentum', 'mass', 'feedback')
    expected = grid()
    verified = set()
    with path.open(newline='') as stream:
        for row in DictReader(stream):
            key = delta, budget = F(row['spread']), F(row['cap'])
            assert key in expected and key not in verified
            a = int(row['excluded_through'])
            assert expected[key] == a and not any(tests(delta, budget, a+1))
            assert tests(delta, budget, a)[names.index(row['test'])]
            verified.add(key)
    assert verified == set(expected) and len(verified) == 45
    print('Verified thresholds and successors', len(verified))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    angle()
    field()
    compare(Path(argv[1]) if len(argv) > 1 else Path(__file__).with_name('limits.csv'))
