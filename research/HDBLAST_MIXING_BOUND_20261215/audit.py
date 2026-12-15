"""Independent checks for the scale factors in limits.csv.

Run with Python 3.10+ and the standard library only. This script does not
import the proof code. It uses rational arithmetic for the tabulated tests,
a pair sum for the mixing rate, and a separate numerical integral for the
loss envelope. The numerical checks are not interval certificates.

A useful interpolation inequality follows by writing w=p²/(p²+μ²).
In Var(h)·(p²+μ²)/μ⁴, each weighted squared energy difference becomes

  (r_i²−r_j²)² / [sqrt(w+(1−w)r_i²)+sqrt(w+(1−w)r_j²)]².

It is convex in w. The bracket is positive concave and x -> x^(-2)
is decreasing convex. At the endpoints the summed variances are Var(r)
and Var(r²)/4. The two grid identities in the study therefore imply

  sigma <= rho Δ μ²/(2 sqrt(p²+μ²)),

including the transition from relativistic to nonrelativistic shells.
This interpolation is used only for a comparison with the tabulated tests.
"""
import argparse
import csv
from fractions import Fraction
from functools import cache
from math import cos, exp, expm1, fsum, hypot, isclose, log, pi, sqrt
from pathlib import Path

MU, G, RHO, N = .01, 5.1e-7, .59, 160
KAPPA, BETA = sqrt(1 - 4*MU**2), 1.477
POWERS = (1, 2, 3, 4, 5, 6, 8, 10, 12)


def pairs(b, spread, w):
    """Compute 2 sigma sqrt(p²+μ²)/(Δ μ²), avoiding subtraction at small Δ."""
    xs = [j/(b-1)-.5 for j in range(b)]
    r = [1 + spread*x for x in xs]
    e = [sqrt(w+(1-w)*t*t) for t in r]
    return 2*sqrt(fsum(
        r[i]*r[j]*((xs[i]-xs[j])*(r[i]+r[j])/(e[i]+e[j]))**2
        for i in range(b) for j in range(i)))/b


def matrix_check():
    maximum = 0.
    for b in (53, 54):
        for spread in (1.99999, 1., .5, *(10.**(-k) for k in POWERS)):
            low, high = pairs(b, spread, 0), pairs(b, spread, 1)
            for i in range(17):
                w = i/16
                ratio = pairs(b, spread, w)
                assert ratio**2 <= (1-w)*low**2+w*high**2 + 1e-14
                maximum = max(maximum, ratio)
    assert maximum < RHO
    print(f'Maximum sampled normalized mixing rate {maximum:.10f}')


def field_check(steps):
    """Lower-bound the downward rate using the full exponential, per panel.

    At t=a^(3/2), minimizing (1-exp(-B/q))/B uses q=20/t.
    The factor (1-exp(-x))/x increases along a decreasing field envelope
    as t grows. Freeze it on the left and exponentiate over the panel.
    """
    value = 400.
    dt = 63/steps
    for i in range(steps):
        t = 1+i*dt
        x = 1.478*value/(20*KAPPA**2*t)
        rate = (-expm1(-x)/x)*2*KAPPA*.95/60
        value *= exp(-dt*rate)
    return value


def boole(fn, left, right):
    """Exact rational integration for polynomials through degree five."""
    step = Fraction(right-left, 4)
    return 2*step*sum(c*fn(left+i*step) for i, c in
                      enumerate((7, 32, 12, 32, 7)))/45


def displayed_tests(a, k):
    """Rebuild the sufficient tests with their stated conservative roundings."""
    n = 10**k  # reciprocal spread
    # Reverse the order of integration. For fixed shell y, integrate the
    # rate from its crossing at x=y to the end of each scale panel [l,r].
    # Split y at l because max(l,y) changes formula there.
    def panel(l, r, end):
        def shell(y):
            return 30*y*boole(lambda x: x*x, max(l,y), r)
        edge = min(l, end)
        return boole(shell, 1, edge)+boole(shell, edge, end)

    coarse = panel(1, a, a)
    yes = set()
    if 49*coarse <= 10000*384*n:
        yes.add('capacity')
    if 187*boole(lambda x: 3*x*x, 1, a) <= 10*384*n:
        yes.add('energy')
    if k >= 4:
        flow = duration = 0
        cuts = sorted({1, min(a,10), min(a,16), a})
        for l, r in zip(cuts, cuts[1:]):
            factor = Fraction(20, 20 if l < 10 else 58)
            flow += factor*panel(l, r, min(16,r))
            duration += factor*boole(lambda x: 2*x, l, r)
        if 49*flow <= 10000*165*n:
            yes.add('momentum')
        if 1000*duration <= 32*n:
            yes.add('early shells')
        if 10000**2*a**3 <= (24*n)**2:
            yes.add('first crossing')
    return yes


@cache
def gauss(order):
    """Gauss-Legendre nodes on [-1,1] by recurrence and Newton steps."""
    grid = []
    for j in range(order):
        x = cos(pi*(j+.75)/(order+.5))
        for _ in range(12):
            lo, hi = 0., 1.
            for k in range(1, order+1):
                lo, hi = hi, ((2*k-1)*x*hi-(k-1)*lo)/k
            derivative = order*(lo-x*hi)/(1-x*x)
            if abs(hi/derivative) < 2e-16:
                break
            x -= hi/derivative
        else:
            raise ArithmeticError('Legendre root did not converge')
        grid.append((x, 2/((1-x*x)*derivative**2)))
    assert isclose(fsum(v for _,v in grid), 2, rel_tol=2e-14)
    return grid


def integrate(order, fn, l, r):
    half = (r-l)/2
    return half*fsum(w*fn(l+half*(1+x)) for x,w in gauss(order))


def loss(order, a, spread, cohort):
    """Integrate shell-by-shell bounds on |d'| in dC d log(x).

    For the first-crossing argument, the pre-crossing dark count exceeds
    400 on the late part of the trajectory. This implies q x² >= 2 sqrt(x).
    Use it only past x=841, where it improves the floor of 58. The early
    cohort occupies 1 <= y <= min(x,16). For the unrestricted test use
    all crossed shells with q x² >= 20.
    """
    def shell_integral(logx):
        x = exp(logx)
        end = min(16, x) if cohort else x
        root = max(58., 2*sqrt(x)) if cohort and x >= 10 else 20.
        def density(y):
            p = KAPPA*y/(2*x)
            sigma = RHO*spread*MU**2/(2*hypot(p, MU))
            return 2*KAPPA**3*y*y/(N*BETA)*3*sigma*x*x/(G*root)
        return integrate(order, density, 1., end)

    cuts = {1, a}
    if cohort:
        cuts.update(min(z,a) for z in (10, 16, 841))
    x = 1
    while x < a:
        cuts.add(x)
        x *= 3
    edges = sorted(map(log, cuts))
    return fsum(integrate(order, shell_integral, l, r)
                for l,r in zip(edges, edges[1:]))


def main(path):
    matrix_check()
    values = [field_check(n) for n in (252, 1008, 4032)]
    assert values[2] < values[1] < values[0] < 111
    print('Field envelopes at a=16', *(f'{v:.8f}' for v in values))
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len(POWERS)
    print('Spread     Scale        Test               Integrated loss    Budget')
    for row, k in zip(rows, POWERS):
        assert Fraction(row['spread']) == Fraction(1, 10**k)
        a, name = int(row['excluded_through']), row['test']
        assert name in displayed_tests(a, k) and not displayed_tests(a+1, k)
        coarse, fine = (loss(n, a, 10.**(-k), k >= 4) for n in (12, 24))
        assert isclose(coarse, fine, rel_tol=1e-7), (coarse, fine)
        budget = 165 if k >= 4 else 384
        assert 0 < fine < budget
        print(f'1e-{k:<8} {a:>7}      {name:<18} {fine:>12.6f}     {budget:>6}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser = argparse.ArgumentParser(description='Audit the mixing limits.')
    parser.add_argument('csv', nargs='?', type=Path,
                        default=Path(__file__).with_name('limits.csv'))
    main(parser.parse_args().csv)
