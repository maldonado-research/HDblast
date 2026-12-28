"""Exact algebra and rational examples for reserve.md. No evolution solver required."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Enable assertions")


def split(power, reserve, target, limit, rate, variable):
    """Return a feasible routing fraction and decay rate, or None."""
    if reserve < 0 or not (1-limit)*power <= target <= power+rate*reserve:
        return None
    if not variable:
        net = power + rate*reserve - target
        if net > limit*power:
            return None
        return (net/power if power else Q(0)), rate
    if target > power:
        return Q(0), (target-power)/reserve
    return ((power-target)/power if power else Q(0)), Q(0)


def check_split():
    values = [Q(i, 3) for i in range(7)]
    count = 0
    for power, reserve, target, limit, rate, variable in product(
            values, values, values, values[:4], values, (False, True)):
        control = split(power, reserve, target, limit, rate, variable)
        # All allowed outputs lie between corner values of an affine function.
        possible = [(1-f)*power + h*reserve
                    for f in (0, limit) for h in ((0, rate) if variable else (rate,))]
        assert (control is not None) == (min(possible) <= target <= max(possible))
        if control is not None:
            f, h = control
            assert 0 <= f <= limit and 0 <= h <= rate
            assert variable or h == rate
            assert target == (1-f)*power+h*reserve
        count += 1
    print("Fixed-rate and variable-rate splits checked at", count, "rational inputs")


def check_memory():
    # One scalar component. Summing this identity gives the general norm formula.
    for A, X, root, eta in product(map_values(), repeat=4):
        gamma = root**2/2
        D = A-root*X
        B = eta*D
        dX = -gamma*X+root*A
        Wdot = 4*X*dX
        power = 2*(1-eta**2)*D**2
        assert 2*(A**2-B**2) == Wdot+power
    print("Both-face memory power identity checked")


def map_values():
    return [Q(0), Q(1, 4), Q(1, 2), Q(1)]


def check_scales():
    c = Q(1, 30)

    def energy(x):
        return (4*x**3-3*x**2-1)/(6*x)

    def stock(x, a):
        return c*(x*x-1)-a*(x*x-x)

    def work(x):
        # Primitive of e(x)/x.
        return x*x/3-x/2+1/(6*x)

    def total(x, a):
        # Algebraic junction consistency only. No bulk trajectory is assumed.
        R, k = 2*x, 1/x
        T = a*energy(x)+stock(x, a)
        sigma = Q(9, 8)+T/R**3
        m = R**4*(k*k+1+1/R**2-sigma**2)
        z = k*k+1+1/R**2-m/R**4
        root = Q(isqrt(z.numerator), isqrt(z.denominator))
        assert root**2 == z and m > 0
        recovered = R**3*(root-Q(9, 8))
        assert recovered == T
        return recovered

    xs = [1+Q(i, 40) for i in range(41)]
    for scale in range(49, 77):
        a = c*Q(scale, 50)
        controls = []
        for x in xs:
            I = 2*c*x
            L = a*(2*x-1)
            Y = stock(x, a)
            ctrl = split(I, Y, L, Q(1, 2), Q(1), False)
            if ctrl is None:
                break
            f, h = ctrl
            assert f*I-h*Y == 2*c*x-a*(2*x-1)
            controls.append(f)
        allowed = len(controls) == len(xs)
        assert allowed == (c <= a <= 7*c/5)
        if allowed:
            assert (len(set(controls)) == 1) == (a == c)
            for l, r in zip(xs, xs[1:]):
                net_in = c*(r*r-l*l)
                change = total(r, a)-total(l, a)
                assert (net_in-change)/(work(r)-work(l)) == a
    print("Sharp scale endpoints, positive branch and work calibration checked")

    def bin_data(l, r):
        return (c*(r**2-l**2), c*((r-1)**2-(l-1)**2)/2, stock(r, c)-stock(l, c))

    A, B, d = bin_data(xs[0], xs[10])
    C, D, e = bin_data(xs[10], xs[20])
    det = A*D-B*C
    assert det != 0
    f, h = (d*D-B*e)/det, (d*C-A*e)/det
    assert (f, h) == (Q(1, 2), Q(1))
    for l, r in zip(xs[20:], xs[21:]):
        A, B, d = bin_data(l, r)
        assert f*A-h*B == d
    print("Constant routing and decay recovered from two intervals and checked on 20 more")


def check_cap():
    for k, rate, x in product((Q(1, 3), Q(2)), (Q(1, 5), Q(8)), map_values()):
        z = 1-(1/(1+x))**4
        g = z**4
        # Exact derivative dG/d(log R) for z = 1-(2/R)^4.
        gradient = (1-z)*(1/(1-z)-1-z-z**2-z**3)
        assert gradient == g
        for cumulative, coefficient, delivered in product(map_values(), repeat=3):
            candidate = cumulative-coefficient*delivered
            cap = coefficient*k*g
            follows_cap = candidate >= 0 and min(rate*candidate, cap) == cap
            assert follows_cap == (cumulative >= coefficient*(delivered+k*g/rate))
    print("Cap primitive derivative and release criterion checked")


def cap_integral(R):
    y = 2/R
    p = (1155, 3727, 7085, 9705, 10710, 9870, 7602, 4970, 2695, 1155, 385, 77)
    return 2*(1-y)**5*sum(c*y**i for i,c in enumerate(p))/(1155*y)


def check_peak():
    # Multiplication by y turns both representations into polynomials of
    # degree at most 16. Agreement at 17 distinct nonzero y proves equality.
    for i in range(17):
        y = Q(i+1, 17)
        expanded = 2*sum(c*(1-y**(4*j-1))/(4*j-1)
                         for j,c in enumerate((1,-4,6,-4,1)))
        assert cap_integral(2/y) == expanded
    for R, sign in ((Q("3.99598903"), 1), (Q("3.99598904"), -1)):
        assert sign*(R*(1-(2/R)**4)**4-4*cap_integral(R)) > 0
    assert cap_integral(Q(4)) == Q(14646259, 18923520)
    print("Saturated radiation polynomial verified, peak between 3.99598903 and 3.99598904")


if __name__ == "__main__":
    check_memory()
    check_split()
    check_scales()
    check_cap()
    check_peak()
