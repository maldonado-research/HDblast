"""Exact rational checks of the rounded inequalities in excursion.md."""
from fractions import Fraction as Q
from math import factorial, isqrt
import json


T, CREST, E_MAX = Q(1, 20), Q(12, 10000), Q(1, 10)
A_MIN_RADIUS, A_MAX_RADIUS = 4, 5
PI_HI = Q(355, 113)
M4L = Q("2.435e18") * Q("50e-6") / Q("1.973269804e-16")
SEED = Q("1e-60")
HALF = Q(1, 2)

# Case, K, highest n used for the bound, total seed, magnetic fraction, A_max,
# excursion upper bound in millionths, lower bound on integrated damping.
CASES = (
    ("primary", 1000, 3, SEED, HALF, 1, 472, 162),
    ("34", 1000, 4, SEED, HALF, 1, 413, 207),
    ("3456", 1000, 6, SEED, HALF, 1, 342, 284),
    ("small", 1000, 3, Q("1e-70"), HALF, 1, 564, 139),
    ("large", 1000, 3, Q("1e-50"), HALF, 1, 380, 185),
    ("magnetic", 1000, 3, SEED, 1, 1, 469, 163),
    ("electric", 1000, 3, SEED, 0, 1, 555, None),
    ("K10", 10, 3, SEED, HALF, 1, 1521, None),
    ("K100", 100, 3, SEED, HALF, 1, 847, 31),
    ("K650", 650, 3, SEED, HALF, 1, 527, 131),
    ("K10000", 10000, 3, SEED, HALF, 1, 263, 395),
    ("primary relaxed", 1000, 3, SEED, HALF, Q("2.24"), 701, 62),
)


def sqrt_lo(x):
    scale = 10**6
    return Q(isqrt(int(x * scale**2)), scale)


def taylor(x):
    """Partial sum of exp(x) through degree 12."""
    term = total = Q(1)
    for k in range(1, 13):
        term *= x / k
        total += term
    return total


def exp_lo(x):
    if x <= 0:
        raise ValueError("positive exponent required")
    m = int(x)
    return taylor(Q(1))**m * taylor(x - m)


def coupling_power(K, pi):
    # Eighth power of the coupling substituted from #237 vacuum.py.
    return (6 * Q(".05")**8 * Q(16, 30)**3 * (K / Q("1e-5"))**4
            * M4L**2 / (256 * pi**2))


def constant_current(B, cap2):
    """Necessary rate band with an initially empty passive sink."""
    n, B_hi = 3, 5_202_000_000
    if not B_hi**8 > coupling_power(1000, Q("3.1415")):
        raise ArithmeticError("upper coupling bound failed")
    r = 7 * 10**29
    d, loss = Q(1, 2), Q(".51")
    p0 = 124000
    if not (n*n*T / (1 - (n*T)**2/2) < d and n*B > p0**2
            and (p0*d+n*n)/(p0-d) < loss and cap2 / HALF < r*r):
        raise ArithmeticError("current comparison constants failed")
    # q(q+nu)=nB, p=q+nu. Upper bounds on (U/X0)^2 in two intervals.
    if 58000 * (58000 + 210000) >= n*B or 51860 * (51860 + 249000) >= n*B:
        raise ArithmeticError("growth rates failed")
    if exp_lo(58000 * CREST - T * loss)**2 <= (1+Q(n*n, p0**2))*r*r:
        raise ArithmeticError("first constant damping interval failed")
    norm = Q(".000489")
    if (norm**2 <= T/210000 + Q(1, 210000**2)
            or exp_lo(51860 * CREST - T * loss) <= 1+n*r*norm):
        raise ArithmeticError("second constant damping interval failed")

    # The exponential tail from degree 13 is at most (1/13!)/(1-1/14).
    rate, e_hi = 375000, Q("2.719")
    if (taylor(Q(1)) + Q(14, 13 * factorial(13)) >= e_hi
            or 2*(n*B_hi*CREST+n*n*T)/rate >= 100):
        raise ArithmeticError("exponential upper bound failed")
    energy = SEED * Q(A_MAX_RADIUS, A_MIN_RADIUS)**4 * (
        1 + Q(B_hi, 2*n) * (1+Q(n, rate))**2 * e_hi**100)
    if energy >= Q("6e-8"):
        raise ArithmeticError("excessive damping bound failed")
    # #237 results.json, 16384-{0,1}-main cut.u decimal inputs.
    for speed in (Q(".04000013949965573"), Q(".03885721175584633")):
        if speed <= Q(".03885") or Q(".03885")**2 / 20000 <= Q("7.5e-8"):
            raise ArithmeticError("cold benchmark bound failed")
    return dict(continuous_nu_if_joint_gt=249000, continuous_nu_if_joint_lt=rate)


def prove(name, K, n, seed, magnetic, speed, micro, damping):
    B = isqrt(isqrt(isqrt(int(coupling_power(K, PI_HI)))))
    theta = n * T
    if not 0 < theta < 1:
        raise ValueError("short interval required")
    c = 1 - theta**2 / 2
    lam = sqrt_lo(B * n * (1 - theta**2 / 6) / speed)
    seed_n = seed / (n - 2)
    cap2 = E_MAX * Q(A_MAX_RADIUS, A_MIN_RADIUS)**4 / seed_n

    def cross_lo(excursion):
        # Y_f / X_0 in the initially magnetic column.
        return B * c**2 * (exp_lo(lam * excursion) - 1) / (2 * lam) - theta

    distance = Q(micro, 10**6)
    if magnetic:
        gain = cross_lo(distance)
        fraction = magnetic
    else:
        gain = c * exp_lo(lam * distance) / 2
        fraction = 1
    if gain <= 0 or fraction * gain**2 <= cap2:
        raise ArithmeticError(f"{name}: excursion certificate failed")

    if damping is not None:
        p = sqrt_lo(n * B * speed)
        d = n * theta / c
        if p <= d or not magnetic:
            raise ValueError("magnetic damping test inapplicable")
        loss = (p * d + n**2) / (p - d)
        exponent = p * CREST / speed - T * loss - Q(damping, 2)
        if magnetic * exp_lo(exponent)**2 <= (1 + n**2 / p**2) * cap2:
            raise ArithmeticError(f"{name}: damping certificate failed")

    result = dict(case=name, n=n, K=K, B_floor=B, excursion_lt_millionths=micro,
                  excludes_crest=distance <= CREST, damping_if_crest_gt=damping)
    if name == "primary":
        weight = n / (12 * PI_HI**2 * M4L**2 * A_MAX_RADIUS**4)
        gain_q = cross_lo(Q(508, 10**6))
        if gain_q <= 0 or weight * (gain_q**2 - 2) / 4 <= E_MAX:
            raise ArithmeticError("finite oscillator certificate failed")
        result["oscillator_excursion_lt_millionths"] = 508
        result.update(constant_current(B, cap2))
    return result


if __name__ == "__main__":
    for case in CASES:
        print(json.dumps(prove(*case), allow_nan=False))
