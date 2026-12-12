"""Rational checks of the analytic spinor Sauter bounds in bound.md."""
from fractions import Fraction as Q
import json

PI_LO, PI_HI = Q("3.1415926"), Q("3.1415927")
CHARGE, MU_MAX = Q(".303"), Q(".287")
MATCH, LONG = Q(".70"), Q("19.02")
BINS = 20


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def polynomial(x, order):
    """Taylor polynomial of exp(x) at zero, evaluated exactly."""
    term = total = Q(1)
    for i in range(1, order + 1):
        term *= x / i
        total += term
    return total


def exp_negative_lower(x):
    # The next derivative of exp(-x) has positive sign after odd order.
    need(x >= 0, "Taylor argument")
    lower = polynomial(-x, 21)
    need(lower > 0, "positive lower bound")
    return lower


def one_minus_exp_negative_lower(x):
    need(x > 0, "positive exponent")
    return 1 - 1 / polynomial(x, 12)


def broad_pulse_coefficient(t_min):
    """Lower bound on R/T^2 for all T >= t_min."""
    total = Q(0)
    for i in range(BINS - 1):
        left, right = Q(i, BINS), Q(i + 1, BINS)
        # Average of 1-x^2 in this band, for Jensen's inequality.
        mean = 1 - (left**2 + left*right + right**2) / 3
        weight = mean * exp_negative_lower(PI_HI * MU_MAX**2 / mean)
        for sign in (-1, 1):
            weight *= one_minus_exp_negative_lower(
                2 * PI_LO * t_min**2 * (1 + sign*right))
        total += (right - left) * weight
    return 2 * CHARGE**2 * total / PI_HI**3


def short_pulse_ratio():
    """Lower bound on R for all 0 < T <= MATCH."""
    z = Q("3.328")
    need((2*PI_HI*MATCH)**2 * (MU_MAX**2 + MATCH**2) < z**2, "short exponent")
    return 4 * CHARGE**2 / PI_HI**4 * exp_negative_lower(z) * (1 + z + z**2/3)


def prove():
    need(0 < MATCH < LONG, "coverage")
    short, broad, long = Q(".00108"), Q(".00221"), Q(".002765")
    need(short_pulse_ratio() > short, "short pulse")
    need(broad_pulse_coefficient(MATCH) > broad, "broad pulse")
    need(broad_pulse_coefficient(LONG) > long, "long pulse")
    need(long * LONG**2 > 1, "peak comparison")
    L = Q("50e-6") / Q("1.973269804e-16")
    ohmic = Q(".000503")
    need(8*400000*560/(3*L*Q("4.69")) < ohmic, "Ohmic reference")
    multiple = Q("3.06")
    need(min(short/MATCH, broad*MATCH) > multiple*ohmic, "all-duration comparison")
    return dict(short_T_at_most=float(MATCH), short_ratio_above=float(short),
                broad_T_at_least=float(MATCH), broad_ratio_over_T2_above=float(broad),
                long_T_at_least=float(LONG), long_ratio_over_T2_above=float(long),
                ohmic_ratio_over_T_below=float(ohmic),
                out_over_reference_loss_above=float(multiple))


if __name__ == "__main__":
    print(json.dumps(prove(), indent=2, allow_nan=False))
