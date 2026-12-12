"""Rational checks for the transverse annuli in annuli.md. No simulation."""
from fractions import Fraction as Q
from math import factorial


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def lower_exp_minus(x):
    # Taylor through degree 7. The remainder has the sign of the eighth derivative.
    check(x > 0, "positive argument")
    return sum((-x)**j / factorial(j) for j in range(8))


def certify():
    pi_upper = Q(22, 7)
    q, mu = Q(".303"), Q(".287")
    M4, L = Q("2.435e18"), Q("50e-6") / Q("1.973269804e-16")
    omega4 = q**2 * 6 * (M4 / L)**2 * Q("2e-25")
    check(Q(".28")**4 * omega4 < Q(".000511")**4 < mu**4 * omega4, "mass")
    a_lo, a_hi = Q(".99999"), Q("1.00001")
    v_lo, v_hi = Q(".98"), Q("1.01")
    dv, da = Q("4e-5"), Q("1e-9")
    R, D_max = Q(8), Q(1068)
    check(1024 * v_lo / a_hi > 1000, "full impulse")
    check(512 * v_lo / a_hi > 500, "half impulse")
    check(1024 * v_hi / a_lo < D_max, "longitudinal bound")
    check((D_max - R)**2 + Q(".6")**2 < 1100**2, "fixed sphere")
    # This includes both actual tail mass terms and both join errors.
    remainder = mu * da * ((D_max - R) / R + 1)
    check(remainder < Q("1e-7"), "tail and join allowance")
    gap_ceilings = (305, 351, 416, 493, 577, 666)
    amplitude_floors = (769, 716, 637, 537, 426, 308)
    weights = {}
    integral = Q(0)
    for j, (g, p) in enumerate(zip(gap_ceilings, amplitude_floors), 1):
        r, amp = Q(g, 1000), Q(p, 1000)
        lo, hi = Q(j - 1, 10), Q(j, 10)
        check(hi**2 + (mu * a_hi)**2 < r**2, f"gap {j}")
        core = 2 * (dv / v_lo**2 * (R**3 / 3 + r * R**2 / 2)
                    + mu * da / v_lo * R**2 / 2)
        check(core < Q(".016"), f"central propagator {j}")
        x = pi_upper * r**2 / (2 * v_lo)
        lower_amp = lower_exp_minus(x) - Q(".016") - 2 * r / R - Q("1e-7")
        check(lower_amp > amp > 0, f"transition amplitude {j}")
        weight = (hi**2 - lo**2) / 2
        check(weight == Q(2 * j - 1, 200), "transverse measure")
        integral += weight * amp**2
        weights[j] = integral
    check(weights[4] == Q(".030883785"), "four annuli")
    check(weights[6] == Q(".044267725"), "six annuli")
    # One optional finite adjustment from endpoints.md. For mu_actual > .28,
    # asinh(1100/mu_actual) < log(2*1100/.28 + 1) < 10, and pi > 3.
    check(sum(Q(10)**j / factorial(j) for j in range(12))
          > 2 * 1100 / Q(".28") + 1, "log bound")
    correction = Q(".02")
    check(10 * q**2 * v_hi**2 / (6 * 3**2) < correction, "electric adjustment")
    for count, D, claim in [(4, 1000, "47.82"), (6, 1000, "68.54"), (6, 500, "17.11")]:
        D = Q(D)
        check(D > 2 * R, "increasing longitudinal integral")
        longitudinal = D**2 / 3 - 2 * R**2 + 4 * R**3 / (3 * D)
        energy = q**2 * weights[count] * longitudinal / (2 * pi_upper**2)
        check(energy > Q(claim) > 2 * Q("8.3") + correction, "endpoint comparison")
        print(f"{count} annuli, D > {D}, endpoint energy sum > {claim}")
    print("All exact rational comparisons passed.")


if __name__ == "__main__":
    certify()
