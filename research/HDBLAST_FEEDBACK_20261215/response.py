"""Rational constants for the two limited-response comparisons."""

from fractions import Fraction as F
from math import factorial

T, G, C = F(".001"), F("5.1e-7"), F(".000663201231")
L0, L1, W0 = F(".00005"), F(".000050006"), F(".49989")
J0, J1 = F("9.21"), F("9.2104")
B1, K1 = F("1.478"), 7460000
M, d, X = F("1.06"), F(".00028"), F(".0000026")


def main():
    assert (1 - 4 * L1) ** 2 < F(".9996") < (1 - 4 * L0) ** 2
    assert (1 - 4 * L1) / 2 > W0

    def total(z):
        return sum(z**i / factorial(i) for i in range(61))

    assert total(J0) + J0**61 / factorial(61) / (1 - J0 / 62) < (F(".5") - L1) / L1
    assert total(J1) > (F(".5") - L0) / L0
    assert K1 > 160 * B1 / (20 * F("3.14") * G * (1 - T / 2))
    q = T / (20 * G * (1 - T / 2) * F("3.14159"))
    assert M * 40 * B1 * C * T * T * q / W0 < X
    assert M * 40 * B1 * C * T * T / (12 * W0**2 * L0) < d < F(".01")
    assert (1 + X / L0) / (1 - d) < F("1.053") < M

    e = 2 * X * J1 / W0
    eps = (d + e + X / (2 * W0 * L0 * J0)) / (1 - d)
    assert eps < F(".00603")
    A = 4 * K1 * C * J1 / (3 * W0)
    assert A * T**3 < F(".00012155")
    a = 3 * A * T**3 / (5 * L0 * J0)
    assert a < F(".159")
    errors(a, d + e, eps, F(".018"), F(".01"))

    # Second comparison. Apply cap to both directions of reaction.
    assert q / (1 - T) < 32
    assert 32 / (1 - 1 / (32 * W0)) < F("34.14")
    d2, X2 = F(".000834"), F(".00000285")
    assert M * 40 * B1 * C * T * T * F("34.14") / W0 < X2
    assert 3 * M * 40 * B1 * C * T * T / (12 * W0**2 * L0) < d2 < F(".01")
    assert (1 + X2 / L0) / (1 - d2) < F("1.058") < M
    assert 32 * J1 / (W0 - L1 * J1) < 591
    assert 16 * J1 / (W0 - L1 * J1) < 296
    delta = d2 + 2 * X2 * J1 / W0
    eps2 = (d2 + 296 * X2 + delta) / (1 - d2)
    assert delta < F(".00094") and eps2 < F(".00262")
    errors(591 * A * T**3, delta, eps2, F(".0062"), F(".0041"))


def errors(a, delta, eps, count_cap, energy_cap):
    eta = eps / (1 - a)
    r = eta / (1 - 2 * T - a)
    count = 2 * r + r**2
    tau = K1 * (4 * C * J1 / W0) ** 2 * T**3 / (20 * C * (1 - T))
    v = (delta + tau * count) / (1 - tau)
    energy = r + v + r * v
    print(
        "Net supply error, inverse source error, contraction, moment error",
        *(float(x) for x in (delta, eps, a, r)),
    )
    print(
        "Classical D/I, waiting, processed count and energy errors",
        *(float(x) for x in (tau, v, count, energy)),
    )
    assert tau < F(".00135")
    assert count < count_cap and energy < energy_cap


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
