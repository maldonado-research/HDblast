"""Directed comparisons in optical.md. Standard library, exact fractions."""

from fractions import Fraction as F
from math import factorial

T, S = F(".001"), F(".00055")
C, G = F(".000663201231"), F("5.1e-7")
B0, B1 = F("1.477"), F("1.478")
L0, L1, W0, LOG = F(".00005"), F(".000050006"), F(".49989"), F("9.2104")
K0, K1 = 7_370_000, 7_460_000
V = F(".000426")
P0 = F(".01")
A = 8 * C * LOG / W0
E = 40 * B1 * C / W0
Z_S = F(".000065")
DELTA = F(".01")


def series(x, m=80):
    assert 0 <= x < m + 2
    base = sum(x**j / factorial(j) for j in range(m + 1))
    tail = x ** (m + 1) / factorial(m + 1) / (1 - x / (m + 2))
    return base, base + tail


def check_inputs():
    assert (1 - 4 * L1) ** 2 < F(".9996") < (1 - 4 * L0) ** 2
    assert (1 - 4 * L1) / 2 > W0
    assert series(LOG)[0] > (F(".5") - L0) / L0
    assert K0 < 160 * B0 / (20 * F(22, 7) * G)
    assert K1 > 160 * B1 / (20 * F("3.14") * G * (1 - T / 2))
    assert A * T < V
    assert 40 * B1 * C / (W0**2 * L0) < K0 * V
    assert 27 * F(".193") ** 2 > 1


def early():
    x = E * S * S / L0**2
    m = 48
    denom = lambda j: 2 * j * (2 * j + 2) * (2 * j + 3)
    partial = sum(x**j / factorial(j) / denom(j) for j in range(1, m + 1))
    lo, hi = series(x, m)
    z = K1 * S**3 * (A / 6 + 4 * C / W0**2 * (partial + (hi - lo) / denom(m + 1)))
    assert z < Z_S
    print("Upper optical depth at .00055", float(z))


def central():
    d = DELTA
    assert L1 / (1 - T) < d and F(".5") - d < F(".5") - L1
    gap = d - T / (2 * (1 - T))
    assert gap > 0
    cap = (40 * B1 / 12) * 4 * C * T * T / (W0 * d * d) * series(E * T * T / gap**2)[1]
    assert cap < F(".001") < P0
    assert (1 - 4 * d) * (1 - 2 * T) * (1 - cap) > F(".95")
    print("Upper central partner lepton occupation", float(cap))


def compare(p, w, x, thresholds):
    a = F(".00005011")
    b = a + w
    assert L1 / (1 - T) < a < b < F(".5") - L1
    lo = 40 * B0 * C * (1 - 2 * T) * 8 * (F(".5") - L1 - b) / b**2
    hi = 80 * B1 * C / (W0 * a * a)
    m = (40 * B1 / 12) / (F(".5") - b) ** 2
    gamma = 1 / a + hi * m / (w * p) * (T * b / K0 + F(".193") * V * T**3)
    eta = K0 * a * w / (10 * B1)
    z = gamma * eta * T
    assert 0 < z < 1
    y = lo * T * T / 2
    tail = sum(y**j / (factorial(j) * (2 * j + 1)) for j in range(1, 81))
    lower = 1 + z * (1 - z) * tail
    assert lower > series(gamma * x)[1]
    assert Z_S < x < DELTA
    count = (x - Z_S) ** 2 / (K1 * (T - S))
    energy = F(".95") * 4 * C * S**2 * (x - Z_S) * (1 - (x + Z_S) / (2 * DELTA))
    classical = (K1 * A * T**3 / 6, K1 * A**2 * T**5 / 20, 4 * C * K1 * A * T**5 / 10)
    gains = [new / old for new, old in zip((x, count, energy), classical, strict=True)]
    assert all(v > F(floor) for v, floor in zip(gains, thresholds, strict=True))
    print(
        "P floor, optical, count, energy lower bounds",
        *map(float, (p, x, count, energy)),
    )
    print("Classical upper bounds", *map(float, classical))
    print("Ratio lower bounds", *map(float, gains))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_inputs()
    early()
    central()
    compare(P0, F(".0000033"), F(".00073"), ("6", "36", "2.5"))
    compare(F(1), F(".000001"), F(".00090"), ("7.4", "58", "3.1"))
