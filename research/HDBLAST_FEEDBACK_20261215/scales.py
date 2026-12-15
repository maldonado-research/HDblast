"""Rational tests for scales.md. No external files. Run python3 -I -B scales.py."""

from fractions import Fraction as F
from math import factorial


T, G, C = map(F, (".001", "5.1e-7", ".000663201231"))
L_LO, L_HI = F(".00005"), F(".000050006")
W_LO, LOG_LO, LOG_HI = F(".49989"), F("9.21"), F("9.2104")
B_LO, B_HI = F("1.477"), F("1.478")
K_HI = 7460000
P0, P1 = F(".000125"), F(".49")
BASELINE = F(".656")


def exp_bounds(x):
    assert 0 <= x < 60
    low = sum(x**j / factorial(j) for j in range(61))
    return low, low + x**61 / factorial(61) / (1 - x / 62)


def inputs():
    assert (1 - 4 * L_HI) ** 2 < F(".9996") < (1 - 4 * L_LO) ** 2
    assert W_LO < F(".5") - 2 * L_HI
    assert exp_bounds(LOG_LO)[1] < (F(".5") - L_HI) / L_HI
    assert exp_bounds(LOG_HI)[0] > (F(".5") - L_LO) / L_LO
    assert L_HI < P0 < P1 < F(".5") - L_HI
    assert exp_bounds(F("8.27"))[1] < P1 / P0
    assert 160 * B_HI / (20 * G * F("3.14") * (1 - F(".01") / 2)) < K_HI


def limits(t, k):
    # k is a comoving upper bound at observation t (log scale factor).
    a_opt = 4 * K_HI * C * LOG_HI / (3 * W_LO)
    moment = 8 * C * t * t * (1 - 2 * t) * (F("8.27") - a_opt * t**3 / P0)
    assert moment > 0
    gamma = 160 * B_LO * moment / (F(22, 7) * k * k)
    phase = k * t / (20 * G * (1 - t / 2))
    return phase, gamma


def tail(y):
    return 10 * B_HI * C * T * T / (W_LO**2 * y * y * LOG_LO)


def main():
    inputs()
    # Columns are y*, phase ceiling, rate floor, high-side excess ceiling,
    # net fraction floor and the scalar mass threshold rounded upward.
    rows = [
        ("0.000600072", ".059", "8.05", ".01183", ".9819", ".000361"),
        (".00170", ".167", "1.003", ".001474", ".99775", ".000592"),
        (".01018", "1", ".0279", ".0000411", ".999937", ".001431"),
    ]
    assert F(rows[0][0]) == 12 * L_HI
    for row in rows:
        y, phase_cap, gamma_min, tail_cap, share_min, mass = map(F, row)
        phase, gamma = limits(T, y / (1 - T))
        outside = tail(y)
        assert phase < phase_cap and gamma > gamma_min
        assert outside < tail_cap and 1 - outside / BASELINE > share_min
        assert 4 * L_HI * (y + L_HI) < mass**2
        print(
            "upper y, phase, rate ratio, outside, net share",
            *(float(v) for v in (y, phase, gamma, outside, 1 - outside / BASELINE)),
        )
    assert 1 - F(".059") ** 2 > F(".9965")
    assert limits(T, L_HI / (1 - T))[1] > 1159
    # Earlier bands in pauli.md are specified directly in comoving k.
    for row in [
        (".00048", ".0000501", ".00236", "298"),
        (".0008", ".000054", ".00424", "679"),
        (".0008", ".0000502", ".00394", "786"),
    ]:
        t, k, phase_cap, gamma_min = map(F, row)
        phase, gamma = limits(t, k)
        assert phase < phase_cap and gamma > gamma_min
        print(
            "Pauli band time, upper k, phase, rate ratio",
            *(float(v) for v in (t, k, phase, gamma)),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled.")
    main()
