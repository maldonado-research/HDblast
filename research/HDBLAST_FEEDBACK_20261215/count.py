"""Exact comparisons for the early count and spectral bounds. Run with -I -B."""
from fractions import Fraction as F
from pathlib import Path
import runpy

o = runpy.run_path(str(Path(__file__).with_name("optical.py")))
C, T, b, L, W = [o[k] for k in ("C", "T", "B1", "L0", "W0")]
K, Kmin = o["K1"], o["K0"]
v, vn = o["V"], F(".000432")
lo, hi = F("3.14159"), F("3.14160")
ge = F("106.75")
floor = F(".99")


def occupation():
    assert o["A"] * T < vn * floor
    assert 40 * b * C < W**2 * L * Kmin * vn * floor
    scalar = o["series"](o["E"] * T**2 / (floor * F(".1")**2))[1]
    small = 40 * b / 12 * C * T**2 / (L * W**2) * scalar / floor
    path = 20 * b * 2 * C * T**2 / L**2
    large = 40 * b / 12 / F(".4")**2 * (8 * C * T / W) * (T + F("15.69")) / floor
    assert small < F(".000265") and path < F("15.69") and large < F(".0052")
    print("Partner occupation bounds at low and high p", float(small), float(large))


def coefficients():
    o["check_inputs"]()
    o["central"]()
    assert o["series"](F(4))[0] > 49
    z = K * v * T**2 / 2
    assert (1 - 2*T) * F(".999") * 2 * (F(".48") - 4*z) > F(".94")
    assert 1 - T - K * vn**2 * T / (12*C) > F(".824")
    growth = 1 + 40 * b * v * T / (3 * W * L)
    assert growth < F("1.337") and F("2.5") > F("1.86") * growth
    zeta_lower = sum(F(1, i**3) for i in range(1, 501))
    assert F("95.5") * zeta_lower / (20*b) > F("3.883")
    assert F(".54")**4 < 600 * o["B0"] / (ge * hi**4)
    assert F(".541")**4 > 600 * b / (ge * lo**4)


def compare(rate, fraction, ratio, distance):
    a3 = (3 * C * fraction / rate)**3 * 3 / (K * rate**2)
    count4 = (F("3.883") * F(".54")**3)**4 * a3
    assert count4 > ratio**4
    tail = 118 * 27 * 15 / (o["series"](F(3))[0] * ge * lo**4)
    # d_E >= 1 - tail - 3*.541 / A^(3/4)
    assert 1 - tail > distance
    assert (1 - tail - distance)**4 * a3 > (3 * F(".541"))**4
    print("Count and spectral thresholds verified", float(ratio), float(distance))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    occupation()
    coefficients()
    compare(v, F(".94"), F("2.26"), F(".332"))
    compare(vn, F(".824"), F("2.01"), F(".278"))
