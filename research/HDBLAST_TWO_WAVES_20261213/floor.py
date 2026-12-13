"""Rational arithmetic checks for the conditional first-dip bounds in memory.md.

The state boxes at y=.010 are hypotheses. Testing two sampled integrations
against them does not enclose the exact trajectory on its approach.
"""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
# S, X, U, u_-, quoted field floor, quoted elapsed-time upper bound.
ROWS = {
    ("0", "full"): (422100, "4.301", "8.406", ".1521", ".00448", 14515),
    ("0", "reduced"): (456540, "4.258", "8.489", ".1541", ".00316", 18172),
    ("1", "full"): (415025, "4.347", "8.321", ".1500", ".00544", 12345),
    ("1", "reduced"): (449510, "4.281", "8.445", ".1530", ".00389", 16030),
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_shell(data):
    rate, mu = data["rate"], data["mu"]
    require(452540940 <= rate <= 452540942, "time scale")
    require(F(".2861") <= mu <= F(".2862"), "mass")
    require(data["epsilon"] == F("2e-25"), "energy scale")
    # Standard elementary lower bound on pi.
    pi0 = F("3.1415")
    alpha = F(".9999")
    require(F(".303") ** 2 / (2 * pi0**3) < F(".001481"), "C")
    require(pi0 * (mu * alpha) ** 2 / F(".010") > F("25.69"), "exponent")
    lower = sum(F("25.69") ** k / factorial(k) for k in range(55))
    require(
        lower > 14 * 10**10 and F(".001481") * F(".010") / (14 * 10**10) < F("1.1e-16"),
        "new charges",
    )
    require(mu**2 + F(".010") / pi0 < F(".30") ** 2, "birth energy")
    dt = F("4.42e-5")
    require(20000 / rate < dt, "clock")
    require(F("4.69999") * alpha > F("4.699"), "radius")
    require(F("4.4e-6") + 100 * F("5.642e-9") < F("5e-6"), "magnetic field")
    power = 5201356184 * F("5e-6") * F(".010")
    require(20000 * power * F(".17") / rate < F(".002"), "work")
    require(1 + (F("5e-6") ** 2 + F(".010") ** 2) / 2 + F(".002") < 2, "wave and particles")
    require(2 * data["epsilon"] / alpha**4 < F("1e-23"), "r")
    require(power * data["epsilon"] / alpha**4 < F("1e-21"), "drain")

    # The coupling decreases in w=10^6 phi throughout this interval.
    def k10(w):
        return 95**10 / (w * w + F(".01")) / (1 + F(w, 69) ** 2) ** 10

    require(9**10 < k10(115) < k10(80) < 17**10, "coupling")
    require(F("63.6") * 115 / 1200 * (1 - F(115, 1200)) < 6, "potential slope")
    require(
        min(F("3.4") * k - F(".155") * k * k for k in (9, 17)) > 6 + F("1e-21"), "velocity floor"
    )
    require(2 * 17 * F("3.1") + 3 * F(".02") * F(".17") < 106, "acceleration ceiling")
    require(F(".155") + 106 * dt < F(".16") and 100 + 10**6 * F(".17") * dt < 108, "scalar")
    require(
        F(".17") ** 2 / 2 + 3 * F(".01272") * F(115, 1200) ** 2 + F("1e-23") < F(".02"), "energy"
    )
    require(17 * F(".17") < F("3.1"), "reflected amplitude")
    h_loss = (
        2 * 14 / F("4.699") ** 4
        + F("1.02") * (3 * F(".17") ** 2 + 4 * F("1e-23"))
        + 2 * F("3.1") ** 2
    )
    require(h_loss < 20 and 1 / F("4.699") ** 2 < F("1.7") ** 2, "H slopes")
    require(F(".013") + 20 * dt < F(".02"), "H bound")
    require(4 * F("4.7") ** 4 * F("1.04") * F("3.1") ** 2 < 22000 and 22000 * dt < 2, "gap mass")
    require(F(".99999") * (1 - F(".02") * dt) > alpha, "contraction")


def check_row(data, results, key, row):
    signal, seed = key
    S, x, n, u, floor, duration = map(F, row)
    require(F(".15") <= u <= F(".155"), "u lower edge")
    require(0 < x <= F("4.4") and n > 0, "wave edges")
    info = data["inputs"][signal + "-16384"]
    a0 = info["crossings"]["contact"]["a"]
    require(F("4.69999") <= a0 <= F("4.7"), "contact radius")
    require(5201356180 <= info["B"] <= 5201356184, "drive coefficient")
    require(F("5.6419e-9") <= 12 / (a0 * data["rate"]) <= F("5.642e-9"), "curl")
    times, values = zip(*info["incident"])
    times = [t * data["rate"] for t in times]
    require(all(a < b for a, b in zip(times, times[1:])), "knots")
    left = max(i for i, t in enumerate(times) if t <= S - 20)
    right = min(i for i, t in enumerate(times) if t >= S + 20000)
    require(all(F("1.7") <= v <= F("3.1") for v in values[left : right + 1]), "incident")
    # Compare sampled states to the assumed state boxes as a separate check.
    for mesh in ("fine", "coarse"):
        p = results[signal][seed][mesh]["probe"]
        require(abs(p["y"] - F(".010")) < F("1e-13") and S - 20 <= p["s"] <= S, "sample")
        require(p["slope"] < 2 * p["H"] * p["y"] / data["rate"], "physical descent")
        require(
            x <= p["x"] * 10**6 <= F("4.4") and 0 <= p["N"] * 10**6 <= n and 0 <= p["D"] <= 1,
            "wave",
        )
        require(u <= p["u"] <= F(".155") and 80 <= p["phi"] * 10**6 <= 100, "rolling scalar")
        require(F(".99999") <= p["alpha"] <= 1 and F("-.013") <= p["H"] <= F("-.011"), "geometry")
        require(9 <= p["shell_mass"] <= 12, "gap")
    g = F(".9999") * (5201356180 * u - 12 / F("4.699")) / 452540942
    d = (n - g * x) * F("1e-6") + F(".30") * F("1.1e-16")
    G = F("5.6419e-9") * g - F("1.1e-16")
    require(G > 0 and 0 < d < 100 * G, "potential limit")
    m2 = F(".010") ** 2 - d * d / G
    require(floor > 0 and m2 > floor * floor, "rounded lower bound")
    # sinh(z) exceeds z times this positive polynomial in z^2.
    z2 = G * duration**2
    poly = sum(z2**k / factorial(2 * k + 1) for k in range(9))
    require(0 < duration < 19000 and d * d < m2 * G * z2 * poly**2, "rounded time bound")


if __name__ == "__main__":
    inputs = json.loads((ROOT / "base/base/input.json").read_text(), parse_float=F)
    saved = json.loads((ROOT / "memory.json").read_text(), parse_float=F)
    check_shell(inputs)
    for label, bounds in ROWS.items():
        check_row(inputs, saved, label, bounds)
    print("All four conditional floors and elapsed-time bounds pass exact rational checks.")
