"""Exact comparisons for impulse.md. Run python -I -B impulse.py to verify impulse.json."""
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
import sys


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def exp_minus_lower(x):
    """Lower bound for exp(-x) by Bernoulli and 36 downward-rounded squarings."""
    scale, steps = 10**80, 36
    base = 1 - x / 2**steps
    check(0 < base <= 1, "exponential range")
    v = (scale * base.numerator) // base.denominator
    for _ in range(steps):
        v = (v * v) // scale
    check(v > 0, "exponential precision")
    return Q(v, scale)


def certify():
    # Decimals from the pinned records and the conditional domain in impulse.md.
    a_min, a_max, a_ref = map(Q, ("4.69", "4.71", "4.7"))
    seed, target, ref = map(Q, ("1e-60", "7.5e-8", "1e-25"))
    contact_window, S = Q(".011"), Q(".002346")
    q, M4, L = Q(".303"), Q("2.435e18"), Q("50e-6") / Q("1.973269804e-16")
    B, variation = Q("5.202e9"), Q("1.5")
    beta = B * variation / 2
    K, kappa, alpha = 1000, Q("1e-5"), Q(".05")
    speeds = ["0.04000013949965573", "0.03885721175584633"]
    for u in speeds:
        check(Q(u)**2 / 20000 > target, "cold target")
    check(contact_window / a_min < S, "conformal window")
    # pi > 333/106. The eighth power eliminates the coupling roots.
    upper_B8 = (6 * (M4 * L)**2 * alpha**8 * (K / kappa)**4
                * Q(16, 30)**3 / (256 * Q(333, 106)**2))
    check(upper_B8 < B**8, "coupling")
    U0 = a_max**4 * seed
    Ugoal = a_min**4 * target
    Xmax = Q("3.14e-29")
    check(2 * U0 < Xmax**2, "initial magnetic norm")
    omega4 = q**2 * 6 * (M4 / L)**2 * (2 * ref)

    # Values are decimal strings to keep comparisons independent of binary rounding.
    cases = {
        "3": dict(M="5.56800e-8", M_one="7.87435e-8",
                  fixed="1.1987e13", fixed_one="1.6953e13",
                  proper="1.1962e13", proper_one="1.6917e13",
                  peak="3.3832e6", peak_clock="4.106e6",
                  t="0.0022137", eta_split="0.000420"),
        "6": dict(M="3.93717e-8", M_one="5.56800e-8",
                  fixed="8.4767e12", fixed_one="1.1987e13",
                  proper="8.4587e12", proper_one="1.1962e13",
                  peak="2.3922e6", peak_clock="2.731e6",
                  t="0.0015759", eta_split="0.000300"),
    }
    for key, item in cases.items():
        n = int(key)
        row = {k: Q(v) for k, v in item.items()}
        check(all(x > 0 for x in row.values()), "positive bounds")
        m, ell = row["M"], row["M_one"]
        for size, coeff, extra in [(m, 2 * beta, 0),
                                   (ell, beta, Xmax**2 / 4), (ell, beta, 0)]:
            work = coeff * (Xmax * size + n * size**2 / 2 + extra)
            check(U0 + work < Ugoal, "impulse or path length")
        for name, radius in (("fixed", a_ref), ("proper", a_max)):
            for suffix, size in (("", m), ("_one", ell)):
                left = 36 * (q * M4 * size)**4
                right = (row[name + suffix] * radius)**4 * omega4
                check(left > right, name + suffix)
        check(ell**2 > (row["peak"] * S * a_max**2)**2 * 2 * ref, "peak")

        # P <= H exp(c eta), H^2 <= H2. For c use enclosing rationals.
        scale = 10**12
        c2 = beta * n
        k = isqrt(c2.numerator * scale**2 // c2.denominator)
        lo, hi = Q(k, scale), Q(k + 1, scale)
        check(0 < lo**2 <= c2 < hi**2 < beta**2, "clock roots")
        H2 = 2 * U0 * (1 + beta / lo)**2 / 4
        t = row["t"]
        check(H2 < 2 * Ugoal * exp_minus_lower(2 * hi * t / a_min), "time")
        split = row["eta_split"]
        check(split < t / a_max < S, "early interval")
        # Early area <= H exp(c split)/c. Bound its square from above.
        early2 = H2 / (c2 * exp_minus_lower(2 * hi * split))
        tail2 = (row["peak_clock"] * (S - split) * a_max**2)**2 * 2 * ref
        # sqrt(early2) + sqrt(tail2) < ell with no irrational operations.
        room = ell**2 - early2 - tail2
        check(room > 0 and room**2 > 4 * early2 * tail2, "clock peak")
        item["length"] = item["M_one"]

    return {
        "description": "Strict lower bounds in impulse.md by highest allowed harmonic. "
                       "eta_split is an auxiliary integration point. "
                       "Suffix _one assumes one helicity. Other bounds allow both.",
        "cold_cut_speeds": speeds,
        "target": "7.5e-8",
        "cases": cases,
    }


if __name__ == "__main__":
    expected = json.dumps(certify(), indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--write"]:
        path.write_text(expected, encoding="utf-8")
    elif len(sys.argv) != 1:
        raise SystemExit("usage: python -I -B impulse.py [--write]")
    check(path.read_text(encoding="utf-8") == expected, "stored impulse results")
    print("Verified all rational comparisons and impulse.json for N = 3 and 6.")
