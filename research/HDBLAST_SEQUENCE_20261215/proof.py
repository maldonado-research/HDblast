"""Reconstruct phase-independent bounds from the published first crossing.

Uses the standard library only. Run with --write to regenerate proof.csv.
"""
import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "HDBLAST_CROSSING_20261215"
OUTPUT = HERE / "proof.csv"
LABELS = ("case", "stretch", "drag", "q0")
COUNTS = (1, 2, 4, 8, 16, 32, 36, 64, 100, 200)
N = 160
WEAK = 5.1e-7
MPL = 2.435e18
EPS = .002
BNU = (4 / 7) * 10.75 * (10.75 / 106.75)**(1 / 3)


def require(test, message):
    if not test:
        raise ValueError(message)


def read(filename):
    with filename.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def key(row):
    return tuple(row[name] for name in LABELS)


def trial_budgets(row, limits):
    """H4 ceilings. The weak equal-coupling case also saturates its budget."""
    cases = []
    for label, start in (("upper", .5), ("full", 0.)):
        q = limits[key(row), start]
        require(float(q["end"]) == 1 and float(q["N_max"]) == N and
                float(q["tolerance"]) == .01, "force fit")
        budget = float(q["sum_h4_max"])
        require(math.isclose(math.sqrt(N * budget) / (8 * math.pi),
                             float(q["g_max"]), rel_tol=1e-10), "width normalization")
        cases.append((label, budget))
    cases.append(("weak", (8 * math.pi * WEAK)**2 / N))
    require(cases[0][1] > cases[1][1] > cases[2][1] > 0, "budget order")
    return cases


def curve(row, trial, budget):
    pi = math.pi
    u, y, w, m = (float(row[k]) for k in ("U_star", "y_star", "hidden", "mass_GeV"))
    require(u > 0 and w > 0 and m > 0 and 0 < y < 2 / 3, "first zero")
    require(math.isclose(u*u + w, y*y, rel_tol=1e-10), "Friedmann")
    delta = BNU * w / u**2
    require(math.isclose(delta, float(row["delta_instant"]), rel_tol=1e-10), "excess")

    c = 1.5 * y
    alpha = 1.5 * EPS / (1 - c)
    nu = 1 - alpha
    p = (3 + alpha) / 2
    require(0 < nu < 1, "growth exponent")

    # Accumulate times using a speed bound that permits variation of y within an arc.
    tmin = 0.
    tmax = 0.
    zmax = (1+c)*w / (u*u + (1+c)*w)
    gain = (3 - 1.5*EPS - zmax) / 2

    h = (budget / N)**.25
    C = math.sqrt(6) * MPL / m
    coeff = math.sqrt(N * budget) / pi**3
    limit = 0.
    for j in range(1, max(COUNTS) + 1):
        Y = 1 / (1/y + tmin * gain)
        d = 1 if j == 1 else 2
        speed = u if j == 1 else Y
        K2 = C * h * speed
        cj = 1.5 * Y
        number = 4*pi * math.sqrt(pi) / (4 * (pi/d)**1.5)
        second = 4*pi * 3*math.sqrt(pi) / (8 * (pi/d)**2.5)
        term = coeff * d**1.5 * (1 + cj) * math.sqrt(1.5*d/pi + K2 / (1 - cj))
        # Check against the two moment expression before normalization.
        raw = N * h**2 * (1+cj) / pi**3 * math.sqrt(
            number * (second + number*K2/(1-cj)))
        require(math.isclose(term, raw, rel_tol=1e-12), "moment check")
        limit += term
        require(0 < limit < EPS, "bootstrap failed")
        tmin += pi / (1 + cj + EPS / (2 * (1 - EPS)))
        tmax += pi / (1 - cj)
        if j not in COUNTS:
            continue

        a_lo = (1 + p * u * tmin / math.sqrt(1+c))**(1/p)
        a_hi = (1 + 1.5 * math.sqrt(u*u/(1-c) + w) * tmax)**(2/3)
        lo = delta * (1-c) / a_hi
        hi = delta * (1+c) / a_lo**nu
        require(1 < a_lo < a_hi and 0 < lo < hi and lo > limit, "expansion check")
        k_next = math.sqrt(C*h / (1/y + tmin * gain))
        yield {k: row[k] for k in LABELS} | dict(
            trial=trial, passages=j, share_max=limit,
            a_min=a_lo, a_max=a_hi, flash_min=lo, flash_max=hi,
            light_ratio_min=lo / limit, K_equal_next_max=k_next)


def audit(rows):
    require(len(rows) == 40 * 3 * len(COUNTS), "number of bounds")
    for count in COUNTS:
        sample = [q for q in rows if q["passages"] == count]
        require(len(sample) == 120, "sample size")
        if count >= 36:
            require(max(q["flash_max"] for q in sample) < .1, "dilution")
        if count not in (64, 200):
            continue
        for trial, ppm in zip(("upper", "full", "weak"),
                              (662, 335, 320) if count == 64 else (1266, 648, 620),
                              strict=True):
            tests = [q for q in sample if q["trial"] == trial]
            cap = max(q["share_max"] for q in tests)
            require(len(tests) == 40 and cap < ppm*1e-6, "particle ceiling")
            if count == 64:
                require(3*cap < EPS, "broadened moments")
                require(all(.02722 < q["flash_min"] < q["flash_max"] < .06745
                            for q in tests), "64-passage expansion")
                require(min(q["light_ratio_min"] for q in tests) > 42.53, "light ratio")
                if trial == "weak":
                    require(6*cap < EPS and max(q["K_equal_next_max"] for q in tests) < 2.21,
                            "weak checks")
            print(trial, count, "upper bound in ppm", cap*1e6,
                  "light ratio floor", min(q["light_ratio_min"] for q in tests),
                  "K equal ceiling", max(q["K_equal_next_max"] for q in tests))
        print(count, "flash limits", min(q["flash_min"] for q in sample),
              max(q["flash_max"] for q in sample))


def main(write=False):
    stars = [q for q in read(PREVIOUS / "crossings.csv") if float(q["drag"]) == .3]
    limits = {(key(q), float(q["start"])): q for q in read(PREVIOUS / "cap.csv")
              if float(q["drag"]) == .3 and float(q["start"]) in (0., .5)}
    require(len(stars) == len(set(map(key, stars))) == 40 and len(limits) == 80, "inputs")
    rows = [r for q in stars for label, budget in trial_budgets(q, limits)
            for r in curve(q, label, budget)]
    audit(rows)
    if write:
        with OUTPUT.open("w", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: format(v, ".14g") if isinstance(v, float) else v
                                 for k, v in row.items()})
    for row, saved in zip(rows, read(OUTPUT), strict=True):
        require(list(row) == list(saved), "columns")
        for k, value in row.items():
            require(value == saved[k] if isinstance(value, str)
                    else math.isclose(value, float(saved[k]), rel_tol=1e-11),
                    ("proof.csv", k, value, saved[k]))
    print("Verified", len(rows), "phase-independent bounds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    main(parser.parse_args().write)
