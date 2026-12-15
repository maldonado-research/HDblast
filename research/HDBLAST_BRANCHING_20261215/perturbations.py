"""Superhorizon responses per absolute change in the hidden energy branch B."""
import argparse
import csv
import io
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "HDBLAST_DISCHARGE_20261215" / "delayed.csv"
OUTPUT = HERE / "perturbations.csv"
F = (106.75 / 10.75) ** (1 / 3)
BNU = (4 / 7) * 10.75 / F
LABELS = ("case", "stretch", "drag", "q0", "rate")
VALUES = ("A", "B", "delta_B", "f_early", "f_late", "S_hv_per_B",
          "late_zeta_per_B", "late_hidden_fraction_per_B")


def response(A, B):
    """Use Delta(B) and energy fractions at two radiation plateaus."""
    X = A / BNU
    h, v = X + B, 1 - B
    f0, f1 = h / (h + v), h / (h + F * v)
    s = 0.75 * (1 / h + 1 / v)
    return (A, B, BNU * h / v, f0, f1, s, (f1 - f0) * s / 3,
            4 * f1 * (1 - f1) * s / 3)


def patch(X, B, change, factor):
    """Solve the uniform density condition and reconstruct the two curvatures."""
    h, v = X + B, factor * (1 - B)
    hp, vp = X + (B + change), factor * (1 - (B + change))
    scale4 = (hp + vp) / (h + v)
    dN = math.log(scale4) / 4
    zh = dN + math.log(hp / (scale4 * h)) / 4
    zv = dN + math.log(vp / (scale4 * v)) / 4
    return 3 * (zh - zv), dN, (hp / scale4 - h) / (h + v)


def check(a, b, tol=2e-14):
    if not math.isclose(a, b, rel_tol=tol, abs_tol=tol):
        raise ValueError(f"{a} != {b}")


def validate(values):
    A, B, delta, f0, f1, s, z, weighted = values
    X = A / BNU
    for change in (-B / 2, B / 2):
        new_delta = (A + BNU * (B + change)) / (1 - B - change)
        for factor in (1.0, F):
            entropy, dN, fraction_change = patch(X, B, change, factor)
            check(entropy, 0.75 * math.log(new_delta / delta))
            check(dN, math.log1p((1 - factor) * change /
                                 (X + B + factor * (1 - B))) / 4)
            f = f0 if factor == 1.0 else f1
            check(fraction_change, f * math.expm1(4 * entropy / 3) * (1 - f)
                  / (1 + f * math.expm1(4 * entropy / 3)))
    step = 1e-7
    plus, minus = (patch(X, B, d, F) for d in (step, -step))
    for p, m, exact in zip(plus, minus, (s, z, weighted)):
        check((p - m) / (2 * step), exact, 2e-8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate CSV")
    write = parser.parse_args().write
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(LABELS + VALUES)
    with SOURCE.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if len(rows) != 135 or len({tuple(r[k] for k in LABELS) for r in rows}) != 135:
        raise ValueError("Expected 135 distinct delayed-decay inputs")
    for row in rows:
        for B in (0.001, 0.003):
            values = response(float(row["delta"]), B)
            validate(values)
            writer.writerow([row[k] for k in LABELS] + [f"{v:.12g}" for v in values])
    if write:
        OUTPUT.write_text(out.getvalue(), encoding="utf-8")
    if out.getvalue() != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("CSV mismatch")
    print("Verified 270 transfer rows, finite patches and linear derivatives.")


if __name__ == "__main__":
    main()
