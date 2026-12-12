"""Independent last-ray test for the two exploratory mixtures near the edges of success."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import runpy

RAYS = runpy.run_path(str(Path(__file__).resolve().with_name("check.py")))


def barrier_test():
    """Finite inequalities in edge.md, treating their constants as exact decimals."""
    height, width = Q(".01272"), Q(".0012")
    delta = Q(".000005")
    x = 1 - delta / width
    required = height * x**2 * (3 - 2 * x) + Q(".946") * 100 * (Q(".000272") - delta) ** 2
    if (
        6 * height * Q(".000925") / width**3 <= 200**2
        or required - height <= Q("6.08e-6")
        or 1 + Q("4.8") ** 2 / 2 + Q("4.8") ** 4 / 24 + Q("4.8") ** 6 / 720 + Q("4.8") ** 8 / 40320 <= 55
    ):
        raise ArithmeticError("Check the displacement and time bounds")


def last_ray(data, n):
    row = RAYS["calculate"](data, n)
    x = row["phi"] / 0.0012
    excess = 0.01272 * x * x * (3 - 2 * x) + 0.5 * row["u"] ** 2 - 0.01272
    rho = 0.01272 + excess + row["r"]
    if not (
        4.699 < row["a"] < 4.70
        and -0.014 < row["H"] < -0.013
        and 0.000925 < row["phi"] < 0.000928
        and row["u"] > 0
        and row["r"] >= 0
        and rho < 0.0131
        and 0 < excess < 5.8e-6
    ):
        raise ArithmeticError("Outside the comparison theorem")
    keys = ("steps", "W", "returned", "H", "a", "phi", "u", "r", "mu")
    return dict(**{k: row[k] for k in keys}, excess=excess, mass_strip=row["max_error"]["mass_strip"])


def calculate(research):
    barrier_test()
    center = RAYS["prepare"](research, "center")
    offset = RAYS["prepare"](research, "half_positive")
    out = {}
    for label, factor in (("negative", -1.134765625), ("positive", 1.8154296875)):
        data = list(center)
        data[4] = center[4] + factor * (offset[4] - center[4])
        coarse = last_ray(data, 512)
        fine = last_ray(data, 1024)
        if abs(coarse["excess"] - fine["excess"]) > 1e-10:
            raise ArithmeticError("Review energy sensitivity")
        out[label] = dict(factor=factor, coarse=coarse, fine=fine)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
