"""A necessary number of late activation events with arbitrary bulk radii."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"


def cap(angle):
    """Volume fraction of a spherical cap, avoiding cancellation at small angle."""
    x = np.asarray(angle)
    z = x * x
    series = (2 / (3 * np.pi)) * x**3 * (1 - z / 5 + 2 * z**2 / 105 - z**3 / 945)
    return np.where(x < 0.08, series, (x - np.sin(x) * np.cos(x)) / np.pi)


def clock_for_volume(volume, count, sin_rho):
    angle = brentq(lambda x: cap(x) - volume / count, 0.0, np.pi / 2, xtol=1e-16)
    return math.asin(sin_rho * math.sin(angle))


def expense(clock, count, sin_rho, radius, potential):
    angle = np.arcsin(np.sin(clock) / sin_rho)
    surviving = potential * (1 - count * cap(angle))
    return np.sqrt(surviving * (2 + surviving) - radius**-2) / (1 + surviving)


def continuous_threshold(radius, potential, target):
    sin_rho = radius / math.hypot(1, radius)
    if (
        target >= 1
        or ((1 - target) * potential) * (2 + (1 - target) * potential) <= radius**-2
    ):
        raise ValueError("Remaining vacuum does not ensure expansion until this target")

    def needed(count):
        upper = clock_for_volume(target, count, sin_rho)
        return (
            radius
            * quad(
                expense,
                0.0,
                upper,
                args=(count, sin_rho, radius, potential),
                epsabs=2e-15,
                epsrel=5e-14,
            )[0]
        )

    # Find the continuous count at which the optimistic inverse-radius budget
    # is used up. A count at or below this root cannot reach at finite a.
    count = brentq(lambda m: needed(m) - 1, 1000.0, 1e8, xtol=1e-8)
    return count


def bound(radius, potential, target):
    sin_rho = radius / math.hypot(1, radius)
    count = continuous_threshold(radius, potential, target)
    last_impossible = math.floor(count)

    # The integrand decreases monotonically on this interval. Certify the
    # reported integer using finite lower/upper Riemann sums at adjacent counts.
    def bracket(number):
        upper = clock_for_volume(target, number, sin_rho)
        start = expense(0.0, number, sin_rho, radius, potential)
        finish = expense(upper, number, sin_rho, radius, potential)
        # Accumulate in blocks to bound peak memory even for close thresholds.
        for power in range(14, 26):
            panels = 2**power
            step = upper / panels
            pieces = []
            for i in range(0, panels, 65536):
                j = min(i + 65536, panels)
                grid = np.arange(i + 1, j + 1) * step
                pieces.append(
                    float(np.sum(expense(grid, number, sin_rho, radius, potential)))
                )
            low = math.fsum(pieces) * step * radius
            high = low + (start - finish) * step * radius
            # Outward safety margin exceeds both floating-point and small-angle
            # series errors at the clock angles used in the certificate.
            if low > 1 + 1e-10 or high < 1 - 1e-10:
                return dict(panels=panels, lower=low - 1e-10, upper=high + 1e-10)
        raise ArithmeticError("Monotone quadrature did not resolve this integer")

    last = bracket(last_impossible)
    next_one = bracket(last_impossible + 1)
    if last["lower"] <= 1 or next_one["upper"] >= 1:
        raise ArithmeticError(
            "Whole-site lower limit disagrees with bounded quadrature"
        )
    return dict(
        converted_fraction_target=target,
        threshold_count=count,
        necessary_sites=last_impossible + 1,
        last_excluded_inverse_radius_budget=last,
        first_unexcluded_inverse_radius_budget=next_one,
    )


def calculate():
    rows = json.loads((PARENT / "holdout.json").read_text())["rows"]
    v = json.loads((PARENT / "plateau.json").read_text())["plateau_potential"]
    output = {}
    for row in rows:
        if row["status"] != "upper_radius_limit":
            continue
        state = row["final"]
        a0 = state["a"]
        if not 0 <= state["mu"] < a0**2:
            raise ValueError(
                "Optical comparison requires a regular endpoint and bounded mass"
            )
        initial_energy = (
            v + state["chi_energy"] + state["sheet"] + 0.5 * state["pi"] ** 2
        )
        targets = {"half_volume": 0.5}
        for n in (1, 2):
            targets[f"majority_{n}_efold"] = 1 - 0.5 * initial_energy / v * math.exp(
                -2 * n
            )
        output[row["label"]] = {
            name: bound(a0, v, target) for name, target in targets.items()
        }
    if len(output) != 4:
        raise ValueError("Incomplete parent endpoint inventory")
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(calculate(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
