"""Can a passive metastable field stay exactly at rest on the inherited history?"""

import argparse
from itertools import product
import json
import math
from pathlib import Path

PARENT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203"
    / "runs"
)


def direction(record):
    electric, magnetic = record["X"], record["B"]
    norm = math.hypot(electric, magnetic)
    if norm == 0:
        raise ValueError("No orientation information in a field-free event")
    x, b = electric / norm, magnetic / norm
    return x * x - b * b, 2 * x * b


def forces(record, potential, barrier, excursion, axial):
    scale = 12 * potential / (1 - 2 * barrier)
    width = math.sqrt(scale * barrier) / 4
    saddle = width * barrier
    kinetic_slope = record["K"] * excursion / saddle
    x, b = record["X"], record["B"]
    force = kinetic_slope * (x * x - b * b) / 2 + 2 * axial * x * b
    # Stable form of the root of U_qq=0 between the minimum and barrier.
    xm = barrier / (1 + barrier + math.sqrt(1 - barrier + barrier**2))
    max_restoring = scale / width * xm * (xm - barrier) * (xm - 1)
    return dict(
        acceleration_at_false_minimum=force,
        maximum_bare_restoring=max_restoring,
        instantaneous_force_over_maximum_bare_restoring=force / max_restoring,
    )


def calculate(parent):
    holdout = json.loads((parent / "holdout.json").read_text())
    potential = json.loads((parent / "plateau.json").read_text())["plateau_potential"]
    report = {}
    for run in holdout["rows"]:
        if run["status"] != "upper_radius_limit":
            continue
        entrance, exit_ = (
            run["events"][name] for name in ("barrier_entry", "barrier_exit")
        )
        checks = []
        for first, last in product(("left", "right"), repeat=2):
            one, two = entrance[first], exit_[last]
            if not one["t"] < two["t"]:
                raise ValueError("Parent event ordering changed")
            u, w = direction(one), direction(two)
            inner = sum(a * b for a, b in zip(u, w))
            det = u[0] * w[1] - u[1] * w[0]
            # Unit-row singular values are sqrt(1±|inner|). The lower
            # singular-value direction has equal-magnitude outputs in two rows.
            minimax = math.sqrt((1 - abs(inner)) / 2)
            witness = (
                u[0] - math.copysign(1, inner) * w[0],
                u[1] - math.copysign(1, inner) * w[1],
            )
            length = math.hypot(*witness)
            coupling = tuple(value / length for value in witness)
            direct = max(
                abs(sum(a * b for a, b in zip(row, coupling))) for row in (u, w)
            )
            if (
                abs(det * det + inner * inner - 1) > 2e-14
                or abs(minimax - direct) > 2e-14
            ):
                raise ArithmeticError("Normalization or minimax identity failed")
            checks.append(
                {
                    "start_event_side": first,
                    "end_event_side": last,
                    "start_time": one["t"],
                    "end_time": two["t"],
                    "unit_rows": [u, w],
                    "normalized_determinant": det,
                    "minimum_worst_case_force_per_intensity_and_slope_norm": minimax,
                }
            )
        if min(abs(j["normalized_determinant"]) for j in checks) < 0.4:
            raise ArithmeticError(
                "Two sample orientations no longer separate the couplings"
            )
        snapshots = {}
        for name, event in (("barrier_entry", entrance), ("barrier_exit", exit_)):
            for side in ("left", "right"):
                r = event[side]
                if not math.isclose(r["K"], run["final"]["K"], rel_tol=1e-13):
                    raise ArithmeticError(
                        "Kinetic coefficient changed between the sampled and handoff states"
                    )
                snapshots[name + "_" + side] = {
                    "shell_time": r["t"],
                    "parent_scalar": r["phi"],
                    "old_kinetic_coefficient": r["K"],
                    "electric": r["X"],
                    "magnetic": r["B"],
                    "even_b_0p0002": forces(r, potential, 0.0002, 1.0, 0.0),
                    "axial_b_0p0003": forces(r, potential, 0.0003, 0.0, 2e5),
                }
        report[run["label"]] = {
            "orientation_pairs": checks,
            "recorded_snapshots": snapshots,
        }
    if len(report) != 4:
        raise ArithmeticError("Expected four parent runs")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(calculate(PARENT), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
