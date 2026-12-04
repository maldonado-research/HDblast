"""Check which scalar values the dormant parent histories visit at early and late times."""

import argparse
import json
import math
from decimal import Decimal, localcontext
from pathlib import Path

PARENT = Path(__file__).resolve().parents[2] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"
GRIDS = ("quad_mesh", "oct_mesh")
CASES = ("center", "half_positive")
START_RADIUS = 60.0


def as_pair(marker):
    return {name: marker[name] for name in ("t", "a", "phi")}


def close(actual, expected):
    if not math.isclose(actual, expected, rel_tol=1e-12):
        raise ValueError(f"Parent or arithmetic mismatch: {actual} vs {expected}")


def check_late_case(case, anchors, potential):
    # Use the raw holdout endpoint independently of the stored plateau momentum.
    end = case["final"]
    radius, phi, velocity = (end[key] for key in ("a", "phi", "pi"))
    momentum = radius**3 * velocity
    dust_mass = end["mass"] * end["action"]
    plateau = anchors["endpoint"]
    base = anchors["radius_6"]
    close(momentum, plateau["momentum"])
    close(phi, plateau["phi"])
    close(radius, plateau["a"])
    close(dust_mass / radius**3, plateau["neutral_energy_density"])
    if not (base["a"] < START_RADIUS < radius and end["H"] > 0 and base["H"] > 0
            and end["rho"] >= potential and end["mu"] >= 0
            and base["future_momentum_max_relative_error"] < 1e-8
            and 0 < base["future_lower"] <= phi <= base["future_upper"] < 0.36):
        raise ValueError("The inherited force-free interval or its expanding branch changed")

    min_rate = math.sqrt(potential * (2 + potential) - START_RADIUS**-2)
    travel = abs(momentum) / (3 * min_rate) * (START_RADIUS**-3 - radius**-3)
    # Check the same integral in endpoint variables with 60-digit arithmetic.
    with localcontext() as ctx:
        ctx.prec = 60
        r, v, a, V = map(lambda x: Decimal(str(x)), (radius, velocity, START_RADIUS, potential))
        independent = abs(v) * ((r / a)**3 - 1) / (3 * (V * (2 + V) - 1 / a**2).sqrt())
    close(travel, float(independent))
    other = phi - math.copysign(travel, momentum)
    return {
        "radius_end": radius, "phi_end": phi, "momentum": momentum,
        "field_direction": "increasing" if momentum > 0 else "decreasing",
        "max_travel": travel, "late_phi_interval": sorted([other, phi]),
        "derivative_floor_for_0p8_gain_change": 0.8 / travel,
        "dust_density_at_60": dust_mass / START_RADIUS**3,
        "dust_density_at_endpoint": dust_mass / radius**3,
        "dust_density_ratio": (radius / START_RADIUS)**3,
    }


def analyze():
    holdout = json.loads((PARENT / "holdout.json").read_bytes())
    plateau = json.loads((PARENT / "plateau.json").read_bytes())
    rows = {r["label"]: r for r in holdout["rows"]}
    potential = plateau["plateau_potential"]
    late = {}
    early = {}
    for grid in GRIDS:
        center = rows[f"{grid}_center"]
        # Stay inside the time interval between the two bracketed events.
        bounce = center["events"]["bounce"]["right"]
        prepare = center["events"]["prepare_up"]["left"]
        if not (bounce["t"] < prepare["t"] and bounce["phi"] < prepare["phi"]
                and 0 < bounce["H"] and 0 < prepare["H"]):
            raise ValueError("Early witnesses do not bracket expansion in time and field")
        early[grid] = {"after_bounce": as_pair(bounce), "before_prepare_up": as_pair(prepare)}
        for case in CASES:
            key = f"{grid}_{case}"
            late[key] = check_late_case(rows[key], plateau["rows"][key]["anchors"], potential)
            lo, hi = late[key]["late_phi_interval"]
            if not (bounce["phi"] < lo < hi < prepare["phi"]):
                raise ValueError("Early center ceases to cover the full later field interval")
        if late[f"{grid}_center"]["momentum"] * late[f"{grid}_half_positive"]["momentum"] >= 0:
            raise ValueError("The opposite late field directions were lost")

    gaps = {}
    for case in CASES:
        left, right = sorted(late[f"{grid}_{case}"]["late_phi_interval"] for grid in GRIDS)
        gaps[case] = right[0] - left[1]
        if gaps[case] <= 0:
            raise ValueError("The two grid intervals overlap")
    return {"start_radius": START_RADIUS, "plateau_potential": potential,
            "early_center_witnesses": early, "late": late, "intergrid_phi_gaps": gaps}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(analyze(), indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
