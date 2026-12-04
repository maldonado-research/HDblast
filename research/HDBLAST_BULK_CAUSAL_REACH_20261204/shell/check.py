"""Compare bulk light cones with the constant-density shell in global AdS5."""

import argparse
import json
from math import asin, atan, ceil, cos, degrees, hypot, pi, sin, sqrt
from pathlib import Path

from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
PLATEAU = (
    HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs" / "plateau.json"
)
FRACTIONS = (0.25, 0.3923, 0.5)


def clocks(u, density):
    """Residual angular travel and Killing time from inverse radius u to infinity."""
    s = density * (2 + density)
    if not 0 <= u < sqrt(s):
        raise ValueError(
            "Comparison shell must already be on its expanding outer branch"
        )
    return asin(u / sqrt(s)), atan((1 + density) * u / sqrt(s - u * u))


def check_distance_identity(u0, u, density):
    """Direct radial quadratures and an independent hemisphere distance at finite radius."""
    s = density * (2 + density)
    angle, time = clocks(u0, density)
    remaining_angle, remaining_time = clocks(u, density)
    angle -= remaining_angle
    time -= remaining_time
    qa = quad(lambda z: 1 / sqrt(s - z * z), u, u0)[0]
    qt = quad(lambda z: (1 + density) / ((1 + z * z) * sqrt(s - z * z)), u, u0)[0]
    # rho = pi/2 - atan(u). Haversine form remains accurate at late times.
    sin_rho_product = 1 / (hypot(1, u0) * hypot(1, u))
    haversine = (
        sin((atan(u0) - atan(u)) / 2) ** 2 + sin_rho_product * sin(angle / 2) ** 2
    )
    distance = 2 * asin(sqrt(haversine))
    if max(abs(qa - angle), abs(qt - time), abs(distance - time)) > 8e-12:
        raise ArithmeticError("Constant-density cone comparison failed")


def witness(a0, mass, potential, q):
    """Uniform angular upper bound for all endpoints before the first q crossing."""
    u0 = 1 / a0
    density = (1 - q) * potential
    angle, time = clocks(u0, density)
    deficit = mass / (a0 * a0 * (1 + a0 * a0))
    if not 0 <= deficit < 1:
        raise ValueError("Static exterior with nonnegative mass is required")
    sin_rho0 = 1 / hypot(1, u0)
    # Compute (1-deficit)^(-2)-1 without binary cancellation.
    stretch = deficit * (2 - deficit) / (1 - deficit) ** 2
    upper_haversine = sin(angle / 2) ** 2 + stretch * (time / (2 * sin_rho0)) ** 2
    clock_limit = time / (1 - deficit)
    if not upper_haversine < 1 or not clock_limit < pi:
        raise ValueError("Witness reached the angular or optical-time domain boundary")
    upper = 2 * asin(sqrt(upper_haversine))
    cap = (upper - sin(upper) * cos(upper)) / pi
    independent_cap = (2 / pi) * quad(lambda z: sin(z) ** 2, 0, upper)[0]
    count = ceil(q / cap)
    if abs(independent_cap / cap - 1) > 2e-10 or ceil(q / independent_cap) != count:
        raise ArithmeticError("Independent cap-volume quadrature changed the bound")

    s = density * (2 + density)
    for end in (0.99 * u0, u0 / 2, u0 / 8, 0.0):
        check_distance_identity(u0, end, density)

        def shell_time(z, energy):
            fscaled = 1 + z * z - mass * z**4
            return (1 + energy) / (
                fscaled * sqrt(energy * (2 + energy) - z * z + mass * z**4)
            )

        # Positive dust is an additional time-varying density for the clock check.
        frozen = quad(lambda z: shell_time(z, density), end, u0)[0]
        dust = quad(
            lambda z: shell_time(z, density + potential * (z / u0) ** 3), end, u0
        )[0]
        pure_time = quad(
            lambda z: (1 + density) / ((1 + z * z) * sqrt(s - z * z)), end, u0
        )[0]
        if (
            not dust <= frozen + 1e-13
            or not frozen <= pure_time / (1 - deficit) + 1e-13
        ):
            raise ArithmeticError(
                "Positive-mass shell exceeded its causal clock budget"
            )

    return dict(
        converted_fraction=q,
        bulk_mass=mass,
        starting_radius=a0,
        potential_floor=density,
        maximum_metric_deficit=deficit,
        comparison_shell_angle_rad=angle,
        optical_time_upper=clock_limit,
        bulk_angle_upper_rad=upper,
        bulk_angle_upper_deg=degrees(upper),
        maximum_cap_fraction=cap,
        required_sites_real=q / cap,
        minimum_sites=count,
    )


def calculate():
    rows = {}
    data = json.loads(PLATEAU.read_bytes())
    for name, case in data["rows"].items():
        anchors = case.get("anchors") or {}
        if not {"radius_3", "radius_6", "endpoint"} <= anchors.keys():
            continue
        rows[name] = {}
        for stage in ("radius_3", "radius_6", "endpoint"):
            sample = anchors[stage]
            rows[name][stage] = [
                witness(sample["a"], sample["mu"], data["plateau_potential"], q)
                for q in FRACTIONS
            ]
    if len(rows) != 4:
        raise ValueError("Expected the two expanding preparations at both resolutions")
    onset_test = witness(2.65, 0.64, data["plateau_potential"], 0.275)
    if onset_test["minimum_sites"] != 2:
        raise ArithmeticError(
            "The one-site exclusion did not hold at the reference radius"
        )
    return dict(
        model="fixed nonnegative exterior mass in static global Schwarzschild-AdS5",
        hypothetical_single_origin_cutoff=onset_test,
        plateau_potential=data["plateau_potential"],
        cases=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    dest = parser.parse_args().output
    result = calculate()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
