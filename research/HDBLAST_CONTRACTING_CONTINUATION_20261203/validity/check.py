"""Check the wall and bulk geometry on the continuation traces."""

import argparse
import json
from pathlib import Path

import numpy as np


def peak(values):
    return float(np.max(np.abs(values)))


def integral(values, time):
    return np.r_[0.0, np.cumsum((values[:-1] + values[1:]) * np.diff(time) / 2)]


def crossing(radius, threshold):
    return np.flatnonzero((radius[:-1] >= threshold) & (radius[1:] < threshold))


def vacuum_control(data, depth):
    # On the exact contracting pure-tension closed brane with initial a=2,
    # mu=4. Spatial coordinates increase from the wall into the retained bulk.
    time = data["t"]
    mass = 4.0
    a2 = mass - time**2
    if np.min(a2) <= 0:
        raise ValueError("The vacuum comparison lies outside the exact regular branch")
    a = np.sqrt(a2)
    radial = np.exp(-2 * depth)
    depth_term = mass * np.sinh(depth) ** 2
    r2 = a2 * radial + depth_term / a2
    r = np.sqrt(r2)
    lapse = a / r * (radial - depth_term / a2**2)
    h = -time / a2
    u = -time / a
    derivative = (-a2 * radial + mass / a2 * np.sinh(depth) * np.cosh(depth)) / r
    f = 1 + r2 - mass / r2
    marginal_radius_squared = (np.sqrt(1 + 4 * mass) - 1) / 2
    first_wall_squared = (
        marginal_radius_squared
        + np.sqrt(marginal_radius_squared**2 - 4 * radial * depth_term)
    ) / (2 * radial)
    tube_crossing = np.sqrt(mass - first_wall_squared)
    truth = dict(
        a=a,
        H=h,
        r=r,
        h=u / r,
        lapse=lapse,
        mu=np.full_like(a2, mass),
        mu_tube=np.full_like(a2, mass),
        R4=np.zeros_like(a2),
        K4=24 * (mass / a2**2) ** 2,
        f_min=f,
        f_node_r=r,
        f_node_rx=derivative,
        f_node_u=u,
    )
    errors = {k: peak(data[k] - v) for k, v in truth.items()}
    if max(errors.values()) > 2e-6:
        raise ValueError(f"Exact five-dimensional vacuum control failed {errors}")
    return dict(
        exact_empty_max_absolute_errors=errors,
        invariant_marginal_radius=float(np.sqrt(marginal_radius_squared)),
        tube_marginal_wall_time=float(tube_crossing),
        bulk_kretschmann_at_marginal=float(
            40 + 72 * mass**2 / marginal_radius_squared**4
        ),
        wall_marginal_time=float(np.sqrt(mass - marginal_radius_squared)),
        wall_radius_at_tube_marginal=float(np.sqrt(first_wall_squared)),
        end_time_minus_exact_first_tube_marginal=float(time[-1] - tube_crossing),
    )


def check(data):
    t, a, H, mu, rho, p = (
        data[k] for k in ("t", "a", "H", "mu", "wall_energy", "wall_pressure")
    )
    if np.any(np.diff(t) <= 0.0) or not np.all(
        np.isfinite(np.column_stack(list(data.values())))
    ):
        raise ValueError("Invalid recorded time or state")
    r, N = data["r"], data["lapse"]
    if min(np.min(a), np.min(r), np.min(N)) <= 0:
        raise ValueError("Wall or tube diagnostic outside its coordinates")
    pressure = data["wall_in"] ** 2 + data["wall_out"] ** 2 - 0.5 * data["wall_b"] ** 2
    flux = data["wall_in"] ** 2 - data["wall_out"] ** 2
    acceleration = (1 + rho) * (1 - 2 * rho - 3 * p) - 1 - mu / a**4 - 2 * pressure
    fried = H**2 + 1 / a**2 - rho * (2 + rho) - mu / a**4
    wall_F = 1 + a**2 - mu / a**2
    tube_F = 1 + r**2 - data["mu_tube"] / r**2
    theta_in, theta_back = 3 * (H - 1 - rho), 3 * (H + 1 + rho)
    ru, rx, at_r = (data[k] for k in ("f_node_u", "f_node_rx", "f_node_r"))
    f = data["f_min"]
    theta_node = (3 * (ru + rx) / at_r, 3 * (ru - rx) / at_r)
    norm2 = H**2 + 1 / a**2
    geometry_errors = dict(
        friedmann=peak(fried),
        wall_null_expansion_product=peak(theta_in * theta_back + 9 * wall_F / a**2),
        min_node_null_expansion_product=peak(
            theta_node[0] * theta_node[1] + 9 * f / at_r**2
        ),
        raychaudhuri_acceleration=peak(data["acc"] - acceleration),
        ricci_scalar=peak(data["R4"] - 6 * (acceleration + norm2)),
        kretschmann_scalar=peak(data["K4"] - 12 * (acceleration**2 + norm2**2)),
    )
    if (
        geometry_errors["friedmann"] > 1e-7
        or geometry_errors["min_node_null_expansion_product"] > 1e-8
        or geometry_errors["ricci_scalar"] > 1e-10 * (1 + peak(data["R4"]))
        or geometry_errors["kretschmann_scalar"] > 1e-10 * (1 + peak(data["K4"]))
    ):
        raise ValueError(f"Independent geometric constraints failed {geometry_errors}")

    # Integrated evolution uses measured stresses and wall proper time. The exact
    # starting data and the sampled stresses are the only anchors for these tests.
    derivs = {
        "mu": (-4 * a**4 * (pressure * H + flux * (1 + rho)), mu),
        "rho": (2 * flux - 3 * H * (rho + p), rho),
        "wall_velocity": (a * acceleration, a * H),
    }
    integration = {}
    old = crossing(a, 1.6)
    if not len(old):
        raise ValueError("Missing descending crossing of the previous radius cutoff")
    after_cut = slice(old[0] + 1, None)
    dec = np.unique(np.r_[np.arange(0, len(t), 2), len(t) - 1])
    for key, (rhs, native) in derivs.items():
        predicted = native[0] + integral(rhs, t)
        coarse = native[0] + integral(rhs[dec], t[dec])
        integration[key] = dict(
            maximum_absolute_residual=peak(native - predicted),
            when_decimated_by_two=peak(native[dec] - coarse),
            post_cutoff_maximum_absolute_residual=peak(
                (native - predicted)[after_cut] - (native - predicted)[old[0] + 1]
            ),
        )
    untrapped = (f > 0) & (data["rx_max"] < 0)
    max_mass_excess = (
        max(0.0, float(np.max((data["mu_tube"] - mu)[untrapped])))
        if untrapped.any()
        else None
    )
    energy = dict(
        min_wall_density=float(np.min(rho)),
        min_wall_null_energy=float(np.min(rho + p)),
        min_tension_inclusive_dominant_margin=float(np.min(1 + rho - np.abs(p - 1))),
        min_wall_mass=float(np.min(mu)),
        min_tube_mass=float(np.min(data["mu_tube"])),
        min_any_bulk_node_mass=float(np.min(data["bulk_mass_min"])),
        maximum_tube_mass_excess_on_untrapped_inward_slices=max_mass_excess,
    )

    if max_mass_excess is not None and max_mass_excess > 1e-7 * (1 + peak(mu)):
        raise ValueError("Tube mass exceeds wall mass on the untrapped inward branch")

    def snapshot(interpolator):
        grad = interpolator(f)
        pair = [interpolator(theta) for theta in theta_node]
        return dict(
            t=interpolator(t),
            a=interpolator(a),
            H=interpolator(H),
            min_F=grad,
            min_F_node_radius=interpolator(at_r),
            min_F_node_theta_into=pair[0],
            min_F_node_theta_back=pair[1],
            wall_F=interpolator(wall_F),
            tube_F=interpolator(tube_F),
            wall_theta_into=interpolator(theta_in),
            wall_theta_back=interpolator(theta_back),
            min_lapse=interpolator(data["lapse_min"]),
            mu_wall=interpolator(mu),
            wall_R4=interpolator(data["R4"]),
            wall_K4=interpolator(data["K4"]),
        )

    i = old[0]
    frac = (a[i] - 1.6) / (a[i] - a[i + 1])
    old_state = snapshot(lambda v: float(v[i] + frac * (v[i + 1] - v[i])))
    averaged = data["active"] > 0.5
    conditions = None
    if np.any(averaged):
        action, mass = data["parent_action"][averaged], data["parent_mass"][averaged]
        if np.min(mass) <= 0.0 or np.min(action) < 0.0:
            raise ValueError("Invalid averaged state")
        changes = np.diff(1.0 / mass)
        conditions = dict(
            max_abs_H_over_parent_mass=peak(H[averaged] / mass),
            max_sampled_abs_mass_rate_over_mass_squared=(
                peak(changes / np.diff(t[averaged])) if len(changes) else None
            ),
            min_action=float(np.min(action)),
            max_action=float(np.max(action)),
            relative_action_range=(
                float(np.ptp(action) / np.max(action)) if np.max(action) > 0 else None
            ),
        )
    return dict(
        old_cutoff=old_state,
        maximum_H_after_cutoff=float(np.max(H[after_cut])),
        terminal=snapshot(lambda v: float(v[-1])),
        geometry_errors=geometry_errors,
        sampled_integrated_equation_residuals=integration,
        energy_conditions=energy,
        averaging=conditions,
        trace_min_F=float(np.min(f)),
        trace_min_lapse=float(np.min(data["lapse_min"])),
        trace_min_radius=float(np.min(data["r_min"])),
        trace_max_inward_radius_derivative=float(np.max(data["rx_max"])),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", type=Path, required=True)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    live = json.loads(args.live.read_text())
    rows = {}
    keys = (
        "t a H mu wall_energy wall_pressure r lapse h f_node_u f_node_rx f_node_r f_min "
        "wall_in wall_out wall_b acc R4 K4 mu_tube rx_max bulk_mass_min active parent_action "
        "parent_mass lapse_min r_min"
    ).split()
    for row in live["rows"]:
        label = row["label"]
        with np.load(args.traces / (label + ".npz"), allow_pickle=False) as trace:
            data = {k: trace[k] for k in keys}
        if row["status"] == "neutral_drive_return":
            # The first accepted state beyond the edge no longer has closed parent
            # dynamics. Quote the actual left endpoint and audit only through it.
            edge = row["events"]["drive_return"]["left"]["t"]
            in_domain = data["t"] <= edge
            data = {k: v[in_domain] for k, v in data.items()}
            if data["t"][-1] != edge:
                raise ValueError("Missing last accepted pre-return state")
        value = check(data)
        value["terminal_state"] = (
            "last_valid_before_drive_return"
            if row["status"] == "neutral_drive_return"
            else row["status"]
        )
        if label == "nominal_empty":
            control = vacuum_control(data, 0.002)
            exact = control["tube_marginal_wall_time"]
            left, right = (row["events"]["guard"][s]["t"] for s in ("left", "right"))
            if not (
                left <= exact <= right
                and row["guard_left"]["f_min"] > 0
                and row["guard_right"]["f_min"] <= 0
                and row["guard_right"]["u"] < 0
            ):
                raise ValueError(
                    "The bracket must contain the exact empty-tube future marginal sphere"
                )
            control["recorded_marginal_time_bracket"] = [left, right]
            value["vacuum_control"] = control
        rows[label] = value
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps({"rows": rows}, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
