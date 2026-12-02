"""Bound the charged-particle kinetic density with causal electric-field return."""

import argparse
import json
from pathlib import Path

import numpy as np


PRIOR = Path(__file__).resolve().parents[2] / "HDBLAST_POSTBIRTH_LAUNCH_20261202"
MODE_SCALE = np.array([0.04 / np.sqrt(2.), 0.04 / np.sqrt(2.), 1.])


def cumulative(values):
    return np.r_[0., np.cumsum(values)]


def prepare(history, end):
    """Conservative integrals on each piecewise-linear proper-time interval."""
    knots = history["t"]
    if not knots[0] < end <= knots[-1] or np.any(np.diff(knots) <= 0):
        raise ValueError("Invalid proper-time coverage")
    t = np.r_[knots[knots < end], end]
    dt = np.diff(t)

    def at(name):
        return np.interp(t, knots, history[name])

    a, d, k, recoil = (at(key) for key in ("a", "D", "K", "R"))
    if (np.any(a <= 0) or d[0] != 0 or np.any(np.diff(d) < 0)
            or not np.all(k == k[0]) or k[0] <= 0):
        raise ValueError("Requires positive radius, nondecreasing birth weights and fixed coupling")
    prior_e = np.column_stack([at(key) for key in ("E1", "E2", "X")]) * MODE_SCALE
    prior_b = np.array([history[key][0] for key in ("B1", "B2", "B")]) * MODE_SCALE
    prior_i = np.column_stack([at(key) for key in ("I1", "I2", "incoming")]) * MODE_SCALE
    u0 = .5 * k[0] * a[0]**4 * (prior_e[0] @ prior_e[0] + prior_b @ prior_b)
    i2 = np.sum(prior_i**2, axis=1)
    # A linear vector interpolant's Euclidean norm is convex on each segment.
    min_a, max_a = np.minimum(a[:-1], a[1:]), np.maximum(a[:-1], a[1:])
    measure = 2 * dt * max_a**4
    nominal = cumulative(measure * np.maximum(i2[:-1], i2[1:]))
    birth = np.diff(d) * max_a * np.maximum(0., np.maximum(recoil[:-1], recoil[1:])-1)
    contraction = d[1:] * np.maximum(0., -np.diff(a))
    j = abs(float(history["charge_to_mass"])) * d[1:] / min_a
    return dict(t=t, a=a, cell_radius=min_a, initial=float(u0),
                reference_e=np.maximum.accumulate(np.linalg.norm(prior_e, axis=1)),
                norm_factor=np.sqrt(2/k[0]) / np.minimum.accumulate(a)**2,
                incident_norm=np.sqrt(nominal), radius_measure=np.sqrt(cumulative(measure)),
                other=cumulative(birth + contraction),
                current_clock=np.sqrt(2/k[0]) * cumulative(j*dt),
                current_squared=cumulative(.5*dt*j*j))


def envelope(path, gain, details=False):
    if not np.isfinite(gain) or gain < 0:
        raise ValueError("A nonnegative finite return gain is required")
    h = path["incident_norm"] + gain * path["radius_measure"] * path["reference_e"]
    b = gain * path["radius_measure"] * path["norm_factor"]
    if b[-1] >= 1:
        raise ValueError("The global energy bootstrap cannot close at this gain")
    room = 1 - b*b
    nonincident = path["initial"] + path["other"]
    incident_norm = (h + b * np.sqrt(h*h + room * nonincident)) / room
    incoming = incident_norm**2
    supply = nonincident + incoming
    # Invert the constraint on charge work with the mandatory radiated energy.
    z = path["current_squared"]
    base = path["other"] + np.sqrt(z) * incident_norm
    gap = np.maximum(supply - base, 0.)
    denominator = np.sqrt(z) + np.sqrt(z + 4*gap)
    root = np.divide(2*gap, denominator, out=np.zeros_like(gap), where=denominator > 0)
    outgoing_limit = np.minimum(supply, base + np.sqrt(z) * root)
    # Finite current also bounds work before the original field energy can be exhausted.
    initial_norm = np.sqrt(path["initial"])
    clock = np.minimum(initial_norm, path["current_clock"] / 2)
    speed_limit = path["other"] + incoming + clock * (2*initial_norm - clock)
    bound = np.minimum(speed_limit, outgoing_limit)
    cells = bound[1:] / path["cell_radius"]**4
    peak = int(np.argmax(cells))
    if not details:
        return float(cells[peak])
    limit_e = path["norm_factor"] * np.sqrt(supply)
    fixed_point_error = np.max(abs(incident_norm - h - b*np.sqrt(nonincident + incoming)))
    if fixed_point_error > 1e-11 * max(1., incident_norm[-1]):
        raise ValueError("Incident-energy quadratic check failed")
    return dict(full_window_density_upper=float(cells[peak]),
                peak_bound_age_interval=(path["t"][peak:peak+2]-path["t"][0]).tolist(),
                endpoint_density_upper=float(bound[-1] / path["a"][-1]**4),
                gross_incoming_comoving_upper=float(incoming[-1]),
                return_only_comoving_upper=float((gain*path["radius_measure"][-1] *
                                                  (path["reference_e"][-1]+limit_e[-1]))**2),
                physical_vector_return_peak_upper=float(gain*(path["reference_e"][-1]+limit_e[-1])),
                bootstrap_coefficient=float(b[-1]), bootstrap_h=float(h[-1]),
                nonincident_supply_upper=float(nonincident[-1]))


def crossing(path, target):
    """Bracket where this sufficient ceiling first reaches the original endpoint."""
    if envelope(path, 0) >= target:
        return None
    low = 0.
    high = (1 - 1e-8) / (path["radius_measure"][-1] * path["norm_factor"][-1])
    if envelope(path, high) <= target:
        raise ValueError("No sensitivity crossing inside the energy bootstrap domain")
    for _ in range(26):
        middle = .5*(low+high)
        if envelope(path, middle) < target:
            low = middle
        else:
            high = middle
    return dict(excluded_through_gain=low, ceiling_reaches_target_by_gain=high,
                upper_density_at_low=envelope(path, low), upper_density_at_high=envelope(path, high))


def calculate(histories, bulk):
    prior = json.loads((PRIOR / "budget/results.json").read_text())
    particle_rows = json.loads((PRIOR / "particles/results.json").read_text())["rows"]
    targets = {r["history"].split("_")[1]:r["kinetic_density"] for r in particle_rows
               if r["history"].startswith("a1000_") and "series" in r}
    if set(prior) != set(bulk["runs"]):
        raise ValueError("Geometry coverage differs from the six launch histories")
    rows = {}
    for name, recorded in sorted(prior.items()):
        with np.load(histories / (name + ".npz"), allow_pickle=False) as data:
            path = prepare(data, recorded["end"])
        transfer = bulk["runs"][name]
        ordinary_gain = transfer["characteristic_gain"]["I_peak_over_E_peak_upper"]
        gain = transfer["signed_characteristic_gain"]["I_peak_over_E_peak_upper"]
        if not 0 <= gain <= ordinary_gain:
            raise ValueError("The signed gain failed its comparison check")
        origin = envelope(path, 0., True)
        archived = recorded["full_interval_combined_ceiling"]["upper_bound"]
        # This implementation uses simple upper rectangular sums for every source.
        if not archived*(1-2e-11) <= origin["full_window_density_upper"] <= archived*(1+1e-4):
            raise ValueError("Zero-return check differs from the archived leakage/current bound")
        new = envelope(path, gain, True)
        if new["full_window_density_upper"] < origin["full_window_density_upper"]:
            raise ValueError("Allowing a return reduced the upper bound")
        result = dict(gain=gain, elapsed_age=float(path["t"][-1]-path["t"][0]),
                      archived_zero_return_density_upper=archived, zero_gain=origin, with_return=new,
                      unsigned_gain=ordinary_gain, unsigned_gain_density_upper=envelope(path, ordinary_gain))
        if name.startswith("a1001_"):
            target = targets[name.split("_")[1]]
            threshold = crossing(path, target)
            if threshold is None or gain >= threshold["excluded_through_gain"]:
                raise ValueError("The stronger-launch exclusion failed")
            result.update(original_prescribed_inflow_endpoint=target,
                          original_endpoint_divided_by_return_ceiling=target/new["full_window_density_upper"],
                          gain_sensitivity=threshold)
        rows[name] = result
    return {"runs": rows}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--histories", type=Path, required=True)
    cli.add_argument("--bulk", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    result = calculate(args.histories, json.loads(args.bulk.read_text()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n")
