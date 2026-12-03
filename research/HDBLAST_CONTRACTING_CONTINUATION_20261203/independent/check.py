"""Compare the frozen-field forecast and scalar work with the continued trajectory."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
FORECAST = runpy.run_path(str(HERE / "predict.py"))
FIELDS = ("t", "a", "phi", "pi", "wall_e", "wall_b", "K")
ENVELOPE = (HERE.parents[1] / "HDBLAST_POLARIZATION_20261121" /
            "parent/parent/parent/prior/prior/envelope/ENVELOPE.json")


def entry_drive(a, b, x):
    # The switch coefficient is V_DROP * (1 - critical_radius**4 / a**4)
    # when the bracket (magnetic flux squared minus electric term) is positive.
    flux = a*a*b
    electric = a*a*x
    critical_fourth = 0.5 * FORECAST["K_GAIN"] * (flux**2-electric**2) / FORECAST["V_DROP"]
    return {
        "wall_radius": a, "wall_b": b, "wall_e": x, "comoving_magnetic_flux": flux,
        "switch_coefficient": FORECAST["V_DROP"] - 0.5 * FORECAST["K_GAIN"] * (b*b-x*x),
        "critical_radius_at_measured_flux_and_electric_amplitude": max(0., critical_fourth)**0.25,
    }


def interpolate_event(trace, left, ordinate, value):
    y = trace[ordinate]
    fraction = (value - y[left]) / (y[left+1] - y[left])
    if not 0 <= fraction <= 1:
        raise ValueError(f"Unbracketed {ordinate} crossing")
    return {key: float(v[left] + fraction*(v[left+1] - v[left])) for key, v in trace.items()}


def section(trace, start, end):
    inside = (trace["t"] > start["t"]) & (trace["t"] < end["t"])
    return {key: np.r_[start[key], vals[inside], end[key]] for key, vals in trace.items()}


def work(band):
    k, pi, a = (band[key] for key in ("K", "pi", "a"))
    # Crossing weights follow the signed changes of coupling and log-radius.
    magnetic = -0.5 * np.trapezoid(band["wall_b"]**2, x=k)
    electric = 0.5 * np.trapezoid(band["wall_e"]**2, x=k)
    gravity = -3 * np.trapezoid(pi**2, x=np.log(a))
    potential_drop = FORECAST["V_DROP"] * (k[-1] - k[0]) / FORECAST["K_GAIN"]
    initial, final = 0.5*pi[0]**2, 0.5*pi[-1]**2
    return {
        "initial_scalar_kinetic_density": float(initial),
        "signed_magnetic_work": float(magnetic),
        "signed_electric_work": float(electric),
        "potential_drop": float(potential_drop),
        "contraction_work": float(gravity),
        "closing_residual": float(final-initial-magnetic-electric-potential_drop-gravity),
    }


def evaluate(trace, pred):
    t, phi, velocity = (trace[key] for key in ("t", "phi", "pi"))
    if not np.all(np.diff(t) > 0.) or not all(np.isfinite(v).all() for v in trace.values()):
        raise ValueError("Invalid live samples")
    start = FORECAST["START"]
    crossings = np.flatnonzero((t[1:] >= pred["parent_stop_time"]) &
                               (phi[:-1] < start) & (phi[1:] >= start))
    if not crossings.size:
        return {"parent_forecast": pred, "outcome": "no_preparation_entry_in_trace"}
    entry_id = crossings[0]
    entry = interpolate_event(trace, entry_id, "phi", start)
    flat = (t >= pred["parent_stop_time"]) & (t <= entry["t"])
    flat_a = trace["a"][flat]
    if flat_a.size < 2:
        raise ValueError("Insufficient flat-segment samples")
    p0 = pred["flat_segment_comoving_momentum"]
    momentum_drift = float(np.max(np.abs(flat_a**3*velocity[flat] / p0 - 1.)))
    result = {
        "parent_forecast": pred,
        "measured_entry_time": entry["t"],
        "sampled_radius_nonincreasing_to_entry": bool(np.all(np.diff(flat_a) <= 0.)),
        "entry_time_slack_against_conditional_limit": pred["latest_first_entry_if_still_contracting"] - entry["t"],
        "max_flat_comoving_momentum_fractional_drift": momentum_drift,
        "entry_scalar_velocity": entry["pi"],
        "entry_fields": entry_drive(entry["a"], entry["wall_b"], entry["wall_e"]),
    }
    turns = np.flatnonzero((velocity[entry_id+1:-1] > 0.) & (velocity[entry_id+2:] <= 0.))
    stop = entry_id + 1 + turns[0] if turns.size else t.size-1
    if np.any(phi[entry_id+1:stop+1] >= start + FORECAST["WIDTH"]):
        return dict(result, outcome="passed_entire_switch_on_first_encounter")
    if not turns.size:
        return dict(result, outcome="first_encounter_unresolved_in_trace")
    turn = interpolate_event(trace, stop, "pi", 0.)
    # The final scalar sample can lie past the maximum. Integrate the linearly
    # interpolated positive velocity to its zero instead of interpolating phi
    # across the maximum. Reconstruct K from the same prepared state.
    turn["phi"] = float(phi[stop] + 0.5*velocity[stop]*(turn["t"] - t[stop]))
    turn["K"] = float(entry["K"] + FORECAST["K_GAIN"]*FORECAST["switch"](turn["phi"]))
    band = section(trace, entry, turn)
    full = work(band)
    if np.any(np.diff(band["K"]) < -1e-8):
        raise ValueError("The first preparation rise is not monotone")
    half_indices = np.unique(np.r_[np.arange(0, len(band["t"]), 2), len(band["t"])-1])
    coarse = work({key: vals[half_indices] for key, vals in band.items()})
    stride_delta = max(abs(coarse[k] - full[k]) for k in ("signed_magnetic_work",
                                                          "signed_electric_work", "contraction_work"))
    return {
        **result,
        "outcome": "turned_within_preparation_switch",
        "measured_first_maximum_phi": turn["phi"],
        "turn_minus_frozen_forecast": turn["phi"] - pred["central_frozen_field_turn"],
        "turn_inside_frozen_sensitivity_interval": pred["frozen_sensitivity_turns"][0] <= turn["phi"] <= pred["frozen_sensitivity_turns"][1],
        "measured_first_turn_time": turn["t"],
        "turn_shell_radius": turn["a"],
        "turn_gauge_coupling": turn["K"],
        "first_turn_work": full,
        "largest_work_difference_on_alternate_samples": float(stride_delta),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path, default=FORECAST["PRIOR"])
    parser.add_argument("--envelope", type=Path, default=ENVELOPE)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    predictions = FORECAST["forecasts"](args.previous)
    prescribed = json.loads(args.envelope.read_bytes())["runs"]["mass_4e12_half_step"]
    rows = {}
    for case, pred in predictions.items():
        with np.load(args.traces / (case + ".npz")) as data:
            rows[case] = evaluate({key: data[key] for key in FIELDS}, pred)
    result = {
        "central_wall_magnetic_proxy": FORECAST["B_PROXY"],
        "central_wall_electric_proxy": 0.,
        "switch_B2_minus_E2_zero_force": 2*FORECAST["V_DROP"]/FORECAST["K_GAIN"],
        "prescribed_entry_fields": entry_drive(prescribed["prepare_radius"],
                                              prescribed["prepare_B"], prescribed["prepare_X"]),
        "runs": rows,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
