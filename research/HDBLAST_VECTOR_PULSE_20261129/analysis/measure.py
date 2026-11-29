"""Measure angular memory at the endpoint and direct collision impulses during the pulse."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np


def endpoint(particles, angular):
    if particles.ndim != 2 or particles.shape[1] != 3 or not np.isfinite(particles).all():
        raise ValueError("Expected three finite momentum components per particle")
    momentum = np.linalg.norm(particles, axis=1)
    if np.any(momentum == 0):
        raise ValueError("Direction undefined for a particle at rest")
    energy = np.hypot(1, momentum)
    directions = particles / momentum[:, None]
    cutoff = np.quantile(energy, 0.90)
    hard = energy >= cutoff
    stress = (particles.T / energy) @ particles / energy.sum()
    shear = (particles[:, 2] ** 2 - momentum ** 2 / 3) / energy
    measures = {}
    for name, selected, weights in (
        ("by_number", slice(None), np.ones(len(momentum))),
        ("by_energy", slice(None), energy),
        ("hardest_tenth_by_number", hard, np.ones(np.count_nonzero(hard))),
    ):
        test = angular(directions[selected], weights)
        best = max(test["caps"], key=lambda item: item["any_boost_gap"])
        measures[name] = {
            "stationary_isotropic_gap": test["stationary_gap"],
            "moving_thermal_gap": best["any_boost_gap"],
            "cone_degrees": best["angle_degrees"],
            "retained_cones": best["retained_poles"],
            "observed_probability_floor": best["observed_floor"],
            "moving_thermal_probability_ceiling": best["target_ceiling"],
            "axisymmetric_fourth_moment_gap": test["natural_cyclic_axial_gap"],
        }
    return {
        "particles": len(momentum),
        "principal_pressures_over_energy": np.linalg.eigvalsh(stress).tolist(),
        "Q": float(shear.sum() / energy.sum()),
        "hardest_tenth_particles": int(hard.sum()),
        "hardest_tenth_energy_fraction": float(energy[hard].sum() / energy.sum()),
        "hardest_tenth_Q_contribution": float(shear[hard].sum() / energy.sum()),
        "orthogonal_copies": measures,
    }


def collision_impulses(tape, bounds):
    if tape.ndim != 2 or tape.shape[1] != 7 or not np.isfinite(tape).all():
        raise ValueError("Expected finite rows of seven floats per accepted event")
    _, channel, x, radius, energy, shear_jump, cosine = tape.T
    if (not np.isin(channel, [0, 1, 2]).all() or (x <= 0).any()
            or (radius <= 0).any() or (energy < 2).any() or (np.abs(cosine) > 1).any()):
        raise ValueError("Invalid collision record")
    pair_energy = radius * energy
    impulse = radius * shear_jump
    unlike = channel == 0
    near = unlike & (x > bounds[0]) & (x < bounds[1])
    subsets = {"all": np.ones(len(tape), dtype=bool), "unlike": unlike,
               "like": ~unlike, "unlike_in_J1_band": near}
    sums = {}
    for name, selected in subsets.items():
        kicks = impulse[selected]
        sums[name] = {
            "count": int(selected.sum()),
            "incident_pair_energy_sum": float(pair_energy[selected].sum()),
            "signed_shear_impulse_sum": float(kicks.sum()),
            "absolute_shear_impulse_sum": float(np.abs(kicks).sum()),
        }
    return sums


def write_report(study, runs, limits, output):
    angular = runpy.run_path(str(study / "triad/diagnose.py"))["angular"]
    results = {}
    for case, momenta, events in runs:
        data = np.load(momenta)
        try:
            values = endpoint(data["p"], angular)
        finally:
            data.close()
        rows = np.fromfile(events, dtype="=f8").reshape(-1, 7)
        results[case] = {"endpoint": values, "collisions": collision_impulses(rows, limits)}
    payload = {"unlike_J1_band_in_sqrt_s_over_M": list(limits), "runs": results}
    output.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", required=True, type=Path)
    parser.add_argument("--case", nargs=3, action="append", required=True,
                        metavar=("LABEL", "MOMENTA_NPZ", "EVENTS_BINARY"))
    parser.add_argument("--bounds", nargs=2, type=float, required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if len({case for case, _, _ in args.case}) != len(args.case) or not 0 < args.bounds[0] < args.bounds[1]:
        parser.error("Supply unique case labels and ordered positive energy bounds")
    write_report(args.axial, args.case, args.bounds, args.output)
