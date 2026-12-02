"""Bound particle kinetic energy using the interpolated radial histories before sampling births."""
import argparse
import json
from pathlib import Path
from runpy import run_path

import numpy as np


END = 7.05


def evaluate(history, bounds=None):
    """Use the native, piecewise-linear radius, cumulative daughter rest D, and birth R."""
    native = history["t"]
    if not (native[0] < END <= native[-1]) or not np.all(np.diff(native) > 0):
        raise ValueError("The radial time history must increase through the endpoint")
    time = np.append(native[native < END], END)

    def at(key):
        return np.interp(time, native, history[key])

    radius, rest, recoil = at("a"), at("D"), at("R")
    if not (np.all(radius > 0) and np.all(np.diff(radius) >= 0) and rest[0] == 0
            and np.all(np.diff(rest) >= 0) and np.all(recoil >= 0)):
        raise ValueError("Expected expanding radius, nondecreasing daughter rest from zero, and nonnegative recoil")

    # pairs.py uses p_star = sqrt(max(R**2 - 1, 0)). Thus each unit of daughter
    # rest at birth brings comoving kinetic energy a * max(R - 1, 0).
    native_intervals = len(time) - 1
    below = recoil[:-1] - 1
    above = recoil[1:] - 1
    crossing = np.flatnonzero(below * above < 0)
    fractions = -below[crossing] / (above[crossing] - below[crossing])
    time = np.sort(np.append(time, time[crossing] + fractions * np.diff(time)[crossing]))
    radius, rest = at("a"), at("D")
    kinetic_per_mass = np.maximum(at("R") - 1, 0)
    # Within each split interval, dD/dt is constant and a * (R-1)_+ is quadratic.
    radius_left, radius_right = radius[:-1], radius[1:]
    recoil_left, recoil_right = kinetic_per_mass[:-1], kinetic_per_mass[1:]
    endpoint_sum = radius_left * recoil_left + radius_right * recoil_right
    four_midpoint = (radius_left + radius_right) * (recoil_left + recoil_right)
    mass = np.diff(rest)
    birth = float(np.dot(mass, (endpoint_sum + four_midpoint) / 6))

    # Alternate exact polynomial integral, in terms of left values and slopes.
    da, dr = np.diff(radius), np.diff(kinetic_per_mass)
    integrated = radius_left * recoil_left + (radius_left * dr + recoil_left * da) / 2 + da * dr / 3
    np.testing.assert_allclose(birth, np.dot(mass, integrated), rtol=3e-14, atol=1e-16)
    if bounds is None:
        audit = run_path(str(Path(__file__).resolve().parent / "field_bound/audit.py"))["audit"]
        bounds = audit(history, END)
    if (bounds["time_end"], bounds["time_birth"]) != (END, float(time[0])):
        raise ValueError("Field quadrature uses a different time interval")

    transverse = bounds["transverse_early"]["stored_birth"] + bounds["transverse_late"]["stored_birth"]
    incident = bounds["all"]["incoming_energy"]
    axial_in = bounds["axial"]["incoming_energy"]
    return dict(initial_time=float(time[0]), end_time=END, native_intervals=native_intervals,
                recoil_threshold_crossings=len(crossing), cumulative_birth_rest=float(rest[-1]),
                final_rest_energy=float(rest[-1] * radius[-1]), birth_kinetic=birth,
                contraction_allowance=0., surviving_transverse_stored=transverse,
                all_incoming=incident, axial_incoming=axial_in,
                no_axial_store_kinetic_ceiling=birth + transverse + incident,
                neither_axial_input_kinetic_ceiling=birth + transverse + (incident - axial_in))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.history) as data:
        record = evaluate(data)
    args.output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
