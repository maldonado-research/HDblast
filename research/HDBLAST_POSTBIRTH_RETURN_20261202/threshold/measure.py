"""Necessary incident fluence for a fixed postbirth history to achieve a target kinetic density."""

import argparse
import json
from pathlib import Path

import numpy as np


PREVIOUS = "HDBLAST_POSTBIRTH_LAUNCH_20261202"
MESHES = ("native", "double", "quad")
MODE_SCALE = np.array([.04 / np.sqrt(2), .04 / np.sqrt(2), 1.])


def least_fluence(storage, required_work, clock):
    """Invert w <= sqrt(Z) [sqrt(P) + sqrt(U0 + P - w)], subject to nonnegative terms."""
    work = np.maximum(np.asarray(required_work, dtype=float), 0.)
    clock = np.asarray(clock, dtype=float)
    if storage < 0 or np.any(clock < 0) or not np.all(np.isfinite(work)):
        raise ValueError("Invalid storage, requirement or nonnegative current clock")
    work, clock = np.broadcast_arrays(work, clock)
    # P must also satisfy storage + P >= w.
    remaining = storage - work
    minimum = np.maximum(-remaining, 0.)
    positive = clock > 0
    ratio = np.divide(work, np.sqrt(clock), out=np.zeros_like(work), where=positive)
    active = positive & (ratio > np.sqrt(np.abs(remaining)))
    root = np.zeros_like(work)
    root[active] = .5 * (ratio[active] - remaining[active] / ratio[active])
    return np.where((~positive) & (work > 0), np.inf, np.maximum(minimum, root**2))


def invert_checks():
    # Compare the analytic inverse to bisection of the original inequality,
    # including vanishing exposures and energy-limited solutions.
    for storage in (0., 1., 30.):
        for work in (0., .001, 1., 2., 100.):
            for clock in (0., .01, 1., 1000.):
                got = float(least_fluence(storage, work, clock))
                if clock == 0:
                    expected = 0. if work == 0 else np.inf
                else:
                    def feasible(probe):
                        residual = storage + probe - work
                        return residual >= 0 and np.sqrt(clock) * (np.sqrt(probe) + np.sqrt(residual)) >= work
                    lo, hi = 0., max(1., work, work**2 / clock)
                    if not feasible(hi):
                        raise ValueError("Bisection failed to bracket")
                    for _ in range(125):
                        midpoint = (lo + hi) / 2
                        if feasible(midpoint):
                            hi = midpoint
                        else:
                            lo = midpoint
                    expected = hi
                np.testing.assert_allclose(got, expected, rtol=1.e-11, atol=1.e-16)


def reference_fluence(t, a, components):
    # On a native segment the integrand 2 a^4 |I|^2 has degree at most six.
    delta_t = np.diff(t)
    increment = np.zeros_like(delta_t)
    for node, weight in zip(*np.polynomial.legendre.leggauss(4)):
        frac = (node + 1) / 2
        radius = a[:-1] + frac * np.diff(a)
        wave = components[:-1] + frac * np.diff(components, axis=0)
        increment += delta_t * weight * radius**4 * (wave * wave).sum(axis=1)
    return np.cumsum(increment)


def required(history, endpoint, density):
    knots = history["t"]
    if not knots[0] < endpoint <= knots[-1] or np.any(np.diff(knots) <= 0) or density <= 0:
        raise ValueError("Invalid proper-time domain or target density")
    t = np.r_[knots[knots < endpoint], endpoint]

    def read(name):
        return np.interp(t, knots, history[name])

    a, d, recoil = (read(key) for key in ("a", "D", "R"))
    k = history["K"]
    if np.any(np.diff(d) < 0) or np.any(a <= 0) or d[0] != 0 or k[0] <= 0 or np.any(k != k[0]):
        raise ValueError("Uncertified radius, charge supply or wall response")
    electric = MODE_SCALE * np.array([read(key)[0] for key in ("E1", "E2", "X")])
    magnetic = MODE_SCALE * np.array([read(key)[0] for key in ("B1", "B2", "B")])
    storage = .5 * k[0] * a[0]**4 * (electric @ electric + magnetic @ magnetic)
    amin = np.minimum(a[:-1], a[1:])
    amax = np.maximum(a[:-1], a[1:])
    # Upper Darboux sums for the squared available current and supplied birth/contraction work.
    max_current = abs(float(history["charge_to_mass"])) * d[1:] / amin
    clock = np.cumsum(.5 * np.diff(t) * max_current**2)
    max_recoil = np.maximum(np.maximum(recoil[:-1], recoil[1:]) - 1, 0.)
    nonfield = np.cumsum(np.diff(d) * amax * max_recoil + d[1:] * np.maximum(-np.diff(a), 0.))
    incoming = MODE_SCALE * np.column_stack([read(key) for key in ("I1", "I2", "incoming")])
    ref_fluence = reference_fluence(t, a, incoming)

    def thresholds(radius):
        total = least_fluence(storage, density * radius**4 - nonfield, clock)
        additional = np.maximum(0., np.sqrt(total) - np.sqrt(ref_fluence))**2
        return total, additional

    cell_total, cell_delta = thresholds(amin)
    endpoint_total, endpoint_delta = (float(x[-1]) for x in thresholds(a[1:]))
    idx = int(np.argmin(cell_delta))
    return {
        "target_local_kinetic_density": float(density),
        "initial_comoving_field_energy": float(storage),
        "reference_incoming_fluence": float(ref_fluence[-1]),
        "endpoint_total_fluence_lower": endpoint_total,
        "endpoint_adder_fluence_lower": endpoint_delta,
        "any_time_total_fluence_lower": float(np.min(cell_total)),
        "any_time_adder_fluence_lower": float(cell_delta[idx]),
        "lower_envelope_minimum_age_cell": [float(t[idx] - t[0]), float(t[idx+1] - t[0])],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--histories", type=Path, required=True)
    parser.add_argument("--budget", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    archived = args.research / PREVIOUS
    runs = json.loads((archived / "particles/results.json").read_bytes())["rows"]
    parent = json.loads((archived / "parent/results.json").read_bytes())["runs"]
    checks = json.loads((archived / "budget/results.json").read_bytes())
    envelope = json.loads(args.budget.read_bytes())["runs"]
    invert_checks()
    results = {}
    for mesh in MESHES:
        target, = (r["kinetic_density"] for r in runs if r["history"] == "a1000_"+mesh and "series" in r)
        label = "a1001_" + mesh
        with np.load(args.histories / (label+".npz"), allow_pickle=False) as history:
            row = required(history, parent[label]["matched_end"], target)
        np.testing.assert_allclose(row["reference_incoming_fluence"], sum(checks[label]["inward_comoving_by_axis"]),
                                   rtol=5e-12, atol=1e-19)
        # Total incident wave = parent input + linear collar return on the changed
        # wall field + a freely added wall characteristic. The bootstrap continues
        # to allow the changed field to grow as the extra driver supplies energy.
        terms = envelope[label]["with_return"]
        base = terms["bootstrap_h"]
        gain = terms["bootstrap_coefficient"]
        available = terms["nonincident_supply_upper"]
        if not (0 <= gain < 1 and available >= row["initial_comoving_field_energy"] and base >= 0):
            raise ValueError("Invalid input to the independent-drive inequality")
        for scope in ("any_time", "endpoint"):
            norm = np.sqrt(row[scope+"_total_fluence_lower"])
            added = max(0., norm - base - gain * np.hypot(np.sqrt(available), norm))
            row[scope+"_independent_drive_fluence_lower"] = float(added**2)
        results[label] = row
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
