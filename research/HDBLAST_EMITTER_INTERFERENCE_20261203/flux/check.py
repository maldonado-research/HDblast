"""Recover the shell magnetic flux from the electric field in each recorded history."""

import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import cumulative_trapezoid

HERE = Path(__file__).resolve().parent
COMMON_TIME = 0.04


def integrate(values, time):
    return cumulative_trapezoid(values, time, initial=0)


def measure(path):
    with np.load(path, allow_pickle=False) as trace:
        time, radius, rate, electric, magnetic = (
            trace[name] for name in ("t", "a", "H", "wall_e", "wall_b")
        )
    if time[0] != 0 or time[-1] < COMMON_TIME or np.any(np.diff(time) <= 0):
        raise ValueError(f"History does not span the common time: {path.name}")
    series = (time, radius, rate, electric, magnetic)
    if np.any(radius <= 0) or not all(np.isfinite(values).all() for values in series):
        raise ValueError(f"Invalid field or geometry in {path.name}")

    flux = radius**2 * magnetic
    flux_rate = 2 * radius * electric
    reconstructed = flux[0] + integrate(flux_rate, time)
    frozen = flux[0] + 2 * radius[0] * integrate(electric, time)
    # Integrating (a0/a) dF by parts gives an alternative calculation of the
    # fixed-initial-radius proxy that only needs the more slowly varying F and H.
    frozen_parts = radius[0] * (flux / radius + integrate(flux * rate / radius, time))
    denser = time <= COMMON_TIME
    early_error = np.max(np.abs(reconstructed[denser] - flux[denser]))
    if early_error > 1e-7:
        raise ValueError(f"Early electric integral misses the measured flux in {path.name}")

    def snapshot(at):
        return {
            "time": at,
            "radius": np.interp(at, time, radius),
            "measured_flux": np.interp(at, time, flux),
            "electric_integral": np.interp(at, time, reconstructed),
            "fixed_radius_electric_integral": np.interp(at, time, frozen),
            "fixed_radius_by_parts": np.interp(at, time, frozen_parts),
        }

    # Keep both endpoints in the coarsened archive even for an even sample count.
    half = np.unique(np.r_[np.arange(0, time.size, 2), time.size - 1])
    coarse = flux[0] + integrate(flux_rate[half], time[half])
    return {
        "common_time": snapshot(COMMON_TIME),
        "terminal": snapshot(time[-1]),
        "max_early_integral_residual": early_error,
        "max_full_integral_residual": np.max(np.abs(reconstructed - flux)),
        "max_full_integral_residual_half_samples": np.max(np.abs(coarse - flux[half])),
        "terminal_fixed_radius_by_parts_half_samples": radius[0]
        * (flux[-1] / radius[-1] + np.trapezoid((flux * rate / radius)[half], time[half])),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cases = runpy.run_path(str(HERE.parent / "runs/run.py"))["selection"]()
    rows = {}
    for grid, case in cases:
        label = f"{grid}_{case}"
        rows[label] = measure(args.traces / f"{label}.npz")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    serialized = json.dumps({"rows": rows}, indent=2, sort_keys=True, allow_nan=False)
    args.output.write_text(serialized + "\n")


if __name__ == "__main__":
    main()
