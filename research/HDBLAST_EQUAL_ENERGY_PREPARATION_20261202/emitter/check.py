"""Reconstruct the incident pulse and its proper-clock moments on the emitting tube."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import expit

STOP = 3 + np.log(39) / 4 + 0.0625


def taper(x):
    y = np.empty_like(x)
    y[x <= 0] = 0.0
    y[x >= 1] = 1.0
    interior = (x > 0) & (x < 1)
    z = x[interior]
    y[interior] = expit(1 / (1 - z) - 1 / z)
    return y


def profile(phase):
    s = np.asarray(phase, dtype=float)
    z = 4 * (s - 3.0)
    return np.sqrt(expit(z)) * expit(-z) * taper(s / 0.35) * taper((STOP - s) / 0.125)


def derivative(s):
    def step_slope(x):
        if x <= 0.0 or x >= 1.0:
            return 0.0
        z = 1 / (1 - x) - 1 / x
        return expit(z) * expit(-z) * (1 / (1 - x) ** 2 + 1 / x**2)

    increasing = expit(4 * (s - 3))
    decreasing = expit(-4 * (s - 3))
    carrier = np.sqrt(increasing) * decreasing
    left, right = np.asarray(s / 0.35), np.asarray((STOP - s) / 0.125)
    up, down = taper(left), taper(right)
    return carrier * (
        (2 * decreasing - 4 * increasing) * up * down
        + step_slope(left) * down / 0.35
        - up * step_slope(right) / 0.125
    )


def integral(moment, power):
    def integrand(x):
        return float(x**moment * profile(x) ** power)

    return quad(
        integrand, 0.0, STOP, epsabs=1e-13, epsrel=1e-13, points=[0.35, STOP - 0.125], limit=200
    )[0]


def moments(sigma, radii, width, onset, dose, norm):
    # Linear radius reconstruction and Gaussian integration of the actual nonlinear
    # waveform at eight nodes in every recorded interval inside the pulse.
    end = onset + width * STOP
    breaks = onset + width * np.array([0.0, 0.35, STOP - 0.125, STOP])
    grid = np.union1d(breaks, sigma[(sigma > onset) & (sigma < end)])
    half = 0.5 * np.diff(grid)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    clock = grid[:-1, None] + half[:, None] * (1 + nodes)
    radius = np.interp(clock, sigma, radii)
    inc = np.sqrt(dose / width) * profile((clock - onset) / width) / norm
    weights = half[:, None] * weights
    flux = weights * 2 * radius**3 * inc**2
    energy = np.sum(flux)
    centroid = np.sum(clock * flux) / energy
    rms = np.sqrt(np.sum((clock - centroid) ** 2 * flux) / energy)
    return dict(
        energy=float(energy),
        centroid=float(centroid),
        rms=float(rms),
        area=float(np.sum(weights * inc)),
        fluence=float(np.sum(weights * 2 * inc**2)),
    )


def examine(row, archive, norm, unit_area, rms_frequency):
    with np.load(archive, allow_pickle=False) as z:
        sigma, radii, recorded_inc, recorded_energy = (
            z[k] for k in ("sigma", "radius", "incident", "emitted")
        )
        width, onset, dose = (float(z[k]) for k in ("duration", "onset", "dose"))
        if abs(float(z["norm"]) / norm - 1) > 5e-13 or abs(float(z["shape_stop"]) - STOP) > 1e-14:
            raise ValueError("The traced waveform constants disagree with independent quadrature")
    if (
        sigma[0] != 0
        or np.any(np.diff(sigma) <= 0.0)
        or np.min(radii) <= 0.0
        or sigma[-1] < onset + width * STOP
        or recorded_inc[-1] != 0.0
        or abs(row["source_duration"] / width - STOP) > 1e-13
        or onset != row["onset"]
    ):
        raise ValueError("The trace must cover one complete registered pulse")
    predicted_inc = np.sqrt(dose / width) * profile((sigma - onset) / width) / norm
    point_error = np.max(abs(predicted_inc - recorded_inc)) / np.max(recorded_inc)
    if point_error > 5e-12:
        raise ValueError(f"Incident field differs at the emitter for {row['label']}")
    measured = moments(sigma, radii, width, onset, dose, norm)
    coarse = np.r_[np.arange(0, len(sigma) - 1, 2), len(sigma) - 1]
    coarse_energy = moments(sigma[coarse], radii[coarse], width, onset, dose, norm)["energy"]
    target = row["proper_energy_target"]
    actual = row["emitted_proper_energy"]
    reconstruction_error = measured["energy"] / actual - 1.0
    area_error = measured["area"] / (unit_area * np.sqrt(dose * width)) - 1.0
    fluence_error = measured["fluence"] / dose - 1.0
    if (
        abs(recorded_energy[-1] / actual - 1) > 1e-12
        or abs(actual / target - 1) > 1e-12
        or abs(reconstruction_error) > 5e-9
        or abs(fluence_error) > 1e-11
        or abs(area_error) > 1e-11
    ):
        raise ValueError(
            (
                "Source integral failed",
                row["label"],
                reconstruction_error,
                fluence_error,
                area_error,
            )
        )
    return dict(
        label=row["label"],
        signed_field_integral=measured["area"],
        proper_fluence_without_area=measured["fluence"],
        geometric_energy=measured["energy"],
        waveform_rms_angular_frequency=float(rms_frequency / width),
        energy_centroid=measured["centroid"],
        energy_rms_width=measured["rms"],
        maximum_relative_to_peak_field_error=float(point_error),
        integrated_energy_relative_to_native=reconstruction_error,
        doubled_sampling_interval_energy_shift=coarse_energy / measured["energy"] - 1.0,
        geometric_energy_relative_to_target=measured["energy"] / target - 1.0,
        signed_field_integral_relative_to_analytic=area_error,
        fluence_relative_to_prescribed=fluence_error,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=Path, required=True)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = json.loads(args.scan.read_text())["rows"]
    norm = np.sqrt(2 * integral(0, 2))
    unit_area = integral(0, 1) / norm
    normalized_centroid = integral(1, 2) * 2 / norm**2
    normalized_rms = np.sqrt(integral(2, 2) * 2 / norm**2 - normalized_centroid**2)
    slope_norm = quad(
        lambda s: derivative(s) ** 2,
        0.0,
        STOP,
        points=[0.35, STOP - 0.125],
        epsrel=1e-12,
        epsabs=1e-12,
    )[0]
    rms_frequency = np.sqrt(2 * slope_norm) / norm
    records = [
        examine(row, args.traces / (row["label"] + ".npz"), norm, unit_area, rms_frequency)
        for row in rows
    ]
    output = dict(
        normalization=float(norm),
        unit_signed_field_area=float(unit_area),
        waveform_rms_angular_frequency_times_width=float(rms_frequency),
        unweighted_fluence_centroid_phase=float(normalized_centroid),
        static_radius_reversal_delay_over_width=float(2 * normalized_centroid - STOP),
        unweighted_fluence_rms_width_phase=float(normalized_rms),
        rows=records,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
