"""Predict radiation from every equal-energy rest displacement on a stationary source."""

import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm, solve_continuous_lyapunov

PARENT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_POLARIZATION_EMITTER_20261203/live/run.py"
)
REST = np.eye(4)[:, :2]


def rest_states(k):
    """Two mirror pairs and the calibrated launch in normalized energy coordinates."""
    reflected = np.array([1 - k**2, 2 * k]) / (1 + k**2)
    maximum = np.array([1, k]) / np.hypot(1, k)
    return {
        "baseline": np.array([1.0, 0.0]),
        "reflected_plus": reflected,
        "reflected_minus": reflected * [1, -1],
        "maximum_plus": maximum,
        "maximum_minus": maximum * [1, -1],
    }


def time_integration(frequencies, couplings, fast_period):
    """Integrate two basis launches and their wave products in source time."""

    def rhs(time, state):
        position, velocity = state[:8].reshape(2, 2, 2)
        wave = -couplings @ velocity / 2
        position_rate = frequencies[:, None] * velocity
        velocity_rate = -frequencies[:, None] * position + np.outer(couplings, wave)
        flux = np.outer(wave, wave).ravel()
        return np.r_[
            position_rate.ravel(),
            velocity_rate.ravel(),
            wave,
            flux,
            time * flux,
            time**2 * flux,
        ]

    initial = np.r_[REST.ravel(), np.zeros(14)]
    run = solve_ivp(
        rhs,
        (0, 100),
        initial,
        method="DOP853",
        rtol=2e-12,
        atol=1e-14,
        max_step=0.125,
        t_eval=[fast_period, 100.0],
    )
    if not run.success or np.linalg.norm(run.y[:8, -1]) > 1e-12:
        raise ValueError(
            "The independent time integration failed to exhaust the source"
        )
    return (
        run.y[8:10, -1],
        run.y[10:, -1].reshape(3, 2, 2),
        4 * run.y[10:14, 0].reshape(2, 2),
    )


def calculate():
    settings = runpy.run_path(str(PARENT))
    low_coupling = settings["TWO_MODE_G1"]
    clock = settings["TWO_MODE_SCALE"]
    target_fluence = settings["ISOLATED_FLUENCE"]
    frequencies = np.array([1.0, 4.0])
    couplings = np.array([low_coupling, 3.0])
    omega = np.diag(frequencies)
    generator = np.block(
        [[np.zeros((2, 2)), omega], [-omega, -np.outer(couplings, couplings) / 2]]
    )
    output = np.r_[np.zeros(2), -couplings / 2]
    if np.max(np.linalg.eigvals(generator).real) >= 0:
        raise ValueError("An undamped mode would invalidate the infinite-time moments")

    # Integration by parts gives a Lyapunov equation for each intensity moment.
    flux = solve_continuous_lyapunov(generator.T, -np.outer(output, output))
    first = solve_continuous_lyapunov(generator.T, -flux)
    second = solve_continuous_lyapunov(generator.T, -2 * first)
    moments = np.array([m[:2, :2] for m in (flux, first, second)])
    area = couplings / (2 * frequencies)
    np.testing.assert_allclose(flux, np.eye(4) / 4, rtol=0, atol=3e-13)
    np.testing.assert_allclose(
        -output @ np.linalg.solve(generator, REST), area, atol=3e-14
    )

    # Fraction radiated into both directions, measured after one fast-mode period.
    fast_period = 2 * np.pi / frequencies[1]
    transition = expm(generator * fast_period) @ REST
    fraction = np.eye(2) - transition.T @ transition
    eigenvalues, directions = np.linalg.eigh(fraction)
    # Choose the common-sign convention with positive first-mode displacement.
    directions *= np.sign(directions[0])
    area_ode, moments_ode, fraction_ode = time_integration(
        frequencies, couplings, fast_period
    )
    np.testing.assert_allclose(area_ode, area, rtol=1e-10, atol=1e-13)
    np.testing.assert_allclose(moments_ode, moments, rtol=4e-10, atol=1e-13)
    np.testing.assert_allclose(fraction_ode, fraction, rtol=4e-10, atol=1e-13)

    k = area[1] / area[0]
    states = rest_states(k)
    records = {}
    for name, direction in states.items():
        np.testing.assert_allclose(direction @ direction, 1, atol=4e-16, rtol=0)
        energy_moments = np.einsum("i,kij,j->k", direction, moments, direction)
        mean = energy_moments[1] / energy_moments[0]
        width = np.sqrt(energy_moments[2] / energy_moments[0] - mean**2)
        records[name] = {
            "direction": direction.tolist(),
            "source_mode_energy_fractions": (direction**2).tolist(),
            "signed_area_over_baseline": float(area @ direction / area[0]),
            "signed_area": float(
                2 * np.sqrt(target_fluence / clock) * (area @ direction)
            ),
            "fluence": float(4 * target_fluence * energy_moments[0]),
            "intensity_centroid": float(mean / clock),
            "intensity_rms_width": float(width / clock),
            "radiated_fraction_at_fast_period": float(direction @ fraction @ direction),
        }

    reflected = records["reflected_plus"]
    baseline = records["baseline"]
    null_area = np.array([k, -1.0]) / np.hypot(k, 1)
    np.testing.assert_allclose(area @ null_area, 0, atol=2e-16)
    np.testing.assert_allclose(
        reflected["signed_area"], baseline["signed_area"], rtol=4e-16
    )
    max_area = np.hypot(1, k)
    np.testing.assert_allclose(
        records["maximum_plus"]["signed_area_over_baseline"], max_area
    )
    return {
        "frequency_scale": clock,
        "couplings_in_scaled_time": couplings.tolist(),
        "isolated_fluence": target_fluence,
        "signed_area_coefficient_ratio": float(k),
        "max_abs_area_over_baseline": float(max_area),
        "zero_area_direction": null_area.tolist(),
        "reflected_plus_over_baseline_rms_width": reflected["intensity_rms_width"]
        / baseline["intensity_rms_width"],
        "one_fast_mode_period": float(fast_period / clock),
        "across_all_rest_states_at_fast_period": {
            "minimum_radiated_fraction": float(eigenvalues[0]),
            "maximum_radiated_fraction": float(eigenvalues[1]),
            "minimizing_direction": directions[:, 0].tolist(),
            "maximizing_direction": directions[:, 1].tolist(),
            "fraction_matrix": fraction.tolist(),
        },
        "states": records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
