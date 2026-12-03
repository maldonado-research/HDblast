"""Test a passive two-mode polarization source at fixed radius with zero return."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import brentq

# x = (omega1*q1/sqrt(r), omega2*q2/sqrt(r), sqrt(r)*p1, sqrt(r)*p2).
# Use r=1 for the dimensionless calculation. Both currents enter one field.
X0 = np.array([1.0, 0.0, 0.0, 0.0])
TARGET_FLUENCE = 0.0615  # Half the registered 0.123 proper fluence 2*integral(I^2).


def source(g1):
    frequencies = np.diag([1.0, 4.0])
    g = np.array([g1, 3.0])
    generator = np.block(
        [
            [np.zeros((2, 2)), frequencies],
            [-frequencies, -np.outer(g, g) / 2],
        ]
    )
    output = np.r_[np.zeros(2), -g / 2]
    if np.max(np.linalg.eigvals(generator).real) >= 0:
        raise ValueError("Each free mode must decay")
    # U=|x|²/2, so the identity holds for every state, including mode mixtures.
    if not np.allclose((generator + generator.T) / 2, -2 * np.outer(output, output)):
        raise ValueError("The total stored energy and the radiated power disagree")
    return generator, output


def summarize(area, norm, first, second):
    mean = first / norm
    rms = np.sqrt(second / norm - mean**2)
    return dict(
        signed_area=float(area),
        fluence=float(norm),
        centroid=float(mean),
        rms=float(rms),
        area_duration_over_rms=float(area**2 / (norm * rms)),
    )


def moments(g1):
    generator, output = source(g1)
    # Pk=integral t^k exp(A.T*t) c c.T exp(A*t) dt. Integration by parts
    # gives A.T Pk + Pk A = -k P(k-1), with -c c.T on the right for k=0.
    gram = solve_continuous_lyapunov(generator.T, -np.outer(output, output))
    first = solve_continuous_lyapunov(generator.T, -gram)
    second = solve_continuous_lyapunov(generator.T, -2 * first)
    if not np.allclose(gram, np.eye(4) / 4, rtol=0, atol=5e-13):
        raise ValueError("The asymptotic fluence must exhaust the initial storage")
    area = -output @ np.linalg.solve(generator, X0)
    return summarize(area, X0 @ gram @ X0, X0 @ first @ X0, X0 @ second @ X0)


def time_domain(g1):
    generator, output = source(g1)

    def evolve(t, y):
        state = y[:4]
        wave = output @ state
        flux = wave**2
        return np.r_[generator @ state, wave, flux, t * flux, t * t * flux]

    run = solve_ivp(
        evolve,
        (0.0, 100.0),
        np.r_[X0, np.zeros(4)],
        method="DOP853",
        rtol=1e-11,
        atol=2e-13,
        max_step=0.15,
    )
    if not run.success or np.linalg.norm(run.y[:4, -1]) > 1e-12:
        raise ValueError("The independent integration did not exhaust the source")
    stored = 0.5 * np.sum(run.y[:4] ** 2, axis=0)
    if np.max(abs(stored + 2 * run.y[5] - 0.5)) > 1e-10:
        raise ValueError("The time-domain energy identity failed")
    summary = summarize(*run.y[4:, -1])
    gram = moments(g1)
    for name, value in summary.items():
        if not np.isclose(value, gram[name], rtol=5e-10, atol=5e-12):
            raise ValueError(f"The two time-moment calculations differ for {name}")
    return summary


def calculate(benchmark):
    # A preliminary static-source search varied the frequency ratio, both positive
    # couplings and initial displacement angle. This round-number family retains
    # zero excitation in mode two. The fit uses only the archived pulse moments.
    ratio = benchmark["area_duration_over_rms"]
    low, witness = moments(1.70), moments(7 / 4)
    # Exact values follow from the same linear equations over the rationals.
    if not np.allclose(
        [
            witness["signed_area"],
            witness["fluence"],
            witness["centroid"],
            witness["rms"] ** 2,
            witness["area_duration_over_rms"] ** 2,
        ],
        [
            7 / 8,
            1 / 4,
            1075523 / 705600,
            1576387192403 / 4480842240000,
            42025399290000 / 1576387192403,
        ],
        rtol=5e-13,
        atol=5e-15,
    ):
        raise ValueError(
            "The rational two-mode witness differs from the numerical solution"
        )
    if not low["area_duration_over_rms"] < ratio < witness["area_duration_over_rms"]:
        raise ValueError("This preparation does not bracket the target")
    coupling = brentq(
        lambda g: moments(g)["area_duration_over_rms"] - ratio, 1.70, 7 / 4, xtol=1e-14
    )
    fitted = time_domain(coupling)
    kappa = fitted["rms"] / benchmark["rms_duration"]
    # Scaling both frequencies by kappa and both couplings by sqrt(kappa)
    # multiplies the wave by sqrt(kappa) and divides every duration by kappa.
    # Multiplying x0 by amplitude sets the field fluence at fixed r=1.
    amplitude = np.sqrt(TARGET_FLUENCE / fitted["fluence"])
    signed_area = amplitude * fitted["signed_area"] / np.sqrt(kappa)
    target_area = np.sqrt(TARGET_FLUENCE * benchmark["area_duration"])
    if not np.isclose(target_area, signed_area, rtol=1e-10, atol=1e-13):
        raise ValueError(
            "The source failed the absolute signed-area check at matched RMS and fluence"
        )
    clock = dict(
        frequencies=[float(kappa), float(4 * kappa)],
        couplings=[float(np.sqrt(kappa) * coupling), float(3 * np.sqrt(kappa))],
        initial_energy_per_radius_cubed=2 * TARGET_FLUENCE,
        fluence=float(amplitude**2 * fitted["fluence"]),
        signed_area=float(signed_area),
        target_signed_area=float(target_area),
        rms=float(fitted["rms"] / kappa),
        target_rms=benchmark["rms_duration"],
        centroid=float(fitted["centroid"] / kappa),
        target_centroid=benchmark["centroid_duration"],
    )
    return dict(
        natural_frequencies=[1.0, 4.0],
        second_coupling=3.0,
        initial_state=X0.tolist(),
        lower_bracket=dict(g1=1.70, **low),
        upper_bracket=dict(g1=7 / 4, **witness),
        independent_upper=time_domain(7 / 4),
        fit=dict(g1=float(coupling), **fitted, frequency_scale=float(kappa)),
        source_clock_at_target_fluence=clock,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moments", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate(json.loads(args.moments.read_bytes())["benchmark"])
    args.output.parent.mkdir(exist_ok=True, parents=True)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
