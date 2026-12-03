"""Find the best waveform match available from the two-mode source at fixed energy."""

import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[1]
MOMENTS = RESEARCH / "HDBLAST_POLARIZATION_EMITTER_20261203" / "moments"
TARGET = RESEARCH / "HDBLAST_EQUAL_ENERGY_PREPARATION_20261202" / "emitter/check.py"
WIDTH = 0.001  # archived prescribed pulse width in emitter proper time
CARRIER_PEAK = 2 / (3 * np.sqrt(3))


def load_model():
    parent = json.loads((MOMENTS / "two_mode.json").read_text())["fit"]
    generator, c = runpy.run_path(str(MOMENTS / "two_mode.py"))["source"](parent["g1"])
    scale = WIDTH * parent["frequency_scale"]
    A = scale * generator
    output = 2 * np.sqrt(scale) * c
    if not np.allclose(A + A.T, -np.outer(output, output), atol=2e-13, rtol=0):
        raise ValueError("The normalized output is not an isometry")
    if max(np.linalg.eigvals(A).real) >= 0:
        raise ValueError("Free emitter must decay at late times")
    target = runpy.run_path(str(TARGET))
    return A, output, target["profile"], float(target["STOP"]), parent["g1"]


def delay_grid(A, output, profile, stop, bins):
    # Integrate the causal response against a piecewise-constant target exactly
    # on each cell. The backward recursion is stable by passivity.
    delta = stop / bins
    midpoint = (np.arange(bins) + 0.5) * delta
    amplitude = profile(midpoint)
    norm = np.sqrt(delta * (amplitude @ amplitude))
    step = expm(delta * A.T)
    # Block exponential integrates exp(A.T*u) output without cancellation.
    augmented = np.zeros((5, 5))
    augmented[:4, :4] = A.T
    augmented[:4, 4] = output
    integral = expm(delta * augmented)[:4, 4]
    vectors = np.zeros((bins + 1, 4))
    for i in range(bins - 1, -1, -1):
        vectors[i] = step @ vectors[i + 1] + amplitude[i] * integral
    vectors /= norm
    # These discretization bounds use the total variations of f and f^2.
    # The small arithmetic allowance is reported separately and tested by an
    # independent continuous-time integration at the maximizing delay.
    norm_lo = np.sqrt(norm**2 - 4 * CARRIER_PEAK**2 * delta)
    norm_hi = np.sqrt(norm**2 + 4 * CARRIER_PEAK**2 * delta)
    max_slope = np.linalg.norm(output) * 4 * CARRIER_PEAK / norm_lo
    err_normalization = max(norm / norm_lo - 1, 1 - norm / norm_hi)
    knot_error = max_slope * delta + err_normalization
    between = max_slope * delta / 2
    return vectors, delta, knot_error, between


def exact_moment(A, output, profile, stop, norm, delay):
    def integrand(t):
        return float(profile(t)) * (expm(A.T * (t - delay)) @ output) / norm

    value, error = quad_vec(
        integrand,
        delay,
        stop,
        epsabs=3e-13,
        epsrel=3e-13,
        points=[x for x in (0.35, stop - 0.125) if delay < x < stop],
    )
    if error > 1e-10:
        raise ValueError("Direct integral did not converge")
    return value


def calculate():
    A, output, profile, stop, g1 = load_model()
    old = runpy.run_path(str(TARGET))
    norm = np.sqrt(old["integral"](0, 2))
    bins = 2**18
    vectors, delta, knot_error, between = delay_grid(A, output, profile, stop, bins)
    # An initially quiet radiating current allows counter-moving modes.
    null_current = np.r_[0.0, 0.0, -output[3], output[2]]
    null_current /= np.linalg.norm(null_current)
    groups = {
        "released_at_rest": np.eye(4)[:, :2],
        "zero_initial_current": np.column_stack((np.eye(4)[:, :2], null_current)),
        "all_initial_states": np.eye(4),
    }
    cases = {}
    tgrid = np.arange(bins + 1) * delta
    spectra = {}
    curves = {}
    arithmetic_allowance = 5e-9
    for name, basis in groups.items():
        corr = np.linalg.norm(vectors @ basis, axis=1)
        spectra[name] = corr
        i = int(np.argmax(corr))
        peak = corr[i]
        best_delay = i * delta
        b = exact_moment(A, output, profile, stop, norm, best_delay)
        best = np.linalg.norm(basis.T @ b)
        initial = basis @ (basis.T @ b / best)
        zero_delay = np.linalg.norm(
            basis.T @ exact_moment(A, output, profile, stop, norm, 0)
        )
        if name == "zero_initial_current" and abs(output @ initial) > 1e-14:
            raise ValueError("Selected initial state emits at the release instant")
        if abs(best - peak) > knot_error or abs(zero_delay - corr[0]) > knot_error:
            raise ValueError("Direct integral disagrees with the finite-cell result")
        upper = min(1.0, peak + knot_error + between + arithmetic_allowance)
        lower = max(0.0, peak - knot_error - arithmetic_allowance)
        cases[name] = dict(
            no_delay_max_overlap=zero_delay,
            optimal_delay_approx=WIDTH * best_delay,
            optimal_state_approx=initial.tolist(),
            peak_overlap_approx=best,
            global_overlap_lower=lower,
            global_overlap_upper=upper,
            same_fluence_relative_field_error_floor=np.sqrt(2 * (1 - upper)),
            free_amplitude_unrepresented_squared_norm_floor=1 - upper**2,
        )
        curves[name] = (best_delay, initial)

    k = 0.75 / g1
    angle = np.arctan(k)
    candidates = {
        "baseline": 0.0,
        "reflected_positive": 2 * angle,
        "reflected_negative": -2 * angle,
        "max_area_positive": angle,
        "max_area_negative": -angle,
    }
    no_delay = exact_moment(A, output, profile, stop, norm, 0)[:2]
    fixed = {
        key: float(no_delay @ [np.cos(theta), np.sin(theta)])
        for key, theta in candidates.items()
    }
    report = dict(
        time_unit=WIDTH,
        support_end=WIDTH * stop,
        time_bins=bins,
        between_delay_error=between,
        knot_error=knot_error,
        arithmetic_allowance=arithmetic_allowance,
        cases=cases,
        registered_initial_states_overlap_at_zero_delay=fixed,
    )
    return report, (A, output, profile, norm, stop, tgrid, spectra, curves)


def figure(path, model):
    import matplotlib.pyplot as plt

    A, output, profile, norm, stop, tgrid, spectra, curves = model
    time = np.linspace(0, stop + 1, 650)
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.7), layout="constrained")
    wave, ceiling = axes
    wave.plot(
        time, profile(time) / norm, color="black", lw=2.2, label="Prescribed pulse"
    )
    styles = [
        ("released_at_rest", "Released at rest", "#287466", "--"),
        ("all_initial_states", "Any initial motion", "#93521f", "-."),
    ]
    for name, label, color, ls in styles:
        delay, initial = curves[name]
        values = [
            output @ expm(A * (t - delay)) @ initial if t >= delay else 0.0
            for t in time
        ]
        wave.plot(time, values, ls=ls, color=color, label=label)
        ceiling.plot(
            tgrid[::128], spectra[name][::128], ls=ls, color=color, label=label
        )
        ceiling.plot(
            delay, np.linalg.norm(spectra[name], ord=np.inf), "o", color=color, ms=4
        )
    wave.set(
        xlabel="Emitter time / reference width",
        ylabel="Normalized field",
        title="Best matching pulses at equal energy",
    )
    ceiling.set(
        xlabel="Release delay / reference width",
        ylabel="Maximum waveform overlap",
        title="Maximum match for each release delay",
        ylim=(0, 1.025),
    )
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
        ax.grid(axis="y", alpha=0.18)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    report, model = calculate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )
    if args.figure:
        figure(args.figure, model)


if __name__ == "__main__":
    main()
