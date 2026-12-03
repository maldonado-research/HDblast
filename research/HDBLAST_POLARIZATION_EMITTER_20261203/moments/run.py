"""Check a full-pulse moment inequality for an isolated polarization oscillator."""
import argparse
import json
import math
from pathlib import Path
import runpy

from scipy.integrate import quad

STUDY = Path(__file__).resolve().parents[1]
ENVELOPE = STUDY.parent / "HDBLAST_EQUAL_ENERGY_PREPARATION_20261202" / "emitter"
LIMIT = 8 / math.sqrt(3)


def oscillator_measurements(damping):
    """Use natural frequency and initial field slope equal to one."""
    half = damping / 2
    if half < 1:
        frequency = math.sqrt(1 - half**2)

        def field(time):
            return math.exp(-half * time) * math.sin(frequency * time) / frequency

    elif half == 1:
        def field(time):
            return time * math.exp(-time)

    else:
        gap = 2 * math.sqrt(half**2 - 1)
        slow_rate = 1 / (half + gap / 2)

        def field(time):
            return -math.exp(-slow_rate * time) * math.expm1(-gap * time) / gap

    def integral(power, moment):
        value, error = quad(lambda t: t**moment * field(t)**power,
                            0, math.inf, epsabs=2e-12, epsrel=2e-12, limit=500)
        if error > 1e-10 * max(1, abs(value)):
            raise ValueError("Oscillator quadrature failed to resolve a moment")
        return value

    area = integral(1, 0)
    norm = integral(2, 0)
    mean = integral(2, 1) / norm
    variance = integral(2, 2) / norm - mean**2
    duration = area**2 / norm
    ratio = duration / math.sqrt(variance)
    expected = {"area": 1., "norm": 1 / (2 * damping),
                "mean": 1 / damping + damping / 2,
                "variance": (1 / damping - duration / 8)**2 + 3 * duration**2 / 64}
    actual = dict(area=area, norm=norm, mean=mean, variance=variance)
    for key in expected:
        if not math.isclose(actual[key], expected[key], rel_tol=2e-10, abs_tol=2e-12):
            raise ValueError((damping, key, actual[key], expected[key]))
    if ratio > LIMIT + 1e-10:
        raise ValueError("The time-domain waveform violated the analytic bound")
    return dict(damping_over_natural_frequency=damping, **actual,
                area_duration=duration, area_duration_over_rms=ratio)


def registered_moments():
    # Derive every moment from the closed envelope. Its arbitrary amplitude and
    # the dilation from phase to source proper time both cancel in the ratio.
    model = runpy.run_path(str(ENVELOPE / "check.py"))
    integral = model["integral"]
    area = integral(0, 1)
    norm = integral(0, 2)
    center = integral(1, 2) / norm
    variance = integral(2, 2) / norm - center**2
    rms = math.sqrt(variance)
    fixed = json.loads((ENVELOPE / "results.json").read_text())
    if not math.isclose(rms, fixed["unweighted_fluence_rms_width_phase"], rel_tol=1e-12):
        raise ValueError("The registered comparison waveform changed")
    width = .001
    duration = width * area**2 / norm
    rms_time = width * rms
    return dict(area_duration=duration, rms_duration=rms_time, centroid_duration=width * center,
                minimum_oscillator_rms_at_same_area_duration=duration/LIMIT,
                area_duration_over_rms=duration/rms_time,
                fractional_excess_over_oscillator_limit=duration/(rms_time*LIMIT)-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cases = [oscillator_measurements(g) for g in (.35, 1., 1.8, 2., 2.2, 4., 8.)]
    if not math.isclose(cases[3]["area_duration_over_rms"], LIMIT, rel_tol=1e-11):
        raise ValueError("Critical damping did not saturate the bound")
    result = dict(all_damping_upper_limit=LIMIT, benchmark=registered_moments(),
                  time_domain_checks=cases)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
