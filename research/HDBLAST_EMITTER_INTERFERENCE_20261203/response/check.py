"""Predict the first potential ascent from launch work and two one-way wave models."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.linalg import expm
from scipy.optimize import brentq

GATE = 0.0005
STEP_BOTTOM = 0.004
STEP_TOP = 0.012
HEIGHT = 0.111
H_LIMIT = 0.25
STOP = 0.05
DT = 2.0e-6
STRENGTH = math.sqrt(8 / 0.12) / 0.001
LOG_CAP = math.log(40)


def crossing(time, field, target, descending=False, start=0):
    values = field[start:] - target
    if descending:
        values = -values
    indices = np.flatnonzero((values[:-1] < 0) & (values[1:] >= 0))
    if len(indices) == 0:
        return None
    i = start + indices[0]
    return float(
        time[i]
        + (target - field[i]) / (field[i + 1] - field[i]) * (time[i + 1] - time[i])
    )


def records(time, data, start, end):
    grid = np.r_[start, time[(time > start) & (time < end)], end]
    return {key: np.interp(grid, time, data[key]) for key in data}


def launch_work(data, end, stride):
    time = data["t"]
    selected = {k: data[k] for k in ("K", "a", "pi", "wall_e", "wall_b")}
    trace = records(time, selected, 0.0, end)
    indices = np.unique(
        np.r_[np.arange(0, len(trace["a"]), stride), len(trace["a"]) - 1]
    )
    k, a, pi, x, b = (trace[name][indices] for name in selected)
    return np.array(
        [
            0.5 * np.trapezoid(x * x, k),
            -0.5 * np.trapezoid(b * b, k),
            -3 * np.trapezoid(pi * pi, np.log(a)),
        ]
    )


def conditional(speed):
    upper = speed + 3 * H_LIMIT * (STEP_TOP - GATE)
    bottom_speed = math.sqrt(2 * HEIGHT)
    if speed > bottom_speed:
        outcome = "crosses"
    elif upper < bottom_speed:
        outcome = "cannot cross"
    else:
        outcome = "unresolved"
    return dict(conditional_forecast=outcome, speed_lower=speed, speed_upper=upper)


def live_budget(data):
    t, phi, pi = (data[k] for k in ("t", "phi", "pi"))
    gate = crossing(t, phi, GATE)
    if gate is None:
        return dict(status="no gate crossing")
    speed = float(np.interp(gate, t, pi))
    measured = conditional(speed)
    work = launch_work(data, gate, 1)
    coarse = launch_work(data, gate, 2)
    energy = 0.5 * speed**2
    error = float(sum(work) - energy)
    # The integration is independent of the recorded scalar velocity apart from
    # the geometric work, and uses recorded fields on their native time grid.
    if abs(error) > 2.0e-5 or max(abs(work - coarse)) > 8.0e-5:
        raise ValueError(
            f"Launch work quadrature failed at {gate}: {work}, {coarse}, {error}"
        )
    if (
        np.interp(gate, t, data["K"]) != 0.04
        or data["pi"][0] != 0
        or data["K"][0] != 0.001
    ):
        raise ValueError("Gauge window or initial scalar state changed")
    idx = int(np.searchsorted(t, gate) - 1)
    top = crossing(t, phi, STEP_TOP, start=idx)
    turn = crossing(t, pi, 0.0, descending=True, start=idx)
    ends = [
        (time, description)
        for time, description in [(top, "crossed"), (turn, "turned")]
        if time is not None
    ]
    stop, status = min(ends) if ends else (float(t[-1]), "right censored")
    segment = records(t, {"H": data["H"], "K": data["K"]}, gate, stop)
    low, high = float(min(segment["H"])), float(max(segment["H"]))
    in_domain = low >= -H_LIMIT and high <= 0.0
    if max(abs(segment["K"] - 0.04)) > 2.0e-14:
        raise ValueError("Gauge force persists on the supposed plateau")
    if in_domain and (
        (status == "turned" and measured["conditional_forecast"] == "crosses")
        or (status == "crossed" and measured["conditional_forecast"] == "cannot cross")
    ):
        raise ValueError("Conditional forecast contradicts the first ascent")
    needed = max(0.0, (math.sqrt(2 * HEIGHT) - speed) / (3 * (STEP_TOP - GATE)))
    available = max(0.0, -low)
    if needed > available and status == "crossed":
        raise ValueError("A subthreshold crossing violates the contraction inequality")
    return dict(
        status=status,
        gate_time=gate,
        gate_kinetic=energy,
        minimum_peak_contraction_needed=needed,
        sampled_peak_contraction=available,
        gauge_electric_work=work[0],
        gauge_magnetic_work=work[1],
        contraction_work=work[2],
        energy_closure_error=error,
        maximum_quadrature_change=float(max(abs(work - coarse))),
        event_time=stop,
        event_scalar=float(np.interp(stop, t, phi)),
        measured_H_min=low,
        measured_H_max=high,
        sampled_H_in_domain=in_domain,
        **measured,
    )


def gauge(phi):
    s = abs(phi) * STRENGTH
    q = (s - LOG_CAP + 0.2) / 0.4
    if q >= 1.0:
        return (0.04 if phi >= 0 else 0.001 / 40), 0.0
    if q > 0.0:
        f = LOG_CAP - 0.2 + 0.4 * (q - 2.5 * q**4 + 3 * q**5 - q**6)
        derivative = (1 - q) ** 3 * (1 + 3 * q + 6 * q * q)
    else:
        f, derivative = s, 1.0
    k = 0.001 * math.exp(math.copysign(f, phi))
    return k, k * STRENGTH * derivative


def wall_rhs(state, incoming, radius):
    c, momentum, phi, pi = state
    k, dk = gauge(phi)
    electric = momentum / k
    magnetic = 2 * c / radius
    return np.array(
        (
            electric,
            4 * incoming - 2 * electric - 4 * k * c / radius**2,
            pi,
            0.5 * dk * (electric**2 - magnetic**2),
        )
    )


def launch_from_samples(signal, radius, dt):
    """One fixed shell, initially unexcited, driven up to the end of its gauge ramp."""
    state = np.zeros(4)
    for i in range(0, len(signal) - 2, 2):
        k1 = wall_rhs(state, signal[i], radius)
        k2 = wall_rhs(state + dt / 2 * k1, signal[i + 1], radius)
        k3 = wall_rhs(state + dt / 2 * k2, signal[i + 1], radius)
        k4 = wall_rhs(state + dt * k3, signal[i + 2], radius)
        updated = state + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if updated[2] >= GATE:
            fraction = (GATE - state[2]) / (updated[2] - state[2])
            # The potential and gauge coupling are constant in a neighborhood
            # of this plane. The frozen-shell speed is constant there.
            speed = float(updated[3])
            return dict(
                status="reached",
                gate_time=(i / 2 + fraction) * dt,
                gate_speed=speed,
                gate_kinetic=0.5 * speed**2,
                frozen_ascent=(
                    "crosses" if 0.5 * speed**2 > HEIGHT else "cannot cross"
                ),
            )
        state = updated
    return dict(status="no gate within input window")


def isolated_wave(data, times):
    r = float(data["r"][0])
    w = np.array([float(data["omega"]), float(data["omega2"])])
    g = np.array([float(data["g"]), float(data["g2"])])
    generator = np.block(
        [[np.zeros((2, 2)), np.diag(w)], [-np.diag(w), -0.5 * np.outer(g, g)]]
    )
    step = expm(generator * (times[1] - times[0]))
    state = np.r_[
        w * np.array([data["q"][0], data["q2"][0]]) / r, data["p"][0], data["p2"][0]
    ]
    signal = np.empty_like(times)
    for i in range(len(times)):
        signal[i] = -0.5 * np.dot(g, state[2:]) / r
        state = step @ state
    return signal


def analyze(data):
    live = live_budget(data)
    # Both diagnostics end before a neutral parent can first be produced.
    output = dict(live=live)
    end = min(STOP, float(data["t"][-1]))
    radius = float(data["a"][0])
    previous = {}
    for dt in (DT, DT / 2):
        times = np.arange(2 * int(end / dt) + 1) * (0.5 * dt)
        signals = {
            "isolated_emitter": isolated_wave(data, times),
            "incident_at_shell": np.interp(times, data["t"], data["wall_in"]),
        }
        for name, wave in signals.items():
            estimate = launch_from_samples(wave, radius, dt)
            if name in previous:
                coarse = previous[name]
                if estimate["status"] != coarse["status"]:
                    raise ValueError(f"Launch status changes under refinement: {name}")
                if estimate["status"] == "reached":
                    delta = abs(estimate["gate_speed"] - coarse["gate_speed"])
                    if (
                        delta > 5.0e-5
                        or estimate["frozen_ascent"] != coarse["frozen_ascent"]
                    ):
                        raise ValueError(
                            f"Frozen launch is unresolved under refinement: {name}"
                        )
                    estimate["step_halving_speed_change"] = delta
                    if "gate_kinetic" in live:
                        estimate["speed_difference_from_live"] = (
                            estimate["gate_speed"] - live["speed_lower"]
                        )
            previous[name] = estimate
            output[name] = estimate
    return output


def angular_forecast(initial, dt, intervals=32, reference_surplus=None):
    # Both bases are computed from the same source energy and released at rest.
    times = np.arange(2 * int(0.008 / dt) + 1) * (dt / 2)
    w1, w2 = float(initial["omega"]), float(initial["omega2"])
    r, wall_radius = initial["r"][0], initial["a"][0]
    scale = np.sqrt(2 * r * float(initial["U0"]))
    waves = []
    for c1, c2 in [(1.0, 0.0), (0.0, 1.0)]:
        state = {
            **initial,
            "q": [scale * c1 / w1],
            "q2": [scale * c2 / w2],
            "p": [0.0],
            "p2": [0.0],
        }
        waves.append(isolated_wave(state, times))

    def surplus(angle):
        wave = np.cos(angle) * waves[0] + np.sin(angle) * waves[1]
        gate = launch_from_samples(wave, wall_radius, dt)
        if gate["status"] != "reached":
            raise ValueError(
                "Selected angular interval exceeds the gate sampling window"
            )
        return gate["gate_kinetic"] - HEIGHT

    limit = float(np.arctan((initial["g2"] / w2) / (initial["g"] / w1)))
    grid = np.linspace(-limit, limit, intervals + 1)
    margins = [surplus(angle) for angle in grid]
    crossing_indices = np.flatnonzero(
        np.signbit(margins[:-1]) != np.signbit(margins[1:])
    )
    if len(crossing_indices) != 2 or not margins[intervals // 2] > 0:
        raise ValueError(
            "Unexpected crossing brackets around the source starting in mode one"
        )
    brackets = [(grid[i], grid[i + 1]) for i in crossing_indices]
    roots = [brentq(surplus, *pair, xtol=1.0e-10) for pair in brackets]
    result = dict(
        source_angle_limit=limit,
        angle_grid=grid.tolist(),
        gate_energy_minus_step=margins,
        threshold_angles=roots,
        threshold_brackets=brackets,
    )

    if reference_surplus is not None:
        # The single calibration point predates the new angular trajectories.
        center = margins[intervals // 2]
        offset = reference_surplus - center
        interpolated = PchipInterpolator(grid, margins)
        half_intervals = [(-limit, 0.0), (0.0, limit)]
        announced = [
            brentq(lambda theta: interpolated(theta) + offset, *half)
            for half in half_intervals
        ]
        direct = [
            brentq(lambda theta: surplus(theta) + offset, *half, xtol=1.0e-10)
            for half in half_intervals
        ]
        error = max(abs(np.array(announced) - direct))
        if error > 0.003:
            raise ValueError(
                "Angular interpolation error exceeds registration resolution"
            )
        result["calibrated_from_original"] = dict(
            historical_surplus_at_original=reference_surplus,
            frozen_surplus_at_original=center,
            common_energy_offset=offset,
            initial_interpolation_angles=announced,
            direct_reevaluated_angles=direct,
            max_interpolation_error=float(error),
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = json.loads(args.runs.read_text())["rows"]
    names = [row["label"] for row in rows] if isinstance(rows, list) else list(rows)
    ans = {}
    reference_initial = None
    for name in sorted(names):
        with np.load(args.traces / (name + ".npz"), allow_pickle=False) as data:
            # Unpack once since the traces use compressed NPZ members.
            need = (
                "t",
                "a",
                "H",
                "phi",
                "pi",
                "wall_in",
                "wall_e",
                "wall_b",
                "K",
                "r",
                "U0",
                "g",
                "g2",
                "omega",
                "omega2",
                "q",
                "q2",
                "p",
                "p2",
            )
            state = {k: data[k] for k in need}
            ans[name] = analyze(state)
            if name == "oct_mesh_original":
                # This calculation uses only initial data, including the two radii.
                reference_initial = {
                    k: state[k] for k in ("omega", "omega2", "g", "g2", "U0")
                }
                for k in ("a", "r"):
                    reference_initial[k] = state[k][:1]
    if reference_initial is None:
        raise ValueError(
            "Missing finest original launch parameters for the angular prediction"
        )
    reference_file = (
        Path(__file__).resolve().parents[2]
        / "HDBLAST_POLARIZATION_EMITTER_20261203/barrier/results.json"
    )
    reference_surplus = json.loads(reference_file.read_text())["rows"][
        "oct_mesh_two_mode"
    ]["energy_above_full_step"]
    fine = angular_forecast(
        reference_initial, DT / 2, reference_surplus=reference_surplus
    )
    coarse = angular_forecast(reference_initial, DT, intervals=8)
    difference = max(
        abs(np.array(fine["threshold_angles"]) - coarse["threshold_angles"])
    )
    if difference > 2.0e-6:
        raise ValueError("Unresolved source-angle brackets on step halving")
    fine["max_step_halving_threshold_change"] = float(difference)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            dict(
                gate=GATE,
                step_height=HEIGHT,
                conditional_contraction_ceiling=H_LIMIT,
                frozen_wave_time_limit=STOP,
                frozen_angular_scan=fine,
                rows=ans,
            ),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
