"""Optical distance bounds and independently shot null rays in the frozen exterior."""

import argparse
import json
from math import atan, ceil, cos, exp, log1p, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

PARENT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203"
    / "runs"
)
GUARD = 10.0
FRACTIONS = (0.25, 0.3923, 0.5)


def integrals(u0, u1, mass, energy):
    """Elapsed static time and total angle for an outward null ray with L=1."""

    def optical_terms(u):
        radial_factor = 1 + u**2 - mass * u**4
        return radial_factor, sqrt((energy - 1) * (energy + 1) - u**2 + mass * u**4)

    def clock(u):
        factor, speed = optical_terms(u)
        return energy / (factor * speed)

    def sweep(u):
        return 1 / optical_terms(u)[1]

    return tuple(
        quad(func, u1, u0, epsabs=2e-15, epsrel=3e-14)[0] for func in (clock, sweep)
    )


def cap(angle):
    return quad(lambda z: (2 / pi) * sin(z) ** 2, 0, angle, epsabs=1e-18)[0]


def envelope(radius, mass, plateau, fraction):
    energy = 1 + (1 - fraction) * plateau
    u0 = 1 / radius
    duration, sweep = integrals(u0, 0, mass, energy)
    flight_lower = atan(radius) - atan(GUARD)
    if flight_lower <= duration or (energy - 1) * (energy + 1) <= GUARD**-2:
        raise ArithmeticError("The calibration's radial domain is not certified")
    count = ceil(fraction / cap(sweep))
    inferred_count = ceil(fraction * pi / (sweep - sin(2 * sweep) / 2))
    if count != inferred_count:
        raise ArithmeticError("Cap integrations disagree on the integer bound")
    pure_time, pure_sweep = integrals(u0, 0, 0.0, energy)
    # Directly check the global-AdS endpoint null invariant in a form which
    # stays finite as the receiving shell radius tends to infinity.
    if abs(cos(pure_time) - cos(pure_sweep) / sqrt(1 + u0**2)) > 2e-14:
        raise ArithmeticError("Vacuum embedding light cone disagrees with the envelope")
    # A delayed launch or a source deeper than the shell loses optical reach.
    # Test the exact radial-action formula with nontrivial signs and radii.
    for emission, source, arrival in (
        (radius, radius, 1.5 * radius),
        (1.2 * radius, 0.8 * radius, 1.8 * radius),
        (1.1 * radius, 15.0, 2.4 * radius),
    ):
        time_span, shell_angle = integrals(1 / emission, 1 / arrival, mass, energy)

        def radial_action(u):
            factor = 1 + u**2 - mass * u**4
            return sqrt(energy**2 - factor) / factor

        action = quad(radial_action, 1 / arrival, 1 / source, epsabs=2e-15)[0]
        if energy * time_span - action > shell_angle + 2e-14 or shell_angle > sweep:
            raise ArithmeticError("Off-shell source or emission delay increases bound")
    return dict(
        converted_fraction=fraction,
        latest_static_duration=duration,
        radial_guard_travel_lower_bound=flight_lower,
        maximum_angle=sweep,
        maximum_volume_fraction=cap(sweep),
        required_point_sources=count,
    )


def endpoint_clocks(initial, plateau, rate, fraction):
    """Integrate the same proper-time transfer model as the parent's homogeneous run."""
    radius = initial["a"]
    mass = initial["mu"]
    gamma = rate * initial["H"]
    end = -log1p(-fraction)

    def rates(x, state):
        n, rad, clock, angle = state
        a = radius * exp(n)
        vacuum = plateau * exp(-x)
        e = (
            vacuum
            + rad
            + initial["chi_energy"] * exp(-3 * n)
            + initial["sheet"] * exp(-4 * n)
            + 0.5 * initial["pi"] ** 2 * exp(-6 * n)
        )
        h = sqrt(e * (2 + e) + mass / a**4 - 1 / a**2)
        f = 1 + a * a - mass / a**2
        return [
            h / gamma,
            vacuum - 4 * h * rad / gamma,
            (1 + e) * a / (gamma * f),
            1 / (a * gamma),
        ]

    sol = solve_ivp(
        rates,
        [0, end],
        [0.0, 0.0, 0.0, 0.0],
        rtol=5e-13,
        atol=1e-15,
        method="DOP853",
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def shoot(radius, target_radius, mass, energy):
    """Follow the null Hamilton equations in an affine parameter to target radius."""

    def equations(lam, y):
        r, speed, time, angle = y
        return [
            speed,
            r**-3 - 2 * mass * r**-5,
            energy / (1 + r * r - mass / r**2),
            r**-2,
        ]

    def arrival(lam, y):
        return y[0] - target_radius

    arrival.terminal = True
    speed = sqrt(energy**2 - 1 - radius**-2 + mass * radius**-4)
    sol = solve_ivp(
        equations,
        [0, 1.1 * (target_radius - radius) / speed],
        [radius, speed, 0.0, 0.0],
        method="DOP853",
        events=arrival,
        rtol=2e-13,
        atol=1e-15,
    )
    if not sol.success or len(sol.y_events[0]) != 1:
        raise RuntimeError("Affine null geodesic failed to arrive")
    return sol.y_events[0][0][2:]


def compare_paths(initial, plateau, rate, fraction):
    a0, mass = initial["a"], initial["mu"]
    result = endpoint_clocks(initial, plateau, rate, fraction)
    n, radiation, duration, intrinsic = result.y[:, -1]
    a1 = a0 * exp(n)
    u0, u1 = 1 / a0, 1 / a1

    def difference(energy):
        return integrals(u0, u1, mass, energy)[0] - duration

    min_energy = 1 + plateau * (1 - fraction)
    max_energy = 1 + initial["rho"]
    energy = brentq(difference, min_energy, max_energy, xtol=1e-15)
    _, angle = integrals(u0, u1, mass, energy)
    shot_time, shot_angle = shoot(a0, a1, mass, energy)
    if max(abs(1 - shot_time / duration), abs(1 - shot_angle / angle)) > 1e-10:
        raise ArithmeticError("Affine and quadrature geodesics disagree")
    if not intrinsic <= angle <= integrals(u0, u1, mass, min_energy)[1]:
        raise ArithmeticError("The finite-radius characteristic bounds failed")

    # At the same intermediate radius the ray arrives later in static time,
    # so the expanding shell is already farther out. Check this side explicitly.
    side_lags = []
    for x in np.linspace(0.0, result.t[-1], 41)[1:-1]:
        n_mid, _, shell_time, _ = result.sol(x)
        ray_time, _ = integrals(u0, u0 * exp(-n_mid), mass, energy)
        side_lags.append(ray_time - shell_time)
    if min(side_lags) < -1e-13:
        raise ArithmeticError("Direct saturated ray crossed onto the outer side")
    return dict(
        gamma_over_H0=rate,
        fraction_released=fraction,
        final_radius=a1,
        final_static_time=duration,
        intrinsic_angle=intrinsic,
        two_sided_bulk_angle=angle,
        fractional_gain=angle / intrinsic - 1,
        ray_conserved_energy_per_angular_momentum=energy,
        lag_at_half_decay_clock=side_lags[len(side_lags) // 2],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    plateau = json.loads((PARENT / "plateau.json").read_text())["plateau_potential"]
    records = json.loads((PARENT / "holdout.json").read_text())["rows"]
    rows = []
    for record in records:
        if record["status"] != "upper_radius_limit":
            continue
        initial = record["final"]
        cases = [envelope(initial["a"], initial["mu"], plateau, q) for q in FRACTIONS]
        paths = [
            compare_paths(initial, plateau, rate, q)
            for rate in (0.1, 0.3, 1.0, 3.0, 10.0)
            for q in (0.3923, 0.5)
        ]
        rows.append(
            dict(
                label=record["label"],
                initial_radius=initial["a"],
                fixed_bulk_mass=initial["mu"],
                envelopes=cases,
                released_paths=paths,
            )
        )
    if len(rows) != 4:
        raise ValueError("Expected four expanding terminal records")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            dict(guard_radius=GUARD, rows=rows),
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
