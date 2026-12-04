"""Propagate the inherited oscillator's remaining light and price a fresh finite pulse."""

import argparse
import json
import math
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

PARENT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203"
    / "runs"
)
DEPTH = 0.002
OMEGA = 1511.7043847258083
W = OMEGA * np.array([1.0, 4.0])
G = math.sqrt(OMEGA) * np.array([1.7113123309262084, 3.0])
SIGMA_END = 0.018


def geometry(a0, potential):
    scale = math.sqrt(potential * (2 + potential))
    warp = lambda y: math.cosh(y) - (1 + potential) * math.sinh(y)
    A = warp(DEPTH)
    delay = quad(lambda y: 1 / warp(y), 0.0, DEPTH, epsabs=1e-14)[0]
    v0 = math.sqrt((a0 * scale) ** 2 - 1)

    def radial(t):
        c, s = math.cosh(scale * t), math.sinh(scale * t)
        return a0 * c + (v0 / scale) * s, v0 * c + a0 * scale * s

    return A, delay, radial


def barrier(v, b):
    return v * b**3 * (2 - b) / (1 - 2 * b)


def critical_b(v, energy):
    return brentq(lambda b: barrier(v, b) - energy, 0.0, 0.499, xtol=1e-17)


def residual_oscillator(row, v):
    y = row["final"]
    a0, rm = y["a"], row["end_geometry"]["r"]
    A, delay, radial = geometry(a0, v)
    r0 = A * a0
    # Match physical q,p. The energy uses the new clock's radius.
    q = np.array([y["q1"], y["q2"]])
    p = np.array([y["p1"], y["p2"]])
    measured = (sum((W * q) ** 2) / rm + rm * sum(p**2)) / 2
    energy = (sum((W * q) ** 2) / r0 + r0 * sum(p**2)) / 2
    if not math.isclose(
        measured, row["diagnostics"]["end_source_energy"], rel_tol=5e-13
    ):
        raise ArithmeticError("Reconstructed oscillator energy has wrong normalization")
    x0, y0 = W * q / math.sqrt(2 * r0 * energy), p * math.sqrt(r0 / (2 * energy))

    # The accumulated variables use dimensionless normalizations to keep the
    # small collected fluence and the energy ledger numerically resolved.
    ceiling = A * energy / a0**3

    def ode(sigma, z):
        x, u = z[:2], z[2:4]
        a, vel = radial(sigma / A)
        aa, _ = radial(sigma / A + delay)
        h = vel / (A * a)
        current = np.dot(G, u)
        work = h * (np.dot(u, u) - np.dot(x, x))
        # Emitted energy on the two collar-directed faces = U0*current^2 per sigma.
        return [
            *(W * u - h * x / 2),
            *(-W * x + h * u / 2 - G * current / 2),
            current**2,
            work,
            current**2 * (a0 / aa) ** 3,
        ]

    start = np.r_[x0, y0, 0.0, 0.0, 0.0]
    sol = solve_ivp(
        ode,
        (0, SIGMA_END),
        start,
        method="DOP853",
        dense_output=True,
        rtol=1e-11,
        atol=8e-14,
        max_step=2e-5,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    z = sol.y[:, -1]
    balance = np.dot(z[:4], z[:4]) + z[4] - z[5] - 1
    if abs(balance) > 8e-12 or not 0 < z[6] < 1 or np.dot(z[:4], z[:4]) > 5e-20:
        raise ArithmeticError("Residual emitter energy or ledger check failed")

    # Independent quadrature of the arriving squared field in receiver proper time.
    def field(tau):
        sigma = (tau - delay) * A
        a = radial(tau)[0]
        return -A * math.sqrt(energy / (2 * a**3)) * np.dot(G, sol.sol(sigma)[2:4])

    independent = quad(
        lambda tau: 2 * field(tau) ** 2 / ceiling,
        delay,
        delay + SIGMA_END / A,
        epsabs=1e-12,
        epsrel=4e-12,
        limit=150,
    )[0]
    if abs(independent - z[6]) > 1e-10:
        raise ArithmeticError("Energy transfer from rays and characteristic disagree")
    # Fixed-radius independent oscillator control for the initial mode normalization.
    block = np.block(
        [[np.zeros((2, 2)), np.diag(W)], [-np.diag(W), -np.outer(G, G) / 2]]
    )
    fixed = quad(
        lambda s: (G @ (expm(block * s) @ start[:4])[2:]) ** 2,
        0,
        SIGMA_END,
        epsabs=2e-12,
    )[0]
    if abs(fixed - 1) > 1e-11:
        raise ArithmeticError("Two-face stationary source energy balance failed")
    measured_fluence = ceiling * z[6]
    return dict(
        parent_radius=a0,
        source_terminal_radius=rm,
        optical_warp=A,
        tube_lapse_in_parent=row["end_geometry"]["lapse_min"],
        tube_to_shell_proper_delay=delay,
        initial_energy_per_copy=row["U0"],
        terminal_energy_per_copy=measured,
        mapped_energy_per_copy=energy,
        energy_fraction_remaining=measured / row["U0"],
        terminal_sheet_density=y["sheet"],
        emitted_collar_energy_per_solid_angle=energy * z[4],
        wall_fluence_over_pulse=measured_fluence,
        all_time_fluence_upper=ceiling,
        b_upper_if_only_fluence=critical_b(v, ceiling),
        b_upper_if_sheet_and_fluence=critical_b(v, ceiling + y["sheet"]),
        wall_field_at_first_arrival=field(delay),
    )


def target_fluence(t, amplitude, duration):
    return (
        2 * (amplitude * math.sin(math.pi * t / duration) ** 2) ** 2
        if 0 < t < duration
        else 0.0
    )


def fresh_packet(row, v, amplitude, duration):
    y = row["final"]
    a0 = y["a"]
    A, delay, radial = geometry(a0, v)
    p = lambda t: target_fluence(t, amplitude, duration)

    def factor(t):
        a, velocity = radial(t)
        return (1 + v) * a + velocity

    def inverse_cost(t):
        a, _ = radial(t)
        return a**3 * p(t)

    area = 2 * math.pi**2
    integrated = lambda f: quad(f, 0, duration, epsabs=1e-19, epsrel=3e-13)[0]
    fluence = 0.75 * amplitude**2 * duration
    if not math.isclose(integrated(p), fluence, rel_tol=2e-13):
        raise ArithmeticError("Finite pulse energy normalization failed")
    window = integrated(lambda t: 1 / factor(t))
    cost = area * integrated(lambda t: inverse_cost(t) * factor(t))
    mass_debit = cost / math.pi**2
    source_compactness = lambda R: mass_debit / (R**2 * (1 + R**2))

    def required_radius(epsilon):
        m = mass_debit / epsilon
        radius = math.sqrt(2 * m / (1 + math.sqrt(1 + 4 * m)))
        if not math.isclose(source_compactness(radius), epsilon, rel_tol=2e-14):
            raise ArithmeticError("Finite-source compactness inversion failed")
        return radius

    # Difference of the static receiver clock and the pure-AdS radial null flight:
    # at the vacuum bounce global T=0, and shell normalisation sets the later T.
    def emission(t):
        a, velocity = radial(t)
        T = math.atan2(velocity, 1 + v)
        return T - math.atan(a)

    if abs(emission(duration) - emission(0.0) - window) > 6e-15:
        raise ArithmeticError("Proper-time redshift and null travel time disagree")

    # An independent, closed nearby energy store with an externally selected gate.
    # Its two equal faces each receive half of the lost energy. The two spherical
    # copies together send one store's proper energy into the collar.
    debit = integrated(inverse_cost) / A
    sigma_end = A * duration

    def tube_power(s):
        return inverse_cost(s / A) / A**2

    def fraction_used(s):
        return quad(tube_power, 0, s, epsabs=1e-19)[0] / debit

    def rate(s):
        return tube_power(s) / ((2 - fraction_used(s)) * debit)

    def reservoir(s, z):
        # z[0] is source energy in units of the debit; z[1] captures the
        # wall fluence normalized by the target fluence.
        p_source = rate(s) * z[0]
        a = radial(s / A)[0]
        return [-p_source, A * debit * p_source / (a**3 * fluence)]

    sol = solve_ivp(
        reservoir,
        (0, sigma_end),
        (2.0, 0.0),
        rtol=2e-12,
        atol=5e-14,
        max_step=sigma_end / 80,
        dense_output=True,
        method="DOP853",
    )
    if not sol.success or max(abs(sol.y[:, -1] - 1)) > 8e-11:
        raise ArithmeticError("Finite source debit and arrival fluence disagree")
    # Calculate the complete received field from the emitter's stored energy/gate.
    profiles = np.linspace(0, sigma_end, 129)
    for s in profiles:
        a = radial(s / A)[0]
        received = A**2 * debit * rate(s) * sol.sol(s)[0] / a**3
        if abs(received - p(s / A)) > 2e-10 * amplitude**2:
            raise ArithmeticError("Emitter fails to generate the target energy profile")
    return dict(
        shell_fluence=fluence,
        receiving_duration=duration,
        pooled_incident_energy_on_shell=area * integrated(inverse_cost),
        central_emission_start=emission(0.0),
        central_emission_end=emission(duration),
        central_emission_duration=window,
        central_received_frequency_fraction_at_start=1 / factor(0.0),
        central_received_frequency_fraction_at_end=1 / factor(duration),
        pooled_central_killing_energy=cost,
        radial_null_packet_mass_per_copy=mass_debit,
        packet_mass_over_measured_bulk_mass=mass_debit / y["mu"],
        central_no_trapping_radius=required_radius(1.0),
        central_one_percent_test_radius=required_radius(0.01),
        nearby_onset_relative_to_endpoint=-delay,
        nearby_initial_energy_per_copy_per_solid_angle=2 * debit,
        nearby_spent_energy_per_copy_per_solid_angle=debit,
        debit_over_measured_terminal_source_energy=debit
        / row["diagnostics"]["end_source_energy"],
        debit_over_measured_initial_source_energy=debit / row["U0"],
        nearby_duration_in_source_clock=sigma_end,
        reconstructed_normalized_fluence=sol.y[1, -1],
        initial_and_final_source_energy_ratio=sol.y[0, -1] / 2,
        peak_sampled_outcoupling_rate=max(rate(s) for s in profiles),
    )


def live_debit(row, v, model, parameters):
    y = row["final"]
    params = parameters
    wall = model["Wall"](y, v, params)
    sol = wall.solve(params.duration, rtol=1e-10, max_step=0.005)
    if not sol.success or sol.t[-1] < params.duration:
        raise ArithmeticError("The pulse trajectory stopped before its archive control")

    def ledger(t):
        vals = wall.background(t, sol.sol(t))
        a, e, h, inc, out = (vals[i] for i in (0, 8, 10, 11, 12))
        magnetic = sol.sol(t)[4]
        return np.array(
            [
                4 * a**4 * (h + 1 + e) * inc**2,
                4 * a**4 * (1 + e - h) * out**2,
                2 * a**4 * h * magnetic**2,
            ]
        )

    # Accumulate the three signed mass terms independently of the wall's mass ODE.
    integrals = [
        quad(
            lambda t: ledger(t)[i],
            0,
            sol.t[-1],
            epsabs=4e-12,
            epsrel=3e-10,
            points=list(sol.t_events[1]),
            limit=180,
        )[0]
        for i in range(3)
    ]
    incident, returned, magnetic = integrals
    radius = y["a"] * math.exp(sol.y[0, -1])
    exact_end = sol.y[6, -1] * radius**4
    if abs(y["mu"] - incident + returned + magnetic - exact_end) > 5e-9:
        raise ArithmeticError("Wall mass change disagrees with signed pulse integrals")
    return dict(
        incoming_debit=incident,
        return_credit=returned,
        magnetic_credit=magnetic,
        initial_mass=y["mu"],
        mass_after_pulse=exact_end,
        net_decrease=y["mu"] - exact_end,
        incoming_debit_over_initial_mass=incident / y["mu"],
    )


def compute():
    rows = json.loads((PARENT / "holdout.json").read_text())["rows"]
    v = json.loads((PARENT / "plateau.json").read_text())["plateau_potential"]
    model = run_path(str(Path(__file__).resolve().parents[1] / "transition/model.py"))
    params = model["Parameters"](
        barrier=0.0003,
        frequency=4.0,
        damping=4.0,
        excursion=0.0,
        axion_strength=200000.0,
        amplitude=2e-5,
        duration=0.5,
    )
    result = {}
    for row in rows:
        if row["status"] != "upper_radius_limit":
            continue
        residual = residual_oscillator(row, v)
        fresh = fresh_packet(row, v, params.amplitude, params.duration)
        live = live_debit(row, v, model, params)
        result[row["label"]] = dict(
            residual_emitter=residual,
            fresh_packet=fresh,
            live_mass=live,
            pulse_fluence_over_residual_ceiling=fresh["shell_fluence"]
            / residual["all_time_fluence_upper"],
            barrier_cost_over_sheet_plus_residual={
                str(b): barrier(v, b)
                / (
                    residual["terminal_sheet_density"]
                    + residual["all_time_fluence_upper"]
                )
                for b in (0.0002, 0.0003)
            },
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(exist_ok=True, parents=True)
    args.output.write_text(
        json.dumps(compute(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
