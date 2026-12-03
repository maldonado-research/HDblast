"""Audit the source from its measured radius and returning characteristic on the tube."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.special import gammainc, gammaincinv
from scipy.interpolate import CubicSpline

FIELDS = (
    "sigma",
    "r",
    "h",
    "q",
    "p",
    "I",
    "O",
    "emitted",
    "returned",
    "transmitted",
    "expansion",
    "moment",
)


def maximum(values):
    return float(np.max(np.abs(values)))


def integral(values, clock):
    return cumulative_trapezoid(values, clock, initial=0.0)


def interpolate_midpoints(values):
    refined = np.empty(2 * len(values) - 1)
    refined[::2] = values
    refined[1::2] = (values[:-1] + values[1:]) * 0.5
    return refined


def propagate(clock, radius, returning, q0, p0, omega, charge, *, cubic=False):
    """Exact critical propagator at constant midpoint radius and polynomial forcing."""
    dt = omega * np.diff(clock)
    scale = 0.5 * (radius[1:] + radius[:-1]) / radius[0]
    drive = charge * (radius[0] / omega) ** 2 * scale
    end_force = drive * returning[1:]
    slope = drive * np.diff(returning) / dt
    m0, m1, m2 = gammainc(1, dt), gammainc(2, dt), 2 * gammainc(3, dt)
    u0 = end_force * m0 - slope * m1
    u1 = end_force * m1 - slope * m2
    if cubic:
        # Express the source cubic backward from each interval's endpoint, in v=omega*(end-t).
        # Exponential moments integrate it exactly against exp(-v)*(Id+v*N).
        c3, c2, c1, _ = CubicSpline(clock, returning).c
        ds = np.diff(clock)
        slope = drive * (c1 + 2 * c2 * ds + 3 * c3 * ds**2) / omega
        curvature = drive * (c2 + 3 * c3 * ds) / omega**2
        jerk = drive * c3 / omega**3
        m3, m4 = 6 * gammainc(4, dt), 24 * gammainc(5, dt)
        u0 = end_force * m0 - slope * m1 + curvature * m2 - jerk * m3
        u1 = end_force * m1 - slope * m2 + curvature * m3 - jerk * m4
    qforce = scale * u1
    pforce = u0 - u1
    exp = np.exp(-dt)
    a11, a12 = exp * (1 + dt), exp * dt * scale
    a21, a22 = -exp * dt / scale, exp * (1 - dt)
    count = len(clock)
    q_initial, y_initial = np.empty(count), np.empty(count)
    q_return, y_return = np.empty(count), np.empty(count)
    q_initial[0], y_initial[0] = q0, radius[0] * p0 / omega
    q_return[0], y_return[0] = 0.0, 0.0
    for j in range(count - 1):
        q_initial[j + 1] = a11[j] * q_initial[j] + a12[j] * y_initial[j]
        y_initial[j + 1] = a21[j] * q_initial[j] + a22[j] * y_initial[j]
        q_return[j + 1] = a11[j] * q_return[j] + a12[j] * y_return[j] + qforce[j]
        y_return[j + 1] = a21[j] * q_return[j] + a22[j] * y_return[j] + pforce[j]

    factor = omega / radius[0]
    return q_initial, y_initial * factor, q_return, y_return * factor


def replay_coupled(clock, radius, returning, frequencies, couplings, q0, p0):
    """Freeze only r at each midpoint, retaining cross damping and cubic return input."""
    count = len(frequencies)
    frequency_matrix = np.diag(frequencies)
    damping = -0.5 * np.outer(couplings, couplings)
    generator = np.block(
        [[np.zeros_like(damping), frequency_matrix], [-frequency_matrix, damping]]
    )
    # The two registered frequencies give a diagonalisable, well-conditioned generator.
    poles, basis = np.linalg.eig(generator)
    if np.max(poles.real) >= 0 or np.linalg.cond(basis) > 100:
        raise ValueError("Coupled modal exponential requires stable separated poles")
    inverse = np.linalg.inv(basis)
    dt = np.diff(clock)
    transition = np.einsum(
        "ij,tj,jk->tik", basis, np.exp(dt[:, None] * poles), inverse
    ).real
    midpoint = 0.5 * (radius[1:] + radius[:-1])
    scales = np.column_stack(
        [
            np.repeat(1 / np.sqrt(midpoint[:, None]), count, axis=1),
            np.repeat(np.sqrt(midpoint[:, None]), count, axis=1),
        ]
    )
    # Work in [omega_i*q_i,p_i]. At a frozen midpoint radius the local energy
    # coordinates [omega_i*q_i/sqrt(r),sqrt(r)*p_i] evolve under the generator above.
    transition *= scales[:, None, :] / scales[:, :, None]
    modal_drive = inverse @ np.r_[np.zeros(count), couplings]
    spline = CubicSpline(clock, returning)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    modal_increment = np.zeros((len(dt), len(poles)), dtype=complex)
    for node, weight in zip((1 + nodes) / 2, weights / 2):
        field = spline(clock[:-1] + node * dt)
        modal_increment += (weight * dt * field)[:, None] * np.exp(
            ((1 - node) * dt)[:, None] * poles
        )
    increment = (
        ((modal_increment * modal_drive) @ basis.T).real
        * midpoint[:, None] ** 1.5
        / scales
    )
    initial, forced = np.empty((len(clock), 2 * count)), np.empty(
        (len(clock), 2 * count)
    )
    initial[0], forced[0] = np.r_[frequencies * q0, p0], 0.0
    for j, matrix in enumerate(transition):
        initial[j + 1] = matrix @ initial[j]
        forced[j + 1] = matrix @ forced[j] + increment[j]
    return initial, forced


def scattering_checks(frequencies, couplings):
    """Compare harmonic matrix response with the two-mode admittance formula."""
    kernel = np.diag(frequencies)
    generator = np.block(
        [[np.zeros((2, 2)), kernel], [-kernel, -np.outer(couplings, couplings) / 2]]
    )
    drive = np.r_[np.zeros(2), couplings]
    trans_freq = np.sqrt(
        (couplings**2) @ (frequencies[::-1] ** 2) / np.sum(couplings**2)
    )

    def reflected(nu):
        state = np.linalg.solve(1j * nu * np.eye(4) - generator, drive)
        return -(couplings @ state[2:]) / 2

    discrepancies = []
    defects = []
    for nu in frequencies[0] * np.array([0.11, 0.73, 1.16, 2.01, 3.4, 5.1, 10.0]):
        z = 1j * nu
        admittance = np.sum(couplings**2 * z / (z * z + frequencies**2)) / 2
        amplitude = reflected(nu)
        discrepancies.append(abs(amplitude + admittance / (1 + admittance)))
        defects.append(abs(abs(amplitude) ** 2 + abs(1 + amplitude) ** 2 - 1))
    transmission_error = abs(reflected(trans_freq))
    resonance_error = max(abs(1 + reflected(nu)) for nu in frequencies)
    if max(*discrepancies, *defects, transmission_error, resonance_error) > 1e-12:
        raise ValueError("Harmonic two-mode scattering check failed")
    return dict(
        transparency_frequency_over_first=float(trans_freq / frequencies[0]),
        reflection_amplitude_at_transparency=float(transmission_error),
        peak_transmission_amplitude_at_bare_resonance=float(resonance_error),
        maximum_off_resonance_response_discrepancy=max(discrepancies),
        maximum_power_balance_defect=max(defects),
    )


def analytic_checks():
    # The zero-return pulse with q(0)>0 and p(0)=0 has emitted energy proportional
    # to u^2 exp(-2u), where u=omega*sigma. A variable-radius case is checked
    # against an independent high-order ODE integration with prescribed smooth O.
    omega, radius0, q0 = 3.0, 1.7, 0.5
    charge = 2 * np.sqrt(omega)
    clock = np.linspace(0.0, 5.0, 501)
    u = omega * clock
    radius = np.full_like(u, radius0)
    q, p, _, _ = propagate(clock, radius, np.zeros_like(u), q0, 0.0, omega, charge)
    q_exact = q0 * (1 + u) * np.exp(-u)
    p_exact = -omega * q0 / radius0 * u * np.exp(-u)
    flat_error = max(
        maximum(q - q_exact) / q0, maximum(p - p_exact) / (omega * q0 / radius0)
    )
    if flat_error > 1e-12:
        raise ValueError(
            "Constant-radius free solution disagrees with its analytic limit"
        )

    def radius_at(t):
        return radius0 * (1 + 0.06 * t + 0.035 * np.sin(2 * t))

    def returning_at(t):
        return 0.28 * np.exp(-0.18 * t) * np.sin(3.2 * t)

    def rhs(t, state):
        radius = radius_at(t)
        q, p = state
        return [
            radius * p,
            -(omega**2) * q / radius
            - 2 * omega * p
            + charge * radius * returning_at(t),
        ]

    truth = solve_ivp(
        rhs,
        (clock[0], clock[-1]),
        [q0, 0.0],
        method="DOP853",
        rtol=3e-14,
        atol=1e-15,
        dense_output=True,
    )
    errors = []
    for intervals in (100, 200, 400):
        times = np.linspace(0.0, 5.0, intervals + 1)
        q_i, p_i, q_r, p_r = propagate(
            times, radius_at(times), returning_at(times), q0, 0.0, omega, charge
        )
        ref_q, ref_p = truth.sol(times)
        errors.append(
            max(
                maximum(q_i + q_r - ref_q) / q0,
                maximum(p_i + p_r - ref_p) / (omega * q0 / radius0),
            )
        )
    if not truth.success or min(np.asarray(errors[:-1]) / errors[1:]) < 3.8:
        raise ValueError(
            "Source replay did not reach second order on a controlled history"
        )
    frequencies = np.array([omega, 4 * omega])
    couplings = np.sqrt(omega) * np.array([1.7113123309262084, 3.0])
    qstart, pstart = np.array([q0, 0.0]), np.zeros(2)

    def coupled_rhs(t, state):
        rad = radius_at(t)
        qvec, pvec = state[:2], state[2:]
        jump = -(couplings @ pvec) / (2 * rad)
        return np.r_[
            rad * pvec,
            -(frequencies**2) * qvec / rad + couplings * rad * (jump + returning_at(t)),
        ]

    reference = solve_ivp(
        coupled_rhs,
        (clock[0], clock[-1]),
        np.r_[qstart, pstart],
        method="DOP853",
        rtol=3e-14,
        atol=1e-15,
        dense_output=True,
    )
    coupled_errors = []
    for intervals in (100, 200, 400):
        times = np.linspace(0.0, 5.0, intervals + 1)
        rad = radius_at(times)
        free, forced = replay_coupled(
            times, rad, returning_at(times), frequencies, couplings, qstart, pstart
        )
        truth_qp = reference.sol(times).T
        truth_qp[:, :2] *= frequencies
        residual = free + forced - truth_qp
        scaled = np.sum(residual[:, :2] ** 2, axis=1) / rad + rad * np.sum(
            residual[:, 2:] ** 2, axis=1
        )
        coupled_errors.append(float(np.sqrt(np.max(scaled) * radius0) / (omega * q0)))
    if (
        not reference.success
        or min(np.asarray(coupled_errors[:-1]) / coupled_errors[1:]) < 3.7
    ):
        raise ValueError(
            "Coupled replay did not reach second order on a controlled history"
        )
    quantiles = {str(n): float(gammaincinv(3, n / 100) / 2) for n in (5, 50, 95)}
    return dict(
        flat_analytic_state_error=float(flat_error),
        manufactured_scaled_errors=errors,
        coupled_manufactured_energy_norm_errors=coupled_errors,
        coupled_harmonic_response=scattering_checks(frequencies, couplings),
        manufactured_intervals=[100, 200, 400],
        flat_energy_quantiles_omega_sigma=quantiles,
        flat_energy_centroid_omega_sigma=1.5,
        flat_energy_rms_width_omega_sigma=float(np.sqrt(3) / 2),
    )


def summarize(path, mode):
    with np.load(path, allow_pickle=False) as z:
        data = {key: z[key] for key in FIELDS}
        data["load"] = (
            z["load"]
            if mode == "shielded" or "load" in z
            else np.zeros_like(data["sigma"])
        )
        omega, charge, per_copy_u0 = (float(z[key]) for key in ("omega", "g", "U0"))
        coupled = mode == "two_mode"
        if coupled:
            data["q2"], data["p2"] = z["q2"], z["p2"]
            frequencies = np.array([omega, float(z["omega2"])])
            couplings = np.array([charge, float(z["g2"])])
    clock, r, q, p = (data[k] for k in ("sigma", "r", "q", "p"))
    h, incoming, outgoing = (data[k] for k in ("h", "I", "O"))
    if (
        len(clock) < 3
        or np.any(np.diff(clock) <= 0.0)
        or np.min(r) <= 0.0
        or any(
            v.shape != clock.shape or not np.all(np.isfinite(v)) for v in data.values()
        )
    ):
        raise ValueError(f"Invalid source trace in {path.name}")
    if not coupled and not np.isclose(charge * charge / 2, 2 * omega, rtol=1e-13):
        raise ValueError("The analytic propagator requires critical radiation damping")
    kinetic = r * p * p
    potential = omega * omega * q * q / r
    if coupled:
        kinetic += r * data["p2"] ** 2
        potential += frequencies[1] ** 2 * data["q2"] ** 2 / r
    twin_u = kinetic + potential
    if not np.isclose(twin_u[0], 2 * per_copy_u0, rtol=1e-12, atol=1e-15):
        raise ValueError("Initial reservoir energy does not match the specification")
    if per_copy_u0 == 0:
        controls = {
            key: maximum(data[key])
            for key in (
                "I",
                "O",
                "q",
                "p",
                "moment",
                "emitted",
                "returned",
                "transmitted",
            )
        }
        if max(controls.values()) > 1e-13:
            raise ValueError("Nonzero response in the source-off case")
        return dict(zero_source_maxima=controls)

    total0 = 2 * per_copy_u0
    if q[0] <= 0 or p[0] != 0.0:
        raise ValueError("This suite assumes an initially displaced, resting source")
    shielded = mode == "shielded"
    drive_field = np.zeros_like(outgoing) if shielded else outgoing
    expected_incoming = -charge * p / (2 * r)
    if coupled:
        expected_incoming -= couplings[1] * data["p2"] / (2 * r)
    jump_error = maximum(incoming - expected_incoming) / maximum(incoming)
    ledger = (
        twin_u
        - twin_u[0]
        - data["expansion"]
        + data["emitted"]
        + data["transmitted"]
        - data["returned"]
        + data["load"]
    )
    ledger_error = maximum(ledger) / total0
    expected_moment = -charge * (q - q[0]) / 2
    moment_scale = charge * abs(q[0]) / 2
    if coupled:
        expected_moment -= couplings[1] * (data["q2"] - data["q2"][0]) / 2
        if data["q2"][0] != 0.0 or data["p2"][0] != 0.0:
            raise ValueError(
                "The calibrated two-mode source assumes initial energy only in the first mode"
            )
    native_moment_error = maximum(data["moment"] - expected_moment) / moment_scale
    # The geometric work uses the physical tube expansion rate h=d(ln r)/dsigma.
    outgoing_power = 2 * r**3 * outgoing**2
    inward_power = 2 * r**3 * incoming**2
    transmitted_power = 2 * r**3 * (incoming + drive_field) ** 2
    load_power = outgoing_power if shielded else np.zeros_like(outgoing_power)
    geometric_power = h * (kinetic - potential)
    gain = -4 * r**3 * incoming * (incoming + drive_field)
    gap = 4 * r**3 * (incoming + 0.5 * drive_field) ** 2
    quadrature = {}
    for key, derivative in [
        ("emitted", inward_power),
        ("returned", outgoing_power),
        ("transmitted", transmitted_power),
        ("expansion", geometric_power),
        ("load", load_power),
    ]:
        integrated = integral(derivative, clock)
        quadrature[key] = dict(
            reconstructed_end=float(integrated[-1]),
            maximum_error_over_initial_energy=maximum(integrated - data[key]) / total0,
        )
    reconstructed_moment_error = (
        maximum(integral(r * r * incoming, clock) - expected_moment) / moment_scale
    )

    refined_clock = interpolate_midpoints(clock)
    keep = np.unique(np.r_[np.arange(0, len(clock), 2), len(clock) - 1])
    resolution = {}
    if coupled:
        q0 = np.array([q[0], data["q2"][0]])
        p0 = np.array([p[0], data["p2"][0]])

        def reconstruct(t, rad, wave):
            return replay_coupled(t, rad, wave, frequencies, couplings, q0, p0)

        def state_error(difference, rad):
            return maximum(
                np.sqrt(
                    np.sum(difference[:, :2] ** 2, axis=1) / rad
                    + rad * np.sum(difference[:, 2:] ** 2, axis=1)
                )
            ) / np.sqrt(total0)

        states = np.column_stack(
            [omega * q, frequencies[1] * data["q2"], p, data["p2"]]
        )
        coarse = reconstruct(clock[keep], r[keep], drive_field[keep])
        refined = reconstruct(
            refined_clock,
            interpolate_midpoints(r),
            CubicSpline(clock, drive_field)(refined_clock),
        )
        initial, forced = (v[::2] for v in refined)
        predicted = initial + forced
        error = state_error(predicted - states, r)
        sampling_error = state_error(predicted[keep] - coarse[0] - coarse[1], r[keep])
        free_field = -(initial[:, 2:] @ couplings) / (2 * r)
        return_field = -(forced[:, 2:] @ couplings) / (2 * r)
        resolution["green_retained_poles"] = 4
    else:
        original = propagate(clock, r, drive_field, q[0], p[0], omega, charge)
        refined = propagate(
            refined_clock,
            interpolate_midpoints(r),
            CubicSpline(clock, drive_field)(refined_clock),
            q[0],
            p[0],
            omega,
            charge,
            cubic=True,
        )
        q_i, p_i, q_o, p_o = (v[::2] for v in refined)
        q_fit, p_fit = q_i + q_o, p_i + p_o
        qscale, pscale = q[0], omega * q[0] / r[0]

        def state_error(dq, dp):
            return max(maximum(dq) / qscale, maximum(dp) / pscale)

        error = state_error(q_fit - q, p_fit - p)
        interpolation_error = state_error(
            q_fit - original[0] - original[2], p_fit - original[1] - original[3]
        )
        decimated = propagate(
            clock[keep],
            r[keep],
            drive_field[keep],
            q[0],
            p[0],
            omega,
            charge,
            cubic=True,
        )
        sampling_error = state_error(
            q_fit[keep] - decimated[0] - decimated[2],
            p_fit[keep] - decimated[1] - decimated[3],
        )
        free_field = -charge * p_i / (2 * r)
        return_field = -charge * p_o / (2 * r)
        resolution["green_linear_vs_cubic_difference"] = interpolation_error
    contributions = [
        integral(2 * r**3 * component, clock)
        for component in (free_field**2, return_field**2, 2 * free_field * return_field)
    ]
    energies = [float(term[-1]) for term in contributions]
    early_time = 0.05
    if clock[-1] < early_time:
        raise ValueError("Source record ends before the common comparison time")
    early = [float(np.interp(early_time, clock, term)) for term in contributions]
    resolution["common_early_inward_fluence"] = dict(
        tube_proper_time=early_time,
        initial_displacement=early[0],
        measured_return=early[1],
        interference=early[2],
        sum=float(sum(early)),
        native=float(np.interp(early_time, clock, data["emitted"])),
    )
    inward = data["emitted"][-1]
    if inward <= 0:
        raise ValueError("Positive source produced no inward energy")

    # These are independent algebraic identities with solver-integrated ledgers.
    if jump_error > 2e-12 or ledger_error > 5e-5 or native_moment_error > 5e-5:
        raise ValueError(
            f"Source matching, energy or polarization identity failed in {path.name}"
        )
    gain_error = maximum(gain + gap - r**3 * drive_field**2) / max(
        maximum(outgoing_power), maximum(inward_power)
    )
    if gain_error > 1e-12:
        raise ValueError("Two-face gain identity failed")
    if not coupled:
        # Constant-coefficient damped filter in variables X=omega*q/sqrt(r),
        # Y=sqrt(r)*p. The only generator difference is h*diag(-1,1)/2.
        flux_return = r**1.5 * drive_field
        stationary = propagate(
            refined_clock,
            np.ones_like(refined_clock),
            CubicSpline(clock, flux_return)(refined_clock),
            q[0] / np.sqrt(r[0]),
            p[0] * np.sqrt(r[0]),
            omega,
            charge,
            cubic=True,
        )
        flat_q, flat_p, flat_qo, flat_po = (v[::2] for v in stationary)
        state_difference = np.hypot(
            omega * ((q_i + q_o) / np.sqrt(r) - flat_q - flat_qo),
            (p_i + p_o) * np.sqrt(r) - flat_p - flat_po,
        )
        forced_energy = np.trapezoid(0.5 * charge**2 * flat_po**2, clock)
        # Close a *diagnostic* infinite-time filter test by setting input to zero
        # at the observed endpoint. Half of the remaining forced storage leaves each face.
        ringdown = 0.5 * ((omega * flat_qo[-1]) ** 2 + flat_po[-1] ** 2)
        input_energy = np.trapezoid(2 * flux_return**2, clock)
        band_reflection = (
            float((forced_energy + ringdown) / input_energy)
            if input_energy > 0
            else None
        )
        if band_reflection is not None and not 0 <= band_reflection <= 1.001:
            raise ValueError("Passive frozen filter violates its energy bound")
        resolution["stationary_filter"] = dict(
            maximum_energy_norm_difference_over_initial=maximum(state_difference)
            / np.sqrt(total0),
            sampled_geometry_bound_over_initial=1.5
            / omega
            * maximum(h * np.sqrt(twin_u / total0)),
            forced_reflection_fraction_with_terminal_ringdown=band_reflection,
            forced_reflected_energy=float(forced_energy),
            terminal_ringdown_to_collar=float(ringdown),
        )
    field_error = maximum(free_field + return_field - incoming) / maximum(incoming)
    quadrature_error = max(
        value["maximum_error_over_initial_energy"] for value in quadrature.values()
    )
    if max(field_error, quadrature_error) > 0.01:
        raise ValueError(
            f"Independent source or flux reconstruction differs by more than 1% in {path.name}: "
            f"field={field_error:.3g}, quadrature={quadrature_error:.3g}"
        )
    return dict(
        mode=mode,
        source_frequency=omega,
        source_proper_time_end=float(clock[-1]),
        initial_energy_both_copies=total0,
        final_energy_both_copies=float(twin_u[-1]),
        net_displacement_fraction_at_end=float(expected_moment[-1] / moment_scale),
        maximally_allowed_return_gain=(
            float(0.5 * data["returned"][-1]) if not shielded else 0.0
        ),
        sampled_positive_electric_gain=float(
            np.trapezoid(np.maximum(gain, 0.0), clock)
        ),
        net_electric_gain=float(twin_u[-1] - twin_u[0] - data["expansion"][-1]),
        max_jump_error_relative_to_peak=jump_error,
        max_ledger_error_over_initial_energy=ledger_error,
        max_native_moment_error_over_initial_displacement=native_moment_error,
        max_trapezoid_moment_error_over_initial_displacement=reconstructed_moment_error,
        max_gain_identity_residual_over_peak_flux=gain_error,
        quadrature=quadrature,
        green_replay_state_error=error,
        green_decimated_input_difference=sampling_error,
        **resolution,
        green_replay_field_peak_error=field_error,
        green_inward_fluence=dict(
            initial_displacement=energies[0],
            measured_return=energies[1],
            interference=energies[2],
            sum=float(sum(energies)),
            native=float(inward),
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", type=Path, required=True)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    summary = json.loads(args.live.read_text())
    audit = {}
    rows = summary["rows"]
    for row in rows:
        label = row["label"]
        if "prescribed" not in label:
            audit[label] = summarize(args.traces / f"{label}.npz", row["mode"])
    for row in rows:
        if row.get("initial_energy_control") == "one_mode_U0":
            baseline = f"{row['mesh']}_w1"
            if baseline in audit:
                value = audit[row["label"]]["initial_energy_both_copies"]
                if value != audit[baseline]["initial_energy_both_copies"]:
                    raise ValueError(
                        "Matched-energy control has different measured initial energy"
                    )
    if not audit:
        raise ValueError("No physical-emitter traces found")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            dict(analytic=analytic_checks(), rows=audit),
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
