"""Can a finite, earlier charged oscillator drive the late #219 wall?"""

import argparse
import json
from math import atan2, exp, log, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import expm
from scipy.optimize import brentq

RESEARCH = Path(__file__).resolve().parents[2]
RUNS = RESEARCH / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"
CIRCUIT = RESEARCH / "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204" / "emitter/circuit.py"
OMEGA, COUPLING, TARGET = 4.0, 2.0, 0.0006
B_ORDINARY, B_AXIAL = 0.0002, 0.0003


def inputs():
    holdout = json.loads((RUNS / "holdout.json").read_text())
    plateau = json.loads((RUNS / "plateau.json").read_text())
    for row in holdout["rows"]:
        if row["status"] == "upper_radius_limit":
            anchors = plateau["rows"][row["label"]]["anchors"]
            yield row, plateau["plateau_potential"], [
                anchors[key] for key in ("radius_3", "radius_6", "endpoint")
            ]


def system_matrix(h, gamma):
    return np.array([[-h / 2, OMEGA], [-OMEGA, h / 2 - gamma]])


def retention_bound(anchors, gamma, potential=None):
    """Comparison-metric estimate valid on the entire interval, for all phases."""
    rate_steps = []
    c_values = []
    for start, finish in zip(anchors, anchors[1:]):
        dt = finish["t"] - start["t"]
        dn = log(finish["a"] / start["a"])
        lower = 0.0 if potential is None else sqrt(
            max(0.0, potential * (2 + potential) - start["a"] ** -2)
        )
        c = (gamma - lower) / (2 * OMEGA)
        if dn < lower * dt or abs(c) >= 1:
            raise ArithmeticError("Nonapplicable expansion comparison")
        rate_steps.append(-gamma * dt + (dn - lower * dt) / sqrt(1 - c**2))
        c_values.append(c)
    bound = exp(sum(rate_steps)) * (1 + abs(c_values[0])) / (1 - abs(c_values[-1]))
    for a, b in zip(c_values, c_values[1:]):
        bound *= max((1 - b) / (1 - a), (1 + b) / (1 + a))
    return bound


def propagate(anchors, reflection):
    """Early source transfer and two quadratic work/fluence integrals."""
    times = np.array([s["t"] for s in anchors])
    radii = np.array([s["a"] for s in anchors])
    rates = [s["H"] for s in anchors]
    gamma = 0.5 * COUPLING**2 * (1 + reflection)
    hubble = CubicHermiteSpline(times, np.log(radii), rates).derivative()
    y = np.concatenate((np.eye(2).ravel(), np.zeros(8)))
    constant = np.eye(2)

    def rhs(t, y):
        phi = y[:4].reshape(2, 2)
        h = float(hubble(t))
        xx = np.outer(phi[0], phi[0])
        uu = np.outer(phi[1], phi[1])
        return np.concatenate((
            (system_matrix(h, gamma) @ phi).ravel(), (h * (uu - xx)).ravel(),
            uu.ravel(),
        ))

    for left, right, a, b in zip(times, times[1:], radii, radii[1:]):
        result = solve_ivp(rhs, (left, right), y, method="DOP853", rtol=4e-12,
                           atol=1e-15, max_step=0.08)
        if not result.success:
            raise ArithmeticError(result.message)
        y = result.y[:, -1]
        mean_h = log(b / a) / (right - left)
        constant = expm(system_matrix(mean_h, gamma) * (right - left)) @ constant
    phi, work, velocity = y.reshape(3, 2, 2)
    dt = times[-1] - times[0]
    determinant = exp(-gamma * dt)
    if abs(np.linalg.det(phi) / determinant - 1) > 3e-9:
        raise ArithmeticError("Liouville determinant failed")
    balance = phi.T @ phi + 2 * gamma * velocity - work - np.eye(2)
    if np.linalg.norm(balance) > 3e-9:
        raise ArithmeticError("Source energy ledger failed for the phase plane")
    return phi, constant, work, velocity


def barrier(potential, b):
    # Analytic difference between extrema avoids subtracting nearly equal energies.
    return potential * b**3 * (2 - b) / (1 - 2 * b)


def summary(anchors, reflection):
    phi, constant, work, velocity = propagate(anchors, reflection)
    initial_at_rest = np.array([sqrt(TARGET), 0.0])
    final = phi @ initial_at_rest
    inverse = np.linalg.solve(phi, initial_at_rest)
    constant_inverse = np.linalg.solve(constant, initial_at_rest)
    def squared_norm(z):
        return float(z @ z)

    exposure = float(initial_at_rest @ velocity @ initial_at_rest)
    return dict(
        singular_energy_factors=np.linalg.svd(phi, compute_uv=False)[::-1] ** 2,
        piecewise_constant_factors=np.linalg.svd(constant, compute_uv=False)[::-1] ** 2,
        early_energy_to_match_late_rest=squared_norm(inverse),
        alternative_history_early_energy_to_match=squared_norm(constant_inverse),
        early_phase_to_match_late_rest=atan2(inverse[1], inverse[0]),
        initially_at_rest=dict(
            early_energy=TARGET, late_energy=squared_norm(final),
            late_phase=atan2(final[1], final[0]),
            two_copy_expansion_work=float(2 * initial_at_rest @ work @ initial_at_rest),
            two_copy_far_energy=COUPLING**2 * (1 + reflection)**2 * exposure,
            two_copy_receiver_port_energy=COUPLING**2 * (1 - reflection**2) * exposure,
        ),
    )


def late_test(circuit, row, potential, early):
    p = circuit["MODEL"]["Parameters"](
        barrier=B_AXIAL, excursion=0.0, axion_strength=200000.0
    )
    w = circuit["EmitterWall"](row["final"], potential, p, early["late_energy"],
                               OMEGA, COUPLING, early["late_phase"])
    end = 3.0
    solution = w.solve(end)
    if solution.t_events[0].size:
        raise ArithmeticError("Late test reached the bulk mass cutoff")
    def first(event):
        return float(event[0]) if event.size else None

    remaining_ratio = None
    if not solution.t_events[1].size:
        y = solution.y[:, -1]
        radius, _, _, _, _, sheet, *_ = w.background(end, y)
        x = y[1] / w.F
        excess = w.A * x*x * (.25*x*x - (1+w.b)*x/3 + .5*w.b)
        source = 2 * early["late_energy"] * (y[12]**2 + y[13]**2) / radius**3
        remaining_ratio = (source + sheet + y[3] + y[2]**2 / 2 + excess) / barrier(potential, w.b)
    return dict(
        remaining_fraction_of_barrier_if_uncrossed=remaining_ratio,
        late_duration=end, saddle=first(solution.t_events[1]),
        first_radiation_majority=first(solution.t_events[2]),
        first_well_minimum=first(solution.t_events[3]),
    )


def compute():
    circuit = runpy.run_path(str(CIRCUIT))
    rows = {}
    for row, potential, anchors in inputs():
        label = row["label"]
        s = row["final"]
        ratio_max = retention_bound(anchors, COUPLING**2 / 2, potential)
        uf_max = row["U0"] * ratio_max
        wall_max = s["sheet"] + 2 * uf_max / s["a"]**3
        shallow, deep = [barrier(potential, b) for b in (B_ORDINARY, B_AXIAL)]
        open_source = summary(anchors, 0.0)
        protected = summary(anchors, -1.0)
        if not max(open_source["singular_energy_factors"]) < ratio_max:
            raise ArithmeticError("Numerics exceeded comparison estimate")
        if wall_max >= shallow:
            raise ArithmeticError("Claimed late energetic obstruction failed")
        protected_test = late_test(circuit, row, potential, protected["initially_at_rest"])
        if protected_test["first_radiation_majority"] is None:
            raise ArithmeticError("Protected carried state failed to produce majority")
        # A partial-reflection example samples a passive imperfect store.
        partial = summary(anchors, -0.75)
        leakage = {}
        for eta in (-.99, -.95, -.90):
            carried = summary(anchors, eta)["initially_at_rest"]
            late = late_test(circuit, row, potential, carried)
            expected = eta == -.99 or (eta == -.95 and "half_positive" in label)
            if (late["first_radiation_majority"] is not None) != expected:
                raise ArithmeticError("Changed partial-shield late response")
            if not expected and not 0 <= late["remaining_fraction_of_barrier_if_uncrossed"] < 1:
                raise ArithmeticError("Missing late no-crossing energy certificate")
            leakage[str(eta)] = dict(early_ledger=carried, release=late)
        rows[label] = dict(
            initial_reference_budget=row["U0"], elapsed=anchors[-1]["t"]-anchors[0]["t"],
            initial_radius=anchors[0]["a"], late_radius=s["a"], late_sheet=s["sheet"],
            open_upper_retained_fraction=ratio_max,
            open_upper_retained_fraction_expanding_only=retention_bound(anchors, 2.0),
            open_upper_source_energy=uf_max, open_upper_late_receiver_energy_density=wall_max,
            barriers=dict(ordinary=shallow, axial=deep),
            maximum_energetically_allowed_b=brentq(
                lambda b: barrier(potential, b)-wall_max, 0.0, B_AXIAL, xtol=1e-16
            ),
            open=open_source, partial_negative_reflection=partial, leaky_at_rest=leakage,
            protected=protected, late_test_after_protected_storage=protected_test,
        )
    if len(rows) != 4:
        raise ArithmeticError("Expected four inherited expanding backgrounds")
    return dict(omega=OMEGA, coupling=COUPLING, target_energy_per_copy=TARGET,
                reflection_coefficients=dict(open=0, partial=-0.75, protected=-1),
                rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    path = parser.parse_args().output
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(compute(), default=lambda arr: arr.tolist(),
                               indent=2, sort_keys=True, allow_nan=False) + "\n")
