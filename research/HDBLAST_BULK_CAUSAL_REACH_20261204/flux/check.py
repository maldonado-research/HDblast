"""Bound the radiation that direct bulk Maxwell influx can support at fixed potential."""

import argparse
import json
import math
import runpy
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

PARENT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203"
    / "runs"
)


def functional(mass_density, potential, radiation, dust, kinetic, magnetic):
    """The compensated density and its part independent of the bulk magnetic field."""
    matter = radiation + dust + kinetic
    core = mass_density + 2 * (1 + potential) * (radiation + kinetic) + matter**2
    return core + magnetic**2, core


def signed_derivative(
    radius,
    hubble,
    potential,
    radiation,
    dust,
    kinetic,
    core,
    magnetic,
    electric,
    radial,
):
    """Exact derivative in log-radius, split into sign-definite pieces when aH >= 1."""
    matter = radiation + dust + kinetic
    expansion = radius * hubble
    loss = matter**2 - matter * dust / 2 + (1 + potential + matter) * kinetic
    return (
        -4 * core
        - 2 * (1 - 1 / expansion**2) * magnetic**2
        - 2 * (electric - magnetic / expansion) ** 2
        - 2 * radial**2
        - 4 * loss
    )


def algebra_check():
    """Check the square completion by exact differentiation at signed rational states."""
    q = Fraction
    cases = 0
    for i in (q(-2, 5), q(1, 2), q(0)):
        for o in (q(1, 7), q(-3, 4), q(0)):
            for magnetic in (q(2, 3), q(-2, 5)):
                a, h = q(7, 2), q(4, 5)
                v, r, d, k, u = q(1, 8), q(1, 3), q(2, 9), q(1, 20), q(1, 23)
                b, flux = r + d + k, i**2 - o**2
                electric, radial = i + o, i - o
                pressure = i**2 + o**2 - magnetic**2 / 2
                r_prime, d_prime, k_prime = -4 * r + 2 * flux / h, -3 * d, -6 * k
                b_prime = r_prime + d_prime + k_prime
                u_prime = -4 * u - 4 * (pressure + (1 + v + b) * flux / h)
                B_prime = -2 * magnetic + 2 * electric / (a * h)
                _, core = functional(u, v, r, d, k, magnetic)
                direct = (
                    u_prime
                    + 2 * (1 + v) * (r_prime + k_prime)
                    + 2 * b * b_prime
                    + 2 * magnetic * B_prime
                )
                identity = signed_derivative(
                    a, h, v, r, d, k, core, magnetic, electric, radial
                )
                if direct != identity:
                    raise ArithmeticError(
                        "Exact wall/mass derivative disagrees with square completion"
                    )
                cases += 1
    return cases


def forced_control():
    """Evolve a hypothetical stress/flux input with both signs and a negative normal pressure."""
    v, a0, r0, d0, k0, magnetic0, mu0 = 0.111, 5.0, 0.008, 0.005, 0.001, 0.05, 4.0
    initial, _ = functional(mu0 / a0**4, v, r0, d0, k0, magnetic0)

    def fields(n, state):
        radiation, magnetic, u = state[:3]
        a = a0 * math.exp(n)
        dust, kinetic = d0 * math.exp(-3 * n), k0 * math.exp(-6 * n)
        rho = v + radiation + dust + kinetic
        h = math.sqrt(rho * (2 + rho) + u - 1 / a**2)
        electric = 0.04 * math.cos(6 * n) * math.exp(-2 * n)
        radial = 0.035 * math.sin(11 * n) * math.exp(-2 * n)
        flux, pressure = electric * radial, (electric**2 + radial**2 - magnetic**2) / 2
        energy, core = functional(u, v, radiation, dust, kinetic, magnetic)
        derivative = signed_derivative(
            a, h, v, radiation, dust, kinetic, core, magnetic, electric, radial
        )
        return a, h, rho, electric, flux, pressure, energy, derivative

    def rhs(n, state):
        radiation, magnetic, u = state[:3]
        a, h, rho, electric, flux, pressure, energy, derivative = fields(n, state)
        return [
            -4 * radiation + 2 * flux / h,
            -2 * magnetic + 2 * electric / (a * h),
            -4 * u - 4 * (pressure + (1 + rho) * flux / h),
            -derivative,
        ]

    n_grid = np.linspace(0.0, 1.0, 401)
    solution = solve_ivp(
        rhs,
        (0.0, 1.0),
        (r0, magnetic0, mu0 / a0**4, 0.0),
        method="DOP853",
        t_eval=n_grid,
        rtol=1e-11,
        atol=1e-14,
        max_step=0.025,
    )
    if not solution.success:
        raise ArithmeticError(solution.message)
    rows = np.array([fields(n, s) for n, s in zip(n_grid, solution.y.T)]).T
    radius, hubble, _, _, flux, pressure, energy, derivative = rows
    if (
        flux.min() >= 0
        or flux.max() <= 0
        or pressure.min() >= 0
        or derivative.max() >= 0
        or min(solution.y[0]) <= 0
        or min(solution.y[2]) <= 0
        or min(radius * hubble) <= 1
    ):
        raise ArithmeticError(
            "Control missed the specified signed flux or regular expansion"
        )
    residual = np.max(np.abs(energy + solution.y[3] - initial))
    if residual > 1e-11 * initial or np.any(np.diff(energy) > 0):
        raise ArithmeticError("Dynamical control violates its integrated balance")
    return dict(
        initial_functional=initial,
        final_functional=energy[-1],
        minimum_flux=flux.min(),
        maximum_flux=flux.max(),
        minimum_normal_pressure=pressure.min(),
        maximum_normal_pressure=pressure.max(),
        minimum_bulk_mass=np.min(solution.y[2] * radius**4),
        minimum_radius_times_hubble=np.min(radius * hubble),
        balance_residual_in_initial_units=residual / initial,
    )


def endpoint(row, potential, release_floor):
    s = row["final"]
    a, mu, dust = s["a"], s["mu"], s["chi_energy"]
    radiation, kinetic, magnetic = s["sheet"], 0.5 * s["pi"] ** 2, s["B"]
    epsilon = radiation + kinetic + dust
    if (
        abs(s["rho"] - (potential + epsilon)) > 1e-14
        or abs(s["pressure"] - (-potential + radiation / 3 + kinetic)) > 1e-14
        or abs(radiation - s["K"] * (s["X"] ** 2 + magnetic**2) / 2) > 1e-25
    ):
        raise ValueError("The inherited energy or pressure split changed")
    u = mu / a**4
    h2 = s["rho"] * (2 + s["rho"]) + u - 1 / a**2
    if abs(h2 - s["H"] ** 2) > 1e-9 or mu < 0 or s["H"] <= 0:
        raise ValueError("Inherited shell constraint or positive-mass branch changed")
    energy, core = functional(u, potential, radiation, dust, kinetic, magnetic)
    lower_expansion2 = a * a * potential * (2 + potential) - 1
    if lower_expansion2 <= 1:
        raise ValueError("The bound on aH cannot prove monotonicity here")
    before = energy / (2 * (1 + potential) * potential)
    bounds = {}
    for n in (0, 1, 2):
        dilution = math.exp(-2 * n) * (1 - math.expm1(-2 * n) / lower_expansion2)
        bounds[str(n)] = before * dilution
    return dict(
        label=row["label"],
        minimum_potential_spent_with_bulk_flux={
            str(n): release_floor(
                a, u + s["rho"] * (2 + s["rho"]) + magnetic**2, potential, n
            )
            for n in (0, 0.5, 1, 2)
        },
        radius=a,
        bulk_mass=mu,
        bulk_mass_rate=s["mu_dot"],
        initial_radiation_like_density=radiation,
        initial_comoving_magnetic_flux=a * a * magnetic,
        initial_functional=energy,
        initial_nonmagnetic_part=core,
        lower_radius_times_hubble=math.sqrt(lower_expansion2),
        initial_radiation_over_V=radiation / potential,
        radiation_over_V_upper_by_efold=bounds,
        required_majority_to_upper_ratio_at_start=1 / before,
        shell_incident_energy_before_start=row["diagnostics"][
            "wall_incident_proper_energy"
        ],
        shell_outgoing_energy_before_start=row["diagnostics"][
            "wall_outgoing_proper_energy"
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads((PARENT / "holdout.json").read_text())
    v = json.loads((PARENT / "plateau.json").read_text())["plateau_potential"]
    mixed = runpy.run_path(str(Path(__file__).with_name("drain.py")))
    rows = [
        endpoint(r, v, mixed["release_floor"])
        for r in data["rows"]
        if r["status"] == "upper_radius_limit"
    ]
    if len(rows) != 4:
        raise ValueError(
            "Expected both expanding preparations at both fine resolutions"
        )
    result = dict(
        plateau=v,
        endpoint_bounds=rows,
        exact_signed_rational_cases=algebra_check(),
        signed_flux_control=forced_control(),
        variable_potential_control=mixed["transfer_control"](),
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
