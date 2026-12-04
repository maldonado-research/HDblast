"""Minimum potential expenditure in a radiation era with signed bulk Maxwell flux."""

import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def release_floor(radius, initial_gravity, potential, length):
    """Use the measured total and the smallest radius of any later majority interval."""
    inverse_radius2 = 1 / radius**2
    factor = math.exp(-2 * length)
    diluted_gravity = initial_gravity * factor
    linear = inverse_radius2 + diluted_gravity
    discriminant = linear**2 - 4 * inverse_radius2 * diluted_gravity * factor
    max_gravity = 0.5 * (linear + math.sqrt(discriminant))
    root = max_gravity / (2 * (1 + math.sqrt(1 + max_gravity)))
    # Below this residual vacuum, expenditure already exceeds the computed requirement.
    prehistory_threshold = (
        2 * inverse_radius2 / (1 + math.sqrt(1 + 2 * inverse_radius2))
    )
    upper = max(prehistory_threshold, root)

    def residual(w):
        min_gravity = 4 * w * (1 + w)
        correction = quad(
            lambda n: 2 / (radius**2 * math.exp(2 * n) * min_gravity - 1),
            0,
            length,
            epsabs=1e-14,
            epsrel=1e-12,
        )[0]
        return min_gravity - diluted_gravity * math.exp(correction)

    if root > prehistory_threshold:
        numerical_root = brentq(residual, prehistory_threshold, potential, xtol=2e-16)
        if abs(root - numerical_root) > 5e-14:
            raise ArithmeticError(
                "Quadrature and implicit root disagree with the quadratic bound"
            )
    return dict(
        maximum_residual_potential=upper,
        minimum_fraction_spent=1 - upper / potential,
        prehistory_threshold=prehistory_threshold,
    )


def transfer_control():
    """Independent mixed-transfer integration with W draining, flux reversals and radiation majority."""
    a0, initial_vacuum, d0, k0 = 120.0, 0.03, 0.0002, 0.0001
    initial_r, initial_B, initial_u = 0.081, 1.1e-5, 4 / a0**4

    def fields(n, y):
        r, magnetic, u = y[:3]
        a = a0 * math.exp(n)
        vacuum = initial_vacuum * math.exp(-4 * n)
        dust, kinetic = d0 * math.exp(-3 * n), k0 * math.exp(-6 * n)
        rho = vacuum + r + dust + kinetic
        enthalpy = 4 * r / 3 + dust + 2 * kinetic
        h = math.sqrt(rho * (2 + rho) + u - 1 / a**2)
        x = 1e-5 * math.cos(6 * n) * math.exp(-2 * n)
        z = 8e-6 * math.sin(11 * n) * math.exp(-2 * n)
        flux, pn = x * z, (x * x + z * z - magnetic * magnetic) / 2
        gravity = u + rho * (2 + rho) + magnetic**2
        g_prime = (
            -4 * u
            - 6 * (1 + rho) * enthalpy
            - 2 * (1 - 1 / (a * h) ** 2) * magnetic**2
            - 2 * (x - magnetic / (a * h)) ** 2
            - 2 * z * z
        )
        return a, vacuum, rho, h, x, flux, pn, gravity, g_prime

    def rhs(n, y):
        r, magnetic, u = y[:3]
        a, vacuum, rho, h, x, flux, pn, _, g_prime = fields(n, y)
        return [
            4 * vacuum - 4 * r + 2 * flux / h,
            -2 * magnetic + 2 * x / (a * h),
            -4 * u - 4 * (pn + (1 + rho) * flux / h),
            -g_prime,
        ]

    grid = np.linspace(0, 1, 301)
    sol = solve_ivp(
        rhs,
        (0, 1),
        (initial_r, initial_B, initial_u, 0),
        method="DOP853",
        rtol=1e-11,
        atol=1e-14,
        t_eval=grid,
        max_step=0.025,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    a, vacuum, rho, h, x, flux, pn, gravity, derivative = np.array(
        [fields(n, s) for n, s in zip(grid, sol.y.T)]
    ).T
    relative_residual = max(abs(gravity + sol.y[3] - gravity[0])) / gravity[0]
    f, minimum_mass = sol.y[0] / rho, min(a**4 * sol.y[2])
    if (
        min(f) < 0.5
        or minimum_mass <= 0
        or min(a * h) <= 1
        or min(flux) >= 0
        or max(flux) <= 0
        or min(pn) >= 0
        or relative_residual > 1e-11
    ):
        raise ArithmeticError("Mixed-source control left its registered domain")
    return dict(
        initial_gravity=gravity[0],
        final_gravity=gravity[-1],
        minimum_radiation_fraction=min(f),
        minimum_bulk_mass=minimum_mass,
        minimum_flux=min(flux),
        maximum_flux=max(flux),
        minimum_normal_pressure=min(pn),
        maximum_normal_pressure=max(pn),
        minimum_radius_times_hubble=min(a * h),
        maximum_relative_ledger_residual=relative_residual,
    )
