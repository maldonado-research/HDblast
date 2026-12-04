"""Euclidean action diagnostics for the isolated test-field false well."""

import math

import numpy as np
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
from scipy.special import kve


def gradient(y, barrier):
    return y * (1 - y) * (1 - barrier * y)


def relative_potential(y, barrier):
    return y * y * (0.5 - (1 + barrier) * y / 3 + barrier * y * y / 4)


def integral(function, stop):
    return quad(function, 0, stop, epsabs=2e-9, epsrel=2e-10, limit=120)[0]


def flat_profile(b, stop=32.0, tolerance=2e-8):
    radius = np.linspace(0.0, stop, 401)

    def rhs(r, z):
        return np.array([z[1], gradient(z[0], b)])

    # In four flat dimensions the small positive tail is proportional to K1(r)/r.
    robin = kve(0, stop) / kve(1, stop) + 2 / stop

    def boundary(start, end):
        return np.array([start[1], end[1] + robin * end[0]])

    trial = 8 / (1 + (radius / 1.4) ** 2) ** 2
    slope = -32 * radius / 1.4**2 / (1 + (radius / 1.4) ** 2) ** 3
    result = solve_bvp(
        rhs,
        boundary,
        radius,
        [trial, slope],
        S=np.array([[0.0, 0.0], [0.0, -3.0]]),
        tol=tolerance,
        max_nodes=16000,
    )
    if not result.success or not (1 < result.y[0, 0] < 1 / b):
        raise RuntimeError("Positive, nonconstant Euclidean solution required")
    if np.max(result.y[1]) > 1e-10 or np.min(result.y[0]) < -1e-10:
        raise ArithmeticError("Flat profile lost monotonicity")
    kinetic = integral(lambda r: 0.5 * r**3 * result.sol(r)[1] ** 2, stop)
    potential = integral(lambda r: r**3 * relative_potential(result.sol(r)[0], b), stop)
    if abs(kinetic + 2 * potential) > 1e-7 * kinetic:
        raise ArithmeticError("Euclidean dilation identity failed")
    return result, 2 * math.pi**2 * (kinetic + potential)


def curved_test(b, mass_over_h_sq, flat, pole_cut=1e-4):
    """Nonconstant O(4)-invariant profile with an imposed round S4 metric."""
    m = math.sqrt(mass_over_h_sq)
    end = math.pi * m
    r = np.unique(
        np.r_[
            np.linspace(pole_cut, min(24, end - pole_cut), 280),
            np.linspace(min(24, end - pole_cut), end - pole_cut, 100),
        ]
    )

    def rhs(r, u):
        return np.array([u[1], gradient(u[0], b) - 3 * u[1] / (m * np.tan(r / m))])

    def boundary(left, right):
        return [
            left[1] - pole_cut * gradient(left[0], b) / 4,
            right[1] + pole_cut * gradient(right[0], b) / 4,
        ]

    trial = flat.sol(np.clip(r, 0, flat.x[-1]))
    solution = solve_bvp(rhs, boundary, r, trial, tol=3e-8, max_nodes=20000)
    if not solution.success or not (
        1 < solution.y[0, 0] < 1 / b and 0 <= solution.y[0, -1] + 1e-13 < 1
    ):
        raise ArithmeticError("No verified inhomogeneous Euclidean profile")
    if np.max(solution.y[1]) > 1e-9:
        raise ArithmeticError("Curved profile must be monotone")

    # Excluded pole caps contribute O(pole_cut^4).
    def density(r):
        y, d = solution.sol(r)
        return (m * np.sin(r / m)) ** 3 * (0.5 * d * d + relative_potential(y, b))

    act = (
        2
        * math.pi**2
        * quad(density, pole_cut, end - pole_cut, epsabs=2e-9, epsrel=2e-10, limit=180)[
            0
        ]
    )
    return act, solution


def spectrum(b, mass_over_h_sq, profile, nodes):
    """Low test-field fluctuation eigenvalues on the fixed four-sphere, in H²."""
    step = math.pi / (nodes + 1)
    theta = np.arange(1, nodes + 1) * step
    y = profile.sol(theta * math.sqrt(mass_over_h_sq))[0]
    potential = mass_over_h_sq * (1 - 2 * (1 + b) * y + 3 * b * y**2)
    off = -np.ones(nodes - 1) / step**2
    eigs = []
    for ell in (0, 1, 2):
        diag = (
            2 / step**2
            + potential
            - 2.25
            + (ell * (ell + 2) + 0.75) / np.sin(theta) ** 2
        )
        eigs.append(
            eigh_tridiagonal(
                diag, off, select="i", select_range=(0, 1), eigvals_only=True
            )
        )
    return np.asarray(eigs)


def analyze(v, b, width):
    A = 12 * v / (1 - 2 * b)
    h2 = v * (2 + v)
    mf2 = A * b / width**2
    barrier_height = v * b**3 * (2 - b) / (1 - 2 * b)
    prefactor = width**4 * b / A
    sol, flat = flat_profile(b)
    _, refined = flat_profile(b, stop=40.0, tolerance=6e-9)
    if abs(flat / refined - 1) > 2e-7:
        raise ArithmeticError("Flat action does not survive tail/mesh refinement")

    # Check by an independent outward IVP from the fitted central field.
    y0 = sol.y[0, 0]
    core_radius = brentq(lambda r: sol.sol(r)[0] - 1, 0.0, 20.0)
    eps = 1e-5

    def ode(r, u):
        return [u[1], gradient(u[0], b) - 3 * u[1] / r]

    ivp = solve_ivp(
        ode,
        (eps, 2 * core_radius),
        [y0 + gradient(y0, b) * eps**2 / 8, gradient(y0, b) * eps / 4],
        method="DOP853",
        rtol=2e-11,
        atol=2e-13,
        dense_output=True,
    )
    if not ivp.success or max(abs(ivp.sol(core_radius) - sol.sol(core_radius))) > 2e-7:
        raise ArithmeticError("Independent IVP disagrees at the barrier radius")

    # Adams (1993), Eq. (3.14); the coefficients fit a reduced action.
    delta = 9 * b / (1 + b) ** 2
    quartic = A / (4 * width**4)
    adams = (
        math.pi**2
        / (3 * quartic)
        * delta
        * (13.832 - 10.819 * delta + 2.0765 * delta**2)
        / (2 - delta) ** 3
    )
    action_flat = prefactor * flat
    if abs(adams / action_flat - 1) > 0.025:
        raise ArithmeticError("Flat action differs from the published quartic fit")
    fixed_s4_constant = 8 * math.pi**2 * barrier_height / (3 * h2 * h2)
    top_ratio = (1 - b) * mf2 / h2

    def negative_count(level):
        return (level + 1) * (level + 2) * (2 * level + 3) // 6

    j = 0
    while (j + 1) * (
        j + 4
    ) < top_ratio:  # strict; an exactly vanishing mode is marginal
        j += 1
    out = dict(
        flat_action_per_S0=action_flat,
        flat_action_adams_fit_per_S0=adams,
        flat_bubble_center_in_barrier_widths=y0,
        flat_barrier_crossing_radius_in_Hubble_lengths=core_radius
        * math.sqrt(h2 / mf2),
        fixed_S4_barrier_action_per_S0=fixed_s4_constant,
        fixed_S4_top_negative_scalar_modes=sum(negative_count(l) for l in range(j + 1)),
        top_curvature_over_H_squared=top_ratio,
        false_well_mass_over_H=math.sqrt(mf2 / h2),
        false_to_top_energy_density=barrier_height,
    )
    # Include a curvature-resolved nonconstant saddle only where the chosen
    # continuation is far enough from the first bifurcation to be well resolved.
    if mf2 / h2 >= 5 and mf2 / h2 <= 2e5:
        s4, profile = curved_test(b, mf2 / h2, sol)
        repeated, _ = curved_test(b, mf2 / h2, sol, pole_cut=5e-5)
        if not 0 < s4 * prefactor < fixed_s4_constant or abs(s4 / repeated - 1) > 1e-7:
            raise ArithmeticError("Curved saddle action checks failed")
        coarse = spectrum(b, mf2 / h2, profile, 4095)
        fine = spectrum(b, mf2 / h2, profile, 8191)
        if not (
            fine[0, 0] < -1
            and fine[0, 1] > 1
            and abs(fine[1, 0]) < 0.01
            and fine[2, 0] > 1
            and np.max(abs(fine - coarse)) < 0.02
        ):
            raise ArithmeticError(
                "Single-negative-mode control failed for fixed sphere"
            )
        # Four exact ℓ=1 zero modes rotate the solution's center. Numerical
        # fluctuations in their tiny residuals are excluded from the report.
        out["fixed_S4_first_two_l0_eigenvalues_over_H_squared"] = fine[0].tolist()
        out["fixed_S4_nonconstant_action_per_S0"] = s4 * prefactor
    return out
