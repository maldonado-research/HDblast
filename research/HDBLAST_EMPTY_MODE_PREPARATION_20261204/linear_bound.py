"""Charge ceiling for a constant coordinate spring and initially resting donor modes.

Run python -I linear_bound.py --output linear-results.json. NumPy supplies a
separate normal-mode check. The analytic bounds do not require numeric evolution.
"""

import argparse
import json
from math import isclose, pi, sqrt
from pathlib import Path

import numpy as np

# Native proper angular frequencies per unit tube clock, and slow frequency on
# the common clock of this primary, fixed-radius control. See linear-note.md.
FAST = (1511.7043847258083, 6046.817538903233)
SLOW = 4.0
TARGET = 0.0006
FROZEN_LAPSE = 0.9980004956632057
# Eightfold #216 isolated proper energies per copy and unit solid angle.
LAUNCH = {
    "center": (0.9779089128602569, 0.0002062368221015465),
    "half_positive": (0.9690527817807102, 0.009062367901648306),
}


def envelope(epsilon, kappa):
    """Supremum over the two independent modal phases, 0 < epsilon <= 1."""
    if not 0 < epsilon <= 1 or not 0 <= abs(kappa) < 1:
        raise ValueError("Require a positive slow frequency and a stable spring")
    c = abs(kappa)
    if c == 0:
        return 0.0
    margin = sqrt((1 - c) * (1 + c))
    if margin < epsilon:
        return epsilon**2
    # The denominator is kappa^2 + (margin-epsilon)^2. This form also
    # handles near-equal bare frequencies without subtracting close numbers.
    return epsilon**2 * c**2 / (c**2 + (margin - epsilon)**2)


def eigen_check(epsilon, kappa):
    """Independent eigenbasis evaluation at extremal phases and on a time grid."""
    c = abs(kappa)
    K = np.array([[1.0, kappa * epsilon], [kappa * epsilon, epsilon**2]])
    vals, basis = np.linalg.eigh(K)
    if np.min(vals) <= 0:
        raise ArithmeticError("Spring is not positive definite")
    rates = np.sqrt(vals)
    # Initial unit donor displacement, zero momenta; 2 E0=1.
    coeff = basis[0].copy()

    def state(angles):
        q = basis @ (coeff * np.cos(angles))
        p = basis @ (-coeff * rates * np.sin(angles))
        return q, p

    # Extremal points of the difference of the two modal ellipses. The
    # squared sine of their common support direction follows from concavity.
    sin2 = 1.0 if c == 0 else min(1.0, (1.0 - epsilon**2) / c**2)
    nx, ny = sqrt(1.0 - sin2), sqrt(sin2)
    angles = np.arctan2(rates * ny, epsilon * nx)
    angles[0] += pi
    q, p = state(angles)
    torus_value = float(p[1]**2 + (epsilon * q[1])**2)
    bound = envelope(epsilon, kappa)
    if not isclose(torus_value, bound, rel_tol=2e-10, abs_tol=1e-22):
        raise ArithmeticError("Eigenbasis and analytic envelope disagree")

    # These two phases actually evolve with a common time. The envelope can
    # exceed the maximum attained on a finite interval or a rational orbit.
    times = np.linspace(0.0, 20.0 / epsilon, 2049)
    angles = rates[:, None] * times
    q = basis @ (coeff[:, None] * np.cos(angles))
    p = basis @ (-coeff[:, None] * rates[:, None] * np.sin(angles))
    fractions = p[1]**2 + (epsilon * q[1])**2
    doubled_energy = np.einsum("it,it->t", p, p) + np.einsum("it,ij,jt->t", q, K, q)
    if np.max(abs(doubled_energy - 1.0)) > 3e-12 or np.max(fractions) > bound + 1e-14:
        raise ArithmeticError("Common-time trajectory failed energy or envelope check")
    return dict(absolute_kappa=c, torus_envelope=bound,
                sampled_common_time_max=float(np.max(fractions)))


def general_donor_check():
    """Three oscillators with two signed springs into the initially empty port."""
    e = SLOW / FAST[0]
    donor = np.diag(np.square(np.asarray(FAST) / FAST[0]))
    mixing = np.array([0.78 * e, -0.60 * e * FAST[1] / FAST[0]])
    K = np.block([[donor, mixing[:, None]], [mixing[None, :], np.array([[e**2]])]])
    q0 = np.array([0.7, -0.45, 0.0])
    vals, U = np.linalg.eigh(K)
    if np.min(vals) <= 0:
        raise ArithmeticError("Indefinite three-mode control")
    rates = np.sqrt(vals)
    modes = U.T @ q0
    angles = rates[:, None] * np.linspace(0.0, 50.0/e, 4097)
    q = U @ (modes[:, None] * np.cos(angles))
    p = U @ (-(modes * rates)[:, None] * np.sin(angles))
    energy0 = float(q0 @ K @ q0 / 2)
    ceiling = float(e**2 * (q0 @ q0) / 2)
    measured = float(np.max((p[-1]**2 + (e*q[-1])**2) / 2))
    # The directly evaluated generalized invariant is 2J = q'q + p'K^-1 p.
    two_j = np.sum(q*q, axis=0) + np.sum(p * np.linalg.solve(K, p), axis=0)
    if np.max(abs(two_j - q0 @ q0)) > 2e-11 or measured > ceiling:
        raise ArithmeticError("Three-mode resting-donor invariant failed")
    return dict(signed_normalized_springs=[0.78, -0.60],
                sampled_max_fraction=measured/energy0, ceiling_fraction=ceiling/energy0)


def benchmark(energies, lapse):
    # All values are in the slow-mode clock. At constant d(sigma)/d(tau)=N,
    # H_tau=N H_sigma and Omega_tau=N Omega_sigma for the donor subsystem.
    mean = sum(energies)
    donor_tau = [lapse * E for E in energies]
    omega_tau = [lapse * om for om in FAST]
    maximum = sum(E * (SLOW / om)**2 for E, om in zip(donor_tau, omega_tau))
    return dict(donor_proper_energies=list(energies),
                donor_energy_on_common_clock=sum(donor_tau),
                angular_frequencies_on_common_clock=omega_tau,
                target_fraction_of_original_proper_energy=TARGET / mean,
                bare_slow_energy_ceiling=maximum,
                ceiling_fraction_of_original_proper_energy=maximum/mean,
                target_over_ceiling=TARGET/maximum)


def compute():
    e = SLOW / FAST[0]
    strengths = (0.0, .5, .9, .99, .999, .99999, .9999999)
    simulated = [eigen_check(e, k) for k in strengths]
    for k in strengths:
        eigen_check(e, -k)
    # Genuinely degenerate bare frequencies, including the uncoupled limit.
    eigen_check(1.0, 0.0)
    eigen_check(1.0, .5)
    return dict(
        source_frequencies_proper=list(FAST), slow_frequency=SLOW, target_per_copy=TARGET,
        fixed_radius_single_clock={k: benchmark(v, 1.0) for k, v in LAUNCH.items()},
        optional_separated_constant_clock=dict(
            lapse=FROZEN_LAPSE, rows={k: benchmark(v, FROZEN_LAPSE) for k, v in LAUNCH.items()}
        ),
        one_donor=dict(bare_frequency_ratio=e, critical_kappa_threshold=sqrt(1-e*e),
                       universal_fraction=e**2, example_envelopes=simulated),
        three_mode_check=general_donor_check(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    dest = parser.parse_args().output
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(compute(), indent=2, sort_keys=True, allow_nan=False) + "\n")
