"""Bound the remaining scalar excursion on a regular expanding plateau."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

V = 0.111
S = V * (2.0 + V)
LOWER = 0.03000000000006
UPPER = 0.36


def excursion(radius, velocity):
    """Bound |P| times the integral over all future radii.

    With z=1/(s a²), scale the integral to [0,1] before evaluation.
    The positive binomial series avoids subtraction at large radii.
    """
    z = 1 / (S * radius**2)
    if not 0 < z < 1:
        raise ValueError("A positive lower bound on the expansion rate is required")
    terms = []
    coefficient = 1.0
    power = 1.0
    for n in range(1000):
        terms.append(coefficient * power / (2 * n + 3))
        power *= z
        coefficient *= (2 * n + 1) / (2 * n + 2)
        # All binomial coefficients are <=1. Bound the entire unadded tail.
        tail = power / ((2 * n + 5) * (1 - z))
        if tail < 2e-17:
            break
    else:
        raise ValueError("Expansion bound did not converge")
    scale = abs(velocity) / math.sqrt(S)
    series = scale * (math.fsum(terms) + tail)
    integral = quad(
        lambda y: y * y / math.sqrt(1 - z * y * y),
        0.0,
        1.0,
        epsabs=3e-15,
        epsrel=1.5e-14,
    )[0]
    exact = scale * integral
    if not math.isclose(series, exact, rel_tol=3e-14, abs_tol=0):
        raise ValueError("Series and normalized quadrature disagree")
    y = math.sqrt(z)
    trig = scale * (math.asin(y) - y * math.sqrt(1 - z)) / (2 * y**3)
    # This analytical form subtracts near-equal terms in the far tail.
    if not math.isclose(trig, exact, rel_tol=max(5e-14, 5e-15 / z), abs_tol=0):
        raise ValueError("Trigonometric integral disagrees with quadrature")
    simple = abs(velocity) / (3 * math.sqrt(S - 1 / radius**2))
    if series > simple * (1 + 1e-14):
        raise ValueError("Integrated bound must improve the constant H bound")
    return dict(
        maximum_excursion=series,
        quadrature_excursion=exact,
        trigonometric_excursion=trig,
        constant_h_excursion=simple,
        series_terms=len(terms),
        series_tail_bound=scale * tail,
    )


def anchor(h, i):
    a, phi, pi = (float(h[key][i]) for key in ("a", "phi", "pi"))
    if not (LOWER < phi < UPPER and pi != 0 and h["H"][i] > 0):
        raise ValueError("Anchor outside the expanding free field plateau")
    calc = excursion(a, pi)
    lower = phi - (calc["maximum_excursion"] if pi < 0 else 0)
    upper = phi + (calc["maximum_excursion"] if pi > 0 else 0)
    if not (LOWER < lower <= phi <= upper < UPPER):
        raise ValueError("Future bound reaches edge of flat sector")
    sl = slice(i, None)
    P = a**3 * pi
    p_err = float(np.max(np.abs(h["a"][sl] ** 3 * h["pi"][sl] / P - 1)))
    rate_margin = float(np.min(h["H"][sl] ** 2 - S + 1 / h["a"][sl] ** 2))
    if (
        p_err > 2e-7
        or rate_margin < 0
        or min(h["mu"][sl]) < 0
        or min(h["wall_energy"][sl]) < V
        or min(h["H"][sl]) <= 0
        or min(np.diff(h["a"][sl]), default=0) < 0
        or np.any(h["pi"][sl] * pi <= 0)
        or any(
            np.any(h[key][sl] != 0)
            for key in ("dk", "dV", "gamma", "parent_force", "D")
        )
    ):
        raise ValueError("Sampled evolutions violate plateau hypotheses")
    action, mass = float(h["parent_action"][i]), float(h["parent_mass"][i])
    if not (
        action > 0
        and mass > 0
        and np.all(h["active"][sl] == 1)
        and np.all(h["parent_mass"][sl] == mass)
        and np.allclose(h["parent_action"][sl], action, rtol=2e-11, atol=0)
    ):
        raise ValueError(
            "Neutral dilution needs a constant massive averaged oscillator"
        )
    neutral_density = mass * action / a**3
    terminal_density = float(
        h["parent_mass"][-1] * h["parent_action"][-1] / h["a"][-1] ** 3
    )
    actual = float(h["phi"][-1])
    if not (lower - 2e-12 <= min(h["phi"][sl]) <= max(h["phi"][sl]) <= upper + 2e-12):
        raise ValueError("Later coupled trajectory left its predicted interval")
    return dict(
        t=float(h["t"][i]),
        a=a,
        H=float(h["H"][i]),
        phi=phi,
        velocity=pi,
        momentum=P,
        neutral_energy_density=neutral_density,
        terminal_neutral_energy_density=terminal_density,
        neutral_density_dilution_to_endpoint=neutral_density / terminal_density,
        terminal_neutral_to_scalar_potential=terminal_density / V,
        mu=float(h["mu"][i]),
        energy=float(h["wall_energy"][i]),
        pressure=float(h["wall_pressure"][i]),
        wall_pressure_over_energy=float(h["wall_pressure"][i] / h["wall_energy"][i]),
        potential_fraction_of_wall_energy=float(V / h["wall_energy"][i]),
        future_lower=lower,
        future_upper=upper,
        sufficient_rate_factor_exclusive=calc["maximum_excursion"]
        / ((UPPER - phi) if pi > 0 else (phi - LOWER)),
        sampled_endpoint_phi=actual,
        observed_change_to_endpoint=actual - phi,
        future_momentum_max_relative_error=p_err,
        sampled_minimum_rate_squared_excess=rate_margin,
        **calc
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--traces", type=Path, required=True)
    p.add_argument("--holdout", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    rows = {}
    for case in json.loads(args.holdout.read_bytes())["rows"]:
        label = case["label"]
        with np.load(args.traces / (label + ".npz"), allow_pickle=False) as trace:
            keys = (
                "t",
                "a",
                "H",
                "phi",
                "pi",
                "mu",
                "wall_energy",
                "wall_pressure",
                "dk",
                "dV",
                "gamma",
                "parent_force",
                "parent_action",
                "parent_mass",
                "active",
                "D",
            )
            h = {k: trace[k] for k in keys}
        ii = np.flatnonzero((h["a"] >= 3.0) & (h["H"] > 0))
        if not len(ii):
            rows[label] = {
                "applicable": False,
                "reason": "Did not reach expansion at radius three",
                "terminal_status": case["status"],
            }
            continue
        markers = {}
        for radius in (3, 6):
            idx = np.flatnonzero((h["a"] >= radius) & (h["H"] > 0))
            if len(idx):
                markers["radius_" + str(radius)] = anchor(h, int(idx[0]))
        markers["endpoint"] = anchor(h, -1)
        rows[label] = {
            "applicable": True,
            "terminal_status": case["status"],
            "anchors": markers,
        }
    result = dict(
        plateau_potential=V,
        minimum_expansion_squared_at_infinite_radius=S,
        minimum_radius_for_positive_bound=1 / math.sqrt(S),
        flat_field_interval=[LOWER, UPPER],
        rows=rows,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
