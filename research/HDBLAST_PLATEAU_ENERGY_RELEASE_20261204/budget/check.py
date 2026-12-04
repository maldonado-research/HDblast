"""Bound radiation production during expansion from the published plateau states."""

import argparse
import json
import math
from pathlib import Path


RESEARCH = Path(__file__).resolve().parents[2]
SOURCE = RESEARCH / "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.json"
MARKERS = ("radius_3", "radius_6", "endpoint")


def minimum_release(initial_nonpotential_ratio, beta, efolds):
    """Lower bounds on the fraction spent from the initial convertible potential."""
    seed = initial_nonpotential_ratio
    # Favor the source by allowing the entire seed to be freely converted.
    survival = math.exp(-4 * efolds)
    sustained = 1 - (1 - beta) * (1 + seed) * math.exp(-4 * beta * efolds)
    prompt = (beta - (1 - beta) * seed * survival) / (
        beta + (1 - beta) * survival
    )
    return {
        "any_transfer_schedule": max(0.0, sustained),
        "single_prompt_release": max(0.0, prompt),
    }


def external_input_floor(seed, beta, efolds):
    """Minimum imported energy in units of the initial comoving plateau energy."""
    radiation_floor = beta / (1 - beta)
    expansion_work_and_inventory = 1 + 4 * math.expm1(3 * efolds) / 3
    return max(0.0, radiation_floor * expansion_work_and_inventory - seed)


def evolve(rhs, initial, end, steps):
    """Integrate the independent dimensionless fluid check by classical RK4."""
    dt = end / steps
    y = tuple(initial)

    def advance(values, slopes, time_step):
        return tuple(v + time_step * s for v, s in zip(values, slopes))

    for i in range(steps):
        t = i * dt
        k1 = rhs(t, y)
        k2 = rhs(t + dt / 2, advance(y, k1, dt / 2))
        k3 = rhs(t + dt / 2, advance(y, k2, dt / 2))
        k4 = rhs(t + dt, advance(y, k3, dt))
        y = tuple(
            v + dt * (a + 2 * b + 2 * c + d) / 6
            for v, a, b, c, d in zip(y, k1, k2, k3, k4)
        )
    return y


def fluid_checks():
    # K and R here are normalized by the initial kinetic energy. The equations
    # are in N = ln(a/a0). The third variable integrates the dilution loss in
    # the a^4-weighted sum; that sum plus this variable must equal one.
    efolds = 1.0
    cases = []
    for gamma in (0.0, 0.5, 2.0, 12.0):
        def damping_rhs(n, state):
            kinetic, radiation, _ = state
            transfer = 2 * gamma * kinetic
            return (
                -6 * kinetic - transfer,
                -4 * radiation + transfer,
                2 * math.exp(4 * n) * kinetic,
            )

        expected_kinetic = math.exp(-(6 + 2 * gamma) * efolds)
        weighted_radiation = -gamma / (1 + gamma) * math.expm1(-2 * (1 + gamma) * efolds)
        for steps in (1024, 2048):
            kinetic, radiation, loss = evolve(damping_rhs, (1, 0, 0), efolds, steps)
            scaled = math.exp(4 * efolds)
            if not math.isclose(scaled * radiation, weighted_radiation, abs_tol=2e-10):
                raise ValueError("Transfer solution disagrees with the constant-rate integral")
            if not math.isclose(kinetic, expected_kinetic, rel_tol=3e-7, abs_tol=1e-22):
                raise ValueError("Kinetic damping solution disagrees with the exponential")
            if abs(scaled * (radiation + kinetic) + loss - 1) > 2e-10:
                raise ValueError("Comoving kinetic-to-radiation budget is inconsistent")
        cases.append({"damping_over_H": gamma, "a4_generated_radiation_per_initial_kinetic": weighted_radiation})

    # Check two physical extremizers in the two-component accounting problem:
    # enough prompt conversion, or an initial pulse plus an on-going transfer
    # that maintains the chosen radiation fraction exactly.
    for beta in (0.5, 0.9):
        for efolds in (0.0, 1.0, 2.0):
            seed = 0.002
            bounds = minimum_release(seed, beta, efolds)
            prompt = bounds["single_prompt_release"]
            final_rad = (seed + prompt) * math.exp(-4 * efolds)
            if not math.isclose(final_rad / (1 - prompt + final_rad), beta, abs_tol=2e-12):
                raise ValueError("Single-pulse saturation check failed")
            total = 1.0 + seed
            def tracking_rhs(_, state):
                potential, radiation = state
                source = 4 * beta * potential
                return -source, -4 * radiation + source

            vacuum, rad = evolve(tracking_rhs, ((1 - beta) * total, beta * total), efolds, 512)
            if max(
                abs(1 - vacuum - bounds["any_transfer_schedule"]),
                abs(rad / (vacuum + rad) - beta),
            ) > 2e-11:
                raise ValueError("Continuously sustained radiation solution failed")

            # With W=1 fixed, replenish radiation at its floor. Track the
            # comoving energy in incoming radiation including the initial pulse.
            minimum_rad = beta / (1 - beta)
            def replenishment_rhs(n, state):
                radiation, _ = state
                external_per_efold = 4 * minimum_rad
                return -4 * radiation + external_per_efold, math.exp(3 * n) * external_per_efold

            rad, imported = evolve(replenishment_rhs, (minimum_rad, minimum_rad - seed), efolds, 512)
            if not math.isclose(imported, external_input_floor(seed, beta, efolds), rel_tol=2e-11):
                raise ValueError("External energy and pressure work failed the saturation check")
            if abs(rad - minimum_rad) > 1e-12:
                raise ValueError("The externally replenished radiation has drifted")
    return cases


def summarize(label, row, potential):
    anchors = row["anchors"]
    endpoint = anchors["endpoint"]
    initial_momentum = anchors["radius_3"]["momentum"]
    results = {}
    for name in MARKERS:
        state = anchors[name]
        a, velocity = state["a"], state["velocity"]
        kinetic = velocity**2 / 2
        remaining = state["energy"] - potential
        if kinetic + state["neutral_energy_density"] > remaining + 2e-15:
            raise ValueError(f"Component energies exceed total density at {label}/{name}")
        if state["H"] <= 0 or state["mu"] < 0 or a > endpoint["a"]:
            raise ValueError(f"Invalid expanding plateau input at {label}/{name}")
        if not math.isclose(a**3 * velocity, initial_momentum, rel_tol=1e-11):
            raise ValueError(f"Inherited force-free momentum mismatch at {label}/{name}")
        efolds = math.log(endpoint["a"] / a)
        kinetic_ratio = kinetic / potential
        seed = remaining / potential
        results[name] = {
            "a": a,
            "kinetic_to_potential": kinetic_ratio,
            "all_nonpotential_to_potential": seed,
            "efolds_to_reference_endpoint_radius": efolds,
            "max_generated_radiation_to_potential_at_reference_radius": kinetic_ratio * math.exp(-4 * efolds),
            "minimum_external_input_per_initial_comoving_plateau_at_fixed_potential": {
                str(beta): {str(n): external_input_floor(seed, beta, n) for n in (0, 1, 2)}
                for beta in (0.5, 0.9)
            },
            "minimum_release_for_radiation_fraction": {
                str(beta): {
                    str(n): minimum_release(seed, beta, n)
                    for n in (0, 1, 2)
                } for beta in (0.5, 0.9)
            },
        }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    parent = json.loads(SOURCE.read_bytes())
    potential = parent["plateau_potential"]
    rows = {
        label: summarize(label, row, potential)
        for label, row in parent["rows"].items() if row["applicable"]
    }
    if len(rows) != 4 or potential != 0.111:
        raise ValueError("Expected four expanding histories on the original plateau")
    record = {
        "potential": potential,
        "constant_damping_control_after_one_efold": fluid_checks(),
        "rows": rows,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
