"""Total non-vacuum matter bound for the HDblast Maxwell wall equations."""

import argparse
import json
import math
from pathlib import Path

from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"


def envelope(n, a0, potential):
    aterm = a0 * a0 * potential * (2 + potential)
    if aterm <= 2 or n < 0:
        raise ValueError(
            "Expansion must have the strictly positive damping margin aH>1"
        )
    exp2 = math.exp(-2 * n)
    return exp2 * (1 + (-math.expm1(-2 * n)) / (aterm - 1))


def ceilings(a, mass, potential, matter, field_squared, neutral, kinetic):
    geom = mass / a**4
    base = geom + matter * (2 * (1 + potential) + matter) + field_squared
    tight = geom + matter**2 + 2 * (1 + potential) * (matter - neutral) + field_squared
    if (
        min(mass, matter, kinetic, matter - neutral - kinetic + 4e-15, field_squared)
        < 0
    ):
        raise ValueError("Negative energy component in the archived starting state")

    # Invert G(V+b)-G(V)=(2+2V+b)b without subtracting nearly equal roots.
    def invert(value):
        return value / (math.sqrt((1 + potential) ** 2 + value) + 1 + potential)

    at = {}
    for label, n in (("initial", 0.0), ("one_efold", 1.0), ("two_efolds", 2.0)):
        factor = envelope(n, a, potential)
        at[label] = dict(
            efolds=n,
            decay_ceiling=factor,
            all_nonvacuum_over_V=invert(base * factor) / potential,
            radiation_over_V_if_dust_and_stiff_separate=tight
            * factor
            / (2 * (1 + potential) * potential),
        )
    return dict(
        a=a,
        mu=mass,
        initial_nonvacuum_over_V=matter / potential,
        initial_B_squared_upper=field_squared,
        initial_general_energy_measure_upper=base,
        bounds=at,
    )


def identity_checks():
    """Direct differentiation and completed squares on signed Maxwell states."""
    for potential in (0.05, 0.111):
        for b in (0.001, 0.2):
            for pressure in (-b / 3, 0, b / 3, b):
                for x, z, mag in (
                    (0.12, -0.07, 0.34),
                    (-0.05, -0.02, -0.08),
                    (0.0, 0.12, -0.3),
                    (0.09, 0.0, 0.0),
                ):
                    a, mu = 5.0, 0.7
                    energy = potential + b
                    h = math.sqrt(energy * (2 + energy) + mu / a**4 - 1 / a**2)
                    normal = (x * x + z * z - mag * mag) / 2
                    influx = x * z
                    mu_prime = -4 * a**4 * (normal + influx * (1 + energy) / h)
                    b_prime = 2 * influx / h - 3 * (b + pressure)
                    mag_prime = -2 * mag + 2 * x / (a * h)
                    direct = (
                        (mu_prime - 4 * mu) / a**4
                        + 2 * (1 + energy) * b_prime
                        + 2 * mag * mag_prime
                    )
                    squares = (
                        -4 * mu / a**4
                        - 6 * (1 + energy) * (b + pressure)
                        - 2 * (1 - 1 / (a * h) ** 2) * mag**2
                        - 2 * (x - mag / (a * h)) ** 2
                        - 2 * z * z
                    )
                    if abs(direct - squares) > 3e-14:
                        raise ArithmeticError(
                            "Signed flux or normal stress identity failed"
                        )


def conversion_example(dust0, a0, mass, potential):
    """Ordinary pressureless matter changing into light at twice the Hubble rate."""

    # Take zero wave and zero initial radiation so that the whole example has
    # an exact solution with constant exterior mass, independent of the clock.
    def rhs(n, y):
        dust, radiation = y
        return [-5 * dust, -4 * radiation + 2 * dust]

    sol = solve_ivp(rhs, (0, 1), (1.0, 0.0), rtol=2e-12, atol=1e-14, dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    witness = None
    initial_measure = mass / a0**4 + dust0 * (2 * (1 + potential) + dust0)
    for index in range(41):
        n = index / 40
        dust = dust0 * math.exp(-5 * n)
        rad = 2 * dust0 * math.exp(-4 * n) * (-math.expm1(-n))
        d_check, r_check = sol.sol(n)
        if max(abs(d_check - dust / dust0), abs(r_check - rad / dust0)) > 5e-12:
            raise ArithmeticError(
                "Mass-to-radiation example disagrees with direct integration"
            )
        b = dust + rad
        measure = mass * math.exp(-4 * n) / a0**4 + b * (2 * (1 + potential) + b)
        if measure > initial_measure * envelope(n, a0, potential) * (1 + 1e-12):
            raise ArithmeticError("Conversion example exceeds the stress ceiling")
        if n == 1:
            witness = dict(
                one_efold_radiation_share_of_nonvacuum=rad / b,
                one_efold_radiation_over_V=rad / potential,
                one_efold_total_nonvacuum_over_V=b / potential,
            )
    return dict(
        assumed_dust0=dust0,
        initial_radiation=0.0,
        conversion_rate_over_H=2.0,
        initial_mass=mass,
        initial_radius=a0,
        **witness
    )


def calculate():
    history = json.loads((PARENT / "holdout.json").read_bytes())
    plateau = json.loads((PARENT / "plateau.json").read_bytes())
    potential = plateau["plateau_potential"]
    identity_checks()
    rows = {}
    for history_row in history["rows"]:
        if history_row["status"] != "upper_radius_limit":
            continue
        label = history_row["label"]
        final = history_row["final"]
        coupling = final["K"]
        if coupling != 0.04:
            raise ValueError("Inherited constant plateau coupling changed")
        case = {}
        for stage, sample in plateau["rows"][label]["anchors"].items():
            kinetic = sample["velocity"] ** 2 / 2
            dust = sample["neutral_energy_density"]
            if stage == "endpoint":
                b = dust + kinetic + final["sheet"]
                bsquared = final["B"] ** 2
                if abs(b + potential - final["rho"]) > 2e-15:
                    raise ArithmeticError("Endpoint component accounting disagrees")
            else:
                b = sample["energy"] - potential
                from_budget = b - dust - kinetic
                from_pressure = 3 * (sample["pressure"] + potential - kinetic)
                if abs(from_budget - from_pressure) > 2e-14:
                    raise ArithmeticError("Anchor radiation estimates disagree")
                # Upper allowance for the rounding of recorded energy and pressure.
                rad = max(0.0, from_budget, from_pressure) + 8 * math.ulp(potential)
                bsquared = 2 * rad / coupling
            result = ceilings(
                sample["a"], sample["mu"], potential, b, bsquared, dust, kinetic
            )
            a = sample["a"]
            A = a * a * potential * (2 + potential)
            for n in (0.25, 1.0, 2.0):
                exponent = quad(lambda t: -2 + 2 / (A * math.exp(2 * t) - 1), 0, n)[0]
                if abs(math.exp(exponent) - envelope(n, a, potential)) > 2e-13:
                    raise ArithmeticError("Grönwall bound did not match quadrature")
            case[stage] = result
        rows[label] = case
    if len(rows) != 4:
        raise ValueError("Expected four archived preparations and resolutions")
    center = plateau["rows"]["oct_mesh_center"]["anchors"]["endpoint"]
    example = conversion_example(
        center["neutral_energy_density"], center["a"], center["mu"], potential
    )
    return dict(cases=rows, potential=potential, dust_to_radiation_example=example)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    dest = parser.parse_args().output
    result = calculate()
    dest.parent.mkdir(exist_ok=True, parents=True)
    dest.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
