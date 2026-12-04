"""Closed-shell rest budgets and two instantaneous donor-removal projections.

All energies U are dimensionless and per source copy per unit solid angle.
The mass parameter belongs to the AdS-Schwarzschild metric at the wall.
"""
import argparse
import json
import math
from pathlib import Path


INHERITED = Path("HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json")


def mass_from_constraint(a, h, e):
    return a**2 + a**4 * (h**2 - e * (2 + e))


def ensure_close(left, right, atol=2e-10):
    if not math.isclose(left, right, rel_tol=1e-11, abs_tol=atol):
        raise ArithmeticError(f"Junction consistency check failed: {left} versus {right}")


def rest_capacity(a):
    return a / (1 + math.hypot(1, 1/a))


def rest_radius(budget, mu):
    """Unique rest radius on the nonnegative-mass branch at fixed positive B."""
    def residual(a):
        return a*a - 2*budget*a - (budget/a)**2 - mu

    lo = 2*budget
    hi = max(1., lo + 1)
    while residual(hi) < 0:
        hi *= 2
    for _ in range(80):
        mid = (lo + hi)/2
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
    a = (lo + hi)/2
    ensure_close(mass_from_constraint(a, 0, budget/a**3), mu)
    return a


def fixed_energy_start(copies, energy):
    a = 2.
    b = copies*energy
    e = b/a**3
    capacity = rest_capacity(a)
    amin = rest_radius(b, 0.)
    ensure_close(rest_capacity(amin), b)
    return dict(
        energy_per_copy=energy, wall_density=e,
        maximum_non_tension_density=capacity/a**3,
        maximum_per_copy_energy=capacity/copies, mass_at_rest=mass_from_constraint(a, 0., e),
        minimum_abs_H_if_mass_nonnegative=math.sqrt(max(0., e*(2+e) - 1/a**2)),
        abs_H_if_mass_four=math.sqrt(e*(2+e)), minimum_radius_for_rest=amin,
        radius_for_rest_at_mass_four=rest_radius(b, 4.),
    )


def inverse_rest(a, d, s):
    """Require zero post-impulse H, remaining specific wall density s."""
    h_before = d
    mu_after = mass_from_constraint(a, 0., s)
    mu_before = mu_after - 2*a**4*(1+s)*d
    cap = (a**-2 - s*(2+s))/(2*(1+s))
    ensure_close(mu_before, mass_from_constraint(a, h_before, s+d))
    if (d <= cap) != (mu_before >= 0):
        raise ArithmeticError("Inverse-rest criterion disagrees with mass sign")
    return dict(removed_density=d, retained_density=s, maximum_removed_density=cap,
                required_H_before=h_before, required_mu_before=mu_before, mu_after=mu_after,
                nonnegative_mass_possible=(mu_before >= 0.))


def projected_open(row):
    """Compare mathematical matching at fixed H to a symmetric outgoing-null impulse."""
    end = row["open"]
    a, h, mu, copies = end["a"], end["H"], row["mu"], row["kappa"]
    high = end["high1_energy"] + end["high2_energy"]
    d = copies*high/a**3
    s = copies*end["slow_energy"]/a**3
    e = s+d
    ensure_close(e, end["wall_density"])
    ensure_close(mass_from_constraint(a, h, e), mu, 8e-9)
    keep_h = a**4*d*(2+e+s)
    null_h = h-d
    null_mass = 2*a**4*(1+e-h)*d
    at_fixed_mu_h2 = h*h - d*(2+e+s)
    if d <= 0 or keep_h <= 0 or null_mass <= 0:
        raise ArithmeticError("Unexpected sign on the nontrapped positive-density input branch")
    ensure_close(mu+keep_h, mass_from_constraint(a, h, s), 8e-9)
    ensure_close(mu+null_mass, mass_from_constraint(a, null_h, s), 8e-9)
    ensure_close(mu, mass_from_constraint(a, h, s) + a**4*(at_fixed_mu_h2-h*h), 8e-9)
    ensure_close(null_mass-keep_h, a**4*d*(d-2*h))
    # Compose two outgoing pulses of unequal strengths.  The invariant 1+e-H
    # is identical at the beginning of each, so either partition gives one mass.
    d1 = 0.375*d
    ensure_close(null_mass, 2*a**4*((1+e-h)*d1 + (1+e-d1-(h-d1))*(d-d1)))
    return dict(radius=a, H_before=h, mu_before=mu, donor_energy_per_copy=high,
                slow_energy_per_copy=end["slow_energy"], removed_density=d, retained_density=s,
                fixed_H_delta_mu=keep_h, fixed_mu_post_H_squared=at_fixed_mu_h2,
                outgoing_null_post_H=null_h, outgoing_null_delta_mu=null_mass,
                outgoing_null_post_mu=mu+null_mass)


def calculate(research, moving):
    ref = json.loads((research/INHERITED).read_text())
    source = ref["retained_energy_unit"]
    ensure_close(source, moving["initial_energy_per_copy"])
    fixed, inverse = {}, {}
    for copies in (1, 2):
        label = f"k{copies}"
        fixed[label] = fixed_energy_start(copies, source)
        inverse[label] = {}
        for prep, row in ref["continuations"].items():
            high, slow = row["high_energy_total"], row["slow_energy"]
            ensure_close(high+slow, source)
            inverse[label][prep] = inverse_rest(2., copies*high/8, copies*slow/8)
        # Distinct target. Evacuating every oscillator would give the bare #221 metric.
        inverse[label]["all_modes_removed"] = inverse_rest(2., copies*source/8, 0.)
    projections = {key: projected_open(row) for key, row in moving["cases"].items()
                   if row["mu"] is not None}
    if not projections or set(fixed) != {"k1", "k2"}:
        raise ArithmeticError("Missing gravitating data")
    return dict(rest_by_source_count=fixed, inverse_impulse_at_a2_using_frozen_221_energies=inverse,
                actual_opening_projections=projections)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", required=True, type=Path)
    parser.add_argument("--moving", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = calculate(args.research, json.loads(args.moving.read_text()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
