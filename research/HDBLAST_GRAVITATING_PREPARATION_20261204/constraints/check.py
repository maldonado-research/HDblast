"""Closed-shell rest budgets, donor-removal projections and a massive emitting tube.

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


def emitter_capacity(radius, speed, gap_mass):
    """Largest ordinary-branch proper energy per angular volume for nonnegative inner mass."""
    inner_sq = 1 + radius**2 + speed**2
    gap_sq = inner_sq - gap_mass/radius**2
    if gap_sq < 0 or gap_mass < 0:
        raise ValueError("Tube junction requires real ordinary roots and nonnegative gap mass")
    return gap_mass/(2*(math.sqrt(inner_sq) + math.sqrt(gap_sq)))


def separate_emitter(ref):
    a, gap_mass = 2., 4.
    radius = ref["continuations"]["center"]["native_source_radius"]
    energy = ref["retained_energy_unit"]
    for row in ref["continuations"].values():
        ensure_close(row["native_source_radius"], radius)
    gap_f = 1 + radius**2 - gap_mass/radius**2
    beta_gap = math.sqrt(gap_f)
    cap = emitter_capacity(radius, 0., gap_mass)

    def required_inner(stored):
        return gap_mass - 4*stored*beta_gap - 4*(stored/radius)**2

    inner_mass = required_inner(energy)
    beta_inner = math.sqrt(1 + radius**2 - inner_mass/radius**2)
    ensure_close(beta_inner-beta_gap, 2*energy/radius**2)
    ensure_close(required_inner(cap), 0.)

    # With mu_inner=0 the UNSQUARED exterior root must remain nonnegative.
    min_gap_beta = math.sqrt(1 + radius**2) - 2*energy/radius**2
    if min_gap_beta < 0:
        raise ArithmeticError("No ordinary exterior at the trial empty-interior threshold")
    min_gap_mass = 4*energy*(math.sqrt(1+radius**2)-energy/radius**2)
    ensure_close(math.sqrt(1+radius**2-min_gap_mass/radius**2), min_gap_beta)
    ensure_close(emitter_capacity(radius, 0., min_gap_mass), energy)

    # At v=0 capacity decreases strictly with radius on the static exterior.
    horizon = math.sqrt(2*gap_mass/(1+math.sqrt(1+4*gap_mass)))
    low, high = math.nextafter(horizon, math.inf), radius
    if not emitter_capacity(low, 0., gap_mass) > energy > cap:
        raise ArithmeticError("Missing radius threshold outside the gap horizon")
    for _ in range(80):
        mid = (low+high)/2
        if emitter_capacity(mid, 0., gap_mass) >= energy:
            low = mid
        else:
            high = mid
    largest = (low+high)/2
    ensure_close(emitter_capacity(largest, 0., gap_mass), energy)

    def depth(r):
        den = math.sqrt(1+4*gap_mass)
        return (math.acosh((1+2*a*a)/den)-math.acosh((1+2*r*r)/den))/2

    native_depth = depth(radius)
    ensure_close(native_depth, .002)
    speeds = {}
    for gamma in (1., .5, .45):
        stored = gamma*energy
        # beta_gap <= mu_gap/(4E)-E/R². Check its sign before squaring.
        beta_bound = gap_mass/(4*stored)-stored/radius**2
        vmax_sq = beta_bound**2-gap_f
        max_speed = math.sqrt(vmax_sq) if beta_bound >= 0 and vmax_sq >= 0 else None
        if max_speed is not None:
            ensure_close(emitter_capacity(radius, max_speed, gap_mass), stored)
        speeds[str(gamma)] = dict(gamma=gamma, maximum_abs_proper_radial_speed=max_speed)
    h_needed = math.sqrt(min_gap_mass/a**4-1/a**2)
    ensure_close(mass_from_constraint(a, h_needed, 0.), min_gap_mass)
    return dict(
        radius=radius, wall_radius=a, energy_per_tube=energy, gap_mass=gap_mass,
        native_cap=cap, maximum_gamma=cap/energy, native_beta_gap=beta_gap,
        required_inner_mass_full_energy=inner_mass, required_beta_inner_full_energy=beta_inner,
        minimum_gap_mass_full_energy=min_gap_mass, required_bare_wall_abs_H=h_needed,
        horizon_radius=horizon, maximum_untrapped_radius_full_energy=largest,
        proper_depth_to_native_emitter=native_depth, proper_depth_to_maximum_radius=depth(largest),
        minimum_depth_ratio=depth(largest)/native_depth, speed_examples=speeds,
        donor_only_required_inner_mass={prep: required_inner(row["high_energy_total"])
                                      for prep, row in ref["continuations"].items()},
    )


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
                actual_opening_projections=projections, separate_emitter=separate_emitter(ref))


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
