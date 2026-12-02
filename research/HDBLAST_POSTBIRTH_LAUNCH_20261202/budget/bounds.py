"""Postbirth bounds for local charged-particle kinetic density on a specified shell history."""
import argparse
import json
from pathlib import Path

import numpy as np


# The same two transverse modes and normalization used by axial/live/evolve.py.
TRANSVERSE = 0.04 / np.sqrt(2.0)


def evaluate(history, end=None):
    native = np.asarray(history["t"])
    if native.ndim != 1 or len(native) < 2 or not np.all(np.diff(native) > 0):
        raise ValueError("History requires a strictly increasing proper-time grid")
    end = float(native[-1] if end is None else end)
    if not native[0] < end <= native[-1]:
        raise ValueError("Endpoint outside the postbirth history")
    t = np.append(native[native < end], end)
    age = end - t[0]
    age_fractions = (.01, .05, .10, .25, .5, 1.)
    checkpoint_times = np.array([t[0] + age * f for f in age_fractions])
    checkpoint_times[-1] = end

    def at(key, times):
        return np.interp(times, native, history[key])

    recoil = at("R", t) - 1
    crossings = np.flatnonzero(recoil[:-1]*recoil[1:] < 0)
    roots = t[crossings] - np.diff(t)[crossings]*recoil[crossings]/np.diff(recoil)[crossings]
    t = np.unique(np.concatenate((t, roots, checkpoint_times)))
    dt = np.diff(t)
    a, d, r, k = (at(key, t) for key in ("a", "D", "R", "K"))
    charge = abs(float(history["charge_to_mass"]))
    if (not np.all(a > 0) or not np.all(np.diff(d) >= 0) or d[0] != 0 or
            not np.all(r >= 0) or not np.all(k == k[0]) or k[0] <= 0 or not np.isfinite(charge)):
        raise ValueError("Bounds require positive radius, fixed positive coupling and cumulative births from zero")

    mode_scale = np.array([TRANSVERSE, TRANSVERSE, 1.])
    start_e = mode_scale * np.array([history[key][0] for key in ("E1", "E2", "X")])
    start_b = mode_scale * np.array([history[key][0] for key in ("B1", "B2", "B")])
    stored = .5*k[0]*a[0]**4*(start_e**2 + start_b**2)
    storage = float(stored.sum())

    # Exact integral on each linear-input segment up to quadrature roundoff.
    incoming = mode_scale * np.column_stack([at(key, t) for key in ("I1", "I2", "incoming")])
    def incident_steps(order):
        nodes, weights = np.polynomial.legendre.leggauss(order)
        result = np.zeros((len(dt), 3))
        di = np.diff(incoming, axis=0)
        da = np.diff(a)
        for fraction, weight in zip((1+nodes)/2, weights/2):
            radius = a[:-1] + fraction * da
            wave = incoming[:-1] + fraction * di
            result += (2*dt*weight*radius**4)[:, None] * wave**2
        return result
    incident = incident_steps(4)
    np.testing.assert_allclose(incident, incident_steps(5), rtol=3e-13, atol=1e-26)

    # Each dD arrives with comoving kinetic energy a * max(R-1, 0) per unit rest mass.
    recoil = np.maximum(r-1, 0.)
    endpoint_sum = a[:-1]*recoil[:-1] + a[1:]*recoil[1:]
    four_midpoint = (a[:-1]+a[1:])*(recoil[:-1]+recoil[1:])
    birth = np.diff(d) * (endpoint_sum + four_midpoint) / 6
    contraction = .5*(d[:-1]+d[1:])*np.maximum(-np.diff(a), 0.)
    supply_increment = incident.sum(axis=1) + birth + contraction
    supplied = np.r_[0., np.cumsum(supply_increment)]

    # Upper Darboux sum for the clock bounding the magnitude of the particle current.
    # D is nondecreasing. The minimum of interpolated a occurs at an interval endpoint.
    min_radius = np.minimum(a[:-1], a[1:])
    max_current = charge * d[1:] / min_radius
    clock = np.r_[0., np.cumsum(dt * np.sqrt(2/k[0]) * max_current)]
    # Evaluate U0 - (sqrt(U0) - clock/2)_+^2 in factored form for early times.
    half_clock = np.minimum(.5 * clock, np.sqrt(storage))
    allowed = supplied + half_clock * (2*np.sqrt(storage) - half_clock)
    supply = storage + supplied
    # Outgoing gross energy is 2 * integral |F - a^2 I|^2 dt. Bounding work
    # on the incoming part of F and the outgoing part separately gives
    # C <= base + sqrt(Z * (supply - C)), with Z = integral j_max^2 / 2 dt.
    z = np.r_[0., np.cumsum(.5 * dt * max_current**2)]
    gross_in = np.r_[0., np.cumsum(incident.sum(axis=1))]
    nonfield_supply = np.r_[0., np.cumsum(birth + contraction)]
    base = nonfield_supply + np.sqrt(z * gross_in)
    gap = np.maximum(supply - base, 0.)
    denominator = np.sqrt(z) + np.sqrt(z + 4 * gap)
    sqrt_gap_at_root = np.divide(2 * gap, denominator, out=np.zeros_like(gap), where=denominator > 0)
    leakage_allowed = np.minimum(supply, base + np.sqrt(z) * sqrt_gap_at_root)
    combined = np.minimum(allowed, leakage_allowed)
    conservation_density = supply/a**4
    current_density = allowed/a**4

    # Both numerators are nondecreasing bounds. Thus these also cover all intermediate times.
    cell_conservation = supply[1:] / min_radius**4
    cell_current = allowed[1:] / min_radius**4
    cell_leakage = leakage_allowed[1:] / min_radius**4
    cell_combined = combined[1:] / min_radius**4
    def maximum(cell):
        j = int(np.argmax(cell))
        return dict(upper_bound=float(cell[j]), age_interval=[float(t[j]-t[0]), float(t[j+1]-t[0])])

    def checkpoint(tau):
        i = np.searchsorted(t, tau)
        return dict(age=float(t[i]-t[0]), radius=float(a[i]), daughter_rest=float(d[i]),
                    supply_kinetic_density_bound=float(conservation_density[i]),
                    current_kinetic_density_bound=float(current_density[i]),
                    outgoing_kinetic_density_bound=float(leakage_allowed[i]/a[i]**4),
                    combined_kinetic_density_bound=float(combined[i]/a[i]**4))
    saturates = np.flatnonzero(half_clock >= np.sqrt(storage))
    return dict(start=float(t[0]), end=end, elapsed_age=float(age), radius_initial=float(a[0]),
                radius_final=float(a[-1]), coeff=float(k[0]), charge_to_mass=charge,
                stored_comoving_by_axis=stored.tolist(), storage_local_initial=storage/a[0]**4,
                birth_kinetic_comoving=float(birth.sum()), contraction_allowance_comoving=float(contraction.sum()),
                inward_comoving_by_axis=incident.sum(axis=0).tolist(), final_kinetic_supply_comoving=float(supply[-1]),
                full_interval_conservation_ceiling=maximum(cell_conservation),
                full_interval_current_ceiling=maximum(cell_current),
                full_interval_outgoing_ceiling=maximum(cell_leakage),
                full_interval_combined_ceiling=maximum(cell_combined),
                age_when_current_constraint_first_saturates_supply=float(t[saturates[0]]-t[0]) if len(saturates) else None,
                checkpoints=[checkpoint(tau) for tau in checkpoint_times])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history", type=Path)
    p.add_argument("--end", type=float)
    p.add_argument("--output", required=True, type=Path)
    opt = p.parse_args()
    with np.load(opt.history) as h:
        answer = evaluate(h, opt.end)
    opt.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + "\n")
