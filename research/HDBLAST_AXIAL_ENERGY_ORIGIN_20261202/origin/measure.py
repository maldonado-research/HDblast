"""Trace the comoving axial energy and independently evolve the Maxwell field on recorded inputs."""
import argparse
import json
from pathlib import Path

import numpy as np


def evolve(t, radius, coefficient, incident, displacement=0., magnetic=0.):
    """Midpoint step for (D,G)=(a² K X,a² B). No derivative of K is needed."""
    dt = np.diff(t)
    a = (radius[1:] + radius[:-1]) / 2
    k = (coefficient[1:] + coefficient[:-1]) / 2
    forcing = 2 * dt * a**2 * (incident[1:] + incident[:-1]) / 2
    c = dt / a
    electric_traj = np.empty_like(t)
    magnetic_traj = np.empty_like(t)
    electric_traj[0], magnetic_traj[0] = displacement, magnetic
    for j, (curl, kinetic, step, force) in enumerate(zip(c, k, dt, forcing), 1):
        # The midpoint equations read Dm=D0+force−(dt/K)Dm−(dt/a)K Gm
        # and Gm=G0+(dt/a)Dm/K.
        middle = (displacement + force - curl * kinetic * magnetic) / (1 + step/kinetic + curl*curl)
        displacement = 2*middle - displacement
        magnetic += 2*curl*middle/kinetic
        electric_traj[j], magnetic_traj[j] = displacement, magnetic
    return electric_traj, magnetic_traj


def stored(displacement, magnetic, k):
    return (displacement**2 / k + k * magnetic**2) / 2


def field_snapshot(h, j):
    k, a = h["K"][j], h["a"][j]
    displacement = a*a*k*h["X"][j]
    magnetic = a*a*h["B"][j]
    return dict(time=float(h["t"][j]), phi=float(h["phi"][j]), gauge=float(k),
                displacement=float(displacement), magnetic_flux=float(magnetic),
                electric_energy=float(displacement**2/(2*k)), magnetic_energy=float(k*magnetic**2/2),
                wave_net=float(h["net"][j]), scalar_work=float(h["pump"][j]),
                release_term=float(h["pump_release"][j]))


def evaluate(h):
    t, a, k, x, b, i = (h[key] for key in ("t", "a", "K", "X", "B", "I"))
    if t[0] != 0 or np.any(np.diff(t) <= 0) or min(k) <= 0 or min(a) <= 0:
        raise ValueError("Invalid native record")
    if np.any(h["D"] != 0) or np.any(h["work"] != 0):
        raise ValueError("The prebirth Maxwell replay requires zero particle work and current")
    displacement = a*a*k*x
    magnetic = a*a*b
    energy = stored(displacement, magnetic, k)
    term = .5 * a**4 * (b*b - x*x) * h["dotK"]
    inward = float(np.trapezoid(2 * a**4 * i*i, t))
    outward = float(np.trapezoid(2 * a**4 * (x-i)**2, t))
    work = float(np.trapezoid(term, t))
    native_balance = np.max(abs(energy - h["net"] - h["pump"]))
    if native_balance > 1e-7 or abs(inward - outward - h["net"][-1]) > 2e-5 or abs(work - h["pump"][-1]) > 2e-5:
        raise ValueError("Native wall energy or independent incident/work quadrature failed")

    # Use the original scalar thresholds. The last grid point before each threshold
    # defines the beginning and the first point beyond defines the end.
    phi = h["phi"]
    if np.any(np.diff(phi) < 0):
        raise ValueError("Nonmonotone scalar trajectory")
    release = int(np.searchsorted(phi, .5265) - 1)
    thresholds = {"initial": 0, "before_preparation": int(np.searchsorted(phi,.36)-1),
                  "after_preparation": int(np.searchsorted(phi,.37)), "before_release": release,
                  "after_release": int(np.searchsorted(phi,.5295)), "last_before_birth": len(t)-1}
    snapshots = {name: field_snapshot(h, index) for name,index in thresholds.items()}
    baseline_d, baseline_g = evolve(t, a, k, i)
    recovered = stored(baseline_d, baseline_g, k)
    error = float(max(abs(recovered - energy)) / max(energy))
    if error > 1e-4:
        raise ValueError(f"Variable-coefficient replay missed the native energy: {error}")
    start_k = k[release]
    if not np.isclose(start_k, 3400.04) or not np.isclose(k[-1],2.54):
        raise ValueError("Did not recover the archived plateaus")

    # Keep the actual pre-release fields. Replacing only the subsequent K evolution
    # isolates the release at fixed radius and fixed incoming wave at the wall.
    late = slice(release, None)
    no_release_k = np.full_like(k[late], start_k)
    d0, g0 = displacement[release], magnetic[release]
    freeze_d, freeze_g = evolve(t[late], a[late], no_release_k, i[late], d0, g0)
    constant = np.full_like(k, k[-1])
    const_d, const_g = evolve(t, a, constant, i)
    pre_energy = energy[release]
    # Initial phases carry the same electromagnetic energy as the native state at
    # release. Select the signs of the native canonical coordinates on both axes.
    phases = {}
    endpoint_vectors = {}
    for name, d, g in (("native", d0, g0),
                       ("pure_electric", np.copysign(np.sqrt(2*start_k*pre_energy),d0),0.),
                       ("pure_magnetic", 0.,np.copysign(np.sqrt(2*pre_energy/start_k), g0))):
        ds, gs = evolve(t[late], a[late], k[late], i[late], d, g)
        endpoint_vectors[name] = np.array([ds[-1]/np.sqrt(2*k[-1]), gs[-1]*np.sqrt(k[-1]/2)])
        phases[name] = dict(initial_displacement=float(d), initial_magnetic_flux=float(g),
                            initial_energy=float(stored(d,g,start_k)),
                            final_energy=float(stored(ds[-1],gs[-1],k[-1])))
    if any(not np.isclose(r["initial_energy"],pre_energy) for r in phases.values()):
        raise ValueError("Different pre-release energy in phase test")
    # The two coordinates have Euclidean norm squared equal to physical comoving
    # field energy. Evolve zero initial data to subtract the common forced response.
    zero_d, zero_g = evolve(t[late], a[late], k[late], i[late])
    forced = np.array([zero_d[-1]/np.sqrt(2*k[-1]), zero_g[-1]*np.sqrt(k[-1]/2)])
    unit_e = np.linalg.norm(endpoint_vectors["pure_electric"] - forced) / np.sqrt(pre_energy)
    unit_b = np.linalg.norm(endpoint_vectors["pure_magnetic"] - forced) / np.sqrt(pre_energy)
    archive = Path(__file__).resolve().parents[2] / "HDBLAST_PULSE_MEMORY_20261201/energy_ceiling.json"
    ceiling = max(json.loads(archive.read_text()), key=lambda g: (g["log2_pairs"],g["steps"]))
    target = ceiling["required_initial_storage"]["minimum_axial_energy"]
    # For any orientation with total initial energy U0, the magnetic contribution
    # has norm at most unit_b*sqrt(U0). The remaining norm must come from E.
    minimum_e = max(0., np.sqrt(target) - np.linalg.norm(forced) - unit_b*np.sqrt(pre_energy))**2 / unit_e**2
    actual_e = d0*d0/(2*start_k)
    composition = dict(pre_release_energy=float(pre_energy), target_at_birth=float(target),
                       electric_column_norm=float(unit_e), magnetic_column_norm=float(unit_b),
                       forced_response_norm=float(np.linalg.norm(forced)),
                       necessary_electric_energy=float(minimum_e), actual_electric_energy=float(actual_e),
                       necessary_fraction=float(minimum_e/pre_energy), actual_fraction=float(actual_e/pre_energy))
    return dict(start=float(t[0]), last_no_particles=float(t[-1]), native_steps=len(t)-1,
                axial_stored=float(energy[-1]), native_scalar_work=float(h["pump"][-1]),
                native_net_radial=float(h["net"][-1]), native_particle_work=float(h["work"][-1]),
                integrated_gross_incoming=inward, integrated_gross_outgoing=outward,
                scalar_power_integral=work, native_peak_energy_residual=float(native_balance),
                native_peak_energy=float(max(energy)), scalar_field_stage_snapshots=snapshots,
                held_inputs=dict(full_replay_final=float(recovered[-1]), peak_energy_error_over_peak=error,
                                 freeze_at_release=float(stored(freeze_d[-1],freeze_g[-1],start_k)),
                                 constant_final_K_throughout=float(stored(const_d[-1],const_g[-1],k[-1])),
                                 equal_energy_before_release=phases, required_initial_electric_component=composition))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args=parser.parse_args()
    with np.load(args.history) as h:
        result=evaluate(h)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
