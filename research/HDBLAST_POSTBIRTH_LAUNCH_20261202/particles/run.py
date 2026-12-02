"""Evolve the inherited live particle current on each postbirth parent history."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import runpy
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
MEMORY = "HDBLAST_PULSE_MEMORY_20261201"
DRESSED = "HDBLAST_DRESSED_VECTOR_20261129"
VECTOR = "HDBLAST_VECTOR_PULSE_20261129"
AXIAL = "HDBLAST_AXIAL_CURRENT_20261121"
POLAR = "HDBLAST_POLARIZATION_20261121"
MESHES = ("native", "double", "quad")
FINE = (13, 4096, 70163)
PILOT = (12, 2048, 18431)
SETTINGS = [PILOT, (12, 2048, 18437), (12, 2048, 18451), (13, 2048, 70163), FINE]


def validate_history(h, end):
    t = h["t"]
    d = h["D"]
    if (not np.isfinite(t).all() or np.any(np.diff(t) <= 0) or not t[0] < end < t[-1]
            or d[0] != 0 or np.any(np.diff(d) < 0) or np.any(h["a"] <= 0)
            or not np.all(h["K"] == 2.54) or float(h["charge_to_mass"]) != 1.e7
            or not all(np.isfinite(h[k]).all() for k in ("D", "a", "c", "d", "target", "R"))):
        raise ValueError("Input domain, production clock or solver constants disagree")


def birth_inputs(h, end, pair_api, power):
    d = float(np.interp(end, h["t"], h["D"]))
    seed = pair_api["SCRAMBLE"] + {12: 1, 13: 71}[power]
    tags = pair_api["seeds"](h, {"time": end, "D": d}, power, seed)
    tags[:, 1] = np.interp(tags[:, 0], h["t"], h["a"])
    # The two sign partners are created with opposite momenta in the parent rest frame.
    recoil = np.interp(tags[:, 0], h["t"], h["R"])
    sampled_gamma = np.sqrt(1. + (tags[:, 5:]**2).sum(axis=1)/tags[:, 1]**2)
    if (tags.shape != (2**power, 8) or not np.isfinite(tags).all() or d <= 0
            or tags[:, 0].min() < h["t"][0] or tags[:, 0].max() > end or recoil.min() < 1
            or not np.allclose(sampled_gamma, recoil, rtol=3.e-14, atol=0)):
        raise ValueError("Invalid decay time or birth energy")
    return tags, d


def moment_tensor(four, wall_gamma):
    """Use one compensated, fixed-order sum per independent tensor component."""
    result = np.empty((4, 4))
    for i in range(4):
        for j in range(i, 4):
            result[i, j] = result[j, i] = math.fsum(four[:, i]*(four[:, j]/wall_gamma))/len(four)
    return result


def preboost_check(tracks):
    """Reconstruct the rest-frame stress of the most collimated double-mesh control."""
    p = tracks[tracks[:, 0] == 1., 1:]
    g = np.sqrt(1. + (p*p).sum(axis=1))
    direction = p.mean(axis=0)
    direction /= np.linalg.norm(direction)
    parallel = (p*direction).sum(axis=1)
    perpendicular = p - parallel[:, None]*direction
    # Rationalize the smaller light-cone component to prevent catastrophic cancellation.
    light_scale = 1. + (perpendicular*perpendicular).sum(axis=1)
    large = g + abs(parallel)
    plus = np.where(parallel >= 0., large, light_scale/large)
    minus = np.where(parallel >= 0., light_scale/large, large)
    probes = []
    for gamma_boost in (16., 64.):
        doppler = gamma_boost + math.sqrt(gamma_boost**2 - 1.)
        new_plus, new_minus = plus/doppler, minus*doppler
        p0 = .5*(new_plus+new_minus)
        pspace = perpendicular + (.5*(new_plus-new_minus))[:, None]*direction
        # Lorentz-transform the two upper indices while preserving the original measure.
        tensor = moment_tensor(np.column_stack((p0, pspace)), g)
        eigenvalues = np.linalg.eigvals(tensor @ np.diag([-1., 1., 1., 1.]))
        if np.max(abs(eigenvalues.imag)) > 2.e-12 or sum(eigenvalues.real < 0) != 1:
            raise ValueError("Preboost does not yield a physical rest frame")
        eigenvalues = np.sort(eigenvalues.real)
        energy = -eigenvalues[0]
        probes.append([energy/g.mean(), *(eigenvalues[1:]/energy)])
    if not np.allclose(probes[0], probes[1], rtol=2.e-8, atol=2.e-12):
        raise ValueError("Changing the intermediate boost alters the recovered stress")
    return dict(boost_gammas=[16, 64], rest_energy_over_wall_and_pressure_ratios=probes)


def species_moments(tracks, rest_density):
    """Report wall-frame moments per sign in units of the single-particle rest mass."""
    result = {}
    for name, sign in (("negative", -1.), ("positive", 1.)):
        p = tracks[tracks[:, 0] == sign, 1:]
        if len(p)*2 != len(tracks):
            raise ValueError("Unbalanced charge population")
        gamma = np.sqrt(1. + (p*p).sum(axis=1))
        four = np.column_stack((gamma, p))
        tensor = moment_tensor(four, gamma)
        mean_p = p.mean(axis=0)
        p_squared = float(mean_p @ mean_p)
        drift = p_squared / (1. + np.sqrt(1. + p_squared))
        spread = float(gamma.mean() - 1. - drift)
        if spread < -1.e-10 or not np.allclose(tensor[0, 1:], mean_p, rtol=1.e-10, atol=1.e-10):
            raise ValueError("Momentum or kinetic-energy decomposition failed")
        result[name] = dict(count=len(p), mean_stress_energy=tensor.tolist(),
                            mean_momentum=mean_p.tolist(), mean_gamma=float(gamma.mean()),
                            minimum_drift_kinetic_density=.5*rest_density*drift,
                            spread_kinetic_density=.5*rest_density*spread)
    return result


def series(table, stress, weight):
    result = []
    if not np.isfinite(stress).all() or len(stress) != 129 or np.any(np.diff(stress[:, 1]) < 0):
        raise ValueError("Invalid particle pressure history")
    for time, count, energy, _, xx, yy, zz, *_ in stress:
        a = float(np.interp(time, table[:, 0], table[:, 1]))
        q = (zz-(xx+yy+zz)/3.)/energy if count else None
        result.append([time-table[0, 0], a, weight*count, weight*(energy-count)/a**3,
                       q, a*weight*(energy-count)])
    return result


def one_run(binary, solve, history, table, tags, rest, scale, setting, collisions,
            table_limit, baseline, work):
    power, steps, seed = setting
    with tempfile.TemporaryDirectory(dir=work) as folder:
        task = Path(folder)
        row = solve(binary, table, tags, rest, scale if collisions else 0.,
                    seed, "both", task)
        path = task / f"{len(tags)}-{steps}-{seed}-both"
        tracks = np.fromfile(path / "tracks").reshape(-1, 4)
        stress = np.fromfile(path / "trace.stress").reshape(-1, 10)
        counts = np.loadtxt(path / "counts")
    tag_hash = hashlib.sha256(tags.tobytes()).hexdigest()
    if history == "a1000_native" and collisions:
        ref = baseline[setting]
        old = ref["cases"]["both"]
        if (tag_hash != ref["birth_hash"] or row["schedule"] != old["schedule"]
                or row["proposals"] != old["proposals"] or row["events_by_charge"] != old["events_by_charge"]
                or not np.allclose([row[k] for k in ("gas", "Q", "kinetic_gas")],
                                   [old[k] for k in ("gas", "Q", "kinetic_gas")], rtol=2.e-10, atol=2.e-12)):
            raise ValueError("Native control differs from the archived K-matrix replay")
    if (not np.isfinite(counts).all() or max(counts[7:9]) > 1.e-10 or max(counts[9:11]) > 1. + 1.e-12
            or not 0 <= counts[6] <= 1. or row["max_pair_energy_bound_over_M"] > table_limit
            or (not collisions and (any(row["proposals"]) or any(row["events_by_charge"])))):
        raise ValueError("Collision domain, acceptance or pair conservation failure")
    a = float(table[-1, 1])
    rest_density = rest/a**3
    species = species_moments(tracks, rest_density)
    kin = row["kinetic_gas"]/a**4
    drift = sum(v["minimum_drift_kinetic_density"] for v in species.values())
    spread = sum(v["spread_kinetic_density"] for v in species.values())
    if not np.isclose(kin, drift+spread, rtol=2.e-12):
        raise ValueError("Sign-resolved kinetic budget does not close")
    row.update(history=history, power=power, steps=steps, seed=seed, collisions=collisions,
               birth_hash=tag_hash, start_time=table[0, 0], end_time=table[-1, 0],
               start_radius=table[0, 1], end_radius=a, total_rest=rest, rest_density=rest_density,
               kinetic_density=kin, proper_kinetic_per_unit_angular_volume=row["kinetic_gas"]/a,
               minimum_drift_kinetic_density=drift, spread_kinetic_density=spread,
               drift_fraction=drift/kin, species=species,
               fraction_tracks_collided=float(counts[6]), acceptance_maxima=counts[9:11].tolist(),
               pair_conservation_errors=counts[7:9].tolist())
    if history == "a1001_double" and not collisions:
        row["positive_raw_track_preboost_check"] = preboost_check(tracks)
    if setting == FINE and collisions:
        row["series"] = series(table, stress, rest/len(tracks))
        if not np.isclose(row["series"][-1][3], kin, rtol=2.e-12):
            raise ValueError("Endpoint disagrees with stress history")
    print(history, power, steps, seed, "elastic" if collisions else "free",
          f"rho_kin={kin:.8g} Q={row['Q']:.8g}", flush=True)
    return row


def calculate(research, histories, jobs):
    previous = json.loads((research / MEMORY / "results.json").read_bytes())
    age = previous["end_time"] - previous["initial_time"]
    baseline = {(r["log2_pairs"], r["steps"], r["seed"]): r for r in previous["groups"]}
    solve = runpy.run_path(str(research / MEMORY / "run.py"))["solve"]
    build = runpy.run_path(str(research / DRESSED / "live/evolve.py"))["build"]
    field_table = runpy.run_path(str(research / AXIAL / "live/evolve.py"))["field_table"]
    pair_api = runpy.run_path(str(research / POLAR / "orbits/pairs.py"))
    limit = float(np.loadtxt(research / DRESSED / "live/DRESSED.txt", usecols=0)[-1])
    rows = []
    with tempfile.TemporaryDirectory(prefix="hdblast-live-") as tmp:
        work = Path(tmp)
        binary = build(research / VECTOR / "live", research, work)
        for mesh in MESHES:
            for launch in ("a1000", "a1001"):
                name = f"{launch}_{mesh}"
                with np.load(histories / f"{name}.npz") as data:
                    h = dict(data)
                end = h["t"][0] + age
                validate_history(h, end)
                scale = float(h["action"])/(6.*float(h["daughter_mass_L"])**3)
                tags = {power: birth_inputs(h, end, pair_api, power) for power in (12, 13)}
                tables = {n: field_table(h, end, n, None) for n in (2048, 4096)}
                if any(not np.isfinite(table).all() for table in tables.values()):
                    raise ValueError("Nonfinite field interpolation")
                settings = [PILOT, FINE] if mesh == "quad" else SETTINGS
                tasks = [(g, True) for g in settings] + [(FINE, False)]
                with ThreadPoolExecutor(max_workers=jobs) as pool:
                    futures = [pool.submit(one_run, binary, solve, name, tables[g[1]], *tags[g[0]],
                                           scale, g, coll, limit, baseline, work) for g, coll in tasks]
                    rows.extend(f.result() for f in futures)
    return dict(matched_age=age, max_table_sqrt_s_over_M=limit,
                series_columns=["age", "radius", "empirical_D", "kinetic_density", "Q",
                                "comoving_kinetic"], rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parents[1])
    p.add_argument("--histories", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args()
    if args.jobs < 1 or args.output.exists():
        p.error("Choose a new output file and a positive job count")
    result = calculate(args.research.resolve(), args.histories, args.jobs)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
