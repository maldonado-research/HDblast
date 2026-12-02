"""Close the loop between the K-matrix particle current and the curved Maxwell collar."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import tempfile
import threading

import numpy as np


HERE = Path(__file__).resolve().parent
PRIOR = "HDBLAST_POSTBIRTH_LAUNCH_20261202"
AXIAL = "HDBLAST_AXIAL_CURRENT_20261121"
DRESSED = "HDBLAST_DRESSED_VECTOR_20261129"
VECTOR = "HDBLAST_VECTOR_PULSE_20261129"
POLAR = "HDBLAST_POLARIZATION_20261121"
FINE = (13, 4096, 70163)
COARSE = (12, 2048, 18431)
FRAME_LOCK = threading.Lock()  # The parent frame routine changes mpmath precision temporarily.


def kinetic(binary, law, table, tags, rest, scale, seed, work, moments, frame):
    table.tofile(work / "fields")
    tags.tofile(work / "births")
    args = [binary, work/"fields", work/"births", rest, 2, 1, scale, seed, work/"counts",
            work/"tracks", work/"trace", work/"ledger", 0, work/"events", 2, law]
    subprocess.run(list(map(str, args)), check=True)
    count = np.loadtxt(work/"counts")
    trace = np.fromfile(work/"trace").reshape(-1, 13)
    stress = np.fromfile(work/"trace.stress").reshape(-1, 10)
    tracks = np.fromfile(work/"tracks").reshape(-1, 4)
    if (not np.isfinite(trace).all() or not np.isfinite(tracks).all() or not np.isfinite(count).all()
            or not np.array_equal(trace[:, 0], table[:, 0]) or not np.array_equal(stress[:, 0], trace[:, 0])
            or len(tracks) != 2*len(tags) or stress[-1, 1] != len(tracks)):
        raise ValueError("Incomplete particle, field or stress trace")
    schedule, max_pair = (work/"events.schedule").read_text().split()
    if (float(max_pair) > 256 or max(count[7:9]) > 1e-10 or max(count[9:11]) > 1+1e-12):
        raise ValueError("Collision-law domain or pair conservation failure")
    data = [np.fromstring(s, sep=" ") for s in (work/"ledger").read_text().splitlines()]
    initial, final, inward, outward, work_fields, work_particles = data[:6]
    gas, birth, expansion, _, _ = data[6]
    residual = max(np.max(abs(final-initial-inward+outward+work_fields)),
                   np.max(abs(work_fields-work_particles)), abs(gas-birth-expansion-work_particles.sum()))
    residual /= max(1., gas, initial.sum(), inward.sum())
    a = table[-1, 1]
    density = (gas-rest*a)/a**4
    by_sign = moments(tracks, rest/a**3)
    pooled = np.mean([by_sign[s]["mean_stress_energy"] for s in ("negative","positive")], axis=0)
    with FRAME_LOCK:
        observed = frame(pooled)
    if residual > 2e-10 or not np.isclose(density, rest/a**3*(pooled[0,0]-1), rtol=3e-12):
        raise ValueError("Field and particle energy budgets disagree")
    row = dict(schedule=schedule, proposals=count[:3].astype(int).tolist(),
               accepted=count[3:6].astype(int).tolist(), fraction_collided=float(count[6]),
               coverage_sqrt_s_over_M=float(max_pair), conservation_residual=float(residual),
               mean_gamma=float(pooled[0,0]), kinetic_density=float(density),
               incident_energy=inward.tolist(), outgoing_energy=outward.tolist(),
               work_to_particles=work_particles.tolist(), principal_pressures_over_energy=
               observed["rest_principal_pressures_over_rest_energy"],
               moving_isotropic_minimum_remainder=observed["any_one_velocity_min_residual_fraction"])
    local = (rest/len(tracks))*(stress[:, 2]-stress[:, 1])/table[:, 1]**3
    if not np.isclose(local[-1], density, rtol=2e-12):
        raise ValueError("Sampled pressure record has inconsistent endpoint density")
    weight_per_volume = rest/len(tracks)/table[:,1]**3
    pressure = weight_per_volume*stress[:,4:7].sum(axis=1)/3
    return trace[:, 1:7], local, weight_per_volume*stress[:,1], pressure, row


def components(table, delta):
    mid = lambda x: .5*(x[:-1]+x[1:])
    w = 2*np.diff(table[:,0])*mid(table[:,1])**4
    original, extra = mid(table[:,8:11]), mid(delta)
    pieces = [(w[:,None]*term).sum(axis=0) for term in
              (original**2, 2*original*extra, extra**2)]
    return dict(original=pieces[0].tolist(), interference=pieces[1].tolist(),
                return_only=pieces[2].tolist(), combined=sum(pieces).tolist())


def one(spec, research, histories, geo, binary, api, work, snapshots):
    name, setting = spec
    power, steps, seed = setting
    with np.load(histories/(name+".npz")) as data:
        history = dict(data)
    end = history["t"][0] + api["age"]
    api["prior"]["validate_history"](history, end)
    tags, rest = api["prior"]["birth_inputs"](history, end, api["orbits"], power)
    scale = float(history["action"])/(6.*float(history["daughter_mass_L"])**3)
    base = api["field_table"](history, end, steps, None)
    t = base[:,0]
    prior = api["reference"][name, setting]
    tag_hash = hashlib.sha256(tags.tobytes()).hexdigest()
    if tag_hash != prior["birth_hash"]:
        raise ValueError("Birth stream differs from the published open run")
    with tempfile.TemporaryDirectory(dir=work) as folder:
        task = Path(folder)
        # Isolate each response calculation's on-disk geometry and field buffers.
        (task/"geometry").symlink_to(geo[1])
        (task/"collar").symlink_to(geo[2])
        extra = np.zeros((len(base),3))
        log = []
        for k in range(12):
            fields = base.copy()
            fields[:,8:11] += extra
            em, density, rest_density, pressure, row = kinetic(binary, research/DRESSED/"live/DRESSED.txt", fields, tags,
                                       rest, scale, seed, task, api["prior"]["species_moments"], api["frame"])
            e, b = em[:,:3], em[:,3:]
            if row["schedule"] != prior["schedule"] or row["proposals"] != prior["proposals"]:
                raise ValueError("Changed common random proposal stream")
            if k == 0:
                if (row["accepted"] != prior["events_by_charge"] or
                        not np.isclose(row["kinetic_density"], prior["kinetic_density"], rtol=2e-11)):
                    raise ValueError("Fixed inflow does not reproduce the published control")
                opened, e_open, b_open, density_open, pressure_open = row, e, b, density, pressure
            delta_e = e - base[:,2:5]
            next_i, ledger = api["response"](geo[0], task, t, delta_e)
            residual = float(np.max(abs(next_i-extra)))
            log.append(dict(replay=k, maximum_inflow_residual=residual,
                            kinetic_density=row["kinetic_density"], accepted=row["accepted"]))
            if k >= 1 and residual < 2.e-14:
                break
            extra = next_i
        else:
            raise ValueError(f"Coupling failed to converge: {name}, {setting}, {log}")
        cap = api["gain_bound"](geo[0], float(t[-1]-t[0]))["I_peak_over_E_peak_upper"]
        if (max(ledger["peak_return_over_peak_wall"]) > cap*(1+2e-8)
                or max(ledger["peak_bulk_balance_residual_over_scale"]) > 1e-8):
            raise ValueError("Collar response exceeds its gain estimate or violates its energy ledger")
        decomp = components(base, extra)
        np.testing.assert_allclose(decomp["combined"], row["incident_energy"], rtol=5e-12, atol=2e-21)
        radial_check = None
        if setting == FINE:
            refined, refined_ledger = api["response"](geo[0], task, t, delta_e, refine=2)
            radial_check = dict(cells=refined_ledger["cells"],
                                peak_inflow_difference=np.max(abs(refined-next_i),axis=0).tolist(),
                                peak_bulk_balance_residual_over_scale=refined_ledger["peak_bulk_balance_residual_over_scale"])
        if snapshots is not None:
            snapshots.mkdir(exist_ok=True, parents=True)
            np.savez(snapshots/f"{name}-{power}-{steps}-{seed}.npz", t=t, a=base[:,1],
                     E_reference=base[:,2:5], E_open=e_open, E=e, B_open=b_open, B=b, rest_density=rest_density,
                     I_original=base[:,8:11], delta_I=extra, rho=density, rho_open=density_open,
                     gas_pressure=pressure, gas_pressure_open=pressure_open)
        record = dict(history=name, log2_pairs=power, steps=steps, seed=seed, birth_hash=tag_hash,
                      age=float(t[-1]-t[0]), final_radius=float(base[-1,1]),
                      open=opened, returned=row, iterations=log, collar=ledger,
                      peak_abs_live_E_change=np.max(abs(e-e_open),axis=0).tolist(),
                      peak_abs_inflow=np.max(abs(extra),axis=0).tolist(), incident_decomposition=decomp,
                      sampled_max_local_kinetic_density=float(density.max()),
                      sampled_peak_age=float(t[np.argmax(density)]-t[0]),
                      endpoint_density_fractional_change=row["kinetic_density"]/opened["kinetic_density"]-1)
        if radial_check is not None:
            record["refined_collar_on_converged_drive"] = radial_check
        record["series_columns"] = ["age","local_kinetic_density_open","local_kinetic_density_with_return"]
        record["series"] = np.column_stack((t-t[0],density_open,density))[::steps//128].tolist()
        print(name, power, steps, seed, len(log), "density", row["kinetic_density"],
              "fractional change", record["endpoint_density_fractional_change"], flush=True)
        return record


def calculate(research, histories, geometry, jobs, cases, snapshots):
    published = json.loads((research/PRIOR/"particles/results.json").read_text())
    reference = {(r["history"],(r["power"], r["steps"], r["seed"])):r for r in published["rows"] if r["collisions"]}
    radial = runpy.run_path(str(research/AXIAL/"return/response.py"))
    api = dict(age=published["matched_age"], reference=reference,
               orbits=runpy.run_path(str(research/POLAR/"orbits/pairs.py")),
               field_table=runpy.run_path(str(research/AXIAL/"live/evolve.py"))["field_table"],
               frame=runpy.run_path(str(research/PRIOR/"frame/measure.py"))["diagnostic"],
               prior=runpy.run_path(str(research/PRIOR/"particles/run.py")), response=radial["calculate"],
               gain_bound=radial["continuum_cap"])
    with tempfile.TemporaryDirectory(prefix="hdblast-kinetic-return-") as folder:
        work = Path(folder)
        build = runpy.run_path(str(research/DRESSED/"live/evolve.py"))["build"]
        binary = build(research/VECTOR/"live", research, work)
        setups = {}
        specs = []
        for name in cases:
            case = work/name
            case.mkdir()
            g = radial["prepare"](geometry/(name+".npz"),case)
            setups[name] = g, case/"geometry", case/"collar"
            settings = [COARSE]
            if name.endswith("double"):
                # Same particles and time step, two additional collision seeds.
                settings += [(12, 2048, 18437), (12, 2048, 18451)]
            if name.endswith("quad"):
                settings.append(FINE)
            specs.extend((name, s) for s in settings)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(one, spec, research, histories, setups[spec[0]], binary,
                                   api, work, snapshots) for spec in specs]
            return dict(rows=[f.result() for f in futures])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, default=HERE.parents[1])
    parser.add_argument("--histories", type=Path, required=True)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--diagnostic-dir", dest="snapshots", type=Path)
    parser.add_argument("--cases", nargs="+", default=[f"{a}_{g}" for g in ("native","double","quad") for a in ("a1000","a1001")])
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    output = calculate(args.research.resolve(), args.histories, args.geometry, args.jobs, args.cases, args.snapshots)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
