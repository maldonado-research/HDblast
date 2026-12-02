"""Exchange wall fields with the charged particles and the radial propagation solver."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
RESPONSIVE = "HDBLAST_RESPONSIVE_EXPANSION_20261202"


def load_api(research):
    live = runpy.run_path(str(research / RESPONSIVE / "live/run.py"))
    post = research / live["LAUNCH"] / "particles"
    published = json.loads((post / "results.json").read_text())
    published_live = json.loads((research / RESPONSIVE / "live/results.json").read_text())
    case_key = lambda r: (r["history"], r["log2_pairs"], r["steps"], r["seed"])
    prior = {case_key(r): r for r in published_live["rows"] if r["control"] == "live"}
    api = dict(published=published, reference={}, law=research / live["DRESSED"] / "live/DRESSED.txt",
               births=runpy.run_path(str(post/"run.py"))["birth_inputs"],
               orbits=runpy.run_path(str(research/live["POLAR"]/"orbits/pairs.py")),
               fields=runpy.run_path(str(research/live["AXIAL"]/"live/evolve.py"))["field_table"],
               prepare=runpy.run_path(str(research/RESPONSIVE/"matter/source.py"))["prepare"])
    return live, api, prior


def fluence(t, x):
    """Exact 2 ∫ |I|² dt for a piecewise linear physical incoming waveform."""
    mid = .5 * (x[1:] + x[:-1])
    return np.sum(np.diff(t)[:, None] * (x[1:]**2 + 4*mid**2 + x[:-1]**2)/3., axis=0)


def summarize(t, trace, row, wave):
    k = trace["gas_e"] - trace["born"]/trace["a"]**3
    peak = int(np.argmax(k))
    inc = fluence(t, wave)
    return dict(final_radius=row["final_radius"], final_H=row["final_H"],
                terminal_kinetic_density=row["terminal_kinetic_density"],
                gas_peak_kinetic_density=float(k[peak]), gas_peak_age=float(t[peak]-t[0]),
                final_sampled_rest=row["final_sampled_rest"], final_tracks=row["final_tracks"],
                final_bulk_mass=row["final_mu"], collisions=row["collisions"],
                proposals=row["proposals"], schedule=row["schedule"],
                max_relative_constraint=row["max_relative_constraint"],
                relative_energy_ledger_error=row["relative_energy_ledger_error"],
                incident_fluence_by_mode=inc.tolist(), total_local_incident_fluence=float(sum(inc)))


def wave_table(t, fields):
    valid = np.isfinite(fields).all() and fields.shape == (len(t), 3)
    if not valid:
        raise ValueError("Incomplete incoming waveform on the shell's proper-time grid")
    return fields


def run_case(case, paths, api, live, prior, ceiling, bulk, binary, folder, recordings, modes, cfl):
    label, power, steps, seed = case
    prefix = f"{label}-{power}-{steps}-{seed}"
    with np.load(paths[0]/(label+".npz"), allow_pickle=False) as data:
        history = dict(data)
    items = live["ingredients"](history, label, power, steps, api)
    base = items[0]
    t = base[:, 0]
    reference = base[:, 8:11].copy()
    storage = .5 * float(history["K"][0]) * (base[0,2:8] @ base[0,2:8])
    baseline = prior[case]
    scratch = folder / prefix
    scratch.mkdir()
    saved = scratch / "traces"
    birth = paths[1] / (label+".npz")
    prop_scratch = folder / "bulk-build"

    def evolve(incoming):
        fields = base.copy()
        fields[:,8:11] = wave_table(t, incoming)
        row = live["one"]("live", label, power, steps, seed, history, (fields, *items[1:]),
                          api, binary, scratch, saved)
        with np.load(saved/(prefix+"-live.npz"), allow_pickle=False) as data:
            tr = dict(data)
        if not np.all(np.diff(tr["a"]) > 0):
            raise ValueError("The noncontracting bound requires a nondecreasing physical radius")
        return tr, row

    def bound(tr, summary):
        cap = ceiling["bounds"](storage, summary["total_local_incident_fluence"],
                                tr["Y"][0], tr["a"][0], float(history["charge_to_mass"]), t[-1]-t[0])
        summary["expanding_density_upper"] = cap["uniform_upper"]
        if summary["gas_peak_kinetic_density"] > cap["uniform_upper"]*(1.+1e-10):
            raise ValueError("Charge trajectories exceed the energy and current bound")

    def save(mode, tr, incoming, wave_result):
        if recordings is None:
            return
        recordings.mkdir(parents=True, exist_ok=True)
        extra = {"incoming": incoming}
        if wave_result is not None:
            extra.update({key: value for key, value in wave_result.items() if key not in ("t", "incoming")})
            extra["wall_incoming"] = wave_result["incoming"]
        np.savez_compressed(recordings/(prefix+"-"+mode+".npz"), **tr, **extra)

    open_trace, open_row = evolve(reference)
    opened = summarize(t, open_trace, open_row, reference)
    if (not np.isclose(opened["terminal_kinetic_density"], baseline["terminal_kinetic_density"], rtol=2e-11)
            or not np.isclose(opened["final_H"], baseline["final_H"], rtol=2e-11)
            or opened["schedule"] != baseline["schedule"] or opened["collisions"] != baseline["collisions"]):
        raise ValueError("The prescribed-input run disagrees with published responsive-shell results")
    bound(open_trace, opened)
    save("open", open_trace, reference, None)
    result = dict(history=label, log2_pairs=power, steps=steps, seed=seed,
                  age=float(t[-1]-t[0]), open=opened)
    for mode in modes:
        wave, tr, row = reference, open_trace, open_row
        log = []
        for i in range(10):
            propagated = bulk(birth, tr, metric=mode, cfl=cfl, scratch=prop_scratch)
            if not np.array_equal(t, propagated["t"]):
                raise ValueError("The radial solver and particle solver have different proper-time grids")
            new_wave = wave_table(t, propagated["incoming"])
            defect = float(np.max(abs(new_wave-wave)))
            new_tr, new_row = evolve(new_wave)
            gas_change = abs(new_row["terminal_kinetic_density"]/row["terminal_kinetic_density"]-1.)
            h_change = abs(new_row["final_H"]/row["final_H"]-1.)
            e_change = float(np.max(abs(new_tr["E"]-tr["E"])))
            accepted_same = row["collisions"] == new_row["collisions"]
            stable_schedule = row["schedule"] == new_row["schedule"]
            log.append(dict(incident_update=defect, peak_field_update=e_change,
                            relative_endpoint_density_update=gas_change,
                            relative_endpoint_H_update=h_change, matching_collision_counts=accepted_same,
                            matching_proposal_clock=stable_schedule))
            tr, row, wave = new_tr, new_row, new_wave
            if (i > 0 and defect <= 2e-12+1e-8*np.max(abs(wave))
                    and e_change < 2e-9 and h_change < 2e-9 and gas_change < 2e-9
                    and accepted_same and stable_schedule):
                break
        else:
            raise ValueError(f"Wave and kinetic trajectories did not settle for {prefix} {mode}: {log}")
        # Measure the returned waveform residual on the very last wall trajectory.
        keep_geometry = recordings is not None and steps == 8192
        check = bulk(birth, tr, metric=mode, cfl=cfl, scratch=prop_scratch, geometry=keep_geometry)
        verified = float(np.max(abs(check["incoming"]-wave)))
        if verified > 2e-12+1e-8*np.max(abs(wave)):
            raise ValueError("Independent last propagation exceeds the convergence tolerance")
        tube = np.asarray(check["tube_time"])
        if tube.shape != t.shape or np.any(np.diff(tube)<=0):
            raise ValueError("Incomplete or nonmonotone proper clock at the outer tube")
        sample = summarize(t, tr, row, wave)
        bound(tr, sample)
        sample.update(iterations=log, verified_input_residual=verified,
                      outer_clock_at_start=float(tube[0]), outer_clock_at_end=float(tube[-1]),
                      emitted_proper_energy_per_unit_solid_angle=check["emitted"][-1].tolist(),
                      peak_incident_physical_wall_amplitude=np.max(abs(wave),axis=0).tolist(),
                      peak_incident_physical_tube_amplitude=np.max(abs(check["outer_incoming"]),axis=0).tolist(),
                      incoming_change_vs_open_by_mode=np.max(abs(wave-reference), axis=0).tolist(),
                      kinetic_density_change_vs_open=sample["terminal_kinetic_density"]/opened["terminal_kinetic_density"]-1,
                      radius_change_vs_open=sample["final_radius"]/opened["final_radius"]-1,
                      H_change_vs_open=sample["final_H"]/opened["final_H"]-1)
        result[mode] = sample
        save(mode, tr, wave, check)
    if "frozen" in result and "full" in result:
        fixed, moving = result["frozen"], result["full"]
        result["moving_vs_frozen"] = {
            key: moving[key]/fixed[key]-1. for key in (
                "final_radius", "final_H", "terminal_kinetic_density", "total_local_incident_fluence")}
        result["moving_vs_frozen"]["matching_proposal_clock"] = fixed["schedule"] == moving["schedule"]
    return result


def necessary_fluence(storage, birth, current_square, target):
    """Invert the energy and charge-current inequalities for a noncontracting shell."""
    gap = storage + birth - target
    energy_only = max(0., -gap)
    if current_square == 0.:
        if target > birth:
            return float("inf"), energy_only
        return energy_only, energy_only
    demand = (target-birth)/np.sqrt(current_square)
    if demand <= np.sqrt(abs(gap)):
        return energy_only, energy_only
    return ((demand*demand-gap)/(2*demand))**2, energy_only


def matched_launches(rows, histories, api, ceiling):
    """Compare both launches at equal age, with each source's own restart state."""
    pairs = {}
    for row in rows:
        launch, mesh = row["history"].split("_")
        key = (mesh, row["log2_pairs"], row["steps"], row["seed"])
        pairs.setdefault(key, {})[launch] = row
    out = []
    for (mesh, power, steps, seed), entries in pairs.items():
        if "a1000" not in entries or "a1001" not in entries or "full" not in entries["a1001"]:
            continue
        original, stronger = (entries[name]["full"] for name in ("a1000", "a1001"))
        target = original["terminal_kinetic_density"]
        needed = stronger["total_local_incident_fluence"]
        with np.load(histories / f"a1001_{mesh}.npz", allow_pickle=False) as f:
            h = dict(f)
        T = entries["a1001"]["age"]
        storage = ceiling["physical_inputs"](h, T)[0]
        src = api["prepare"](h)
        def limit(fluence):
            return ceiling["bounds"](storage, fluence, src["Y"], h["a"][0], src["charge_to_mass"], T)["uniform_upper"]
        if not np.isclose(limit(needed), stronger["expanding_density_upper"], rtol=2e-12, atol=0.):
            raise ValueError("Second calculation of the stronger launch energy ceiling disagrees")
        threshold = ceiling["necessary_threshold"](limit, needed, max(needed, target), target)
        # Independently integrate the worst-case current on a Gaussian quadrature grid
        # and invert the required-fluence inequality algebraically for each birth budget.
        nodes, weights = np.polynomial.legendre.leggauss(16)
        g = ceiling["RATE_MAX"]
        dmax = src["Y"]/h["a"][0]**3
        current2 = .25*T*(src["charge_to_mass"]*dmax)**2 * (
            weights @ np.expm1(-.5*g*T*(nodes+1.))**2)
        released = dmax*(-np.expm1(-g*T))
        floors = [necessary_fluence(storage, factor*released, current2, target)
                  for factor in (ceiling["R_MAX"]-1., ceiling["R_MAX"])]
        analytic = max(item[0] for item in floors)
        energy_only = max(item[1] for item in floors)
        if threshold is None:
            if analytic > needed*(1.+1e-12):
                raise ValueError("Unconstrained fluence disagrees with analytic threshold")
        elif not np.isclose(threshold, analytic, rtol=2e-11, atol=2e-15):
            raise ValueError("Analytic fluence threshold disagrees with the direct bound")
        density = stronger["terminal_kinetic_density"]/target
        volume = (stronger["final_radius"]/original["final_radius"])**3
        out.append(dict(mesh=mesh, log2_pairs=power, steps=steps, seed=seed,
                        local_density_ratio=density, volume_ratio=volume,
                        whole_shell_kinetic_energy_ratio=density*volume,
                        stronger_upper_vs_original_actual=stronger["expanding_density_upper"]/target,
                        min_incident_fluence_to_allow_original=threshold,
                        analytic_min_incident_fluence=analytic,
                        energy_only_min_incident_fluence=energy_only,
                        required_over_actual_incident_fluence=None if threshold is None else threshold/needed))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parents[1])
    p.add_argument("--histories", required=True, type=Path)
    p.add_argument("--bulk", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--traces", type=Path)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--cases", nargs="+", default=[f"{a}_{m}" for m in ("native","double","quad")
                                                  for a in ("a1000","a1001")])
    p.add_argument("--modes", nargs="+", choices=["full","frozen"], default=["full","frozen"])
    p.add_argument("--quick", action="store_true", help="Only the 2,048-step runs on each mesh")
    p.add_argument("--cfl", type=float, default=.65)
    args = p.parse_args()
    if args.jobs<1:
        p.error("Positive number of workers required")
    research = args.research.resolve()
    live, api, prior = load_api(research)
    ceiling = runpy.run_path(str(research / RESPONSIVE / "ceiling/check.py"))
    radial = runpy.run_path(str(HERE.parent / "bulk/propagate.py"))
    propagate = radial["incoming"]
    cases = []
    for label in args.cases:
        cases.append((label,12,2048,18431))
        if label.endswith("double") and not args.quick:
            cases.extend([(label,12,2048,18437),(label,12,2048,18451)])
        if label.endswith("quad") and not args.quick:
            cases.extend([(label,13,4096,70163),(label,13,8192,70163)])
    # Start the longest two integrations early without changing published case order.
    ordered = sorted(cases, key=lambda case: -case[2])
    with tempfile.TemporaryDirectory(prefix="hdblast-moving-kinetic-") as tmp:
        work = Path(tmp)
        binary = live["build"](research, work)
        radial["executable"](work / "bulk-build")
        def solve(case):
            return run_case(case, (args.histories.resolve(),args.bulk.resolve()), api, live, prior,
                            ceiling, propagate, binary, work, args.traces, args.modes, args.cfl)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            computed = dict(zip(ordered, pool.map(solve,ordered), strict=True))
    rows = [computed[case] for case in cases]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    launches = matched_launches(rows, args.histories, api, ceiling)
    args.output.write_text(json.dumps(dict(cfl=args.cfl, rows=rows, matched_launches=launches), indent=2, sort_keys=True, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
