"""Add a controlled, late proper-clock emission to the stronger shell at fixed birth state."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
DURATION = .006
OFFSETS = {"early": .015, "late": .68}


def compact_record(path):
    with np.load(path, allow_pickle=False) as f:
        keys = ("t","a","H","e","p","E","B","incoming","gas_e","gas_p","born",
                "Y","tube_time","outer_radius")
        return {key:f[key] for key in keys}


def kinetic(trace):
    return trace["gas_e"]-trace["born"]/trace["a"]**3


def experiment(setting, paths, common, api, live, cap, propagate, binary, work, reference, target):
    history_name, power, steps, seed, timing, polarity = setting
    prefix = f"{history_name}-{power}-{steps}-{seed}"
    where = work / (prefix+f"-{timing}-{polarity}")
    where.mkdir()
    baseline = compact_record(paths[2] / (prefix+"-full.npz"))
    with np.load(paths[0] / (history_name+".npz"), allow_pickle=False) as f:
        history = dict(f)
    items = live["ingredients"](history, history_name, power, steps, api)
    fields = items[0].copy()
    t = baseline["t"]
    if not np.array_equal(t,fields[:,0]):
        raise ValueError("Control and injected-pulse runs need identical particle steps")
    source_start = float(baseline["tube_time"][0]+OFFSETS[timing])
    if source_start+DURATION >= baseline["tube_time"][-1]:
        raise ValueError("The additional pulse extends outside the experiment")
    rcenter = np.interp(source_start+DURATION/2, baseline["tube_time"], baseline["outer_radius"])
    scale = polarity*np.sqrt(target/(2.*rcenter**3))
    wave = baseline["incoming"]
    tr = baseline
    ref = reference["full"]
    if (ref["emitted_proper_energy_per_unit_solid_angle"] != [0.,0.,0.]
            or not np.isclose(kinetic(tr)[-1],ref["terminal_kinetic_density"],rtol=2e-13)):
        raise ValueError("Expected the published, source-off stronger-launch control")
    row = dict(terminal_kinetic_density=ref["terminal_kinetic_density"], final_H=ref["final_H"],
               collisions=ref["collisions"], schedule=ref["schedule"])
    birth = paths[1] / (history_name+".npz")
    def propagate_extra(tr, amp):
        return propagate(birth,tr,metric="full",scratch=work/"bulk-build",extra_pulse=(source_start,amp))
    log = []
    for it in range(12):
        bulk = propagate_extra(tr, scale)
        new_wave = bulk["incoming"]
        emitted = sum(bulk["emitted"][-1])
        amp_error = emitted/target - 1.
        if emitted <= 0 or np.any(bulk["emitted"][-1][[0,2]] != 0):
            raise ValueError("Dedicated test pulse needs positive emission in the second component")
        if not np.array_equal(t, bulk["t"]):
            raise ValueError("Mismatch of wall proper-time knots")
        fields[:,8:11] = new_wave
        new_row = live["one"]("live",history_name,power,steps,seed,history,(fields,*items[1:]),
                              api,binary,where,where)
        with np.load(where/(prefix+"-live.npz"),allow_pickle=False) as f:
            new_tr = dict(f)
        stable = new_row["schedule"] == row["schedule"] and new_row["collisions"] == row["collisions"]
        wave_update = float(np.max(abs(new_wave-wave)))
        density_update = float(abs(new_row["terminal_kinetic_density"]/row["terminal_kinetic_density"]-1.))
        field_update = float(np.max(abs(new_tr["E"]-tr["E"])))
        log.append(dict(relative_emission_error=amp_error, max_incident_update=wave_update,
                        max_electric_field_update=field_update, relative_kinetic_update=density_update,
                        matching_proposals_and_events=stable))
        tr, row, wave = new_tr, new_row, new_wave
        if it and abs(amp_error)<3e-10 and wave_update<3e-11 and density_update<2e-9 and field_update<2e-9 and stable:
            break
        scale *= np.sqrt(target/emitted)
    else:
        raise ValueError(f"Added-pulse evolution did not settle for {setting}: {log}")
    final = propagate_extra(tr,scale)
    residual = float(np.max(abs(final["incoming"]-wave)))
    Eout = float(np.sum(final["emitted"][-1]))
    if residual>=3e-11 or abs(Eout/target-1.)>=3e-10:
        raise ValueError("Candidate trace does not match the requested emission and incident field")

    I0 = baseline["incoming"]
    dwave = wave-I0
    F0 = common["fluence"](t,I0)
    F = common["fluence"](t,wave)
    deltaF = common["fluence"](t,dwave)
    gas = kinetic(tr)
    g0 = kinetic(baseline)
    pre = final["tube_time"]<source_start
    ypeak = int(np.argmax(abs(dwave[:,1])))
    src = api["prepare"](history)
    storage = cap["physical_inputs"](history,t[-1]-t[0])[0]
    upper = cap["bounds"](storage, float(sum(F)), src["Y"], tr["a"][0], src["charge_to_mass"],
                          t[-1]-t[0])["uniform_upper"]
    if (np.min(np.diff(tr["a"]))<=0 or np.max(gas)>upper or
            np.max(abs(gas[pre]-g0[pre]))>2e-11 or np.max(abs(dwave[pre]))>2e-11):
        raise ValueError("Expansion, density bound, or pre-emission control failed")
    out=dict(history=history_name,log2_pairs=power,steps=steps,seed=seed,timing=timing,polarity=polarity,
             added_emission_proper_clock_start=source_start, added_emission_clock_offset=OFFSETS[timing],
             emission_peak_scale=scale, emitted_energy_per_unit_solid_angle=Eout, target_emitted_energy=target,
             relative_emission_error=Eout/target-1., max_repropagated_incident_residual=residual, iterations=log,
             added_incident_peak_age=float(t[ypeak]-t[0]),
             peak_wall_change_in_incident_component=float(abs(dwave[ypeak,1])),
             incident_fluence_by_mode=F.tolist(), control_incident_fluence_by_mode=F0.tolist(),
             incident_difference_fluence_by_mode=deltaF.tolist(),
             incident_interference_by_mode=(F-F0-deltaF).tolist(), total_local_incident_fluence=float(sum(F)),
             total_incident_ratio_to_control=float(sum(F)/sum(F0)), expanding_density_upper=upper,
             peak_gas_density=float(np.max(gas)), original_launch_density_target=reference["original_density"],
             baseline_endpoint_gas_density=float(g0[-1]), final_gas_density=float(gas[-1]),
             final_density_change=float(gas[-1]-g0[-1]), final_density_relative_change=float(gas[-1]/g0[-1]-1.),
             max_density_change_any_time=float(np.max(abs(gas-g0))),
             pre_emission_max_density_change=float(np.max(abs(gas[pre]-g0[pre]))),
             pre_emission_max_incident_change=float(np.max(abs(dwave[pre]))),
             final_radius=row["final_radius"], final_H=row["final_H"],
             max_relative_constraint=row["max_relative_constraint"],
             relative_energy_ledger_error=row["relative_energy_ledger_error"], final_tracks=row["final_tracks"],
             matching_control_proposal_clock=ref["schedule"]==row["schedule"], collisions=row["collisions"])
    print(f"{prefix} {timing} {polarity:+}: k={gas[-1]:.10g}, dk/k={out['final_density_relative_change']:.3g}, upper={upper:.8g}",
          flush=True)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parents[1])
    p.add_argument("--histories", required=True, type=Path)
    p.add_argument("--bulk", required=True, type=Path)
    p.add_argument("--traces", required=True, type=Path)
    p.add_argument("--coupled", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--quick", action="store_true", help="Only double-grid early and late positive pulses")
    args = p.parse_args()
    research = args.research.resolve()
    common = runpy.run_path(str(HERE.parent/"coupled/run.py"))
    live,api,_ = common["load_api"](research)
    cap = runpy.run_path(str(research/common["RESPONSIVE"]/"ceiling/check.py"))
    radial = runpy.run_path(str(HERE.parent/"bulk/propagate.py"))
    key = lambda r:(r["history"],r["log2_pairs"],r["steps"],r["seed"])
    controls = {key(r):r for r in json.loads(args.coupled.read_text())["rows"]}
    fine = controls["a1000_quad",13,8192,70163]["full"]
    target = sum(fine["emitted_proper_energy_per_unit_solid_angle"])
    settings = [("a1001_double",12,2048,18431)]
    if not args.quick:
        settings = [("a1001_quad",13,8192,70163),("a1001_quad",13,4096,70163),
                    *settings,("a1001_double",12,2048,18437),("a1001_double",12,2048,18451)]
    cases = [(*s,timing,1) for s in settings for timing in ("early","late")]
    if not args.quick:
        cases += [(*settings[0],timing,-1) for timing in ("early","late")]
    with tempfile.TemporaryDirectory(prefix="hdblast-timed-pulse-") as folder:
        work=Path(folder)
        binary = live["build"](research,work)
        radial["executable"](work/"bulk-build")
        paths = (args.histories,args.bulk,args.traces)
        def solve(case):
            ref = dict(controls[case[:4]])
            other = case[0].replace("a1001","a1000")
            ref["original_density"] = controls[other,*case[1:4]]["full"]["terminal_kinetic_density"]
            return experiment(case, paths, common, api, live, cap, radial["incoming"], binary, work, ref, target)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(solve,cases))
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(dict(duration_on_outer_clock=DURATION, rows=rows),indent=2,sort_keys=True,
                                      allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
