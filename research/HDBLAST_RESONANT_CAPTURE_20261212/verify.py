"""Rebuild the scalar capture calculation from pinned historical inputs in an empty tree."""
import argparse
from hashlib import sha256
import json
from math import exp, isclose, isfinite, pi, sqrt
import os
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
DEEP = "HDBLAST_DEEP_EMITTER_TRANSPORT_20261210"
PREVIOUS = "HDBLAST_PULSE_STORAGE_20261212"
HOLDOUT = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
HANDOFF = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
CORE = "HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json"
SOURCES = {
    f"{DEEP}/finite/check.py", f"{DEEP}/native/check.py", HOLDOUT, HANDOFF, CORE,
    f"{PREVIOUS}/field/check.py", f"{PREVIOUS}/field/results.json", f"{PREVIOUS}/independent/check.py",
}
SECTIONS = ("live", "independent", "constant", "design", "scan", "robustness")
PREPARATIONS = {"center", "half_positive"}


def read(path):
    return json.loads(path.read_bytes())


def require(test, message):
    if not test:
        raise ValueError(message)


def close(value, expected, name, absolute=2e-9, relative=2e-8):
    if not isfinite(value) or not isclose(value, expected, abs_tol=absolute, rel_tol=relative):
        raise ValueError(f"{name} is {value}, expected {expected}")


def compare(actual, reference, path):
    """Require matching product structure, categorical outcomes and numerical values."""
    require(type(actual) is type(reference), f"{path}: type changed")
    if isinstance(actual, dict):
        require(actual.keys() == reference.keys(), f"{path}: keys changed")
        for key in reference:
            compare(actual[key], reference[key], f"{path}/{key}")
    elif isinstance(actual, list):
        require(len(actual) == len(reference), f"{path}: list length changed")
        for i, (left, right) in enumerate(zip(actual, reference)):
            compare(left, right, f"{path}/{i}")
    elif isinstance(actual, float):
        # Residuals and refinement differences can vary at the solver's error scale.
        diagnostic = any(term in path for term in ("residual", "refinement", "error", "constraint"))
        close(actual, reference, path, absolute=2e-8 if diagnostic else 2e-12)
    else:
        require(actual == reference, f"{path}: expected {reference}, got {actual}")


def stage(root):
    research = root/"research"
    study = research/HERE.name
    seen = set()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        require(name in SOURCES and name not in seen, "Unexpected or duplicated input "+name)
        payload = (HERE.parent/name).read_bytes()
        require(sha256(payload).hexdigest() == digest, "Historical SHA-256 mismatch for "+name)
        dest = research/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(payload)
        seen.add(name)
    require(seen == SOURCES, "Incomplete historical input manifest")
    for section in SECTIONS:
        dest = study/section
        dest.mkdir(parents=True)
        for src in (HERE/section).glob("*.py"):
            (dest/src.name).write_bytes(src.read_bytes())
        require((dest/"check.py").is_file(), "Missing staged solver in "+section)
    return study


def potential(phi):
    """Independent evaluation of both polynomial pieces and the far quadratic."""
    height, width, shoulder = .01272, .0012, .00003
    distance = sqrt(2*height/.0025)
    if phi <= width:
        x = phi/width
        return height*x*x*(3-2*x)
    if phi < width+shoulder:
        x = (phi-width)/shoulder
        return .00125*(distance-shoulder*x**3*(1-x/2))**2
    return .00125*(distance-(phi-width-.5*shoulder))**2


def check_snapshot(event, z):
    a, phi, u = z["a"], z["phi"], z["velocity"]
    r, mu, V = z["r"], z["mu"], z["V"]
    require(a > 0 and min(r, V, mu) >= 0, event+" negative density, mass or radius")
    close(V, potential(phi), event+" potential", 2e-14, 1e-10)
    density = V+.5*u*u+r
    close(z["density"], density, event+" material energy", 2e-14, 1e-11)
    close(z["H"]**2+a**-2-mu/a**4-density*(2+density), 0., event+" junction", 1e-10)


def check_ledgers(events, old):
    """Check pressure work and bound radiation by the radii at the ends of each segment."""
    a1 = sqrt(4.7**2-old["first_light"]**2)
    prev_a, prev_r4, prev_loss, previous = a1, 0., 0., old["first_light"]
    for name, z in sorted(events.items(), key=lambda pair: pair[1]["tau"]):
        check_snapshot(name, z)
        a = z["a"]
        require(z["tau"] > previous and 0 < z["donor_radius"] < a and
                min(z["received"], z["prompt"], z["damping"]) >= 0, name+" event or shell order")
        close(z["density"]*a**3+z["pressure_work"], z["received"], name+" energy balance", 1e-9)
        # d(a^4 r) = a d(prompt+damping). The radius is monotone on either side of the turn.
        loss, r4 = z["prompt"]+z["damping"], z["r"]*a**4
        lo, hi = sorted((a, prev_a))
        change = loss-prev_loss
        require(change >= -1e-12 and lo*change-1e-9 <= r4-prev_r4 <= hi*change+1e-9,
                name+" radiation outside the two-radius bounds")
        prev_a, prev_r4, prev_loss, previous = a, r4, loss, z["tau"]


def check_null(y, old):
    tail = y["tail"]
    close(y["front_time"], old["first_light"], "Arrival of first ray", 1e-12, 1e-10)
    for key in ("mu", "source_radius", "source_speed"):
        close(tail[key.replace("source","donor")], old[key], "Donor "+key)
    for name in ("prompt", "damping"):
        close(y[name+"_fraction"]*tail["received"], tail[name], name+" share", 2e-12)
    require(min(y["min_sampled_lapse"], y["min_sampled_gap"]) > 0 and
            0 <= y["max_scaled_refinement"] < 1e-7 and
            0 <= y["max_receiver_constraint_error"] < 1e-9 and
            0 <= y["max_mass_ledger_error"] < 1e-8 and 0 <= y["max_energy_ledger_error"] < 1e-8,
            "Null integration failed resolution, conservation or separation checks")
    states = {n:z for n,z in y.items() if isinstance(z, dict) and "received" in z}
    check_ledgers(states, old)
    for name, z in states.items():
        close(z["tau"]-tail["tau"], z["elapsed"], name+" elapsed receiver time", 1e-12)
        if z["elapsed"] >= 0:
            close(z["mu"], old["mu"], name+" mass after illumination")
            close(z["received"], tail["received"], name+" energy after illumination")
    close(states["crest"]["phi"], .0012, "Field crest", 1e-12)
    close(states["gate"]["phi"], .00123, "Far edge", 1e-12)
    close(states["bounce"]["H"], 0., "Bounce", 1e-10)
    close(states["finish"]["elapsed"], 25., "End of initial expansion")
    require(states["gate"]["H"] < 0 < states["finish"]["H"] and
            states["bounce"]["a"] < states["gate"]["a"] < states["finish"]["a"],
            "Turnaround order")


def check_pulse(primary, reference, duration):
    meta, tail = primary["pulse"], primary["tail"]
    for key in ("donor_radius", "donor_speed", "mu"):
        close(meta[key], reference["tail"][key], key)
    close(meta["first_light"], reference["front_time"], "First ray", 1e-12, 1e-10)
    close(meta["last_light"], reference["tail"]["tau"], "Last ray", 1e-12, 1e-10)
    close(meta["donor_end"], duration, "Donor clock", 1e-12, 1e-10)
    close(meta["mismatch_fraction"], reference["prompt_fraction"], "Radiated fraction")
    close(meta["damping_fraction"], reference["damping_fraction"], "Damping fraction")
    require(primary["status"] == "expanding_at_25" and 0 <= primary["refinement"] < 2e-6
            and min(meta["min_gap"], meta["min_g"]) > 0 and meta["max_H"] < 0
            and 0 <= meta["max_mass_error"] < 2e-8 and 0 <= meta["max_energy_error"] < 2e-9
            and 0 <= meta["min_phi"] < meta["max_phi"] < .0012,
            "Source clock resolution, geometry or energy check")
    trace = meta["profile"]
    require(len(trace) == 129 and all(abs(x) < 1e-12 for x in trace[0]), "Initial pulse")
    for left, right in zip(trace, trace[1:]):
        require(right[0] > left[0] and right[4] >= left[4]-1e-12 and right[5] >= left[5]-1e-12,
                "Pulse time or cumulative energy decreased")
    t, _, response, phi, received, prompt = trace[-1]
    x = phi*1e6
    close(response, 95*(x*x+.01)**(-.1)/(1+(x/69)**2)*tail["velocity"], "Tail response")
    close(t, meta["last_light"]-meta["first_light"], "Pulse duration")
    close(phi, tail["phi"], "Trace displacement")
    close(prompt, tail["prompt"], "Trace loss")
    close(received, tail["received"], "Trace deposition")
    amin = primary["bounce"]["a"]
    cap = tail["density"]*(tail["a"]/amin)**6
    limit = sqrt(tail["a"]**2*cap*(2+cap)+tail["mu"]/amin**2-1)
    close(primary["inward_speed_bound"], limit, "Receiver speed bound")
    require(limit < -meta["donor_speed"], "Shell speed ordering")


def verify_states(live, independent, history, duration):
    """Compare the source and null clocks and recompute the physical ledgers."""
    require(live.keys() == independent.keys() == PREPARATIONS, "Missing source preparation")
    for name, primary in live.items():
        reference = independent[name]["reference"]
        old = history[name]["pulse"]
        check_null(reference, old)
        check_pulse(primary, reference, duration)
        require(0 <= reference["max_late_scaled_constraint"] < 1e-8, "Late constraint failed")
        prior = None
        for event in ("tail", "crest", "gate", "bounce", "finish", "acceleration", "equality", "late"):
            y = primary["deceleration" if event == "acceleration" else event]
            z = reference[event]
            check_snapshot(event, dict(y, mu=old["mu"]))
            close(y["radiation_share"], y["r"]/y["density"], "Local radiation fraction", 1e-12)
            keys = ("a", "H", "phi", "velocity", "r", "V", "density", "elapsed")
            if event in ("acceleration", "equality", "late"):
                keys += ("radiation_share", "friedmann_ratio")
                check_snapshot(event, z)
                density, h, a, mu = z["density"], z["H"], z["a"], z["mu"]
                close(z["tau"]-reference["tail"]["tau"], z["elapsed"], "Late clock", 1e-11)
                close(mu, old["mu"], "Late bulk mass")
                close(z["radiation_share"], z["r"]/density, "Radiation fraction", 1e-12, 1e-10)
                close(z["friedmann_ratio"], h*h/(2*z["r"]), "Expansion ratio", 1e-12, 1e-10)
                acceleration = h*h+a**-2-2*mu/a**4-(1+density)*(3*z["velocity"]**2+4*z["r"])
                close(z["acceleration"], acceleration, "Acceleration", 2e-12, 1e-10)
            else:
                # Source clock stores work on the shell, null clock work by the shell.
                close(y["pressure_work"], -z["pressure_work"], event+" pressure work", 2e-10, 5e-8)
                close(y["density"]*y["a"]**3-y["pressure_work"], y["received"],
                      event+" source energy balance", 1e-9, 0.)
                close(y["potential_share"], y["V"]/y["density"], "Potential fraction", 1e-12)
                keys += ("mu", "received", "prompt", "damping")
            for key in keys:
                close(y[key], z[key], name+" two clocks "+event+"/"+key, 2e-10, 5e-8)
            if prior is not None:
                require(y["elapsed"] > prior["elapsed"] and y["phi"] > prior["phi"], "Field or clock order")
                if event in ("crest", "gate", "bounce"):
                    require(y["a"] < prior["a"] and y["density"] >= prior["density"], "Contraction")
                else:
                    require(y["a"] > prior["a"] and y["density"] < prior["density"], "Expansion")
            prior = y
        close(reference["acceleration"]["acceleration"], 0., "Transition to deceleration", 2e-12)
        close(reference["equality"]["radiation_share"], .5, "Equal scalar and radiation densities", 1e-10)
        close(reference["late"]["elapsed"], 5000., "Late time")
        require(reference["late"]["radiation_share"] > .9999 and reference["late"]["acceleration"] < 0,
                "Late radiation dominance or deceleration failed")


def verify_constant(data, history, duration, energy):
    """Recheck the variation test and integrate the recovery bound in inverse radius."""
    require(data["cases"].keys() == PREPARATIONS and .00831 < duration < .00832
            and .978 < energy < .979 and data["early_cut"] == .00065
            and data["late_cut"] == .002 and data["last_time"] == .01, "Calibration changed")
    cost, mu, a0 = data["radiation_cost"], 9.388, 4.7
    rad = cost/4.69**3
    require(cost == .084, "Radiation budget")
    close(data["radiation_ceiling"], rad, "Radiation ceiling", 1e-15)
    lo, hi = 1/a0, 1/(2*cost+sqrt(4*cost**2+2*mu))

    def integrand(x):
        return 2*x*(1-2*mu*x*x-4*cost*x)

    # Simpson quadrature is exact on this cubic.
    recovery = (hi-lo)/6*(integrand(lo)+4*integrand((lo+hi)/2)+integrand(hi))
    close(data["recoverable_squared"], recovery, "Recovery integral", 1e-15, 1e-10)
    require(0 < recovery < .0127**2, "Recovery budget")
    for name, y in data["cases"].items():
        old = history[name]["pulse"]
        front = old["first_light"]
        a1 = sqrt(a0*a0-front*front)
        shift = (a0**2-y["mu_floor"])/(1.5*energy*(a1-front/a1))
        close(y["first_shift"], shift, "Initial frequency ratio", 1e-12)
        require(1.842 < shift < 1.84202 and mu < y["mu_floor"] < old["mu"], "Shift or mass floor")
        for level in ("coarse", "fine"):
            z = y[level]
            x0, x1 = z["x_early"]+1e-9, z["x_late"]+1e-9
            early, late = [1.83*.978*(1-x*x)/a0**3 for x in (x0, x1)]
            close(z["early_density_floor"], early, "Early density", 1e-14)
            close(z["late_density_floor"], late, "Late density", 1e-14)
            close(z["infall_floor"], late-.000025, "Infall", 1e-14)
            close(z["delivered_floor"], late*a0**3, "Energy at late cut")
            require(0 <= z["source_error"] < 1e-11 and .505 < x1 < x0 < 1 and
                    rad < early < late and z["infall_floor"] > .0127, "Early contraction")
            speed = sqrt(2*(late-rad-potential(-.0005)))
            close(z["speed_floor"], speed, "Speed floor", 1e-12)
            require(speed > .084 and 0 < z["displacement_ceiling"] < .0005 and
                    0 < z["receiver_time_ceiling"] < .00157 < z["exit_time_ceiling"] <
                    .0067 < .0078 < z["tail_time_floor"] < data["last_time"], "Excursion timing")
            flux = 1.843*.979*(x1*x1-.25)/4.69**3
            kinetic, amp = z["kinetic_floor"], z["amplitude_integral_ceiling"]
            require(0 < kinetic < rad and amp > 0, "Kinetic or amplitude bound")
            close(z["remaining_flux_ceiling"], flux, "Remaining flux", 1e-13)
            close(z["early_peak_floor"], sqrt((early-rad)/2)/amp, "Minimum early coupling")
            close(z["late_dip_ceiling"], sqrt(flux/kinetic)+sqrt(rad/kinetic-1), "Maximum late coupling")
            require(z["early_peak_floor"] > 32 and z["late_dip_ceiling"] < 6.2, "Constant coupling test")
        require(y["fine"]["early_peak_floor"] > y["coarse"]["early_peak_floor"] and
                y["fine"]["late_dip_ceiling"] < y["coarse"]["late_dip_ceiling"], "Bound refinement")


def ascent(row, port, cells):
    """Separate crest crossing from reversal on the first climb, using tail data only."""
    a, h, mu = row["tail_a"], row["tail_H"], row["final_bulk_mass"]
    phi, u, rad = row["tail_phi"], row["tail_velocity"], row["tail_r"]
    height, width = .01272, .0012
    energy = potential(phi)+.5*u*u
    density = energy+rad
    require(4.699 < a < 4.7 and -.014 < h < -.013 and 9.3 < mu < 9.5 and
            .0009 < phi < .001 and u > 0 and rad >= 0 and density < .0131, "Tail bounds")
    close(h*h+a**-2-mu/a**4, density*(2+density), "Scan junction", 1e-10, 0.)

    def b2(x):
        x *= 1e6
        return port["gain"]**2*(x*x+port["core"]**2)**(-.2)/(1+(x/port["scale"])**2)**2

    step = (width-phi)/cells
    lower, upper = energy-1e-12, energy+1e-12
    elapsed = 0.
    for i in range(cells):
        left, right = phi+i*step, phi+(i+1)*step
        speed_hi = sqrt(2*(upper-potential(left)))
        if upper < height:
            # The energy deficit keeps the field off the flat top and bounds its acceleration.
            force_lo = 6*height*left/width**2*sqrt((height-upper)/(3*height))
            if elapsed+speed_hi/force_lo < .025:
                return False, elapsed+speed_hi/force_lo, height-upper
        lower -= step*(.964+b2(left))*speed_hi+1e-15
        require(lower > potential(right), "Unresolved first climb")
        speed_lo = sqrt(2*(lower-potential(right)))
        upper -= step*(.946+b2(right))*speed_lo-1e-15
        elapsed += step/speed_lo
        require(elapsed < .025, "Climb left the geometry window")
    return True, elapsed, lower-height


def verify_ascent(row, port, success):
    for cells in (128, 512):
        crossed, t, margin = ascent(row, port, cells)
        require(crossed == success, "Ascent bound disagrees with time integration")
        if crossed:
            require(row["crest_time"] <= t < .018 and margin > 2.99e-6, "Crest timing or kinetic floor")
            b2 = port["gain"]**2*1200**(-.4)/(1+(1200/port["scale"])**2)**2
            require(.964+b2 < 1 and t+.00003/(sqrt(2*margin)-.00003) < .031,
                    "Shoulder transit bound")
        else:
            require(row["event_time"] <= t < .025 and margin > 6e-7, "Reversal timing or deficit")


def verify_design(data, history):
    fits = data["fits"]
    require(data["core"] == .1 and 0 <= data["max_scaled_fit_change"] < 1e-8
            and data["ideal"].keys() == PREPARATIONS
            and fits.keys() == PREPARATIONS | {"joint", "selected"}, "Calibration cases or resolution")
    for name, z in data["ideal"].items():
        check_snapshot(name+" ideal", z)
        close(z["mu"], history[name]["pulse"]["mu"], "Ideal tail mass")
        close(z["potential_share"], z["V"]/z["density"], "Ideal potential fraction", 1e-12)
        require(0 < z["phi"] < .0012 and z["velocity"] > 0 and z["prompt"] == 0
                and z["onset"] > 0 and 0 <= z["mass_error"] < 1e-8
                and 0 <= z["quadrature_error"] < 1e-10 and 0 <= z["energy_error"] < 1e-9,
                "Ideal trajectory branch or budget")
        close(z["onset_scale"]**5, 9e5*z["onset"], "Onset power law")
    joint, selected = fits["joint"], fits["selected"]
    for name, fit in fits.items():
        err = fit["mismatch"]
        require(err.keys() == PREPARATIONS and min(err.values()) >= 0 and
                fit["mean"] >= joint["mean"] and fit["gain"] > 0 and .1 < fit["scale"] < 1e4,
                name+" fit or ranking")
        close(fit["mean"], sum(err.values())/2, "Mean squared error", 1e-14)
        for key in PREPARATIONS:
            require(err[key] >= fits[key]["mismatch"][key], "Single preparation fit ranking")
    for key, fixed in (("gain", 95), ("scale", 69)):
        require(round(joint[key]) == selected[key] == fixed, "Rounded fit "+key)


def verify_scan(data, live, holdout):
    """Check the prospective angle grid separately from the one-parameter controls."""
    angles = {z["case"]: z["angle_radians"] for z in holdout["rows"]
              if z["grid"] == "oct_mesh" and z["status"] == "upper_radius_limit"}
    delta = angles["half_positive"]-angles["center"]
    rows = data["mixtures"]
    require(len(rows) == 17 and data["controls"].keys() == PREPARATIONS, "Scan size")

    above_barrier_reversals = []

    def outcome(z):
        require(0 <= z["refinement"] < 2e-6 and 0 < z["event_time"] <= 25 and
                0 < z["event_a"] < 4.7 and 0 < z["tail_phi"] < .0012 and
                min(z["received"], z["mismatch"], z["friction"], z["min_gap"]) > 0,
                "Scan resolution or event bounds")
        if z["status"] == "expanding_at_25":
            require("crest_time" in z and "finish_H" in z and z["finish_H"] > 0 and
                    0 < z["crest_time"] < z["event_time"] and
                    z["event_phi"] > .00123, "Expansion event inconsistent")
            return True
        require(z["status"] == "first_ascent_failed" and "crest_time" not in z and
                "finish_H" not in z and z["tail_phi"] < z["event_phi"] < .0012, "Reversal inconsistent")
        if potential(z["tail_phi"])+.5*z["tail_velocity"]**2 > .01272:
            above_barrier_reversals.append(z)
        return False

    baseline = dict(gain=95., scale=69., core=.1, orthogonal=0.)
    for z, step in zip(rows, range(-6, 11)):
        factor = step/4
        require(z["factor"] == factor and z["design"] is (step in (0, 4)), "Grid or design marker")
        close(z["angle"], angles["center"]+factor*delta, "Mixture angle", 2e-14, 0.)
        require(outcome(z) == (-1 <= factor <= 1.75), "Recorded mixture outcomes changed")
        verify_ascent(z, baseline, z["status"] == "expanding_at_25")
        if z["design"]:
            y = live["center" if step == 0 else "half_positive"]
            for key, rel in (("event_time","elapsed"), ("event_phi","phi"), ("event_a","a")):
                close(z[key], y["bounce"][rel], "Design control "+key)
            close(z["finish_H"], y["finish"]["H"], "Design expansion")
            close(z["mismatch"], y["pulse"]["mismatch_fraction"], "Design mismatch")

    varied = dict(gain=[85.,90.,100.,105.], scale=[60.,80.], core=[1.,3.,5.],
                  orthogonal=[.005,.009,.0095,.01,.012])
    for name, trials in data["controls"].items():
        remaining = {(key, v) for key, values in varied.items() for v in values}
        for z in trials:
            key, port = z["changed"], z["port"]
            require((key, port[key]) in remaining and port == {**baseline, key: port[key]},
                    "Unexpected or duplicated control")
            remaining.remove((key, port[key]))
            close(z["final_bulk_mass"], live[name]["pulse"]["mu"], "Fixed donor mass")
            require(z["mismatch"] >= port["orthogonal"], "Loss below orthogonal power")
            success = outcome(z)
            verify_ascent(z, port, success)
            if key == "orthogonal":
                last_success = .01 if name == "center" else .009
                require(success == (port[key] <= last_success), "Recorded loss outcomes changed")
        require(not remaining, "Missing control")
    require(len(above_barrier_reversals) == 4, "Reversals with excess initial energy changed")


def verify_robustness(data, live):
    for key, a, t, low, high in (("direct",4.69,.002,4.5,4.9), ("extended",4.50,.01,4.,5.)):
        delta = 9*23.1*(4.7-a)*(exp(5*t)-1)/(40*a*a)
        ratio = sqrt(high/low)*delta/(1-delta)
        close(data[key]["delta"], delta, key+" kernel", 1e-14)
        close(data[key]["relative"], ratio, key+" relative norm", 1e-14)
        close(data[key]["squared_error"], 1.351*ratio**2/a**3, key+" squared error", 1e-18)
    require(data["reference"].keys() == PREPARATIONS and data["direct"]["relative"] < 2.5e-5 and
            data["extended"]["squared_error"] < 1e-6, "Waveform bounds")
    for name, z in data["reference"].items():
        y = live[name]
        for key in ("velocity", "density", "phi"):
            close(z["tail_"+key], y["tail"][key], "Reference "+key, 1e-13, 1e-10)
        close(z["min_H"], y["pulse"]["min_H"], "Reference contraction")
        estimates = z["exponents"]
        require(estimates.keys() == {"256","512","1024"} and min(estimates.values()) > 0 and
                max(estimates.values()) < 2.5 and abs(estimates["1024"]-estimates["512"]) < .02,
                "Response integral refinement")
    velocity = sqrt(2*1.351/4.69**3)*2.5e-5*exp(2.5)
    close(data["velocity_error"], velocity, "Speed tolerance", 1e-14)
    close(data["displacement_error"], velocity*.0085, "Displacement tolerance", 1e-14)
    loss = 1.04*.062*(.00123-.000925)+1e-6
    margin = potential(.000925)+.060**2/2-loss-.01272
    close(data["post_loss"], loss, "Energy loss envelope", 1e-14)
    close(data["kinetic_margin"], margin, "Kinetic margin", 1e-14)
    close(data["speed_lower"], sqrt(2*margin), "Speed bound", 1e-14)
    close(data["time_upper"], (.00123-.000925)/sqrt(2*margin), "Time bound", 1e-14)


def rebuild(study, out, section):
    result = out/section/"results.json"
    result.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    run([sys.executable, "-I", "-B", study/section/"check.py", "--research", study.parent, "--output", result],
        cwd=study.parent.parent, env=env, check=True)
    if section == "constant":
        run([sys.executable, "-I", "-B", study/section/"certificate.py", "--research", study.parent],
            cwd=study.parent.parent, env=env, check=True)
    data = read(result)
    compare(data, read(HERE/section/"results.json"), section+"/results.json")
    print("Verified "+section+"/results.json", flush=True)
    return data


def verify_results(study, results):
    history = read(study.parent/PREVIOUS/"field/results.json")["cases"]
    duration = 4*pi/read(study.parent/CORE)["omega_high1"]
    energy = read(study.parent/HANDOFF)["retained_energy_unit"]
    verify_states(results["live"], results["independent"], history, duration)
    verify_constant(results["constant"], history, duration, energy)
    verify_design(results["design"], history)
    verify_scan(results["scan"], results["live"], read(study.parent/HOLDOUT))
    verify_robustness(results["robustness"], results["live"])


def main(out, root):
    study = stage(root)
    verify_results(study, {key: read(HERE/key/"results.json") for key in SECTIONS})
    verify_results(study, {key: rebuild(study, out, key) for key in SECTIONS})
    print("Authenticated inputs, fresh records and physical cross-checks passed.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="New or empty directory for regenerated results")
    args = parser.parse_args()
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        dest = args.output_dir.resolve() if args.output_dir else root/"products"
        dest.mkdir(parents=True, exist_ok=True)
        if any(dest.iterdir()):
            parser.error("--output-dir must be empty")
        main(dest, root)
