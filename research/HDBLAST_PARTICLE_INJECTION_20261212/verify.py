"""Rebuild the particle-injection calculation from pinned historical inputs in an empty tree."""
import argparse
from hashlib import sha256
import json
from math import exp, hypot, isclose, isfinite, pi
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
SECTIONS = ("bounds", "live", "independent", "rate", "detune", "obstruction")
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


def verify_bounds(bounds, history, duration):
    require(bounds["q_limit"] == .01 and bounds["cases"].keys() == PREPARATIONS, "Reference grid")
    for name, case in bounds["cases"].items():
        reference = case["reference"]
        for key in ("deposited", "mu", "tail"):
            close(reference[key], history[name]["pulse"][key], f"{name} cold reference {key}", 2e-12)
        require(max(case["refinement"]) < 1e-10, "Unresolved reference curve")
        for mode in ("one_line", "two_lines", "band"):
            lo, hi = 0., 1.
            for cells in ("65536", "131072", "262144"):
                bracket = case["brackets"][cells][mode]
                require(lo-1e-12 <= bracket["lower"] <= bracket["upper"] <= hi+1e-12,
                        f"{name} {mode} coverage intervals fail to nest")
                lo, hi = bracket["lower"], bracket["upper"]
            if mode == "band":
                require(.99998 < lo <= hi < .99999, "Continuous coverage changed")
            else:
                require(hi < .0034, "Discrete carrier coverage changed")
        for row in case["examples"]:
            stop, total = 0., 0.
            for window in row["windows"]:
                require(stop <= window["start"] < window["stop"] <= duration and window["share"] >= 0,
                        f"{name} invalid reference window")
                stop = window["stop"]
                total += window["share"]
            close(total, row["share"], f"{name} reference share", 1e-12)
            require(total <= case["brackets"]["262144"][row["mode"]]["upper"]+1e-10,
                    "Example exceeds the numerical upper estimate")


def verify_events(row, other):
    """Recover the particle count and junction independently of either solver's residual."""
    pairs = [("tail", "tail"), ("exit", "reverse")]
    if row["entered"]:
        pairs = [("tail", "tail"), ("crest", "crest"), ("exit", "gate"),
                 ("bounce", "bounce"), ("last", "finish")]
    field_names = {"e": "density", "u": "velocity", "t": "elapsed"}
    pulse = row["pulse"]
    last_time = -1.
    for event, name in pairs:
        y, z = row[event], other[name]
        for key in ("a", "t", "H", "phi", "u", "B", "r", "V", "e"):
            close(y[key], z[field_names.get(key, key)], f"Two clocks {event}/{key}", 2e-9)
        close(pulse["tail_clock"]+y["t"], z["tau"], name+" receiver clock")
        close(pulse["mu"], z["mu"], name+" exterior mass")
        close(pulse["delivered"], z["received"], name+" received energy")
        a, phi, t = y["a"], y["phi"], y["t"]
        require(last_time < t and a > z["donor_radius"] > 0 and min(y["B"], y["r"], y["V"]) >= 0,
                name+" unphysical event or ordering")
        last_time = t
        density = y["B"] + y["r"] + y["V"] + y["u"]**2/2
        close(y["e"], density, name+" energy sum", 1e-13, 1e-12)
        close(y["H"]**2 + a**-2 - density*(2+density) - pulse["mu"]/a**4, 0., name+" junction", 1e-10)
        # All recorded events lie before the shoulder or at/after its far edge.
        require(phi <= .0012+1e-13 or phi >= .00123-1e-13, "Unexpected event inside mass taper")
        mass = exp(-5500*min(phi, .001215))
        p = 4.7*row["q"]/a
        energy = hypot(mass, p)
        count = pulse["scaled_live_number"]*exp(-.5*t)
        close(y["B"]*a**3/energy, count, name+" decay law", 1e-12, 1e-7)
        close(z["comoving_number"], count, name+" number in null clock", 1e-12, 1e-7)
        close(z["b"], (p/energy)**2, name+" squared speed")
    if row["entered"]:
        close(row["crest"]["phi"], .0012, "Crest")
        close(row["exit"]["phi"], .00123, "Release")
        close(row["bounce"]["H"], 0., "Turnaround")
        close(row["last"]["t"], 25., "End time")
        require(row["exit"]["H"] < 0 < row["last"]["H"] and
                row["bounce"]["a"] < row["exit"]["a"] < row["last"]["a"] and
                row["receiver_infall_bound"] < -pulse["donor_speed"], "Turnaround and donor order")
    else:
        close(row["exit"]["u"], 0., "First reversal")
        require(row["exit"]["phi"] < .0012 and "bounce" not in other, "Unexpected crest or bounce")


def verify_cases(live, independent, history, duration):
    require(live.keys() == independent.keys() == PREPARATIONS, "Missing preparation")
    grid = {(ratio, q) for ratio in (4.18, 4.2) for q in (.005, .010, .015)}
    for name, rows in live.items():
        require(len(rows) == len(independent[name]) == len(grid) and
                {(r["ratio"], r["q"]) for r in rows} == grid, "Missing or duplicated injection case")
        for row in rows:
            ratio, q = row["ratio"], row["q"]
            key = f"{q:.3f}" + ("_R4.18" if ratio == 4.18 else "")
            other = independent[name][key]
            pulse, old = row["pulse"], history[name]["pulse"]
            split = name == "center" and ratio == 4.2
            reaches = not split and q < .015
            require(row["entered"] == reaches and row["status"] == (
                "expanding_at_25" if reaches else "first_ascent_failed"), "Changed ascent outcome")
            require(row["refinement_max_absolute"] < 1e-7 and other["max_scaled_refinement"] < 1e-7 and
                    min(pulse["min_gap"], pulse["min_g"], other["min_sampled_lapse"]) > 0,
                    "Resolution or geometry check failed")
            close(other["front_time"], old["first_light"], "First ray")
            for key in ("mu", "donor_speed"):
                close(pulse[key], old["mu" if key == "mu" else "source_speed"], "Common source "+key)
            close(pulse["duration"], duration, "Two source periods", 1e-13)
            windows = pulse["windows"]
            modes = [0, 1, 0, -1] if split else [0, -1]
            require([w["mode"] for w in windows] == modes and len(other["switches"]) == len(modes)-1,
                    "Changed switch sequence")
            start = received = rejected = 0.
            for i, window in enumerate(windows):
                require(window["start"] == start < window["end"] and window["fraction"] >= 0,
                        "Noncontiguous windows or negative flux")
                start = window["end"]
                received += window["fraction"]
                if window["mode"] != 0:
                    rejected += window["fraction"]
                if i+1 < len(windows):
                    switch = other["switches"][i]
                    close(start, switch["s"], "Switch time", 1e-11)
                    close(received*pulse["delivered"], switch["received"], "Energy at switch", 1e-10)
                    close(switch["k"], 1. if modes[i+1] == -1 else 4., "Switch carrier")
                    require(switch["allowed_after"] == (modes[i+1] == 0), "Switch direction")
            close(start, duration, "Last ray")
            close(received, 1., "Incident fractions", 1e-12, 1e-12)
            close(rejected, pulse["prompt_fraction"], "Diverted fractions", 1e-12)
            close(rejected, other["missed_fraction"], "Two clocks diverted fractions", 1e-11)
            close(rejected*pulse["delivered"], other["missed"], "Diverted energy", 1e-11)
            verify_events(row, other)


def verify_rate(rate, duration):
    require(rate["ratio"] == 4.18, "Rate test mass ratio")
    for mode in ("cases", "depletion"):
        require(rate[mode].keys() == PREPARATIONS, "Rate preparations")
        for cases in rate[mode].values():
            require(cases.keys() == {"0.005", "0.01"}, "Rate grid")
            for pair in cases.values():
                lo, hi = pair["failed"], pair["passed"]
                require(not lo["entered"] and hi["entered"] and lo["peak_or_exit_field"] < .0012 and
                        0 < lo["depth"] < hi["depth"] and lo["pair_fraction"] < hi["pair_fraction"] and
                        0 < hi["bounce_time"] < 25 and 4.1 < hi["bounce_radius"] < 4.7,
                        "Rate trials fail to straddle an ascent change")
                close(lo["exit_speed"], 0., "Failed first ascent")
                close(hi["peak_or_exit_field"], .00123, "Successful release")
                for trial in (lo, hi):
                    eligible, converted = trial["eligible_fraction"], trial["pair_fraction"]
                    require(0 < converted < eligible <= 1 and 0 < trial["edge_time"] < duration and
                            trial["quadrature_error"] < 2e-10 and trial["refinement_error"] < 5e-7,
                            "Invalid rate integral")
                    exposure = trial["equivalent_exposure"]
                    survival = 1/(1+exposure) if mode == "depletion" else exp(-exposure)
                    close(eligible*survival, trial["eligible_missed_fraction"], "Exposure law", 1e-12)
                    close(eligible*(1-survival), converted, "Total conversion", 1e-10, 1e-10)


def verify_detune(detune, live):
    require(detune.keys() == PREPARATIONS, "Missing programmed carrier trial")
    outcomes = {-20: "no_pairs", -10: "crest", 0: "crest", 70: "crest", 80: "reversal"}
    for name, rows in detune.items():
        design, = (r for r in live[name] if r["ratio"] == 4.18 and r["q"] == .005)
        require(len(rows) == len(outcomes) and {r["error_ppm"]: r["status"] for r in rows} == outcomes,
                "Changed carrier offset results")
        for row in rows:
            require(row["gap"] > 0 and row["constraint_residual"] < 1e-6 and
                    row["energy_residual"] < 1e-8 and row["refinement_max_absolute"] < 1e-6,
                    "Carrier resolution, energy or geometry")
            if row["status"] == "no_pairs":
                require(row["signed_q2_max"] < 0 and row["tail_speed"] == row["tail_phi"] == 0,
                        "Below-threshold control")
                close(row["prompt_fraction"], 1., "Pair-free prompt fraction")
                continue
            require(row["signed_q2_min"] > 0 and 0 < row["prompt_fraction"] < 1 and row["event_t"] > 0,
                    "Threshold or injection anomaly")
            if row["status"] == "crest":
                close(row["event_phi"], .0012, "Programmed crest", 1e-12)
            else:
                require(row["tail_phi"] < row["event_phi"] < .0012, "Expected sub-crest reversal")
            if row["error_ppm"] == 0:
                for key, target in (("event_t", design["crest"]["t"]), ("tail_phi", design["tail"]["phi"]),
                                    ("tail_speed", design["tail"]["u"]),
                                    ("prompt_fraction", design["pulse"]["prompt_fraction"]),
                                    ("deposited", design["pulse"]["delivered"])):
                    close(row[key], target, "Programmed control "+key, 1e-7)


def verify_obstruction(result, bounds, history, energy):
    require(result["cases"].keys() == PREPARATIONS, "Missing carrier obstruction case")
    crest, bounce = result["crest_budget"], result["bounce_budget"]
    a0, floor, cap = 4.7, 9.388, .01323
    require(all(history[name]["pulse"]["mu"] >= floor for name in PREPARATIONS) and
            1+1/(4*floor) <= (1+cap)**2, "Common mass floor or density bound")
    close(crest, a0**3*(cap-.01272), "Crest budget", 1e-12, 1e-12)
    close(bounce, (a0-2*floor/a0)/4, "Turnaround budget", 1e-12, 1e-12)
    integrated, infall = result["integrated_budget"], result["infall_lower"]
    require(crest < integrated < bounce and infall > 0 and 0 < result["recoverable_squared"] < infall**2,
            "Accumulated acceleration can no longer exclude turnaround")
    # Independent Simpson integration of 2 Hdot_max d(log a) on its positive part.
    critical = 2*integrated + (4*integrated**2+2*floor)**.5
    require(critical < a0, "Recovery interval collapsed")
    step = (a0-critical)/256
    def integrand(i):
        a = critical+i*step
        return 2*(a**2-2*floor-4*integrated*a)/a**5
    recovery = (integrand(0)+integrand(256)+sum(
        (4 if i%2 else 2)*integrand(i) for i in range(1, 256)))*step/3
    close(result["recoverable_squared"], recovery, "Integrated recovery", 1e-12, 1e-12)
    for name, levels in result["cases"].items():
        # Infer the first-ray source lapse and the mass floor using the cold ray table.
        pulse = history[name]["pulse"]
        tau = pulse["first_light"]
        a = (a0**2-tau**2)**.5
        g = bounds["cases"][name]["reference"]["first_g"]
        close(levels["first_H"], -tau/a**2, "Initial contraction", 1e-12)
        close(levels["initial_g"], g, "First ray redshift", 1e-12)
        close(levels["mu_floor"], a0**2-1.5*energy*g*(a-tau/a), "Mass floor", 1e-11, 1e-11)
        require(floor <= levels["mu_floor"] <= pulse["mu"], "Mass below floor")
        for resolution in ("1024", "2048"):
            table = levels[resolution]
            costs = table["costs"]
            require(0 < table["duration_upper"] < .0014 and 0 < table["field_upper"] < .0012 and
                    table["source_difference"] < 1e-11 and 0 < costs[0] <= table["weight_lower"],
                    f"{name} {resolution}: invalid early interval")
            require(len(costs) == 46 and all(isfinite(c) and c >= 0 for c in costs) and
                    all(b <= a+1e-12 for a, b in zip(costs, costs[1:])),
                    f"{name} {resolution}: invalid lower bounds on carrier costs")
        require(.000045+levels["2048"]["weight_lower"]/a0**3-.007*.0014 > infall,
                "Insufficient lower bound on inward speed")
        fine = levels["2048"]["costs"]
        require(fine[10] > bounce and fine[22] > integrated and fine[36] > crest, "Carrier obstruction margins changed")


def rebuild(study, out, section):
    result = out/section/"results.json"
    result.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    run([sys.executable, "-I", "-B", study/section/"check.py", "--research", study.parent, "--output", result],
        cwd=study.parent.parent, env=env, check=True)
    data = read(result)
    compare(data, read(HERE/section/"results.json"), section+"/results.json")
    if section == "obstruction":
        # The reverse optimizer reads only the freshly regenerated carrier costs.
        (study/section/"results.json").write_bytes(result.read_bytes())
        run([sys.executable, "-I", "-B", study/section/"crosscheck.py"],
            cwd=study.parent.parent, env=env, check=True)
    print("Verified "+section+"/results.json", flush=True)
    return data


def verify_results(study, results):
    history = read(study.parent/PREVIOUS/"field/results.json")["cases"]
    duration = 4*pi/read(study.parent/CORE)["omega_high1"]
    verify_bounds(results["bounds"], history, duration)
    verify_cases(results["live"], results["independent"], history, duration)
    verify_rate(results["rate"], duration)
    verify_detune(results["detune"], results["live"])
    verify_obstruction(results["obstruction"], results["bounds"], history,
                       read(study.parent/HANDOFF)["retained_energy_unit"])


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
