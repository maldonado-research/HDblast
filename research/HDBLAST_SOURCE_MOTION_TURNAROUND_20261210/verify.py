"""Rebuild all source-motion results in isolation and check the shared physics across solvers."""
import argparse
from hashlib import sha256
import json
from math import isclose, isfinite, log, sqrt
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
DEEP = "HDBLAST_DEEP_EMITTER_TRANSPORT_20261210"
DONORS = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
HANDOFF = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
CORE = "HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json"
SOURCES = {f"{DEEP}/native/check.py", f"{DEEP}/finite/check.py",
           f"{DEEP}/native/results.json", DONORS, HANDOFF, CORE}
SECTIONS = ("rest", "moving", "independent", "window", "calibrated", "original_cross", "scalar",
            "continuous", "decay_cross")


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
        # Maxima of solver round-off residuals vary across SciPy builds.
        absolute = 1e-8 if path.endswith(("/max_scaled_constraint_residual", "/max_event_time_difference")) else 2e-9
        close(actual, reference, path, absolute=absolute)
    else:
        require(actual == reference, f"{path}: expected {reference}, got {actual}")


def stage(temp):
    research = temp/"research"
    study = research/HERE.name
    files = {}
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        require(name in SOURCES and name not in files, "Unexpected or duplicated input "+name)
        payload = (HERE.parent/name).read_bytes()
        require(sha256(payload).hexdigest() == digest, "Historical SHA-256 mismatch for "+name)
        files[name] = payload
    require(files.keys() == SOURCES, "Incomplete historical input manifest")
    for name, payload in files.items():
        dest = research/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(payload)
    for section in SECTIONS:
        dest = study/section
        dest.mkdir(parents=True)
        for src in (HERE/section).glob("*.py"):
            shutil.copyfile(src, dest/src.name)
        require((dest/"check.py").is_file(), "Missing staged solver in "+section)
    return study


def verify_rest(record):
    grid = record["launch_screen"]
    require(grid["grid_cases"] == grid["finite_speed_boundaries"] + grid["no_speed_can_pass"] == 256,
            "Launch grid incomplete")
    require(grid["finite_speed_boundaries"] > 0 and grid["no_speed_can_pass"] > 0, "Launch controls missing")
    require(grid["minimum_dimensionless_rest_margin"] > 0, "Lost resting-source exclusion")
    for row in grid["illustrative_speed_thresholds"]:
        r, v = row["source_radius"], row["v_critical"]
        b_i, b_g = sqrt(1 + r*r + v*v), sqrt(1 + r*r + v*v - 4/r**2)
        x = row["residual_energy_fraction"]
        m = 4*(x*x + (1-x*x)*(b_i-v)/(b_i+b_g))
        close(2*m, row["arrival_radius"]**2, "Residual mass at critical speed")
    errors=record["sharpness"]["finite_minus_impulse"]
    require(all(0 < b < a*0.11 for a,b in zip(errors, errors[1:])), "Lost pulse-width convergence")
    require(record["positive_pressure_sign_control"]["derivative_J"] < 0, "Source pressure sign control failed")


def verify_fast(moving, independent, window):
    cases = moving["cases"]
    require(set(cases) == {"0.0", "0.7", "0.75", "0.8", "1.0"}, "Missing flux partitions")
    for key, row in cases.items():
        p = float(key)
        require(("bounce" in row) == (p >= 0.75), "Finite pulse classification "+key)
        if "bounce" in row:
            bounce = row["bounce"]
            require(row["tail"]["H"] < 0 and row["bounce_Hdot"] > 0 and
                    row["tail"]["a"] > bounce["a"], "Finite pulse turnaround "+key)
            require(bounce["radiation"] < bounce["vacuum"], "Wrong radiation share at bounce")
    strong = cases["0.8"]
    require(strong["release_end"]["H"]>0 and strong["release_end"]["radiation"]>0 and
            abs(strong["release_end"]["vacuum"]) < 1e-10, "Lost expanding post-conversion radiation")
    close(strong["maximum"]["a"], strong["predicted_maximum_radius"], "Radiation maximum from Friedmann")
    require(strong["maximum"]["a"] > strong["release_end"]["a"] > strong["bounce"]["a"],
            "Wrong order of release and maximum")
    # The impulsive window integrates a separate cut. Compare its exact junction
    # to the zero-width limit in the independent finite-pulse formulation.
    flash = window["finite_reference"]["flash"]
    impulse = independent["impulsive"]
    for a,b in [("mu","mass"),("density","total_density"),("H_after","receiver_H"),
                ("tau_front","front_time"),("source_velocity_after","source_speed")]:
        close(flash[a], impulse[b], "Independent impulsive limit "+a)
    finite_threshold = moving["critical_fraction_in_bracket_0_70_to_0_75"]
    impulse_threshold = 1-window["finite_reference"]["maximum_initial_radiation_fraction"]
    require(0.7 < impulse_threshold < finite_threshold < 0.75, "Wrong threshold ordering")
    close(finite_threshold, independent["critical_vacuum_fraction"], "Independent finite threshold")


def verify_calibrated(calibrated, cross, research):
    native = read(research/DEEP/"native/results.json")
    earliest = min(r["old_wall_event"] for r in native["timing"]["deadlines"].values())
    energy = read(research/HANDOFF)["retained_energy_unit"]
    expected = {"a4.5_radiation0.02":False, "a4.6_radiation0.02":True,
                "a4.7_radiation0.05":True, "a4.7_radiation0.06":False, "a4.7_radiation1":False}
    require({k:r["coast"]["bounces"] for k,r in calibrated["controls"].items()} == expected,
            "Calibrated controls changed")
    require(set(calibrated["cases"]) == set(cross) == {"center", "half_positive"}, "Missing donor preparation")
    for name, record in calibrated["cases"].items():
        p,c = record["pulse"], record["coast"]
        end,other = p["end"],cross[name]
        close(p["initial_energy"], energy, name+" source energy")
        close(p["earlier_benchmark_time"], earliest, name+" earlier threshold clock")
        require(0 < p["first_arrival"] < earliest < end["tau"] < c["bounce_time"], "Event order "+name)
        require(0 < p["absorbed_by_earlier_time"] < end["combined_deposited"] and end["H"] < 0,
                "Receiver energy or contraction at pulse endpoint "+name)
        beta_i = sqrt(1 + p["r0"]**2 + p["v0"]**2)
        close(4*energy*(beta_i - energy/p["r0"]**2), p["a0"]**2, "Signed source mass "+name)
        density = end["vacuum"] + end["radiation"]
        close(end["a"]**4*(end["H"]**2 - density*(2+density) + 1/end["a"]**2), end["mu"],
              name+" wall constraint")
        require(c["bounces"] and c["slope_H_at_bounce"] > 0 and c["exterior_lapse_at_bounce"] > 0 and
                c["donor_speed_margin"] > 0 and p["min_gap"] > 0 and
                other["bounce_radius"] > other["bounce_source_radius"] > 0, "Physical turnaround "+name)
        matched = {"source_speed_initial":p["v0"], "front_receiver_time":p["first_arrival"],
                   "tail_receiver_time":end["tau"], "tail_mu":end["mu"], "tail_radiation":end["radiation"],
                   "tail_vacuum":end["vacuum"], "tail_received":end["combined_deposited"],
                   "tail_source_speed":end["donor_v"], "bounce_H_slope":c["slope_H_at_bounce"],
                   "bounce_radius":c["bounce_radius"], "bounce_receiver_time":c["bounce_time"]}
        for key, ref in matched.items():
            close(other[key], ref, f"{name}/independent/{key}", absolute=2e-9, relative=1e-9)


def verify_scalar(record, moving, calibrated):
    endpoints = {"compact":(moving["first_light"]["tau"], moving["cases"]["0.8"]["tail"]),
                 "calibrated":(calibrated["cases"]["center"]["pulse"]["first_arrival"],
                               calibrated["cases"]["center"]["pulse"]["end"])}
    require(record.keys() == endpoints.keys(), "Unregistered scalar endpoints")
    for name,(front, tail) in endpoints.items():
        result = record[name]
        dt = tail["tau"] - front
        s, r = tail["vacuum"], tail["radiation"]
        close(result["loading_span"], dt, name+" scalar loading interval")
        close(result["required_omega"], sqrt(s/(s+r))/dt, name+" scalar loading bound")
        require(result["required_omega"] > result["sufficient_coast_omega_threshold"] > 0 and
                result["earliest_turnaround_delay"] > result["rest_pressure_zero_by"] > 0,
                name+" scalar obstruction")
        require(all(c["largest_H"] < 0 for c in result["four_period_controls"].values()),
                name+" four-period scalar controls")


def verify_continuous(continuous):
    for name, row in continuous.items():
        end, tail, cert, events = row["end"],row["tail"],row["certificate"],row["events"]
        require(len(events["bounce"]) == 1 and len(events["radiation_equals_vacuum"]) == 1 and
                not events["inner_cut"] and not events["maximum"], name+" continuous events")
        eq = events["radiation_equals_vacuum"][0]
        require(0 < events["bounce"][0]["t"] < eq["t"] < end["t"] and eq["H"] > 0 and
                0 < tail["radiation"] < tail["vacuum"] and end["H"] > 0, name+" continuous event order")
        close(eq["rad_share"], 0.5, name+" material equality")
        a, r, v, mu = end["a"],end["radiation"],end["vacuum"],tail["mu"]
        e = r+v
        c = r*a**4
        four_h = 4*sqrt(e*(2+e) + mu/a**4)
        close(cert["four_H_upper"], four_h, name+" upper expansion rate")
        require(row["rate"] > four_h and cert["min_material_radiation_fraction"] > 0.99 and
                cert["lower_H2_over_2r"] >= 0.99 and cert["upper_H2_over_2r"] < 1.01,
                name+" radiation-era inequalities")
        close(cert["additional_efolds"], 0.5*log(0.01*2*r*a*a), name+" duration in e-folds")
        upper_comoving = c + v*a**4*row["rate"]/(row["rate"]-four_h)
        lower = sqrt(2*c+mu)
        upper = sqrt(2*upper_comoving+mu+upper_comoving**2/lower**4)
        close(cert["minimum_later_maximum"],lower, name+" recollapse lower bound")
        close(cert["maximum_later_maximum"],upper, name+" recollapse upper bound")
        require(upper >= lower > cert["radius_factor"]*a > a, name+" expansion interval below maximum")


def verify_decay_agreement(decay, cross):
    for name, primary in decay.items():
        for label, record in primary["cases"].items():
            other = cross[name]["cases"][label]["events"]
            for key in ("bounce","maximum","radiation_0.5","radiation_0.99","radius_cut"):
                events = record["events"][key]
                require(len(events) == len(other[key]), f"{name}/{label}: event count at {key}")
                for a,b in zip(events,other[key]):
                    close(a["t"],b["t"],f"{name}/{label}/{key}/event time",absolute=1.2e-5,relative=2e-8)
                    close(a["a"],b["a"],f"{name}/{label}/{key}/event radius",absolute=3e-8,relative=2e-6)
                    close(a["rad_share"],b["rad_share"],f"{name}/{label}/{key}/material share",absolute=2e-7)


def verify_decay(decay, moving, calibrated):
    compact = moving["cases"]["0.8"]["tail"]
    native = calibrated["cases"]["center"]["pulse"]["end"]
    for name,ref,mass_key in (("finite",compact,"mass"), ("calibrated",native,"mu")):
        run = decay[name]
        for key, refkey in (("a","a"),("H","H"),("V","vacuum"),("r","radiation"),("mu",mass_key)):
            close(run["tail"][key],ref[refkey], name+" postpulse initial "+key)
        slow, mid, fast = [run["cases"][k] for k in ("slow","intermediate","fast")]
        long = slow["radiation_window"]
        require(long["guaranteed_efolds_from_start"] > long["measured_efolds"] > 0,
                name+" predicted radiation interval")
        require(long["minimum_local_radiation_share"] > 0.9 and
                long["minimum_H_squared_over_linear_radiation"] >= 0.99 and
                long["maximum_H_squared_over_linear_radiation"] < 1.1,
                name+" material and Friedmann dominance")
        require(slow["events"]["bounce"] and slow["events"]["radiation_0.99"][0]["H"]>0,
                name+" expanding ordinary radiation")
        require(mid["events"]["bounce"] and mid["events"]["maximum"] and
                not fast["events"]["bounce"] and fast["events"]["radius_cut"],
                name+" medium- and fast-decay controls")


def rebuild(study, out, section, program="check.py", filename="results.json", extra=()):
    dest = out/section/filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run([sys.executable, "-I", "-B", study/section/program, "--output", dest, *extra],
                   cwd=study.parent.parent, env=env, check=True)
    data=read(dest)
    compare(data, read(HERE/section/filename), section+"/"+filename)
    print("Verified "+section+"/"+filename, flush=True)
    return data


def main(out, temp):
    study=stage(temp)
    records = {}
    for section in SECTIONS:
        args=()
        if section in {"calibrated","original_cross","continuous"}:
            args=("--research",study.parent)
        elif section == "decay_cross":
            args=("--independent",out/"independent/results.json","--calibrated",out/"calibrated/results.json",
                  "--continuous",out/"continuous/results.json")
        elif section == "scalar":
            args=("--moving",out/"moving/results.json","--calibrated",out/"calibrated/results.json")
        elif section == "independent":
            args=("--primary",out/"moving/results.json")
        records[section]=rebuild(study,out,section,extra=args)
    decay=rebuild(study,out,"window","decay.py","decay-results.json",
            ("--moving",out/"moving/results.json","--calibrated",out/"calibrated/results.json"))
    verify_continuous(records["continuous"])
    verify_decay_agreement(decay, records["decay_cross"])
    verify_decay(decay, records["moving"], records["calibrated"])
    verify_scalar(records["scalar"], records["moving"], records["calibrated"])
    verify_rest(records["rest"])
    verify_fast(records["moving"], records["independent"], records["window"])
    verify_calibrated(records["calibrated"], records["original_cross"], study.parent)
    print("Historical inputs, fresh results and physical cross-checks passed.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="New or empty directory for regenerated records")
    args = parser.parse_args()
    with TemporaryDirectory() as temporary:
        tmp = Path(temporary)
        out = args.output_dir.resolve() if args.output_dir else tmp/"products"
        out.mkdir(parents=True, exist_ok=True)
        if any(out.iterdir()):
            parser.error("--output-dir must be empty")
        main(out,tmp)
