"""Rebuild the pulse-driven scalar results from the authenticated source in an empty tree."""
import argparse
from hashlib import sha256
import json
from math import exp, isclose, isfinite, log, sqrt
import os
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
DEEP = "HDBLAST_DEEP_EMITTER_TRANSPORT_20261210"
MOTION = "HDBLAST_SOURCE_MOTION_TURNAROUND_20261210"
HOLDOUT = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
HANDOFF = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
CORE = "HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json"
SOURCES = {
    f"{DEEP}/finite/check.py", f"{DEEP}/native/check.py", HOLDOUT, HANDOFF, CORE,
    f"{MOTION}/scalar/results.json", f"{MOTION}/continuous/results.json",
}
SECTIONS = ("field", "independent", "bounds", "late", "scan", "spectrum")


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
        diagnostic = path.endswith(("residual", "refinement", "error", "constraint"))
        close(actual, reference, path, absolute=2e-9 if diagnostic else 2e-12)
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


def verify_history(research):
    scalar = read(research/MOTION/"scalar/results.json")["calibrated"]
    tail = read(research/MOTION/"continuous/results.json")["calibrated"]["tail"]
    source_energy = read(research/HANDOFF)["retained_energy_unit"]
    source_end = source_energy - 0.5*tail["combined_emitted"]
    r, v = tail["donor_r"], tail["donor_v"]
    mu = 4*source_end*(sqrt(1 + r*r + v*v) - source_end/r**2)
    close(mu, tail["mu"], "Stored donor junction")
    close(mu, scalar["tail"]["mu"], "Common mass of the two stored endpoints")
    close(sqrt(scalar["target_potential_fraction"])/scalar["loading_span"],
          scalar["required_omega"], "Quadratic loading threshold")
    require(scalar["required_omega"] > scalar["sufficient_coast_omega_threshold"],
            "The historical fixed-frequency exclusion no longer applies")
    return tail


def verify_state(row, mass, params):
    a, h = row["a"], row["H"]
    phi, u, b, r = (row[key] for key in ("phi", "u", "B", "r"))
    height, width = params["height"], params["width"]
    if phi <= width:
        x = phi/width
        potential = height*x*x*(3-2*x)
    else:
        minimum = width + params["shoulder"]/2 + sqrt(2*height/params["m2"])
        require(phi >= width+params["shoulder"]-1e-12, "Unexpected point in the shoulder")
        potential = params["m2"]*(minimum-phi)**2/2
    close(row["V"], potential, "Piecewise scalar energy", absolute=1e-12)
    e = potential + u*u/2 + b + r
    close(row["e"], e, "Local material energy", absolute=1e-12)
    close(row["potential_share"], potential/e, "Potential share")
    close(row["radiation_share"], r/e, "Radiation share")
    require(min(b,r) >= -1e-12 and e > 0 and 1+a*a-mass/a**2>0, "Material or exterior sign failed")
    error = h*h+a**-2-mass/a**4-e*(2+e)
    require(abs(error)<2e-7*(h*h+a**-2), "Friedmann relation failed")


def particle_energy(state, params):
    # After the shoulder the logarithmic mass change saturates at κ(d+s/2).
    cutoff = params["width"] + params["shoulder"]/2
    mass = exp(-params["coupling"] * min(state["phi"], cutoff))
    momentum = 4.7*params["momentum"]/state["a"]
    return sqrt(mass*mass + momentum*momentum)


def verify_transfer(tail, row, params):
    # The comoving particle count B a³ / E_particle decays only through λ after the pulse.
    expected = tail["B"]*(tail["a"]/row["a"])**3 * exp(-params["decay"]*row["t"])
    expected *= particle_energy(row,params)/particle_energy(tail,params)
    close(row["B"], expected, "Particle dilution, decay and varying mass", absolute=1e-12)
    require(row["a"]**4*row["r"] >= tail["a"]**4*tail["r"], "Lost comoving radiation")


def verify_deceleration(row):
    end = row["acceleration_end"]
    verify_state(end, row["pulse"]["mu"], row["parameters"])
    require(row["bounce"]["t"] < end["t"] < row["radiation_equality"]["t"] and end["H"] > 0,
            "End of acceleration out of order")
    v = 4.7*row["parameters"]["momentum"]/end["a"]/particle_energy(end,row["parameters"])
    cost = 3*end["u"]**2 + (3+v*v)*end["B"] + 4*end["r"]
    hdot = end["a"]**-2-2*row["pulse"]["mu"]/end["a"]**4-(1+end["e"])*cost
    close(-hdot, end["H"]**2, "End of acceleration", absolute=1e-14)
    close(row["log_growth_to_deceleration"], log(end["a"]/row["bounce"]["a"]),
          "Expansion between turnaround and acceleration endpoint")


def verify_era(row, late):
    end = row["late"]
    mu = row["pulse"]["mu"]
    a, r, energy = end["a"], end["r"], end["e"]
    c = r*a**4
    hmax = sqrt(energy*(2+energy) + mu/a**4)
    scalar = end["V"] + end["u"]**2/2
    close(late["scalar"], scalar, "Late scalar density", absolute=1e-21)
    close(late["upper_H"], hmax, "Late expansion bound")
    require(0 < scalar <= late["scalar_upper"] < late["gate_height"] and
            late["uniform_rate"] > 4*hmax and row["parameters"]["decay"] > hmax and
            late["least_determinant"] > 0, "Scalar dissipation certificate")
    require(0 < late["buffer_upper"] <= 1e-300 and late["log_buffer"] < log(late["buffer_upper"]),
            "Cold matter underflow bound")
    extra = (late["scalar_upper"] + late["buffer_upper"])/r
    correction = extra + energy*(1+extra)/2 + mu/(2*c)
    close(late["upper_H2_over_2r"], 1+correction, "Nonradiation correction")
    close(late["additional_efolds"], log(a*sqrt(.02*r)), "Radiation window size")
    close(late["minimum_later_maximum"], sqrt(2*c+mu), "Lower turning radius")
    require(late["maximum_later_maximum"] >= late["minimum_later_maximum"] >
            a*late["expansion_factor"] > a and late["lower_radiation_share"] > .99 and
            late["lower_H2_over_2r"] >= .99 and late["upper_H2_over_2r"] < 1.01,
            "Late radiation interval")


def verify_cases(primary, independent, bounds, late, history):
    cases = primary["cases"]
    require(set(cases) == set(independent) == set(late) == {"center", "half_positive"},
            "Missing initial oscillator preparation")
    for actual, stored in (("source_radius","donor_r"),("source_speed","donor_v"),("mu","mu")):
        close(cases["center"]["pulse"][actual], history[stored], "Archived launch "+actual)
    bound = bounds["cubic"]
    for name, row in cases.items():
        params, pulse, other = row["parameters"], row["pulse"], independent[name]
        mu = pulse["mu"]
        for key in ("width","height","coupling"):
            close(params[key], bound[key], "Barrier parameter "+key)
        dt = pulse["tail"]-pulse["first_light"]
        require(mu > bound["assumed_mass_floor"] and row["bounce"]["e"] <= bound["density_cap"] and
                0 < dt < bound["crossing_time_floor"] < bound["nonnegative_path_time_floor"]
                < dt+row["crest"]["t"], "Transit bounds failed")
        require(pulse["min_gap"] > 0 and pulse["mass_residual"] < 2e-8 and
                0 < pulse["max_phi_during_pulse"] < params["width"], "Pulse admission")
        close(other["front_time"], pulse["first_light"], "First light")
        close(other["tail"]["received"], pulse["deposited"], "Deposited energy")
        stages = (("tail","tail"), ("crest","crest"), ("exit","gate"), ("bounce","bounce"),
                  ("radiation_equality","equality"), ("late","end"))
        previous_time = -1.
        for key, independent_key in stages:
            event, cross = row[key], other[independent_key]
            require(event["t"] > previous_time, "Physical events out of order")
            previous_time = event["t"]
            verify_state(event, mu, params)
            if key != "tail":
                verify_transfer(row["tail"], event, params)
            for field, target in (("t","elapsed"), ("a","a"), ("phi","phi"), ("u","velocity"),
                                  ("H","H"), ("B","B"), ("r","r"), ("V","V"), ("e","density")):
                close(event[field], cross[target], f"{name}/{key}/{field}", absolute=2e-10, relative=2e-7)
        bounce = row["bounce"]
        pressure_cost = 3*(bounce["u"]**2+bounce["B"]) + 4*bounce["r"]
        hdot = bounce["a"]**-2 - 2*mu/bounce["a"]**4 - (1+bounce["e"])*pressure_cost
        require(row["tail"]["H"] < 0 and abs(bounce["H"]) < 1e-10 and hdot > 0 and
                row["late"]["H"] > 0, "First turnaround sign")
        close(row["radiation_equality"]["radiation_share"], .5, "Radiation equality")
        verify_deceleration(row)
        verify_era(row, late[name])

    outcomes = {row["status"] for row in primary["height_scan"].values()}
    require(outcomes == {"contracting_at_cut","expanding_at_25","first_ascent_failed"},
            "Barrier-height controls changed")


def verify_scan(scan):
    tests = {(item["case"], item["value"]) for item in scan["joint"]}
    require(tests == {(name,f) for name in ("center","half_positive") for f in (.004,.008)},
            "Missing simultaneous momentum and bypass control")
    for row in scan["joint"]:
        params = row["parameters"]
        require(params["momentum"] == params["direct"] == row["value"], "Control parameters changed")
        verify_transfer(row["tail"], row["exit"], params)
        if row["value"] == .004:
            require(row["late"]["radiation_share"] > .99 and row["late"]["H"] > 0,
                    "Joint warm and direct control lost radiation domination")
            verify_transfer(row["tail"], row["bounce"], params)
            verify_deceleration(row)
        else:
            require(row["status"] == "first_ascent_failed" and row["exit"]["phi"] < params["width"],
                    "Joint warm and direct control now crosses the crest")

    for name in ("coupling", "damping", "momentum", "direct", "width"):
        for trial in scan[name]:
            require(abs(trial["exit_constraint"]) < 1e-9 and 0 <= trial["speed_squared"] < 1,
                    f"{name}: invalid exterior or momentum control")
            if trial["status"] in ("early_maximum", "expanding_at_25"):
                require(trial["bounce_time"] > trial["exit_time"] and trial["bounce_radius"] > 0,
                        f"{name}: missing turnaround")
            else:
                require(trial["bounce_time"] is None and trial["bounce_radius"] is None,
                        f"{name}: unexpected turnaround")
    for name in ("momentum", "direct"):
        labels = {item["value"]:item["status"] for item in scan[name]}
        require(labels[.01] == "expanding_at_25" and labels[.015] == "first_ascent_failed",
                f"{name}: near-threshold controls changed")
    require(any(row["status"] == "early_maximum" for row in scan["damping"]),
            "Short-lived turnaround control missing")


def verify_spectrum(spectrum, center):
    cases = spectrum["cases"]
    require(set(cases) == {"0.0", "0.001", "0.005", "0.008", "0.01"}, "Missing momentum-width control")
    cold = cases["0.0"]
    close(cold["bounce_delay"], center["bounce"]["t"], "Zero-width turnaround time")
    close(cold["bounce_radius"], center["bounce"]["a"], "Zero-width turnaround radius")
    require(cases["0.008"]["status"] == "expanding_at_25" and
            cases["0.01"]["status"] == "first_ascent_failed", "Momentum-width crossover")
    for key, group in spectrum["resolution"].items():
        orders = group["orders"]
        require([trial["quadrature_nodes"] for trial in orders] == [8, 16, 32, 64],
                "Incomplete momentum quadrature ladder")
        require(orders[-1]["status"] == cases[key]["status"] and
                group["absolute_deviations"][-1] < 1e-7 and group["step_refinement"] < 1e-7,
                "Resolved momentum distribution disagrees with the analytic limit")


def rebuild(study, out, section, *arguments):
    result = out/section/"results.json"
    result.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    run([sys.executable, "-I", "-B", study/section/"check.py", "--output", result, *arguments],
        cwd=study.parent.parent, env=env, check=True)
    data = read(result)
    compare(data, read(HERE/section/"results.json"), section+"/results.json")
    print("Verified "+section+"/results.json", flush=True)
    return data


def main(out, root):
    study = stage(root)
    history = verify_history(study.parent)
    primary = rebuild(study, out, "field", "--research", study.parent)
    independent = rebuild(study, out, "independent", "--research", study.parent)
    bounds = rebuild(study, out, "bounds", "--research", study.parent)
    late = rebuild(study, out, "late", "--primary", out/"field/results.json")
    verify_cases(primary, independent, bounds, late, history)
    verify_scan(rebuild(study, out, "scan", "--research", study.parent))
    spectrum = rebuild(study, out, "spectrum", "--research", study.parent)
    verify_spectrum(spectrum, primary["cases"]["center"])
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
