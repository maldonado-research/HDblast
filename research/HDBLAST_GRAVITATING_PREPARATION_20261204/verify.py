"""Replay a closed shell with gravitating source oscillators and check its calibrated launches."""

import argparse
import hashlib
import json
import math
import os
import runpy
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

from scipy.integrate import quad


HERE = Path(__file__).resolve().parent
DONORS = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
RECTIFIER = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/rectifier-results.json"
HANDOFF = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
GEOMETRY = "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/transition/model.py"
SOURCES = ("core/moving.py", "independent/check.py", "constraints/check.py",
           "port/check.py", "port_audit/check.py", "inverse/check.py")
PARENTS = {DONORS, RECTIFIER, HANDOFF, GEOMETRY}


def read(path):
    return json.loads(path.read_bytes())


def close(a, b, name, relative=4e-12, absolute=0.):
    if not math.isfinite(a) or not math.isclose(a, b, rel_tol=relative, abs_tol=absolute):
        raise ValueError(f"{name}: observed {a}, expected {b}")


def stage(research):
    inputs = {}
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        digest, name = line.split()
        if name not in PARENTS or name in inputs:
            raise ValueError(f"Unexpected or repeated parent input {name}")
        data = (HERE.parent / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Changed parent input {name}")
        dest = research / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        inputs[name] = dest
    if inputs.keys() != PARENTS:
        raise ValueError("Missing parent input in manifest")
    study = research / HERE.name
    for name in SOURCES:
        dest = study / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(HERE / name, dest)
    return study, inputs


def verify_calibration(inputs):
    holdout = read(inputs[DONORS])["rows"]
    original = {r["case"]: r for r in holdout if r["grid"] == "oct_mesh" and r["status"] == "upper_radius_limit"}
    rectifier, handoff = read(inputs[RECTIFIER]), read(inputs[HANDOFF])
    cases = {"center", "half_positive"}
    if (original.keys() != cases or rectifier["preparation_angles"].keys() != cases
            or handoff["continuations"].keys() != cases):
        raise ValueError("Expected the two accepted eightfold parent preparations")
    for case, row in original.items():
        theta, U0 = row["angle_radians"], row["U0"]
        close(rectifier["preparation_angles"][case], theta, "donor angle")
        close(rectifier["initial_energy_per_copy"], U0, "donor energy")
        close(row["U1"], U0*math.cos(theta)**2, "first donor budget")
        close(row["U2"], U0*math.sin(theta)**2, "second donor budget")
        fixed = rectifier["results"]["smooth_even"][case]
        prepared = handoff["continuations"][case]
        close(prepared["native_source_radius"], row["source_r0"], "tube launch radius")
        close(prepared["slow_energy"], fixed["sixth_zero"]["slow_energy"], "static reference slow energy")
        close(handoff["retained_energy_unit"], U0, "native quadrature unit")
        close(rectifier["omega_high2"], 4*rectifier["omega_high1"], "donor frequency ratio")
        close(rectifier["coupling_g"], rectifier["coupling_over_Omega_omega"] *
              rectifier["omega_high1"]*rectifier["omega_slow"], "normalized coupling")
    return rectifier, handoff


def verify_core(result, parent, handoff):
    labels = {"static"}
    for copies in (1, 2):
        labels.add(f"k{copies}_mu0_turning")
        for mass in (0, 4):
            labels.update(f"k{copies}_mu{mass}_{sign}" for sign in ("expanding", "contracting"))
    operators = {"smooth_even", "odd_linear", "smooth_even_lower_coupling"}
    expected = {f"{label}__{case}__{op}" for label in labels
                for case in parent["preparation_angles"] for op in operators}
    if result["cases"].keys() != expected:
        raise ValueError("Expected the registered geometries, two parent states and three couplings")
    unit = parent["initial_energy_per_copy"]
    close(result["charge_comparison"], parent["energy_comparison"], "receiver comparison energy")
    close(result["initial_energy_per_copy"], unit, "oscillator energy unit")
    for key in ("omega_high1", "omega_high2", "omega_slow"):
        close(result[key], parent[key], key)
    counts = {op: sum(row["open"]["slow_energy"] > result["charge_comparison"]
                      for row in result["cases"].values() if row["mu"] is not None and row["operator"] == op)
              for op in operators}
    if counts != result["moving_openings_above_comparison"]:
        raise ValueError("Source charge classifications disagree with the opening energies")
    g1, g2 = handoff["high_native_couplings"]
    for label, row in result["cases"].items():
        geometry, case, operator = label.split("__")
        if [row["geometry"], row["prep"], row["operator"]] != [geometry, case, operator]:
            raise ValueError(f"Case identity changed at {label}")
        before, after, opened = (row[k] for k in ("switch_before", "switch_after", "open"))
        initial, copies = row["initial"], row["kappa"]
        expected_copies = 2 if geometry.startswith("k2_") else 1
        if copies != expected_copies or row["mu"] != initial["mu"]:
            raise ValueError(f"Changed source multiplicity or mass at {label}")
        theta = parent["preparation_angles"][case]
        close(initial["high1_energy"], unit*math.cos(theta)**2, label + " high donor")
        close(initial["high2_energy"], unit*math.sin(theta)**2, label + " second donor")
        close(initial["slow_energy"], 0., label + " empty slow mode")
        times = [initial["t"], *row["node_times"], opened["t"]]
        if (len(times) != 8 or any(later <= earlier for earlier, later in zip(times, times[1:]))
                or before["t"] != after["t"] or before["t"] != times[-2]):
            raise ValueError(f"Invalid order of donor nodes or coasting interval in {label}")
        if before["quadratures"] != after["quadratures"]:
            raise ValueError(f"Disconnection reset the oscillator phase in {label}")
        close(before["oscillator_energy"], after["oscillator_energy"], "disconnecting work", absolute=1e-12)
        for instant in ("initial", "switch_before", "switch_after", "open"):
            point = row[instant]
            x, u = point["quadratures"][0]
            x2, u2 = point["quadratures"][1]
            y, v = point["quadratures"][2]
            energies = [unit*(x*x+u*u), unit*(x2*x2+u2*u2), unit*(y*y+v*v)]
            for key, energy in zip(("high1_energy", "high2_energy", "slow_energy"), energies):
                close(point[key], energy, f"{label} {instant} {key}")
            total = sum(energies) + point["interaction_energy"]
            close(total, point["oscillator_energy"], label + " oscillator split")
            a, H, e, p = (point[k] for k in ("a", "H", "wall_density", "wall_pressure"))
            close(copies * total / a**3, e, label + " wall density")
            close(e + p, point["wall_enthalpy"], label + " wall enthalpy")
            close(total-unit, point["full_pressure_work"], label + " geometric work", absolute=5e-8)
            close(sum(point["geometric_work_by_mode"]), point["full_pressure_work"],
                  label + " partition of pressure work", absolute=5e-8)
            if point["mu"] is not None:
                close(H*H+1/a**2-e*(e+2)-point["mu"]/a**4, 0., label + " Friedmann relation", absolute=5e-8)
                close(point["bulk_metric_f"], 1+a*a-point["mu"]/a**2, label + " exterior metric")
            close(point["slow_over_benchmark"], energies[2]/result["charge_comparison"], label + " charge ratio")
            close(point["scaled_donor_current"], g1*u+g2*u2, label + " emitted current", absolute=5e-13)
        close(opened["scaled_donor_current"], 0., label + " current at opening", absolute=2e-12)
        if geometry == "static":
            reference = parent["results"][operator][case]
            close(before["slow_energy"], reference["sixth_zero"]["slow_energy"], "fixed-radius energy",
                  relative=1e-7, absolute=1e-15)
            close(before["t"], reference["sixth_zero_proper_time"], "fixed-radius charging clock", relative=1e-8)
            if operator == "smooth_even":
                historical = handoff["continuations"][case]
                close(opened["slow_phase"], historical["slow_phase"], "fixed-radius measured phase", relative=1e-7)
                close(opened["t"], historical["proper_clock_since_preparation"], "fixed-radius opening", relative=1e-8)
        if min(row["sampled_limits"].values()) <= 0:
            raise ValueError(f"Sampled positive-energy or geometry condition failed in {label}")
        if row["branch"] == "turning":
            close(initial["H"], 0., label + " turning start")
            if opened["H"] >= 0:
                raise ValueError(f"Turning launch failed to contract in {label}")
        elif row["branch"] in ("expanding", "contracting"):
            if (initial["H"] > 0) != (row["branch"] == "expanding"):
                raise ValueError(f"Wrong Friedmann root in {label}")


def compare(actual, reference, path):
    name = "/".join(map(str, path))
    if type(actual) is not type(reference):
        raise ValueError("Changed type at " + name)
    if isinstance(reference, dict):
        if actual.keys() != reference.keys():
            raise ValueError("Changed record keys at " + name)
        for key in reference:
            compare(actual[key], reference[key], (*path, key))
    elif isinstance(reference, list):
        if len(actual) != len(reference):
            raise ValueError("Changed number of values at " + name)
        for i, (a, b) in enumerate(zip(actual, reference)):
            compare(a, b, (*path, i))
    elif isinstance(reference, float):
        if not math.isfinite(actual):
            raise ValueError("Nonfinite result at " + name)
        field = path[-1]
        if path[0] == "core" and ("checks" in path or "refinement_at_open" in path):
            ceiling = 2e-12 if field == "opening_current" else 5e-8
            if not 0 <= actual <= ceiling:
                raise ValueError("Conservation or refinement defect exceeded tolerance at " + name)
        elif path[0] == "independent" and ("checks" in path or "max_checks" in path):
            ceiling = 1e-7 if field == "total_work" else 2e-8
            if not 0 <= actual <= ceiling:
                raise ValueError("Independent conservation defect exceeded tolerance at " + name)
        elif path[0] == "independent" and "max_primary_differences" in path:
            close(actual, 0., name, absolute=3e-10 if field == "slow_energy" else 1e-7)
        elif field == "mu4_exact_max_error":
            close(actual, 0., name, absolute=1e-12)
        elif path[0] == "independent" and "opening" in path and field == "current":
            close(actual, 0., name, absolute=2e-12)
        elif path[0] == "independent" and "latch" in path and path[-2:] == ("high1_quadratures", 0):
            close(actual, 0., name, absolute=1e-12)
        elif path[0] == "port" and "max_residuals" in path:
            close(actual, 0., name, absolute=2e-8)
        elif path[0] == "port" and field in ("initial_current", "constraint"):
            close(actual, 0., name, absolute=2e-12)
        elif path[0] == "inverse" and (field in ("max_friedmann_residual", "max_integrated_H_budget_error")
                    or "terminal_residual" in path or "cross_check_against_forward_port" in path
                    or (field == "final_H" and "unchanged_primary_launch" not in path)):
            close(actual, 0., name, absolute=2e-8)
        elif path[0] == "inverse" and "neighborhood" in path:
            # Centered finite differences divide small residual changes by 2*step.
            close(actual, reference, name, relative=8e-6, absolute=3e-12)
        elif path[0] == "port_audit" and any(k in path for k in (
                "differences", "max_primary_differences", "max_budget_errors", "max_endpoint_discrepancy")):
            close(actual, 0., name, absolute=1e-7)
        elif path[0] == "port_audit" and field in ("fixed_radius_impulse_max_error", "outward_rate"):
            close(actual, 0., name, absolute=1e-12)
        elif path[0] == "port_audit" and "inverse_endpoint_checks" in path and field == "final_H":
            close(actual, 0., name, absolute=1e-8)
        elif (path[0] == "port_audit" and "end_quadratures" in path and
              list(path).index("end_quadratures") == len(path)-3 and path[-2] in (0, 1)):
            # The emitting donor amplitudes damp below the integrator's absolute scale.
            # The unchanged closed control has order-unity quadratures.
            close(actual, reference, name, relative=5e-8, absolute=3e-14)
        elif path[0] == "core" and field == "friedmann_residual":
            close(actual, 0., name, absolute=5e-8)
        elif path[0] == "core" and "open" in path and field == "scaled_donor_current":
            close(actual, 0., name, absolute=2e-12)
        elif (path[0] == "core" and ("switch_before" in path or "switch_after" in path)
                and (field == "interaction_energy" or path[-3:] == ("quadratures", 0, 0)
                     or path[-2:] == ("scaled_positions", 0))):
            close(actual, 0., name, absolute=1e-12)
        elif (path[0] == "independent" and "opening" in path and
              path[-2:] in (("high1_quadratures", 1), ("high2_quadratures", 1))):
            # Opposite donor momenta partially cancel at the current zero.
            close(actual, reference, name, relative=5e-8, absolute=5e-12)
        else:
            close(actual, reference, name, relative=5e-8)
    elif actual != reference:
        raise ValueError(f"{name} differs: {actual!r}, expected {reference!r}")


def verify_projections(core, independent, constraints):
    moving = {key: row for key, row in core["cases"].items() if row["mu"] is not None}
    projections = constraints["actual_opening_projections"]
    if moving.keys() != projections.keys() or moving.keys() != independent["cases"].keys():
        raise ValueError("Each moving opening needs a canonical replay and an impulse calculation")
    control = independent["tension_only_control"]
    tau = control["mu4_tension_only_duration"]
    close(control["mu4_terminal_a"], math.sqrt(4-tau*tau), "matter-free collapsing solution")
    close(control["max_matter_amplitude"], 0., "matter-free control")
    close(control["mu0_tension_only_H_squared_at_2"], -.25, "empty massless shell at radius two")
    for name, case in moving.items():
        actual, projection = case["open"], projections[name]
        check = independent["cases"][name]
        close(check["latch_time"]+check["coast_duration"], check["opening_time"], "independent clock")
        close(actual["t"], check["opening_time"], "canonical first-current-zero time", absolute=1e-8)
        for key, field in (("a", "a"), ("H", "H"), ("wall_pressure", "pressure"),
                           ("oscillator_energy", "per_copy_energy"), ("slow_energy", "slow_energy")):
            close(actual[key], check["opening"][field], "independent " + key, absolute=3e-10)
        a, h, mu = actual["a"], actual["H"], actual["mu"]
        d, s = projection["removed_density"], projection["retained_density"]
        high = actual["high1_energy"] + actual["high2_energy"]
        close(high*case["kappa"]/a**3, d, "projected donor density")
        close(actual["slow_energy"]*case["kappa"]/a**3, s, "retained slow-mode density")
        close(projection["outgoing_null_post_H"], h-d, "Hubble jump")
        mu_after = a**4 * ((h-d)**2 + 1/a**2 - s*(2+s))
        close(projection["outgoing_null_post_mu"], mu_after, "outgoing-null post mass", absolute=1e-8)
        close(projection["outgoing_null_delta_mu"] - projection["fixed_H_delta_mu"],
              a**4*d*(d-2*h), "distinguishing the two impulse projections", absolute=1e-8)
        close(projection["mu_before"], mu, "opening bulk mass")


def verify_separate_emitter(constraints, handoff):
    row = constraints["separate_emitter"]
    radius, wall, mass = row["radius"], row["wall_radius"], row["gap_mass"]
    energy = handoff["retained_energy_unit"]
    close(energy, row["energy_per_tube"], "separate tube source energy")
    for record in handoff["continuations"].values():
        close(radius, record["native_source_radius"], "actual distinct tube radius")

    # Unsquared ordinary-orientation Israel junction for a single emitting tube.
    def stored(r, inner_mass, outer_mass, speed=0.):
        base = 1 + r*r + speed*speed
        return .5*r*r*(math.sqrt(base-inner_mass/r**2)-math.sqrt(base-outer_mass/r**2))

    cap = stored(radius, 0., mass)
    close(cap, row["native_cap"], "empty-interior capacity")
    close(cap/energy, row["maximum_gamma"], "maximum stored fraction")
    close(stored(radius, row["required_inner_mass_full_energy"], mass), energy,
          "full loading with the native gap mass")
    close(stored(radius, 0., row["minimum_gap_mass_full_energy"]), energy,
          "minimum gap mass with a nonnegative interior")
    close(wall**4 * (row["required_bare_wall_abs_H"]**2 + 1/wall**2),
          row["minimum_gap_mass_full_energy"], "adjusted bare-wall expansion rate")
    for case, m in row["donor_only_required_inner_mass"].items():
        close(stored(radius, m, mass), handoff["continuations"][case]["high_energy_total"],
              "parent high-frequency source energy")
    for sample in row["speed_examples"].values():
        speed, load = sample["maximum_abs_proper_radial_speed"], sample["gamma"]*energy
        if speed is None:
            if load <= cap:
                raise ValueError("A real rest junction was rejected by the speed test")
        else:
            close(stored(radius, 0., mass, speed), load, "limiting radial speed")

    boundary, horizon = row["maximum_untrapped_radius_full_energy"], row["horizon_radius"]
    if not horizon < boundary < radius < wall:
        raise ValueError("Distinct emitter outside the permitted radial ordering")
    close(horizon**2*(1+horizon**2), mass, "static gap horizon")
    close(stored(boundary, 0., mass), energy, "largest untrapped full-energy radius")
    def proper_distance(r):
        return quad(lambda x: 1/math.sqrt(1+x*x-mass/x**2), r, wall,
                    epsabs=1e-13, epsrel=1e-13)[0]
    close(proper_distance(radius), row["proper_depth_to_native_emitter"], "native proper depth")
    close(proper_distance(boundary), row["proper_depth_to_maximum_radius"], "required proper depth")
    close(proper_distance(boundary)/proper_distance(radius), row["minimum_depth_ratio"],
          "proper-depth ratio")


def verify_port(core, port, geometry_input):
    emitting = {k: v for k, v in core["cases"].items()
                if v["mu"] is not None and v["operator"] == "smooth_even"}
    if port["cases"].keys() != emitting.keys():
        raise ValueError("An expected measured opening is missing from the radiating test")
    geometry = runpy.run_path(str(geometry_input))
    close(geometry["Parameters"]().frequency, core["omega_slow"], "archived receiver frequency")
    for label, out in port["cases"].items():
        source = emitting[label]
        start, end = source["open"], out["final"]
        copies = source["kappa"]
        close(out["initial_slow_energy"], start["slow_energy"], "carried slow-channel energy")
        close(out["initial_high_energy"], start["high_bare_energy"], "carried donor energy")
        close(end["H"] - start["H"], out["smooth_H_change"]-out["recoil"],
              "integrated rate of expansion", absolute=2e-8)
        close(copies*(end["high_energy"]-start["high_bare_energy"])+out["emitted_comoving"],
              out["high_geometric_work"], "donor emission minus geometric work", absolute=2e-8)
        close(copies*(end["slow_energy"]-start["slow_energy"]), out["slow_geometric_work"],
              "shielded slow channel", absolute=2e-8)
        if (not out["enabled"] or out["recoil"] <= 0 or out["emitted_comoving"] <= 0
                or end["mu"] <= start["mu"] or out["min_z"] <= 0):
            raise ValueError(f"Outgoing port lost its physical direction in {label}")
        # Apply the archived mass equation to one outward null ray. Its flux F
        # counts both faces: the archived current is -F/2 and pressure is F/2.
        a, h, mu, e = (start[k] for k in ("a", "H", "mu", "wall_density"))
        flux, u = .1, mu/a**4
        fields = (a, 0., 0., 1., 0., 0., 0., 0., e, start["wall_pressure"],
                  h, 0., math.sqrt(flux/2), -flux/2, flux/2, 0.)
        snapshot = SimpleNamespace(background=lambda t, y: fields,
                                   p=geometry["Parameters"](), axion=0.)
        udot = geometry["Wall"].rhs(snapshot, 0., [0., 0., 0., 0., 0., 0., u])[6]
        close((udot+4*h*u)*a**4, 2*a**4*(1+e-h)*flux, "archived null flux law")
    closed = port["controls"]["closed"]
    if closed["enabled"] or closed["emitted_comoving"] != 0. or closed["recoil"] != 0.:
        raise ValueError("The disconnected control emitted radiation or recoiled")
    pulse = port["impulse_limit"]
    close(pulse["target_H"], pulse["H0"]-pulse["loss"], "target recoil")
    close(pulse["target_mu"], pulse["mu0"]+2*pulse["a0"]**4 *
          (1+pulse["e0"]-pulse["H0"])*pulse["loss"], "target impulse mass")
    for larger, smaller in zip(pulse["rows"], pulse["rows"][1:]):
        for key in ("mu_error", "H_error"):
            if not .45 < smaller[key]/larger[key] < .55:
                raise ValueError("Prescribed pulse does not approach the analytic impulse limit")


def verify_inverse(core, inverse, audit):
    target_a, target_h = inverse["target_radius"], inverse["target_H"]
    close(target_a, 2., "target shell radius")
    close(target_h, 0., "target expansion rate")
    names = {f"k{k}_{p}" for k in (1, 2) for p in ("center", "half_positive")}
    if inverse["runs"].keys() != names or audit["inverse_endpoint_checks"].keys() != names:
        raise ValueError("Missing a source-preparation inverse shot")
    for name, row in inverse["runs"].items():
        k = int(name[1])
        e = k*core["initial_energy_per_copy"]/row["initial_radius"]**3
        mass = row["initial_radius"]**4 * (row["initial_H"]**2+1/row["initial_radius"]**2-e*(2+e))
        close(row["initial_mu"], mass, name + " inferred parent mass")
        other = audit["inverse_endpoint_checks"][name]
        if (row["physical_launch"] != (mass >= 0) or other["physical_initial_mass"] != (mass >= 0)
                or row["final_Hdot"] >= 0 or other["final_Hdot"] >= 0):
            raise ValueError("Incorrect source mass or turning classification: " + name)
        for label, shot in [("nominal", row)] + [
                (key, v["local_root_for_new_terminal_time"]) for key, v in row["period_sensitivity"].items()]:
            close(shot["final_H"], target_h, label + " tuned turning rate", absolute=1e-8)
            close(shot["final_radius"], target_a, label + " tuned turning radius", absolute=1e-8)
            if shot["final_mu"] >= inverse["maximum_parent_mass_if_empty_at_target"]:
                raise ValueError("A positive remnant reached the empty-shell target bulk mass")
        close(other["final_a"], target_a, "independent target radius", absolute=1e-8)
        close(other["final_H"], target_h, "independent target expansion", absolute=1e-8)
        close(other["final_mu"], row["final_mu"], "independent bulk mass", absolute=5e-8)
        neighbor = row["neighborhood"]
        jac = neighbor["matrix"]
        for col, key in enumerate(neighbor["columns"]):
            delta = neighbor["neighbors"][key]
            for i in range(2):
                deriv = (delta["plus_residual"][i]-delta["minus_residual"][i])/(2*delta["step"])
                close(deriv, jac[i][col], "neighbor derivative")
        close(jac[0][0]*jac[1][1]-jac[0][1]*jac[1][0], neighbor["determinant"],
              "two-dimensional shooting determinant")


def run(output, workspace):
    research = workspace / "research"
    study, inputs = stage(research)
    calibration, handoff = verify_calibration(inputs)
    settings = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def produce(script, *args):
        section = Path(script).parent
        record = output / section / "results.json"
        record.parent.mkdir(parents=True, exist_ok=True)
        print("Rebuilding " + script, flush=True)
        subprocess.run([sys.executable, "-I", "-B", study/script, *args, "--output", record],
                       cwd=workspace, env=settings, check=True)
        fresh = read(record)
        compare(fresh, read(HERE/section/"results.json"), (str(section),))
        return fresh

    primary_file = output / "core/results.json"
    core = produce("core/moving.py", "--input", inputs[RECTIFIER])
    verify_core(core, calibration, handoff)
    independent = produce("independent/check.py", "--primary", primary_file)
    constraints = produce("constraints/check.py", "--research", research, "--moving", primary_file)
    verify_projections(core, independent, constraints)
    verify_separate_emitter(constraints, handoff)
    port = produce("port/check.py", "--research", research, "--moving", primary_file)
    verify_port(core, port, inputs[GEOMETRY])
    inverse = produce("inverse/check.py", "--input", inputs[RECTIFIER])
    audit = produce("port_audit/check.py", "--opening", output/"independent/results.json",
                    "--primary", output/"port/results.json", "--inverse", output/"inverse/results.json")
    if port["cases"].keys() != audit["cases"].keys():
        raise ValueError("Each of the twenty donor openings must have an independent null-coordinate replay")
    for key, primary in port["cases"].items():
        alternate = audit["cases"][key]
        close(alternate["end_mu"]-alternate["initial_mu"], alternate["mass_gain_from_flux"],
              "independent integrated outward mass flux", absolute=1e-7)
        close(primary["final"]["H"], alternate["end_H"], "independent recoil", absolute=1e-7)
        crossings = [event["time"] for event in alternate["f_zeroes"]]
        if len(crossings) != len(primary["f_zero_proper_times"]):
            raise ValueError("The two formulations disagree on the number of marginal crossings")
        for a, b in zip(crossings, primary["f_zero_proper_times"]):
            close(a, b, "independent marginal event time", absolute=1e-7)
    verify_inverse(core, inverse, audit)
    print("All six sections and their independent physical checks passed.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="Retain all six result files in an empty directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        workspace = Path(temp)
        output = args.output_dir.resolve() if args.output_dir else workspace/"results"
        output.mkdir(parents=True, exist_ok=True)
        if any(output.iterdir()):
            parser.error("--output-dir must be empty")
        run(output, workspace)
