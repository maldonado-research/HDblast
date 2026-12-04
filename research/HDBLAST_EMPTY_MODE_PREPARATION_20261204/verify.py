"""Rebuild the phase-preserving source, native shell and independent late receiver."""

import argparse
import hashlib
import json
import math
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent
DONORS = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
BUDGET = "HDBLAST_DYNAMIC_RESERVOIR_20261204/supply/allocated.json"
FREQUENCIES = "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/check.py"
SCRIPTS = ("linear_bound.py", "rectifier.py", "symplectic_check.py", "handoff.py",
           "joint.py", "late_check.py", "closed_certificate.py")
PRODUCTS = ("linear-results", "rectifier-results", "handoff-results", "joint-results",
            "late-check-results", "certificate-results")


def read(path):
    return json.loads(path.read_bytes())


def stage_inputs(staged):
    seen = set()
    for line in (HERE / "native-inputs.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        relative = Path(name)
        if (re.fullmatch(r"[0-9a-f]{64}", digest) is None or
                re.fullmatch(r"HDBLAST_[A-Z_]+_[0-9]{8}(?:/[a-zA-Z0-9._-]+)+", name) is None or
                name != relative.as_posix() or ".." in relative.parts or relative in seen):
            raise ValueError(f"Invalid or duplicated parent input {name}")
        seen.add(relative)
        data = (HERE.parent / relative).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Changed parent input {name}")
        out = staged / relative
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(data)
    if len(seen) != 15 or not {Path(DONORS), Path(BUDGET), Path(FREQUENCIES)} <= seen:
        raise ValueError("Expected fifteen distinct native inputs including launches, budgets and frequencies")
    study = staged / HERE.name
    study.mkdir()
    for name in SCRIPTS:
        shutil.copyfile(HERE / name, study / name)
    return study


def close(actual, expected, where, rtol=2e-12, atol=0.):
    if not math.isclose(actual, expected, rel_tol=rtol, abs_tol=atol):
        raise ValueError(f"{where}: computed {actual}, expected {expected}")


def compare(actual, reference, parts):
    path = "/".join(map(str, parts))
    key = parts[-1]
    if type(reference) is not type(actual):
        raise ValueError(f"Changed type at {path}")
    if isinstance(reference, dict):
        if reference.keys() != actual.keys():
            raise ValueError(f"Changed fields at {path}")
        for name in reference:
            compare(actual[name], reference[name], (*parts, name))
    elif isinstance(reference, list):
        if len(reference) != len(actual):
            raise ValueError(f"Changed record count at {path}")
        for i, (new, old) in enumerate(zip(actual, reference)):
            compare(new, old, (*parts, i))
    elif key == "native_steps":
        if actual <= 0:
            raise ValueError(f"Empty native trajectory at {path}")
    elif isinstance(reference, float):
        if not math.isfinite(actual):
            raise ValueError(f"Nonfinite value at {path}")
        # These defects are themselves calculated by subtracting two solutions.
        # Test the scientific acceptance criteria on every run.
        at_node = ("sixth_zero" in parts or
                   parts[2:5] == ("smooth_even", "center", "fixed_center_switch_clock"))
        if parts[0] == "rectifier-results" and "checks" in parts:
            bound = 3e-10
        elif at_node and key in ("interaction_energy", "work_to_disconnect"):
            bound = 1e-13
        elif at_node and key == "high1_displacement_quadrature":
            bound = 1e-12
        elif "native_checks" in parts or key == "pooled_signed_residual":
            bound = 1e-7
        elif key in ("slow_ledger_error", "max_constraint_error", "max_wall_energy_error",
                     "max_source_relative_error"):
            bound = 2e-8 if key == "slow_ledger_error" else 4e-8
        elif "comparison_errors" in parts:
            bound = 1e-6
        elif key in ("relative_kinetic_ledger_residual", "relative_radiation_ledger_residual"):
            bound = 2e-7
        elif key == "launch_allocation_residual":
            bound = 2e-12
        elif key == "initial_native_incoming" or parts[-2:] == ("native_launch", "I"):
            bound = 2e-13
        else:
            bound = None
        if bound is not None:
            if abs(actual) > bound:
                raise ValueError(f"{path} exceeds its physical tolerance {bound}")
        elif parts[0] in ("linear-results", "rectifier-results"):
            close(actual, reference, path, 5e-8)
        elif key in ("clock_expansion_work_absolute", "clock_expansion_work_signed"):
            # Adaptive quadrature of a short density-switch work term.
            close(actual, reference, path, 5e-6)
        else:
            close(actual, reference, path, 5e-7)
    elif actual != reference:
        raise ValueError(f"{path}: computed {actual}, expected {reference}")


def verify_donors(research, linear, nonlinear):
    holdout = read(research / DONORS)["rows"]
    allocated = read(research / BUDGET)["rows"]
    frequency_source = (research / FREQUENCIES).read_text()
    if [nonlinear["omega_high1"], nonlinear["omega_high2"]] != linear["source_frequencies_proper"]:
        raise ValueError("Nonlinear comparison used different donor frequencies")
    if nonlinear["energy_comparison"] != linear["target_per_copy"] or nonlinear["omega_slow"] != linear["slow_frequency"]:
        raise ValueError("Receiver and budget must match in both calculations")
    for value in linear["source_frequencies_proper"]:
        if repr(value) not in frequency_source:
            raise ValueError("Donor frequency differs from the five-dimensional launch")
    for case, record in linear["fixed_radius_single_clock"].items():
        (row,) = [r for r in holdout if r["grid"] == "oct_mesh" and r["case"] == case]
        if nonlinear["preparation_angles"][case] != row["angle_radians"]:
            raise ValueError(f"Changed nonlinear launch angle in {case}")
        for channel, energy in enumerate(record["donor_proper_energies"]):
            initial = nonlinear["results"]["smooth_even"][case]["initial_mode_energies"][channel]
            if not math.isclose(initial, energy, rel_tol=1e-12):
                raise ValueError(f"Compared different initial energies in {case}")
        if record["donor_proper_energies"] != [row["U1"], row["U2"]]:
            raise ValueError(f"Changed donor energy in {case}")
        if linear["target_per_copy"] != allocated["oct_mesh_" + case]["low_frequency_initial_per_copy"]:
            raise ValueError(f"Changed late-release reference energy in {case}")


def verify_chain(holdouts, nonlinear, handoff, joint, late):
    expected = {r["label"]: r for r in holdouts if r["status"] == "upper_radius_limit"}
    expected_pairs = {(grid, case) for grid in ("quad_mesh", "oct_mesh")
                      for case in ("center", "half_positive")}
    if ({(r["grid"], r["case"]) for r in expected.values()} != expected_pairs
            or joint["rows"].keys() != expected.keys() or late.keys() != expected.keys()):
        raise ValueError("Both actual parent preparations must run at both spatial resolutions")
    for label, parent in expected.items():
        row = joint["rows"][label]
        case = parent["case"]
        prep = handoff["continuations"][case]
        if prep != row["prepared"]:
            raise ValueError(f"Changed measured starting state in {label}")
        node = nonlinear["results"]["smooth_even"][case]
        close(prep["proper_clock_since_preparation"],
              node["sixth_zero_proper_time"] + prep["coast_proper_time"], "preparation clock")
        if not (prep["coast_proper_time"] > 0 and node["sixth_zero_proper_time"] > 0
                and abs(prep["incoming_at_immediate_node_opening"]) > 2e-13
                and abs(prep["incoming_when_slow_first_at_positive_rest"]) > 2e-13
                and 0 < prep["any_current_zero_absolute_slope_floor"]
                <= abs(prep["incoming_slope_wrt_source_proper_time"])):
            raise ValueError(f"Current-zero opening did not separate from alternate timings in {case}")
        for var in ("p1", "p2", "q1", "q2"):
            close(row["native_launch"][var], prep["native_" + var], "native " + var)
        close(row["native_launch"]["r"], prep["native_source_radius"], "native source radius")
        close(row["native_launch"]["I"], 0, "native opening current", atol=2e-13)
        radius = row["native_launch"]["r"]
        omega = (nonlinear["omega_high1"], nonlinear["omega_high2"])
        native_energy = 0.
        for j, frequency in enumerate(omega, 1):
            q, momentum = (row["native_launch"][key + str(j)] for key in ("q", "p"))
            native_energy += .5 * (radius * momentum**2 + frequency**2 * q**2 / radius)
        ledger = row["native_high_source_ledger"]
        close(native_energy, ledger["source_U0"], "native phase-space launch energy")
        geometry = row["native_geometry"]
        if (geometry["min_lapse"] <= 0 or geometry["min_wall_radius"] <= 0 or
                geometry["min_wall_radius"] > geometry["max_wall_radius"]):
            raise ValueError(f"Nonphysical native geometry in {label}")
        close(ledger["source_U0"] + prep["slow_energy"], parent["U0"], "launch energy", atol=2e-12)
        close(ledger["source_U0"], row["high_energy_native"], "native high-mode energy")
        close(ledger["end_source_energy"], row["end_high_energy"], "native final high-mode energy")
        residual = (2*(ledger["end_source_energy"]-ledger["source_U0"])
                    + ledger["tube_incident_proper_energy"]-ledger["tube_returned_proper_energy"]
                    + ledger["end_transmitted"]+ledger["end_load"]-ledger["end_expansion"])
        close(residual, 0, "native endpoint source energy", atol=1e-7)
        M = np.asarray(row["transfer"])
        W = np.asarray(row["signed_expansion_work_matrix"])
        if np.linalg.norm(M.T @ M - np.eye(2) - W) >= 2e-8:
            raise ValueError(f"Slow oscillator work failed in {label}")
        launch = np.array(prep["slow_quadratures"])
        close(float(launch @ launch) * parent["U0"], prep["slow_energy"], "slow launch energy")
        launch /= np.linalg.norm(launch)
        carried = M @ launch
        phase = math.atan2(carried[1], carried[0])
        energy = prep["slow_energy"] * float(carried @ carried)
        close(row["slow_energy_at_endpoint"], energy, "slow carried energy")
        close(row["slow_phase_at_endpoint"], phase, "slow carried phase")
        independent = late[label]
        closed = (row["pre_average_max_phi"] <= .04 and
                  (row["min_armed_dust"] is None or row["min_armed_dust"] >= 1.45e-9))
        eligible = closed and row["status"] == "upper_radius_limit"
        if (independent["native_status"] != row["status"] or row["gate_stayed_closed"] != closed
                or independent["gate_stayed_closed"] != closed or independent["late_start"] != eligible
                or ("receiver" in row) != eligible or ("cases" in independent) != eligible):
            raise ValueError(f"Invalid native continuation in {label}")
        if row["status"] == "upper_radius_limit" and (row["final"]["a"] < 120
                or row["native_geometry"]["max_wall_radius"] < 120):
            raise ValueError(f"Native integration stopped before the matching radius in {label}")
        if row["final"]["t"] <= 0:
            raise ValueError(f"Native trajectory has zero duration in {label}")
        if not eligible:
            continue
        close(independent["matched_phase_radians"], phase, "independent matching phase")
        close(independent["matched_energy_per_copy"], energy, "independent matching energy")
        controls = {"primary", "port_off", "axial_off"}
        if set(row["receiver"]) != controls or set(independent["cases"]) != controls:
            raise ValueError(f"Missing matched ablation control in {label}")
        for name, trial in row["receiver"].items():
            check = independent["cases"][name]
            close(trial["source_energy_per_copy_at_launch"], prep["slow_energy"], "late launch energy")
            close(trial["source_energy_per_copy_at_120"], energy, "late matching energy")
            if not all(trial[k] for k in ("endpoint_energy_budgets_pass",
                           "pressure_within_neutral_density", "sampled_acceleration_identity_pass")):
                raise ValueError(f"Late energy or pressure check failed in {label}/{name}")
            for primary, other in (("first_saddle", "first_saddle"),
                                   ("first_radiation_majority", "first_majority"), ("mass_zero", "mass_zero")):
                a, b = trial[primary], check[other]
                if (a is None) != (b is None):
                    raise ValueError(f"Independent classifications differ in {label}/{name}/{primary}")
                if a is not None:
                    for key in ("time", "radius"):
                        close(a[key], b[key], "independent " + primary, rtol=1e-6)
            for key in ("radius", "time"):
                close(trial["end_" + key], check["terminal"][key], "independent terminal " + key, rtol=1e-6)
            if trial["mass_zero"] is None:
                close(trial["end_time"], 12., "late model proper-time duration")
            if name in ("port_off", "axial_off") and trial["first_saddle"] is not None:
                raise ValueError(f"Matched disabled control crossed its saddle in {label}/{name}")
            if name == "axial_off":
                close(trial["end_radiation_fraction"], 0., "uncoupled receiver radiation")
            budget = check["first_majority_energy_budget"]
            if (budget is None) != (trial["first_radiation_majority"] is None):
                raise ValueError(f"Energy attribution lost its event in {label}/{name}")
            if budget is not None:
                kinetic = (budget["potential_work_on_field_over_radiation"]
                           + budget["axial_work_on_field_over_radiation"]
                           - budget["damping_heat_over_radiation"]
                           - budget["kinetic_pressure_work_over_radiation"]
                           - budget["field_kinetic_over_radiation"])
                radiation = (budget["damping_heat_over_radiation"]
                             - budget["radiation_pressure_work_over_radiation"] - 1)
                close(kinetic, 0., "first-majority kinetic work balance", atol=2e-7)
                close(radiation, 0., "first-majority radiation balance", atol=2e-7)


def verify_certificate(certificate, joint, late):
    missed = {label for label, row in joint["rows"].items()
              if "receiver" in row and row["receiver"]["primary"]["first_saddle"] is None}
    if set(certificate["rows"]) != missed:
        raise ValueError("A missed crossing lacks an endpoint certificate")
    for label, refinements in certificate["rows"].items():
        independent = late[label]["cases"]["primary"]["post_interval_no_crossing"]
        if independent is None:
            raise ValueError(f"Independent no-crossing conclusion missing in {label}")
        for record in refinements.values():
            positive_terms = [record[k] for k in ("scalar_kinetic", "excess_potential", "radiation",
                                                  "sheet", "source_energy_density")]
            if min(positive_terms) < 0 or record["clock"] != 1 or independent["gate"] != 1:
                raise ValueError(f"Invalid closed-source budget in {label}")
            close(sum(positive_terms), record["available_density"], "remaining energy")
            ratio = sum(positive_terms) / record["barrier"]
            if ratio >= 1e-8:
                raise ValueError(f"Required no-crossing margin failed in {label}")
            close(record["available_over_barrier"], ratio, "remaining energy / barrier")
            close(independent["available_over_barrier"], ratio, "independent trapped-state margin",
                  rtol=1e-4)



def run(output, jobs, temporary):
    staged = temporary / "research"
    study = stage_inputs(staged)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def execute(script, *arguments):
        print(f"Running {script}", flush=True)
        subprocess.run([sys.executable, "-I", "-B", study / script, *arguments],
                       cwd=temporary, env=env, check=True)

    files = {p: output / (p + ".json") for p in PRODUCTS}
    for script, name in (("linear_bound.py", "linear-results"), ("rectifier.py", "rectifier-results")):
        execute(script, "--output", files[name])
    linear, nonlinear = (read(files[name]) for name in PRODUCTS[:2])
    verify_donors(staged, linear, nonlinear)
    execute("symplectic_check.py", "--reference", files["rectifier-results"])
    execute("handoff.py", "--rectifier", files["rectifier-results"], "--holdout", staged / DONORS,
            "--output", files["handoff-results"])
    execute("joint.py", "--research", staged, "--work", temporary / "build",
            "--input", files["handoff-results"], "--output", files["joint-results"], "--jobs", str(jobs))
    execute("late_check.py", "--joint", files["joint-results"], "--output", files["late-check-results"])
    execute("closed_certificate.py", "--research", staged, "--joint", files["joint-results"],
            "--output", files["certificate-results"])
    joint = read(files["joint-results"])
    late = read(files["late-check-results"])
    verify_chain(read(staged / DONORS)["rows"], nonlinear, read(files["handoff-results"]), joint, late)
    verify_certificate(read(files["certificate-results"]), joint, late)
    for name, file in files.items():
        compare(read(file), read(HERE / file.name), (name,))
    print("All six fresh products, phase and energy ledgers, controls and independent trajectories passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="Retain all six fresh JSON products in an empty directory")
    parser.add_argument("--jobs", type=int, default=2, help="Concurrent native simulations")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    with tempfile.TemporaryDirectory() as temp:
        temporary = Path(temp)
        output = args.output_dir.resolve() if args.output_dir else temporary / "results"
        output.mkdir(parents=True, exist_ok=True)
        if any(output.iterdir()):
            parser.error("--output-dir must be empty")
        run(output, args.jobs, temporary)
