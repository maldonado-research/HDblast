"""Rebuild the empty-receiver controls and bind the comparison to the HDblast launches."""

import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
DONORS = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
BUDGET = "HDBLAST_DYNAMIC_RESERVOIR_20261204/supply/allocated.json"
FREQUENCIES = "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/check.py"
HASHES = {
    DONORS: "b8072ee1afc14088caa31ccdc81861c26a68f881e29cf1b4c99471788f717ca6",
    BUDGET: "0f9c1d31aed32b7cd81d8f8ba9d50c6f8c4f4caf0668f99622c99e63d7bbcb24",
    FREQUENCIES: "2c34d9766a9063186581fda92b5fa9a8ae39c9fcf2da057efedd4efd9e7d2649",
}


def compare(actual, reference, path):
    if type(reference) is not type(actual):
        raise ValueError(f"Changed type at {path}")
    if isinstance(reference, dict):
        if reference.keys() != actual.keys():
            raise ValueError(f"Changed data fields at {path}")
        for key in reference:
            compare(actual[key], reference[key], f"{path}/{key}")
    elif isinstance(reference, list):
        if len(reference) != len(actual):
            raise ValueError(f"Changed record count at {path}")
        for idx, (new, old) in enumerate(zip(actual, reference)):
            compare(new, old, f"{path}/{idx}")
    elif isinstance(reference, float):
        if not math.isfinite(actual) or not math.isclose(actual, reference, rel_tol=5e-8, abs_tol=3e-11):
            raise ValueError(f"{path}: computed {actual}, recorded {reference}")
    elif actual != reference:
        raise ValueError(f"{path}: computed {actual}, recorded {reference}")


def main():
    for name, digest in HASHES.items():
        if hashlib.sha256((RESEARCH / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed parent input {name}")
    holdout = json.loads((RESEARCH / DONORS).read_bytes())["rows"]
    allocated = json.loads((RESEARCH / BUDGET).read_bytes())["rows"]
    frequency_source = (RESEARCH / FREQUENCIES).read_text()
    with tempfile.TemporaryDirectory() as temporary:
        target = Path(temporary)
        for script, record in (("linear_bound.py", "linear-results.json"), ("rectifier.py", "rectifier-results.json")):
            subprocess.run([sys.executable, "-I", "-B", str(HERE / script), "--output", str(target / record)], check=True)
            compare(json.loads((target / record).read_bytes()), json.loads((HERE / record).read_bytes()), record)
        linear = json.loads((target / "linear-results.json").read_bytes())
        nonlinear = json.loads((target / "rectifier-results.json").read_bytes())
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
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "symplectic_check.py"),
                        "--reference", str(target / "rectifier-results.json")], check=True)
    print("Both transfer calculations match their records and the independent integrator passed.")


if __name__ == "__main__":
    main()
