"""Replay the wall energy budgets, prebirth wave bounds, and coupled launch experiments."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parents[1]
PREVIOUS = STUDY.parent / "HDBLAST_PULSE_MEMORY_20261201"


def authenticate():
    lines = (STUDY / "parent-inputs.sha256").read_text().splitlines()
    verified = set()
    for line in lines:
        expected, relative = line.split("  ", 1)
        source = ROOT / relative
        if source in verified or not source.resolve().is_relative_to(ROOT) or source.is_symlink():
            raise ValueError(f"Invalid input path in manifest: {relative}")
        with source.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if digest != expected:
            raise ValueError(f"Input digest mismatch for {relative}")
        verified.add(source)
    if not verified:
        raise ValueError("Empty parent manifest")
    print(f"Verified {len(verified)} inherited inputs", flush=True)


def compare(actual, expected, path):
    if type(expected) is not type(actual):
        raise ValueError(f"Changed data type at {path}")
    if isinstance(expected, dict):
        if expected.keys() != actual.keys():
            raise ValueError(f"Changed fields at {path}")
        for key in expected:
            compare(actual[key], expected[key], f"{path}/{key}")
    elif isinstance(expected, list):
        if len(expected) != len(actual):
            raise ValueError(f"Changed record count at {path}")
        for i, (rebuilt, archived) in enumerate(zip(actual, expected)):
            compare(rebuilt, archived, f"{path}/{i}")
    elif isinstance(expected, float):
        limit = 5e-12
        # Residuals for nearly cancelling histories are independently checked
        # on construction. Compare those diagnostics at their numerical scale.
        if path.endswith("/optimal_replay_relative_error"):
            limit = 1e-9
        if path.endswith("/native_peak_energy_residual") or "/max_absolute_ledger_residuals/" in path:
            limit = 2e-9
        if path.endswith("/diagnostics/friedmann_error"):
            limit = 1e-9  # The live solver also checks a 1e-7 constraint ceiling.
        if path.endswith(("/diagnostics/sheet_balance_error", "/diagnostics/driver_balance_error")):
            # Native peak errors subtract volume-weighted energies along each
            # history. These absolute caps are in their respective ledger units.
            if not 0 <= actual < 3e-7 or not 0 <= expected < 3e-7:
                raise ValueError(f"Native energy ledger failed at {path}")
            limit = 3e-8
        if not math.isfinite(actual) or not math.isclose(actual, expected, rel_tol=2e-8, abs_tol=limit):
            raise ValueError(f"{path}: rebuilt {actual!r}, archived {expected!r}")
    elif actual != expected:
        raise ValueError(f"{path}: rebuilt {actual!r}, archived {expected!r}")


def write_product(output, relative, data, verify):
    path = output / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    if verify:
        compare(json.loads(path.read_bytes()), json.loads((STUDY / relative).read_bytes()), relative)
        print(f"Reproduced {relative}", flush=True)


def run(output, jobs, verify):
    authenticate()
    preceding = json.loads((PREVIOUS / "energy_ceiling.json").read_bytes())
    reference, = [row for row in preceding if (row["log2_pairs"], row["steps"]) == (13, 4096)]
    target = reference["required_initial_storage"]["minimum_axial_energy"]

    extract = runpy.run_path(str(STUDY / "origin/extract.py"))
    with tempfile.TemporaryDirectory(prefix="hdblast-prebirth-") as tmp:
        work = Path(tmp)
        history = extract["capture"](*extract["build"](work), work)

    for script, relative in [("origin/measure.py", "origin/results.json"),
                             ("wall_budget.py", "wall_budget.json")]:
        data = runpy.run_path(str(STUDY / script))["evaluate"](history)
        write_product(output, relative, data, verify)

    reach = runpy.run_path(str(STUDY / "reach/solve.py"))["compute"]
    data = [reach(history, target, subdivisions) for subdivisions in (1, 2)]
    write_product(output, "reach/reach.json", data, verify)
    del history

    relative = "launch/results.json"
    product = output / relative
    product.parent.mkdir(parents=True)
    subprocess.run([sys.executable, "-I", "-B", str(STUDY / "launch/scan.py"),
                    "--jobs", str(jobs), "--output", str(product)], check=True)
    if verify:
        compare(json.loads(product.read_bytes()), json.loads((STUDY / relative).read_bytes()), relative)
        print(f"Reproduced {relative}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2, help="Maximum number of simultaneous live launch simulations")
    parser.add_argument("--verify", action="store_true", help="Compare every regenerated record to its archived values")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.output_dir.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error("--output-dir must be new or empty")
    output.mkdir(parents=True, exist_ok=True)
    run(output, args.jobs, args.verify)
