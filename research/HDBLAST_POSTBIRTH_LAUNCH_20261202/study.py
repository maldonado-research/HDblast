"""Regenerate the matched-age launch histories, particle runs and stress and energy tests."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np


STUDY = Path(__file__).resolve().parent
RESEARCH = STUDY.parent
PRODUCTS = ("parent/results.json", "budget/results.json", "particles/results.json", "frame/results.json")


def authenticate():
    root = RESEARCH.parent
    checked = set()
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        expected, relative = line.split("  ", 1)
        path = root / relative
        if path in checked or path.resolve() != path or not path.is_relative_to(RESEARCH):
            raise ValueError(f"Invalid parent input path {relative!r}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Parent checksum mismatch for {relative}")
        checked.add(path)
    if not checked:
        raise ValueError("Empty parent input inventory")
    print(f"Verified {len(checked)} inherited inputs", flush=True)


def compare(actual, expected, path):
    """Check discrete settings exactly and floating-point observables at replay precision."""
    if type(actual) is not type(expected):
        raise ValueError(f"Type mismatch at {path}")
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f"Different record keys at {path}")
        for key in expected:
            compare(actual[key], expected[key], f"{path}/{key}")
    elif isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError(f"Different list length at {path}")
        for i, (value, reference) in enumerate(zip(actual, expected)):
            compare(value, reference, f"{path}/{i}")
    elif isinstance(expected, float):
        atol = 5e-13
        if path.endswith("/native_diagnostics/friedmann_error"):
            # The maximum constraint residual is a difference between order-one terms.
            atol = 1e-9
        if not math.isfinite(actual) or not math.isclose(actual, expected, rel_tol=2e-8, abs_tol=atol):
            raise ValueError(f"{path}: rebuilt {actual!r}, archived {expected!r}")
    elif actual != expected:
        raise ValueError(f"{path}: rebuilt {actual!r}, archived {expected!r}")


def check_endpoints(backgrounds, bounds, particle_record):
    """Match the proper-time window and independently recover the local density."""
    runs = backgrounds["runs"]
    if set(runs) != set(bounds) or set(runs) != {r["history"] for r in particle_record["rows"]}:
        raise ValueError("Parent, bound and particle histories disagree")
    for row in particle_record["rows"]:
        label = row["history"]
        parent = runs[label]
        bound = bounds[label]
        for value, reference in (
            (row["start_time"], parent["birth_left"]),
            (row["end_time"], parent["matched_end"]),
            (row["end_time"], bound["end"]),
            (row["end_radius"], parent["matched_end_state"]["a"]),
            (row["total_rest"], parent["matched_end_state"]["D"]),
            (row["kinetic_density"], row["rest_density"] * (row["mean_gamma"] - 1.0)),
        ):
            if not math.isclose(value, reference, rel_tol=5e-12, abs_tol=1e-15):
                raise ValueError(f"Endpoint or normalization mismatch for {label}: {value} vs {reference}")


def run(output, jobs, verify):
    authenticate()
    for relative in PRODUCTS:
        (output / relative).parent.mkdir(parents=True, exist_ok=True)

    def execute(script, *arguments):
        subprocess.run([sys.executable, "-I", "-B", STUDY / script, *map(str, arguments)], check=True)

    parent, budget, particles, frame = (output / relative for relative in PRODUCTS)
    with tempfile.TemporaryDirectory(prefix="hdblast-postbirth-") as tmp:
        histories = Path(tmp)
        execute("parent/extract.py", "--research", RESEARCH, "--output-dir", histories, "--output", parent,
                "--jobs", jobs)
        records = json.loads(parent.read_bytes())
        evaluate = runpy.run_path(str(STUDY / "budget/bounds.py"))["evaluate"]
        bounds = {}
        for label, row in records["runs"].items():
            with np.load(histories / (label + ".npz"), allow_pickle=False) as data:
                bounds[label] = evaluate(dict(data), row["matched_end"])
        budget.write_text(json.dumps(bounds, indent=2, allow_nan=False) + "\n")
        execute("particles/run.py", "--research", RESEARCH, "--histories", histories, "--output", particles,
                "--jobs", jobs)
    check_endpoints(records, bounds, json.loads(particles.read_bytes()))
    execute("frame/measure.py", "--input", particles, "--output", frame)
    if verify:
        for relative in PRODUCTS:
            compare(json.loads((output / relative).read_bytes()), json.loads((STUDY / relative).read_bytes()), relative)
            print(f"Reproduced {relative}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="New or empty destination for the four records")
    parser.add_argument("--jobs", type=int, default=2, help="Number of simultaneous C++ simulations")
    parser.add_argument("--verify", action="store_true", help="Compare regenerated products with the archived records")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.output_dir.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error("--output-dir must be new or empty")
    output.mkdir(parents=True, exist_ok=True)
    run(output, args.jobs, args.verify)
