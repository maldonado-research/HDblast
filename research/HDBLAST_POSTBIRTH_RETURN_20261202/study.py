"""Rebuild and check the postbirth radiation-return study from its inherited inputs."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PRIOR = RESEARCH / "HDBLAST_POSTBIRTH_LAUNCH_20261202"
SECTIONS = ("validation", "bulk", "budget", "threshold", "particles", "gravity")


def read(path):
    return json.loads(path.read_bytes())


def authenticate():
    entries = (HERE / "parent-inputs.sha256").read_text().splitlines()
    checked = set()
    for entry in entries:
        expected, relative = entry.split("  ", 1)
        path = RESEARCH.parent / relative
        if path in checked or path.resolve() != path or not path.is_relative_to(RESEARCH):
            raise ValueError(f"Invalid inherited input location {relative!r}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Checksum mismatch for {relative}")
        checked.add(path)
    if not checked:
        raise ValueError("Empty input manifest")
    print(f"Authenticated {len(checked)} inherited inputs", flush=True)


def execute(script, *args):
    subprocess.run([sys.executable, "-I", "-B", script, *map(str, args)], check=True)


def cross_check(results, parent):
    """Test independent physical quantities at common wall times on each history."""
    bounds = read(results["budget"])["runs"]
    geometry = read(results["bulk"])["runs"]
    rows = read(results["particles"])["rows"]
    gravity = read(results["gravity"])
    histories = {row["history"] for row in rows}
    if not histories == set(geometry) == set(parent["runs"]) == set(bounds):
        raise ValueError("The source, radial geometry, bound and particle histories differ")

    expected = set()
    for row in rows:
        label = row["history"]
        key = f'{label}-{row["log2_pairs"]}-{row["steps"]}-{row["seed"]}'
        if key in expected:
            raise ValueError(f"Duplicated kinetic integration {key}")
        expected.add(key)
        physical = parent["runs"][label]
        a = physical["matched_end_state"]["a"]
        rest_density = physical["matched_end_state"]["D"] / a**3
        if not (math.isclose(row["age"], parent["matched_age"], abs_tol=2e-12, rel_tol=0.) and
                math.isclose(a, row["final_radius"], rel_tol=2e-12)):
            raise ValueError(f"Mismatch in endpoint or proper age for {key}")
        for mode in ("open", "returned"):
            sample = row[mode]
            if not math.isclose(sample["kinetic_density"], rest_density*(sample["mean_gamma"]-1.), rel_tol=5e-12):
                raise ValueError(f"Local density normalization mismatch for {key} {mode}")
        limit = bounds[label]["with_return"]
        incident = row["incident_decomposition"]
        if (sum(incident["combined"]) > limit["gross_incoming_comoving_upper"]*(1. + 1e-6)
                or sum(incident["return_only"]) > limit["return_only_comoving_upper"]*(1. + 1e-6)):
            raise ValueError(f"Sampled inward fluence exceeds the continuum ceiling at {key}")
        if (row["returned"]["kinetic_density"] > limit["endpoint_density_upper"] * (1.+1e-6)
                or row["sampled_max_local_kinetic_density"] > limit["full_window_density_upper"] * (1.+1e-6)):
            raise ValueError(f"Particle samples exceed the continuous-input energy bound at {key}")
    if expected != set(gravity):
        raise ValueError("Junction checks and particle runs cover different samples")


def run(output, jobs, verify):
    authenticate()
    compare = runpy.run_path(str(PRIOR / "study.py"))["compare"]
    products = {name: output / name / "results.json" for name in SECTIONS}
    for path in products.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    execute(HERE / "validation/check.py", "--output", products["validation"])
    with tempfile.TemporaryDirectory(prefix="hdblast-postbirth-return-") as folder:
        work = Path(folder)
        histories, geometry, traces = work/"histories", work/"geometry", work/"traces"
        parent_record = work / "parent.json"
        execute(PRIOR / "parent/extract.py", "--research", RESEARCH, "--output-dir", histories,
                "--output", parent_record, "--jobs", jobs)
        parent = read(parent_record)
        compare(parent, read(PRIOR / "parent/results.json"), "parent")
        execute(HERE / "bulk/run.py", "--research", RESEARCH, "--histories", histories,
                "--work", geometry, "--output", products["bulk"], "--jobs", jobs)
        execute(HERE / "budget/run.py", "--histories", histories, "--bulk", products["bulk"],
                "--output", products["budget"])
        execute(HERE / "threshold/measure.py", "--histories", histories, "--research", RESEARCH,
                "--budget", products["budget"], "--output", products["threshold"])
        execute(HERE / "particles/run.py", "--research", RESEARCH, "--histories", histories,
                "--geometry", geometry, "--diagnostic-dir", traces, "--output", products["particles"], "--jobs", jobs)
        execute(HERE / "gravity/check.py", "--histories", histories, "--traces", traces, "--output", products["gravity"])
    cross_check(products, parent)
    if verify:
        for section, product in products.items():
            compare(read(product), read(HERE / section / "results.json"), section)
            print(f"Reproduced {section}/results.json", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--verify", action="store_true", help="Compare all six generated results with this edition")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    destination = args.output_dir.resolve()
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        parser.error("choose a new or empty output directory")
    destination.mkdir(parents=True, exist_ok=True)
    run(destination, args.jobs, args.verify)
