"""Rebuild the narrow-vector pulse, angular and probability tests from their checked inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

STUDY = Path(__file__).resolve().parent
RESEARCH = STUDY.parent
AXIAL = RESEARCH / "HDBLAST_AXIAL_CURRENT_20261121"
POLARIZATION = RESEARCH / "HDBLAST_POLARIZATION_20261121"

# Particle-pair counts are 2**power. Each resolution has the same birth sequence
# for every model, and each full/veto sensitivity pair has the same collision seed.
RESOLUTIONS = ((12, 2048, 18431), (13, 4096, 70163), (14, 4096, 91283), (14, 8192, 91283))
PRIMARY = tuple((model, *resolution) for resolution in RESOLUTIONS for model in ("full", "pole"))
SENSITIVITY_RESOLUTIONS = (
    *((12, 2048, seed) for seed in (18431, 18437, 18451, 18461, 18481)),
    (13, 4096, 70163), (14, 8192, 91283),
)
SENSITIVITY = tuple((model, *resolution) for resolution in SENSITIVITY_RESOLUTIONS for model in ("full", "veto"))
PRODUCTS = (
    "live/PULSE.json", "live/SENSITIVITY.json", "live/PRESSURE_BUDGET.json", "analysis/ANGULAR.json",
    "spin/WAVES.json", "theory/RESONANCE.json", "repair/REPAIR.json", "repair/ORTHOGONAL.json",
    "validation/REFERENCE.json", "validation/SAMPLER.json", "validation/CLOCK.json",
)


def label(case):
    model, power, steps, seed = case
    return f"{model}-p{power}-n{steps}-s{seed}"


def authenticate():
    root = RESEARCH.parent
    lines = (STUDY / "parent-inputs.sha256").read_text().splitlines()
    seen = set()
    for line in lines:
        digest, relative = line.split("  ", 1)
        path = root / relative
        if path in seen or not path.resolve().is_relative_to(root) or path.is_symlink():
            raise ValueError(f"Invalid entry for {relative} in parent manifest")
        with path.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if actual != digest:
            raise ValueError(f"Parent checksum mismatch for {relative}")
        seen.add(path)
    if not seen:
        raise ValueError("Empty parent manifest")
    print(f"Verified {len(seen)} inherited inputs", flush=True)


def compare(actual, expected, path):
    if isinstance(expected, dict) and isinstance(actual, dict) and actual.keys() == expected.keys():
        for key in expected:
            compare(actual[key], expected[key], f"{path}/{key}")
        return
    if isinstance(expected, list) and isinstance(actual, list) and len(actual) == len(expected):
        for index, (value, reference) in enumerate(zip(actual, expected)):
            compare(value, reference, f"{path}/{index}")
        return
    if type(expected) is float and type(actual) is float:
        # Allow different last-bit rounding by libm, BLAS and the root finder.
        # Counts, discrete choices, bin labels, seeds and digests are exact.
        # The pressure budget subtracts opposing O(100) impulses to test closure.
        absolute = 2e-11 if path.endswith("/final_minus_sum") else 5e-13
        if math.isfinite(actual) and math.isclose(actual, expected, rel_tol=1e-8, abs_tol=absolute):
            return
    elif type(actual) is type(expected) and actual == expected:
        return
    if isinstance(actual, (dict, list)) or isinstance(expected, (dict, list)):
        raise ValueError(f"Rebuilt structure differs at {path}")
    raise ValueError(f"{path}: rebuilt {actual!r}, archived {expected!r}")


def validate(output):
    for product in PRODUCTS:
        compare(json.loads((output / product).read_bytes()), json.loads((STUDY / product).read_bytes()), product)
        print(f"Reproduced {product}", flush=True)


def run(source, *arguments):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    command = [sys.executable, "-I", "-B", str(source), *map(str, arguments)]
    subprocess.run(command, env=env, check=True)


def assemble_pulse(paths, destination):
    """Archive primary per-run physics results with their resolution and seed labels."""
    data = {}
    for case in PRIMARY:
        row = json.loads((paths[label(case)] / "RESULT.json").read_bytes())
        model, power, steps, seed = case
        if (row["model"], row["pairs"], row["steps"], row["seed"], row["end"]) != (model, 2**power, steps, seed, 7.05):
            raise ValueError(f"Wrong inputs for {label(case)}")
        data[label(case)] = row
    destination.write_text(json.dumps({"runs": data}, indent=2, sort_keys=True, allow_nan=False) + "\n")


def simulate(work, jobs):
    run(AXIAL / "fields/extract.py", "--study", POLARIZATION, "--cases", "dedicated_half",
        "--end", "7.0505", "--output-dir", work, "--output", work / "fields.json", "--jobs", "1")
    evolve = STUDY / "live/evolve.py"
    binary = runpy.run_path(str(evolve))["build"](RESEARCH, work)
    runs = work / "runs"
    cases = list(dict.fromkeys((*PRIMARY, *SENSITIVITY)))
    paths = {label(case): runs / label(case) for case in cases}

    def replay_case(case):
        model, power, steps, seed = case
        print(f"Rebuilding {label(case)}", flush=True)
        run(evolve, "--research", RESEARCH, "--history", work / "dedicated_half.npz", "--end", "7.05",
            "--binary", binary, "--output", paths[label(case)], "--model", model,
            "--power", power, "--steps", steps, "--seed", seed)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(replay_case, cases))
    return runs, paths


def replay(output, jobs):
    if output.is_relative_to(RESEARCH):
        raise ValueError("Write replay outputs outside the source research directories")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Choose an empty or new output directory")
    for product in PRODUCTS:
        (output / product).parent.mkdir(parents=True, exist_ok=True)

    for script, product in (("spin/waves.py", "spin/WAVES.json"), ("theory/resonance.py", "theory/RESONANCE.json"),
                            ("validation/reference.py", "validation/REFERENCE.json"), ("repair/repair.py", "repair/REPAIR.json")):
        run(STUDY / script, "--output", output / product)
    run(STUDY / "repair/orthogonal.py", "--waves", STUDY / "spin/waves.py", "--compare", output / "repair/REPAIR.json",
        "--output", output / "repair/ORTHOGONAL.json")
    for script, product in (("verify.py", "SAMPLER.json"), ("clock.py", "CLOCK.json")):
        run(STUDY / "validation" / script, "--header-dir", STUDY / "live", "--output", output / "validation" / product)
    with tempfile.TemporaryDirectory(prefix="hdblast-vector-pulse-") as folder:
        runs, paths = simulate(Path(folder), jobs)
        assemble_pulse(paths, output / "live/PULSE.json")
        run(STUDY / "live/sensitivity.py", "--root", runs, "--output", output / "live/SENSITIVITY.json")
        run(STUDY / "live/pressure_budget.py", "--research", RESEARCH, "--history", Path(folder) / "dedicated_half.npz",
            "--root", runs, "--output", output / "live/PRESSURE_BUDGET.json")
        args = []
        for case in PRIMARY:
            path = paths[label(case)]
            args.extend(("--case", label(case), path / "snapshot.npz", path / "events.bin"))
        run(STUDY / "analysis/measure.py", "--axial", AXIAL, "--bounds", "0.97851692681", "0.98650347700",
            *args, "--output", output / "analysis/ANGULAR.json")
    validate(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true", help="Regenerate and compare every scientific product")
    mode.add_argument("--validate", type=Path, metavar="DIRECTORY", help="Compare previously regenerated JSON products")
    parser.add_argument("--output-dir", type=Path, help="With --verify, keep the rebuilt numerical results here")
    parser.add_argument("--jobs", type=int, default=2, help="Maximum number of simultaneous pulse simulations")
    args = parser.parse_args()
    if args.jobs < 1 or (args.output_dir is not None and not args.verify):
        parser.error("Use a positive job count. --output-dir requires --verify")
    authenticate()
    if args.validate is not None:
        validate(args.validate)
    if args.verify:
        if args.output_dir is not None:
            replay(args.output_dir.resolve(), args.jobs)
        else:
            with tempfile.TemporaryDirectory(prefix="verified-vector-pulse-") as folder:
                replay(Path(folder), args.jobs)


if __name__ == "__main__":
    main()
