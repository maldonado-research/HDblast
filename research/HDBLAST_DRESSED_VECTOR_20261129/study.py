"""Reconstruct live pulse evolution with two elastic spin-one scattering prescriptions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import runpy
import tempfile

import numpy as np

STUDY = Path(__file__).resolve().parent
RESEARCH = STUDY.parent
PREVIOUS = RESEARCH / "HDBLAST_VECTOR_PULSE_20261129"
AXIAL = RESEARCH / "HDBLAST_AXIAL_CURRENT_20261121"
POLARIZATION = RESEARCH / "HDBLAST_POLARIZATION_20261121"
TABLE = STUDY / "live/DRESSED.txt"
TABLE_HASH = "b8a46c46eca9a991f5cb6d44d143620f415aefce94ff5fb0129912c5025e8de4"
MODELS = ("born", "phase", "K")
RESOLUTIONS = (
    *((12, 2048, seed) for seed in (18431, 18437, 18451, 18461, 18481, 18503, 18517)),
    (13, 2048, 70163), (13, 4096, 70163), (14, 4096, 91283), (14, 8192, 91283),
)
CASES = tuple((model, *resolution) for resolution in RESOLUTIONS for model in MODELS)
WEIGHT_CASES = (
    ("born", 12, 2048, 18431), ("born", 13, 4096, 70163),
    ("born", 14, 4096, 91283), ("born", 14, 8192, 91283),
)
PRODUCTS = ("live/EVOLUTION.json", "live/COMPARISON.json", "live/REFINEMENT.json", "kernel/KERNEL.json",
            "validation/VALIDATION.json", "analysis/WEIGHTS.json")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def authenticate():
    root = RESEARCH.parent
    entries = (STUDY / "parent-inputs.sha256").read_text().splitlines()
    seen = set()
    for line in entries:
        expected, relative = line.split("  ", 1)
        path = root / relative
        if path in seen or not path.resolve().is_relative_to(root) or path.is_symlink():
            raise ValueError(f"Invalid manifest path {relative}")
        if digest(path) != expected:
            raise ValueError(f"Parent checksum mismatch for {relative}")
        seen.add(path)
    if not seen or digest(TABLE) != TABLE_HASH:
        raise ValueError("Missing parent inventory or altered production coefficient table")
    print(f"Verified {len(entries)} inherited inputs and the canonical production table", flush=True)


def label(case):
    model, power, steps, seed = case
    return f"{model}-p{power}-n{steps}-s{seed}"


def compare_kernel(actual, expected):
    """Normalize roundoff in explicitly redundant or error-only spinor diagnostics."""
    resolution = 1e-11
    def align_error(values, refs, key, physics_ceiling):
        value, reference = values[key], refs[key]
        if 0 <= value <= physics_ceiling and 0 <= reference <= physics_ceiling and abs(value - reference) <= resolution:
            values[key] = reference

    matrix = actual["cpp_vs_four_spinors"]
    ref = expected["cpp_vs_four_spinors"]
    align_error(matrix["max_errors"], ref["max_errors"], "quadrature_refinement", 2e-9)
    for index, (row, ref_row) in enumerate(zip(matrix["rows"], ref["rows"])):
        for model in ("phase", "K"):
            values, refs = row[model], ref_row[model]
            for key in ("max_cpp_differential_relative_error", "max_cpp_moment_relative_error"):
                align_error(values, refs, key, 5e-5)
            # The first sampled energy is 2.01 m. At this energy the published
            # differences of nearly identical moments can be below backend resolution.
            # The two absolute moments still undergo their original comparison.
            if index == 0:
                for moment in ("total", "quadrupole"):
                    key = moment + "_relative_change"
                    for record in (row, ref_row):
                        derived = record[model][moment] / record["original_" + moment] - 1
                        if not math.isclose(record[model][key], derived, rel_tol=0, abs_tol=1e-15):
                            raise ValueError(f"Inconsistent threshold {model} {key}")
                    if max(abs(values[key]), abs(refs[key])) <= resolution and abs(values[key] - refs[key]) <= resolution:
                        values[key] = refs[key]


def validate(output, common):
    exact = 0
    errors = []
    for product in PRODUCTS:
        rebuilt = output / product
        reference = STUDY / product
        try:
            actual_hash = digest(rebuilt)
            expected_hash = digest(reference)
            identical = actual_hash == expected_hash
            print(f"{product} {actual_hash} archived={expected_hash} byte-identical={identical}", flush=True)
            actual = json.loads(rebuilt.read_bytes())
            expected = json.loads(reference.read_bytes())
            if product == "kernel/KERNEL.json":
                compare_kernel(actual, expected)
            common["compare"](actual, expected, product)
            exact += identical
        except (ValueError, KeyError, TypeError, OSError) as exc:
            errors.append(f"{product}: {exc}")
    print(f"{exact}/{len(PRODUCTS)} numerical files are byte-identical", flush=True)
    if errors:
        raise ValueError("Scientific comparisons failed\n" + "\n".join(errors))


def rebuild_tables(work, output, run):
    coarse, regenerated = work / "coarse.txt", work / "regenerated.txt"
    for level, path in ((1, coarse), (2, regenerated)):
        run(STUDY / "live/dress_table.py", "--refine", level, "--output", path)
    actual = np.loadtxt(regenerated)
    canonical = np.loadtxt(TABLE)
    if (actual.shape != canonical.shape or not np.isfinite(actual).all() or
            not np.allclose(actual[:, 0], canonical[:, 0], rtol=2e-14, atol=0) or
            not np.allclose(actual[:, 1:], canonical[:, 1:], rtol=1e-9, atol=2e-13)):
        raise ValueError("Regenerated coefficient grid differs from the production table")
    actual_sha = digest(regenerated)
    (output / "table-rebuild.sha256").write_text(f"{actual_sha}  rebuilt-production-table.txt\n")
    print(f"Generated table {actual_sha} canonical {TABLE_HASH} byte-identical={actual_sha==TABLE_HASH}", flush=True)
    # One canonical table supplies all particle runs on every platform. The native
    # reconstruction and independent angular tests verify its numerical content.
    return coarse


def assemble(runs, destination):
    payload = {}
    for model, power, steps, seed in CASES:
        name = label((model, power, steps, seed))
        row = json.loads((runs / name / "RESULT.json").read_bytes())
        if (row["model"], row["pairs"], row["steps"], row["seed"], row["end"], row["coefficient_table_sha256"]) != (
                model, 2**power, steps, seed, 7.05, TABLE_HASH):
            raise ValueError(f"Unexpected inputs for {name}")
        payload[name] = row
    destination.write_text(json.dumps({"runs": payload}, indent=2, sort_keys=True, allow_nan=False) + "\n")


def simulate(work, history, jobs, run):
    live = STUDY / "live/evolve.py"
    binary = runpy.run_path(str(live))["build"](PREVIOUS / "live", RESEARCH, work)
    runs = work / "runs"

    def replay_case(case):
        model, power, steps, seed = case
        name = label(case)
        print(f"Rebuilding {name}", flush=True)
        run(live, "--parent", PREVIOUS / "live", "--research", RESEARCH, "--table", TABLE, "--history", history,
            "--power", power, "--steps", steps, "--seed", seed, "--end", "7.05", "--model", model,
            "--binary", binary, "--output", runs / name)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(replay_case, CASES))
    return runs


def replay(output, jobs, common):
    if output.is_relative_to(RESEARCH):
        raise ValueError("Write regenerated products outside the source research tree")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Choose an empty or new output directory")
    for product in PRODUCTS:
        (output / product).parent.mkdir(parents=True, exist_ok=True)
    run = common["run"]
    with tempfile.TemporaryDirectory(prefix="hdblast-dressed-pulse-") as name:
        work = Path(name)
        coarse = rebuild_tables(work, output, run)
        run(STUDY / "kernel/check_dressed.py", "--previous", PREVIOUS, "--table", TABLE,
            "--header-dir", STUDY / "live", "--output", output / "kernel/KERNEL.json")
        run(STUDY / "validation/verify.py", "--parent", PREVIOUS, "--envelope-dir", STUDY / "live",
            "--coefficient-dir", STUDY / "live", "--born-dir", PREVIOUS / "live", "--coarse-table", coarse,
            "--production-table", TABLE, "--output", output / "validation/VALIDATION.json")
        run(AXIAL / "fields/extract.py", "--study", POLARIZATION, "--cases", "dedicated_half", "--end", "7.0505",
            "--jobs", 1, "--output-dir", work, "--output", work / "fields.json")
        runs = simulate(work, work / "dedicated_half.npz", jobs, run)
        assemble(runs, output / "live/EVOLUTION.json")
        run(STUDY / "live/compare.py", "--root", runs, "--history", work / "dedicated_half.npz",
            "--output", output / "live/COMPARISON.json")
        run(STUDY / "live/refinement.py", "--parent", PREVIOUS / "live", "--research", RESEARCH,
            "--history", work / "dedicated_half.npz", "--table", TABLE, "--jobs", jobs, "--output", output / "live/REFINEMENT.json")
        args = []
        for case in WEIGHT_CASES:
            key = label(case)
            args.extend(("--case", key, runs / key / "events.bin"))
        for model in MODELS:
            key = label((model, 14, 8192, 91283))
            args.extend(("--endpoint", key, runs / key / "snapshot.npz"))
        run(STUDY / "analysis/measure.py", "--axial", AXIAL, "--table", TABLE, "--dressed", STUDY / "live", "--born", PREVIOUS / "live",
            *args, "--output", output / "analysis/WEIGHTS.json")
    validate(output, common)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true", help="Regenerate the complete published numerical study")
    mode.add_argument("--validate", type=Path, metavar="DIR", help="Compare previously regenerated products")
    parser.add_argument("--output-dir", type=Path, help="Preserve results in an empty or new directory")
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    if args.jobs < 1 or (args.output_dir is not None and not args.verify):
        parser.error("Supply a positive job count and use --output-dir with --verify")
    authenticate()
    common = runpy.run_path(str(PREVIOUS / "study.py"))
    if args.validate is not None:
        validate(args.validate, common)
    if args.verify:
        if args.output_dir is not None:
            replay(args.output_dir.resolve(), args.jobs, common)
        else:
            with tempfile.TemporaryDirectory(prefix="verified-dressed-pulse-") as tmp:
                replay(Path(tmp), args.jobs, common)


if __name__ == "__main__":
    main()
