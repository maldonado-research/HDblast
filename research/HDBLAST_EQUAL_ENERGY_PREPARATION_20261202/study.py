"""Rebuild the numerical results and figure for the equal-energy preparation study."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parents[1]
PARENT = STUDY.parent / "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"


def authenticate():
    verified = set()
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        expected, relative = line.split("  ", 1)
        source = ROOT / relative
        if source in verified or source != source.resolve() or not source.is_relative_to(ROOT):
            raise ValueError(f"Invalid inherited input {relative}")
        with source.open("rb") as handle:
            actual = hashlib.file_digest(handle, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Input digest mismatch for {relative}")
        verified.add(source)
    if not verified:
        raise ValueError("Empty input manifest")
    print(f"Verified {len(verified)} inherited files", flush=True)


def check_reference_runs(rows, compare):
    reference = json.loads((PARENT / "launch/results.json").read_bytes())
    original = {
        (r["amplitude"], r["mesh"]): r
        for r in reference
        if r["final_gauge_increment"] == 2.5 and r.get("birth")
    }
    native_keys = runpy.run_path(str(PARENT / "launch/scan.py"))["KEYS"]
    matches = 0
    for row in rows:
        if row["onset"] != 0 or row["width_factor"] != 1:
            continue
        old = original[(row["budget_amplitude"], row["mesh"])]
        for name, ours, prior in (
            ("common", row["common"], old["common"]),
            ("before", row["birth"]["left"], old["birth"]["left"]),
            ("after", row["birth"]["right"], old["birth"]["right"]),
        ):
            for key in native_keys:
                compare(ours[key], prior[key], f"{row['label']}/{name}/{key}")
        for key in ("end_radius", "end_time", "end_phi"):
            compare(row[key], old[key], f"{row['label']}/{key}")
        matches += 1
    if matches == 0:
        raise ValueError("No inherited control runs were present")
    print(
        f"Matched {matches} unmodified histories to the published formation and common-clock records",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="New or empty result directory"
    )
    parser.add_argument("--jobs", type=int, default=2, help="Parallel coupled runs per scan")
    parser.add_argument(
        "--verify", action="store_true", help="Compare rebuilt JSON with archived results"
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.output_dir.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error("--output-dir must be new or empty")
    authenticate()
    compare = runpy.run_path(str(PARENT / "study.py"))["compare"]
    output.mkdir(exist_ok=True, parents=True)

    def run(component, script, options, filename="results.json"):
        relative = Path(component) / filename
        target = output / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                str(STUDY / component / script),
                *map(str, options),
                "--output",
                str(target),
            ],
            check=True,
        )
        if args.verify:
            compare(
                json.loads(target.read_bytes()),
                json.loads((STUDY / relative).read_bytes()),
                str(relative),
            )
            print(f"Reproduced {relative}", flush=True)

    with TemporaryDirectory(prefix="hdblast-emitter-telemetry-") as scratch:
        traces = Path(scratch)
        coupled = ["--research", STUDY.parent, "--jobs", args.jobs]
        run("scan", "run.py", [*coupled, "--traces", traces])
        check_reference_runs(
            json.loads((output / "scan/results.json").read_bytes())["rows"], compare
        )
        postprocess = ["--scan", output / "scan/results.json", "--traces", traces]
        run("emitter", "check.py", postprocess)
        run("impulse", "check.py", postprocess)
        run("mechanism", "check.py", ["--traces", traces])
        run("shape", "run.py", coupled)
        run("mechanism", "stress.py", ["--jobs", args.jobs], "stress.json")
        figure = output / "pulse-preparation.png"
        subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                str(STUDY / "figure.py"),
                "--results-dir",
                str(output),
                "--output",
                str(figure),
            ],
            check=True,
            env={**os.environ, "MPLBACKEND": "Agg", "MPLCONFIGDIR": str(traces / "matplotlib")},
        )
        if args.verify:
            from PIL import Image

            with Image.open(figure) as rebuilt, Image.open(STUDY / figure.name) as archived:
                if rebuilt.format != "PNG" or rebuilt.size != archived.size:
                    raise ValueError("Figure format or dimensions differ")
                rebuilt.verify()
            print(f"Rebuilt {figure.name}", flush=True)


if __name__ == "__main__":
    main()
