"""Rebuild the isolated-emitter predictions and the coupled shell comparisons."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

STUDY = Path(__file__).resolve().parent
RESEARCH = STUDY.parent
ROOT = RESEARCH.parent
PREVIOUS = RESEARCH / "HDBLAST_CONTRACTING_CONTINUATION_20261203"
BASE = RESEARCH / "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"


def verify_inputs():
    checked = set()
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        path = ROOT / name
        if (
            not path.is_relative_to(RESEARCH)
            or path != path.resolve()
            or path in checked
        ):
            raise ValueError(f"Invalid or duplicate inherited input {name}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"Digest mismatch for {name}")
        checked.add(path)
    if not checked:
        raise ValueError("Empty input manifest")
    print(f"Verified {len(checked)} inherited inputs", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="New or empty directory"
    )
    parser.add_argument(
        "--jobs", type=int, default=2, help="Number of concurrent C++ solver runs"
    )
    parser.add_argument(
        "--verify", action="store_true", help="Compare with the archived results"
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.output_dir.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error("--output-dir must be new or empty")
    verify_inputs()
    compare = runpy.run_path(str(BASE / "study.py"))["compare"]
    verify_matter = runpy.run_path(str(PREVIOUS / "study.py"))["verify_matter"]
    output.mkdir(exist_ok=True, parents=True)

    with tempfile.TemporaryDirectory(prefix="hdblast-interference-") as scratch_name:
        scratch = Path(scratch_name)
        traces = scratch / "traces"
        traces.mkdir()
        env = {
            **os.environ,
            "MPLBACKEND": "Agg",
            "MPLCONFIGDIR": str(scratch / "matplotlib"),
            "XDG_CACHE_HOME": str(scratch / "cache"),
        }

        def run(script, target, *options):
            path = output / target
            path.parent.mkdir(exist_ok=True, parents=True)
            subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    str(STUDY / script),
                    *map(str, options),
                    "--output",
                    str(path),
                ],
                check=True,
                env=env,
            )
            if args.verify and path.suffix == ".json":
                actual = json.loads(path.read_bytes())
                archived = json.loads((STUDY / target).read_bytes())
                compare(actual, archived, target)
                verify_matter(actual, archived, target)
                print(f"Reproduced {target}", flush=True)
            return path

        runs = run(
            "runs/run.py",
            "runs/results.json",
            "--research",
            RESEARCH,
            "--jobs",
            args.jobs,
            "--traces",
            traces,
        )
        run("prediction/predict.py", "prediction/results.json")
        figure = output / "waveform-comparison.png"
        run("waveform/check.py", "waveform/results.json", "--figure", figure)
        run("flux/check.py", "flux/results.json", "--traces", traces)
        response = run(
            "response/check.py",
            "response/results.json",
            "--runs",
            runs,
            "--traces",
            traces,
        )
        angles = run("angles/search.py", "angles/results.json", "--jobs", args.jobs)
        subsequent = scratch / "holdout-traces"
        subsequent.mkdir()
        holdout = run(
            "runs/holdout.py",
            "runs/holdout.json",
            "--angles",
            angles,
            "--research",
            RESEARCH,
            "--jobs",
            args.jobs,
            "--traces",
            subsequent,
        )

        run(
            "runs/plateau.py",
            "runs/plateau.json",
            "--holdout",
            holdout,
            "--traces",
            subsequent,
        )
        window = run(
            "plot.py",
            "phase-window.png",
            "--response",
            response,
            "--angles",
            angles,
            "--runs",
            runs,
        )
        if args.verify:
            from PIL import Image

            for product in (figure, window):
                with Image.open(product) as rebuilt, Image.open(
                    STUDY / product.name
                ) as archived:
                    if rebuilt.format != "PNG" or rebuilt.size != archived.size:
                        raise ValueError(
                            f"Rebuilt {product.name} has a different format or size"
                        )
                    rebuilt.load()
                print(f"Rebuilt {product.name}", flush=True)


if __name__ == "__main__":
    main()
