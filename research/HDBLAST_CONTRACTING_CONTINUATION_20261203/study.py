"""Reproduce the contracting histories, physical-domain checks and convergence figure."""

import argparse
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
ROOT = RESEARCH.parent
PREVIOUS = RESEARCH / "HDBLAST_POLARIZATION_EMITTER_20261203" / "live/results.json"
BASE = RESEARCH / "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202" / "study.py"


def authenticate():
    files = set()
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        path = ROOT / name
        if not path.is_relative_to(RESEARCH) or path != path.resolve() or path in files:
            raise ValueError(f"Invalid or duplicate parent input {name}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"Digest mismatch for {name}")
        files.add(path)
    if not files:
        raise ValueError("Empty input manifest")
    print(f"Verified {len(files)} inherited inputs", flush=True)


def verify_matter(record, archived, path, quantity=""):
    # Action, daughter rest and microscopic clocks can be smaller than the
    # generic absolute tolerance. Zero must compare exactly in those units.
    if isinstance(archived, dict):
        if "chi" in archived:
            # m*chi is the displacement quadrature in the same units as chi_vel.
            # A phase with zero velocity can carry all its energy in this term.
            w = record["mass"] * record["chi"]
            expected_w = archived["mass"] * archived["chi"]
            if not math.isclose(w, expected_w, rel_tol=2e-8, abs_tol=5e-12):
                raise ValueError(
                    f"Neutral m*chi changed at {path}: {w} versus {expected_w}"
                )
        for key, expected in archived.items():
            verify_matter(record[key], expected, f"{path}/{key}", key)
    elif isinstance(archived, list):
        for index, (actual, expected) in enumerate(zip(record, archived)):
            verify_matter(actual, expected, f"{path}/{index}", quantity)
    elif isinstance(archived, float) and quantity in {
        "action",
        "handover_action",
        "predicted_forward_action",
        "D",
        "layer_duration",
        "match_duration",
        "max_duration",
        "neutral_period",
        "transit_time_range",
    }:
        if not math.isclose(record, archived, rel_tol=2e-8, abs_tol=0.0):
            raise ValueError(
                f"Neutral matter or clock changed at {path}: {record} versus {archived}"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="New or empty output directory"
    )
    parser.add_argument(
        "--jobs", type=int, default=2, help="Number of simultaneous solver runs"
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Compare regenerated records to the archived edition",
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    dest = args.output_dir.resolve()
    if dest.exists() and (not dest.is_dir() or any(dest.iterdir())):
        parser.error("--output-dir must be new or empty")
    authenticate()
    compare = runpy.run_path(str(BASE))["compare"]
    dest.mkdir(parents=True, exist_ok=True)

    def run(script, target, *options):
        path = dest / target
        path.parent.mkdir(parents=True, exist_ok=True)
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

    with tempfile.TemporaryDirectory(prefix="hdblast-contracting-") as work:
        scratch = Path(work)
        env = {
            **os.environ,
            "MPLBACKEND": "Agg",
            "MPLCONFIGDIR": str(scratch / "matplotlib"),
            "XDG_CACHE_HOME": str(scratch / "cache"),
        }
        traces = scratch / "traces"
        traces.mkdir()
        live = run(
            "live/run.py",
            "live/results.json",
            "--research",
            RESEARCH,
            "--jobs",
            args.jobs,
            "--traces",
            traces,
        )
        run(
            "validity/check.py",
            "validity/results.json",
            "--live",
            live,
            "--traces",
            traces,
        )
        run(
            "independent/check.py",
            "independent/results.json",
            "--previous",
            PREVIOUS,
            "--traces",
            traces,
        )
        phase = run("phase/check.py", "phase/results.json", "--live", live)
        run(
            "mesh/run.py",
            "mesh/results.json",
            "--research",
            RESEARCH,
            "--jobs",
            args.jobs,
        )
        run(
            "recross/run.py",
            "recross/results.json",
            "--research",
            RESEARCH,
            "--jobs",
            args.jobs,
        )
        figure = run(
            "figure.py",
            "contracting-continuation.png",
            "--previous",
            PREVIOUS,
            "--phase",
            phase,
            "--live",
            live,
            "--traces",
            traces,
        )
        if args.verify:
            from PIL import Image

            with Image.open(figure) as generated, Image.open(
                STUDY / figure.name
            ) as archived:
                if generated.format != "PNG" or generated.size != archived.size:
                    raise ValueError(
                        "Rebuilt figure has different format or dimensions"
                    )
                generated.verify()
            print(f"Rebuilt {figure.name}", flush=True)


if __name__ == "__main__":
    main()
