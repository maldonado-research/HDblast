"""Rebuild the coupled polarization emitter, its source audits and the research figure."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

STUDY = Path(__file__).resolve().parent
RESEARCH = STUDY.parent
ROOT = RESEARCH.parent
PARENT = RESEARCH / "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"


def authenticate():
    inputs = set()
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        source = ROOT / name
        if (
            source in inputs
            or not source.is_relative_to(RESEARCH)
            or source != source.resolve()
        ):
            raise ValueError(f"Invalid or duplicate inherited input {name}")
        with source.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != digest:
                raise ValueError(f"Digest mismatch for {name}")
        inputs.add(source)
    if not inputs:
        raise ValueError("Empty inherited-input manifest")
    print(f"Verified {len(inputs)} inherited inputs", flush=True)


def check_reference(live, compare):
    # The original input is already archived. Only its nominal control is evolved here.
    reference = json.loads((PARENT / "launch/results.json").read_bytes())
    (expected,) = [
        r
        for r in reference
        if r["amplitude"] == 1
        and r["mesh"] == "nominal"
        and r["final_gauge_increment"] == 2.5
    ]
    (actual,) = [r for r in live["rows"] if r["label"] == "nominal_prescribed"]
    for key in ("birth", "common", "status"):
        compare(actual[key], expected[key], f"prescribed-control/{key}")
    print(
        "Matched the published nominal pulse at first formation and the common comparison time",
        flush=True,
    )


def check_preparation(live, two_mode, traces):
    """Tie every coupled two-mode history to the independently fitted isolated source."""
    import numpy as np

    clock = two_mode["source_clock_at_target_fluence"]
    cases = [row for row in live["rows"] if row["mode"] == "two_mode"]
    if not {"nominal", "double_mesh", "quad_mesh"}.issubset(r["mesh"] for r in cases):
        raise ValueError("Missing two-mode mesh controls")
    (control,) = [
        row for row in cases if row.get("initial_energy_control") == "one_mode_U0"
    ]
    (one_mode,) = [row for row in live["rows"] if row["label"] == "double_mesh_w1"]
    if control["mesh"] != one_mode["mesh"] or control["U0"] != one_mode["U0"]:
        raise ValueError(
            "The equal-storage control must start with exactly the one-mode energy"
        )
    for row in cases:
        with np.load(traces / (row["label"] + ".npz"), allow_pickle=False) as data:
            radius = float(data["r"][0])
            initial_q = math.sqrt(2 * radius * row["U0"]) / row["omega"]
            measured = [
                row["omega"],
                row["omega2"],
                row["g"],
                row["g2"],
                row["U0"] / radius**3,
                data["q"][0],
                data["p"][0],
                data["q2"][0],
                data["p2"][0],
            ]
            expected = [
                *clock["frequencies"],
                *clock["couplings"],
                (
                    one_mode["U0"] / radius**3
                    if row is control
                    else clock["initial_energy_per_radius_cubed"]
                ),
                initial_q,
                0.0,
                0.0,
                0.0,
            ]
            if not np.allclose(measured, expected, rtol=2e-10, atol=1e-14):
                raise ValueError(
                    f"Coupled history differs from the frozen-source preparation: {row['label']}"
                )
    print(
        f"Verified the two-mode source on {len(cases)} histories, including equal initial storage",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="New or empty result directory"
    )
    parser.add_argument(
        "--jobs", type=int, default=2, help="Parallel coupled histories"
    )
    parser.add_argument(
        "--verify", action="store_true", help="Compare each product with this edition"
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

    def build(script, relative, *options):
        target = output / relative
        target.parent.mkdir(exist_ok=True, parents=True)
        subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                str(STUDY / script),
                *map(str, options),
                "--output",
                str(target),
            ],
            check=True,
        )
        data = json.loads(target.read_bytes())
        if args.verify:
            compare(data, json.loads((STUDY / relative).read_bytes()), relative)
            print(f"Reproduced {relative}", flush=True)
        return data

    with TemporaryDirectory(prefix="hdblast-polarization-emitter-") as scratch:
        traces = Path(scratch) / "traces"
        traces.mkdir()
        live = build(
            "live/run.py",
            "live/results.json",
            "--research",
            RESEARCH,
            "--jobs",
            args.jobs,
            "--traces",
            traces,
        )
        check_reference(live, compare)
        build(
            "audit/check.py",
            "audit/results.json",
            "--live",
            output / "live/results.json",
            "--traces",
            traces,
        )
        build("inverse/check.py", "inverse/results.json", "--research", RESEARCH)
        build("moments/run.py", "moments/results.json")
        two_mode = build(
            "moments/two_mode.py",
            "moments/two_mode.json",
            "--moments",
            output / "moments/results.json",
        )
        check_preparation(live, two_mode, traces)
        build("barrier/check.py", "barrier/results.json", "--traces", traces)
        figure = output / "polarization-emitter.png"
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
            env={
                **os.environ,
                "MPLBACKEND": "Agg",
                "MPLCONFIGDIR": str(Path(scratch) / "matplotlib"),
                "XDG_CACHE_HOME": str(Path(scratch) / "cache"),
            },
        )
        if args.verify:
            from PIL import Image

            with Image.open(figure) as rebuilt, Image.open(
                STUDY / figure.name
            ) as stored:
                if rebuilt.format != "PNG" or rebuilt.size != stored.size:
                    raise ValueError(
                        "Rebuilt figure has different format or dimensions"
                    )
                rebuilt.verify()
            print(f"Rebuilt {figure.name}", flush=True)


if __name__ == "__main__":
    main()
