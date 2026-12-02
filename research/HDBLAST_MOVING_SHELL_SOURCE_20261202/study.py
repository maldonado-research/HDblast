"""Recompute the bulk wave and particle response to a source at the outer tube."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
LAUNCH = RESEARCH / "HDBLAST_POSTBIRTH_LAUNCH_20261202"


def authenticate():
    checked = set()
    for line in (HERE / "parent-inputs.sha256").read_text().splitlines():
        expected, name = line.split("  ", 1)
        path = RESEARCH.parent / name
        if path in checked or path.resolve() != path or not path.is_relative_to(RESEARCH):
            raise ValueError(f"Invalid inherited path {name!r}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Checksum mismatch for {name}")
        checked.add(path)
    if not checked:
        raise ValueError("Missing inherited input inventory")
    print(f"Authenticated {len(checked)} inherited inputs", flush=True)


def execute(script, *arguments):
    subprocess.run([sys.executable, "-I", "-B", script, *map(str, arguments)], check=True)


def read(path):
    return json.loads(path.read_bytes())


def check_receiver(trace, incident):
    """Recover incident intensity and polarization projection from independently recorded stresses."""
    electric, magnetic, flux, normal = (trace[key] for key in ("E", "B", "flux", "normal"))
    if electric.shape != incident.shape or incident.shape != (len(flux), 3):
        raise ValueError("Mismatched receiver clocks or polarization axes")
    def dot(x, y):
        return np.einsum("ij,ij->i", x, y)

    in2 = dot(incident, incident)
    e2 = dot(electric, electric)
    b2 = dot(magnetic, magnetic)
    # Allow roundoff from cancellation in N+flux when outgoing waves dominate.
    scale = e2 + b2 + in2 + abs(flux) + abs(normal)
    atol = 40 * np.finfo(float).eps * scale
    for label, residual in [
        ("intensity", 2*in2 - (normal + flux + b2/2)),
        ("electric projection", 2*dot(electric, incident) - (flux + e2)),
    ]:
        if not np.all(np.abs(residual) <= atol):
            raise ValueError(f"Incident {label} disagrees with the boundary stress")



def verify_traces(directory, coupled, parent):
    rows = coupled["rows"]
    if {row["history"] for row in rows} != set(parent["runs"]):
        raise ValueError("The particle suite does not cover the parent launch histories")
    expected = set()
    for row in rows:
        name = row["history"]
        prefix = "-".join(str(row[key]) for key in ("history", "log2_pairs", "steps", "seed"))
        initial = parent["runs"][name]["birth_state"]
        for mode in ("open", "frozen", "full"):
            label = prefix + "-" + mode
            if label in expected:
                raise ValueError(f"Duplicate trajectory {label}")
            expected.add(label)
            with np.load(directory / (label+".npz"), allow_pickle=False) as trajectory:
                t, a, h = (trajectory[key] for key in ("t", "a", "H"))
                if (len(t) != row["steps"]+1 or not np.all(np.diff(t)>0)
                    or not np.allclose([a[0], h[0], t[-1]-t[0]],
                                       [initial["a"], initial["H"], parent["matched_age"]],
                                       rtol=1e-12, atol=0)):
                    raise ValueError(f"Launch state or duration differs in {label}")
                check_receiver(trajectory, trajectory["incoming"])
                if mode != "open":
                    defect = float(np.max(abs(trajectory["incoming"] - trajectory["wall_incoming"])))
                    if defect != row[mode]["verified_input_residual"]:
                        raise ValueError(f"Recorded fixed-point residual differs in {label}")
    if {p.stem for p in directory.glob("*.npz")} != expected:
        raise ValueError("Saved particle trajectories do not match the reported runs")
    print(f"Matched the received wave to both boundary stresses in {len(expected)} trajectories", flush=True)


def run(output, jobs, verify):
    authenticate()
    compare = runpy.run_path(str(LAUNCH / "study.py"))["compare"]
    sections = ("bulk", "coupled", "frame", "origin", "timing")
    products = {name: output/name/"results.json" for name in sections}
    for path in products.values():
        path.parent.mkdir(parents=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-moving-shell-") as folder:
        scratch = Path(folder)
        histories, births, traces = (scratch/key for key in ("histories", "births", "traces"))
        parent = scratch/"parent.json"
        execute(LAUNCH/"parent/extract.py", "--research", RESEARCH, "--output-dir", histories,
                "--output", parent, "--jobs", jobs)
        compare(read(parent), read(LAUNCH/"parent/results.json"), "parent")
        execute(HERE/"bulk/birth.py", "--research", RESEARCH, "--output-dir", births, "--jobs", jobs)
        execute(HERE/"bulk/controls.py", "--research", RESEARCH, "--births", births,
                "--histories", histories, "--scratch", scratch/"control", "--output", products["bulk"],
                "--jobs", jobs)
        execute(HERE/"coupled/run.py", "--histories", histories, "--bulk", births,
                "--traces", traces, "--jobs", jobs, "--output", products["coupled"])
        verify_traces(traces, read(products["coupled"]), read(parent))
        execute(HERE/"frame/check.py", "--traces", traces,
                "--output", products["frame"])
        execute(HERE/"origin/check.py", "--birth", births, "--traces", traces, "--output", products["origin"])
        execute(HERE/"timing/run.py", "--histories", histories, "--bulk", births, "--traces", traces,
                "--coupled", products["coupled"], "--jobs", jobs, "--output", products["timing"])
    if verify:
        for name, path in products.items():
            compare(read(path), read(HERE/name/"results.json"), name)
            print(f"Reproduced {name}/results.json", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="New or empty destination")
    parser.add_argument("--jobs", type=int, default=2, help="Concurrent independent launch simulations")
    parser.add_argument("--verify", action="store_true", help="Compare all records with this edition")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    destination = args.output_dir.resolve()
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        parser.error("--output-dir must be new or empty")
    destination.mkdir(parents=True, exist_ok=True)
    run(destination, args.jobs, args.verify)
