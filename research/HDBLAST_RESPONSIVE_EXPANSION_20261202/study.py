"""Rebuild the responsive shell calculation from its published numerical inputs."""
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


HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PRIOR = RESEARCH / "HDBLAST_POSTBIRTH_LAUNCH_20261202"
SECTIONS = ("matter", "live", "validation", "ceiling", "anisotropy")


def read(path):
    return json.loads(path.read_bytes())


def authenticate():
    checked = set()
    for entry in (HERE / "parent-inputs.sha256").read_text().splitlines():
        checksum, relative = entry.split("  ", 1)
        path = RESEARCH.parent / relative
        if path in checked or path.resolve() != path or not path.is_relative_to(RESEARCH):
            raise ValueError(f"Invalid inherited input {relative!r}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != checksum:
                raise ValueError(f"Checksum mismatch for {relative}")
        checked.add(path)
    if not checked:
        raise ValueError("Empty inherited input inventory")
    print(f"Authenticated {len(checked)} inherited inputs", flush=True)


def execute(script, *args):
    subprocess.run([sys.executable, "-I", "-B", script, *map(str, args)], check=True)


def check_trajectories(parent, rows, caps, traces):
    """Compare complete paths with parent boundary data and the independently derived ceiling."""
    if {row["history"] for row in rows} != set(parent["runs"]) or set(caps) != set(parent["runs"]):
        raise ValueError("The parent, particle and energy records must cover the same six launches")
    for row in rows:
        name, control = row["history"], row["control"]
        label = "-".join(str(row[key]) for key in ("history", "log2_pairs", "steps", "seed", "control"))
        initial, endpoint = (parent["runs"][name][key] for key in ("birth_state", "matched_end_state"))
        with np.load(traces / (label+".npz"), allow_pickle=False) as trajectory:
            t, a, hubble = (trajectory[key] for key in ("t", "a", "H"))
            if not np.allclose([t[-1]-t[0], a[0]], [parent["matched_age"], initial["a"]], rtol=1e-12, atol=0):
                raise ValueError(f"Wrong launch radius or comparison age in {label}")
            if control != "common_mass" and not np.isclose(hubble[0], initial["H"], rtol=1e-12, atol=0):
                raise ValueError(f"Wrong launch expansion in {label}")
            if control in ("archive", "fixed") and not np.allclose(
                    [a[-1], hubble[-1]], [endpoint["a"], endpoint["H"]], rtol=1e-12, atol=0):
                raise ValueError(f"Prescribed trajectory does not return its parent endpoint in {label}")
            dt = np.diff(t)
            if np.any(dt <= 0) or np.any(hubble <= 0) or np.any(np.diff(a) <= 0):
                raise ValueError(f"The noncontracting trajectory check does not apply in {label}")
            # H = d log(a)/dt. The trapezoidal integration error is second order in the step.
            integral = np.r_[0., np.cumsum(dt * (hubble[:-1]+hubble[1:])/2)]
            if np.max(np.abs(np.log(a/a[0])-integral)) > .2*np.max(dt)**2 + 1e-12:
                raise ValueError(f"Radius and integral of the expansion rate disagree in {label}")
            kinetic = trajectory["gas_e"]-trajectory["born"]/a**3
            if np.max(kinetic) > caps[name]["noncontracting"]["uniform_upper"]:
                raise ValueError(f"Charged particle trajectory exceeds the analytic ceiling in {label}")
    print(f"Cross-checked all {len(rows)} trajectories against parent data, kinematics and energy ceilings", flush=True)


def compare_record(actual, expected, section, compare):
    if section == "matter":
        # DOP853 changes its adaptive substeps near narrow angular-acceptance transitions.
        # These quantities describe a second solve along parent data. Its source is checked
        # independently against native D and phi and its own conservation identities.
        tolerances = {
            "final_D_relative_error": (0., 1e-7),
            "maximum_D_error_over_matched_end_D": (0., 1e-7),
            "independent_final_D": (1e-7, 0.),
            "max_abs_phi_error": (0., 3e-11),
        }
        for name, native in expected["runs"].items():
            regenerated = actual["runs"][name]
            for field, (rtol, atol) in tolerances.items():
                if not math.isclose(regenerated[field], native[field], rel_tol=rtol, abs_tol=atol):
                    raise ValueError(f"Independent neutral solution differs at {section}/{name}/{field}")
            # The dictionaries came from this edition and the run, and are local to comparison.
            for data in (native, regenerated):
                for field in tolerances:
                    del data[field]
    compare(actual, expected, section)


def run(output, jobs, verify):
    authenticate()
    compare = runpy.run_path(str(PRIOR / "study.py"))["compare"]
    products = {section: output / section / "results.json" for section in SECTIONS}
    for path in products.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-responsive-") as folder:
        work = Path(folder)
        histories, traces = work/"histories", work/"traces"
        reference = work/"parent.json"
        execute(PRIOR / "parent/extract.py", "--research", RESEARCH, "--output-dir", histories,
                "--output", reference, "--jobs", jobs)
        compare(read(reference), read(PRIOR / "parent/results.json"), "parent")
        execute(HERE / "matter/source.py", "--histories", histories, "--output", products["matter"])
        execute(HERE / "ceiling/check.py", "--histories", histories, "--matter", products["matter"],
                "--output", products["ceiling"])
        execute(HERE / "live/run.py", "--research", RESEARCH, "--histories", histories, "--traces", traces,
                "--output", products["live"], "--jobs", jobs)
        check_trajectories(read(reference), read(products["live"])["rows"], read(products["ceiling"]), traces)
        execute(HERE / "validation/check.py", "--histories", histories, "--traces", traces,
                "--output", products["validation"])
    execute(HERE / "anisotropy/check.py", "--input", products["live"], "--output", products["anisotropy"])
    if verify:
        for section, path in products.items():
            compare_record(read(path), read(HERE / section / "results.json"), section, compare)
            print(f"Reproduced {section}/results.json", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="Empty destination for the regenerated records")
    parser.add_argument("--jobs", type=int, default=2, help="Number of simultaneous independent simulations")
    parser.add_argument("--verify", action="store_true", help="Compare all five generated records with this edition")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    destination = args.output_dir.resolve()
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        parser.error("--output-dir must be new or empty")
    destination.mkdir(parents=True, exist_ok=True)
    run(destination, args.jobs, args.verify)
