"""Rebuild the dynamical reservoir study from its pinned parent records and source."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parents[1]
SECTIONS = ("native", "response", "supply", "timing", "balance", "density", "density_audit")


def read_manifest():
    manifest = {}
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        digest, filename = line.split("  ", 1)
        name = Path(filename)
        if (
            len(digest) != 64
            or set(digest) - set("0123456789abcdef")
            or name in manifest
            or name.is_absolute()
            or ".." in name.parts
            or len(name.parts) < 3
            or name.parts[0] != "research"
            or name.parts[1] == STUDY.name
        ):
            raise ValueError(f"Invalid parent manifest record {filename}")
        manifest[name] = digest
    if not manifest:
        raise ValueError("Missing parent manifest records")
    return manifest


def stage_parent_files(workspace):
    manifest = read_manifest()
    for name, digest in manifest.items():
        destination = workspace / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, destination)
        with destination.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if actual != digest:
            raise ValueError(f"Parent digest mismatch for {name}")
    print(f"Authenticated {len(manifest)} inherited files", flush=True)


def compare(actual, expected, path):
    if type(actual) is not type(expected):
        raise ValueError(f"{'/'.join(path)}: changed data type")
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f"{'/'.join(path)}: changed result fields")
        for name in expected:
            compare(actual[name], expected[name], (*path, name))
    elif isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError(f"{'/'.join(path)}: changed number of entries")
        for index, (value, reference) in enumerate(zip(actual, expected)):
            compare(value, reference, (*path, str(index)))
    elif isinstance(expected, float):
        metric = path[-1].lower()
        # Near-zero net clock work is a cancellation of signed quadratures.
        # Require relative agreement even here, preserving sign and nonzero values.
        relative = (
            5e-6
            if metric in {"clock_expansion_work_signed", "clock_expansion_work_absolute"}
            else 3e-8
        )
        diagnostic = any(word in metric for word in ("error", "residual", "discrepancy"))
        absolute = 5e-13 if diagnostic or "max_scaled_errors" in path else 0.0
        # The response section reports resolved mesh/decimation convergence
        # as differences between two O(1) ratios of separately integrated responses.
        if path[0].startswith("response/") and any(
            x.startswith("relative_") and "difference" in x for x in path
        ):
            absolute = 2e-10
        # Thinning the response history changes which knots are used by a second
        # integration. Its small difference of two estimates varies across SciPy.
        if "relative_every_fourth_knot_difference_in_final_response" in path:
            absolute = 4e-9
        # This diagnostic is the difference of two independently located events.
        if "comparison_relative_errors" in path:
            absolute = 2e-8
        if not (
            math.isfinite(actual)
            and math.isfinite(expected)
            and math.isclose(actual, expected, rel_tol=relative, abs_tol=absolute)
        ):
            raise ValueError(f"{'/'.join(path)}: computed {actual}, archived {expected}")
    elif actual != expected:
        raise ValueError(f"{'/'.join(path)}: computed {actual!r}, archived {expected!r}")


def compare_history(rebuilt, archived):
    import numpy as np

    with np.load(rebuilt, allow_pickle=False) as actual, np.load(
        archived, allow_pickle=False
    ) as expected:
        if set(actual.files) != {"quad_mesh", "oct_mesh"} or set(expected.files) != set(
            actual.files
        ):
            raise ValueError("Unexpected radial meshes in the unforced response history")
        for mesh in actual.files:
            new, old = actual[mesh], expected[mesh]
            if (
                new.shape != old.shape
                or new.dtype != old.dtype
                or new.ndim != 2
                or new.shape[1] != 6
                or not np.all(np.diff(new[:, 0]) > 0)
                or not np.isfinite(new).all()
                or not np.isfinite(old).all()
                or not np.allclose(new, old, rtol=3e-8, atol=2e-13)
            ):
                raise ValueError(f"Native disabled history changed on {mesh}")


def compare_figure(rebuilt, canonical):
    from PIL import Image, ImageChops, ImageStat

    with Image.open(rebuilt) as new, Image.open(canonical) as old:
        if new.format != "PNG" or old.format != "PNG" or new.size != old.size:
            raise ValueError(f"{rebuilt.name}: format or dimensions changed")
        # The data curve in each panel must survive rendering at a
        # comparable line weight, independently of text and grid placement.
        old_rgb, new_rgb = old.convert("RGB"), new.convert("RGB")
        w, h = old.size
        for left, right in ((0, w // 2), (w // 2, w)):
            box = (left, 0, right, h)
            expected = {color: count for count, color in old_rgb.crop(box).getcolors(w * h)}
            actual = {color: count for count, color in new_rgb.crop(box).getcolors(w * h)}
            # Each panel displays both benchmark colors in its curves or scatter points.
            # Ignore the many near-duplicates produced by anti-aliasing around a curve.
            colors = ((39, 103, 120), (170, 86, 51))
            if any(
                expected.get(c, 0) == 0 or abs(actual.get(c, 0) / expected[c] - 1) > 0.35
                for c in colors
            ):
                raise ValueError(f"{rebuilt.name}: colored traces differ in panel at x={left}")
        # A thumbnail tolerates documented inter-version legend and font shifts.
        a = new_rgb.resize((96, 64), Image.Resampling.LANCZOS)
        b = old_rgb.resize((96, 64), Image.Resampling.LANCZOS)
        if max(ImageStat.Stat(ImageChops.difference(a, b)).rms) > 9:
            raise ValueError(f"{rebuilt.name}: rendered content differs from the archive")


def verify_terminal_states(result):
    """Recover the gravitational constraint and the two potential-work accounts from output."""
    for name, row in result["runs"].items():
        final = row["terminal"]
        a, rho = final["a"], final["rho"]
        x, ramp = final["q_over_F"], final["s"]
        empty = name.endswith("_empty_emitter")
        if empty:
            t = final["time"]
            if not (
                rho == 0
                and final["radiation"] == 0
                and ramp == 0
                and x == 0
                and math.isclose(a * a, 4 - t * t, rel_tol=0.0, abs_tol=2e-10)
                and math.isclose(final["H"], -t / (4 - t * t), rel_tol=0.0, abs_tol=2e-10)
                and final["mu"] == 4
            ):
                raise ValueError(f"{name}: empty shell failed the analytic vacuum solution")
        if (
            a <= 0
            or (not empty and rho <= 0)
            or not 0 <= ramp <= 1
            or not 0 <= final["radiation"] <= rho
        ):
            raise ValueError(f"{name}: nonphysical terminal state")
        # The positive factorization also checks the definition of x at the final state.
        potential = 0.111 * ramp * (1 - x) ** 2 * (1 + 2 * x + 3 * x * x / (1 - 0.0006))
        if not math.isclose(potential, final["W"], rel_tol=2e-12, abs_tol=0.0):
            raise ValueError(f"{name}: terminal potential disagrees with constitutive law")
        work_error = abs(final["phi_to_potential"] + final["q_to_potential"] - final["W"])
        if work_error > 1e-10:
            raise ValueError(f"{name}: terminal potential disagrees with its two work accounts")
        constraint = final["H"] ** 2 + a**-2 - rho * (rho + 2) - final["mu"] / a**4
        if abs(constraint) > 5e-7:
            raise ValueError(f"{name}: reconstructed Friedmann constraint failed")
        for key in ("first_saddle", "first_well"):
            if key in row:
                event = row[key]
                if not 0 <= event["left"] <= event["time"] <= event["right"] <= final["time"]:
                    raise ValueError(f"{name}: invalid {key} bracket")


def run(study, destination, verify):
    with tempfile.TemporaryDirectory(prefix="hdblast-dynamic-reservoir-") as tmp:
        workspace = Path(tmp)
        stage_parent_files(workspace)
        isolated = workspace / study.relative_to(ROOT)
        for section in SECTIONS:
            (isolated / section).mkdir(parents=True)
            for script in (study / section).glob("*.py"):
                shutil.copyfile(script, isolated / section / script.name)

        shutil.copyfile(study / "balance/probe.cpp", isolated / "balance/probe.cpp")
        shutil.copyfile(study / "figure.py", isolated / "figure.py")
        cache = str(workspace / "cache")
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MPLBACKEND="Agg",
            MPLCONFIGDIR=cache,
            XDG_CACHE_HOME=cache,
        )
        carried = destination / "supply/carried.json"
        allocated = destination / "supply/allocated.json"
        for section in SECTIONS:
            target = Path(section) / "results.json"
            output = destination / target
            output.parent.mkdir(exist_ok=True)
            command = [
                sys.executable,
                "-I",
                "-B",
                str(isolated / section / "check.py"),
                "--output",
                str(output),
            ]
            if section == "supply":
                for product, options in ((carried, []), (allocated, ["--rebudget"])):
                    carry_command = [
                        sys.executable,
                        "-I",
                        "-B",
                        str(isolated / "supply/carry.py"),
                        *options,
                        "--output",
                        str(product),
                    ]
                    subprocess.run(carry_command, cwd=destination, env=env, check=True)
                    if verify:
                        relative = product.relative_to(destination)
                        compare(
                            json.loads(product.read_bytes()),
                            json.loads((study / relative).read_bytes()),
                            (relative.as_posix(),),
                        )
                        print(f"Reproduced {relative}", flush=True)
            history = destination / "response/history.npz"
            if section == "native":
                command.extend(["--response-traces", str(history)])
            elif section == "response":
                command.extend(["--input", str(history)])
            elif section in {"density", "density_audit"}:
                command.extend(["--carry", str(carried)])
            if section in {"density", "density_audit"}:
                command.extend(["--allocated", str(allocated)])
            if section == "density_audit":
                command.extend(["--density", str(destination / "density/results.json")])
            subprocess.run(command, cwd=destination, env=env, check=True)
            if section == "native" and verify:
                compare_history(history, study / "response/history.npz")
                print("Rebuilt response/history.npz from the native solver", flush=True)
            if section == "native":
                verify_terminal_states(json.loads(output.read_bytes()))
            if verify:
                actual = json.loads(output.read_bytes())
                expected = json.loads((study / target).read_bytes())
                compare(actual, expected, (target.as_posix(),))
                print(f"Reproduced {target}", flush=True)

        figure = Path("plots/dynamic-reservoir.png")
        (destination / figure).parent.mkdir(exist_ok=True)
        subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                str(isolated / "figure.py"),
                "--output",
                str(destination / figure),
            ],
            cwd=destination,
            env=env,
            check=True,
        )
        if verify:
            compare_figure(destination / figure, study / figure)
            print(f"Rebuilt {figure}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="A new or empty directory")
    parser.add_argument(
        "--verify", action="store_true", help="Check against the archived numerical records"
    )
    args = parser.parse_args()
    destination = args.output_dir.resolve()
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        parser.error("--output-dir must be new or empty")
    destination.mkdir(parents=True, exist_ok=True)
    run(STUDY, destination, args.verify)


if __name__ == "__main__":
    main()
