"""Recompute the pulse-triggered scalar transition and its energy and stability checks."""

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
PARENT = "research/HDBLAST_EMITTER_INTERFERENCE_20261203/runs"
BOOST = "research/HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/boost"
INPUTS = {
    f"{PARENT}/holdout.json", f"{PARENT}/plateau.json",
    f"{BOOST}/lookup.hpp", f"{BOOST}/BOOST_TABLE.dat",
    "research/HDBLAST_POLARIZATION_EMITTER_20261203/live/emitter.hpp",
    "research/HDBLAST_CONTRACTING_CONTINUATION_20261203/live/events.hpp",
}
SECTIONS = ("gate", "source", "transition", "perturbations", "independent", "precursor", "emitter", "early", "native")


def verify_inputs(root):
    checked = set()
    for line in (STUDY / "parent-inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if name not in INPUTS or name in checked:
            raise ValueError(f"Unexpected or duplicate parent file {name}")
        path = root / name
        if path.resolve() != path:
            raise ValueError(f"Parent input resolves outside its declared location: {name}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"Parent digest mismatch: {name}")
        checked.add(name)
    if checked != INPUTS:
        raise ValueError(f"Missing parent files: {sorted(INPUTS - checked)}")
    print(f"Authenticated {len(checked)} inherited input records", flush=True)


def compare(actual, expected, path):
    if type(actual) is not type(expected):
        raise ValueError(f"{path}: changed data type")
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f"{path}: changed result fields")
        for name in expected:
            compare(actual[name], expected[name], path + (name,))
    elif isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError(f"{path}: changed record count")
        for index, (value, reference) in enumerate(zip(actual, expected)):
            compare(value, reference, path + (str(index),))
    elif isinstance(expected, float):
        metric = path[-1].lower()
        absolute = 0.0
        relative = 3e-8
        if any(word in metric for word in ("residual", "error", "discrepancy")):
            absolute = 5e-13
        # Near the true well U is quadratic in a displacement approaching the
        # solver's field accuracy. Compare in displacement units there.
        if metric == "potential_over_initial":
            if min(actual, expected) < 0.:
                raise ValueError(f"Negative potential at {path}")
            actual, expected = math.sqrt(actual), math.sqrt(expected)
            absolute = 1e-10
            relative /= 2
        # Each producer enforces an absolute 2e-9 wall-ledger tolerance. Its
        # reported maximum roundoff/truncation residual is itself diagnostic.
        if metric == "max_absolute_energy_ledger_error":
            absolute = 2e-9
        # Maxima include dense-output samples and accepted integration steps.
        if metric in {"maximum_q_over_saddle", "source_energy_two_copies"}:
            relative = 3e-7
        if metric in {"maximum_incident", "minimum_incident"}:
            relative = 3e-6
        if not (math.isfinite(actual) and math.isfinite(expected)
                and math.isclose(actual, expected, rel_tol=relative, abs_tol=absolute)):
            raise ValueError(f"{'/'.join(path)}: computed {actual!r}, archived {expected!r}")
    elif actual != expected:
        raise ValueError(f"{'/'.join(path)}: computed {actual!r}, archived {expected!r}")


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
            expected = {color: count for count, color in old_rgb.crop(box).getcolors(w*h)}
            actual = {color: count for count, color in new_rgb.crop(box).getcolors(w*h)}
            # The figure uses both full-energy and half-energy curves in both panels.
            # Ignore the many near-duplicates produced by anti-aliasing around a curve.
            colors = ((39, 103, 120), (170, 86, 51))
            if any(expected.get(c,0) == 0 or
                   abs(actual.get(c,0) / expected[c] - 1) > .35 for c in colors):
                raise ValueError(f"{rebuilt.name}: colored traces differ in panel at x={left}")
        # A thumbnail tolerates documented inter-version legend and font shifts.
        a = new_rgb.resize((96, 64), Image.Resampling.LANCZOS)
        b = old_rgb.resize((96, 64), Image.Resampling.LANCZOS)
        if max(ImageStat.Stat(ImageChops.difference(a, b)).rms) > 9:
            raise ValueError(f"{rebuilt.name}: rendered content differs from the archive")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", type=Path, required=True, help="New or empty directory")
    p.add_argument("--verify", action="store_true", help="Compare with archived outputs")
    args = p.parse_args()
    dest = args.output_dir.resolve()
    if dest.exists() and (not dest.is_dir() or any(dest.iterdir())):
        p.error("--output-dir must be new or empty")
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-pulse-trigger-") as work:
        # Stage scripts and inherited inputs only. Expected results and the
        # figure stay outside the producers' checkout throughout the run.
        workspace = Path(work)
        isolated = workspace / STUDY.relative_to(ROOT)
        for section in SECTIONS:
            (isolated / section).mkdir(parents=True)
            for script in (STUDY / section).glob("*.py"):
                shutil.copyfile(script, isolated / section / script.name)
        for fixture in ("early/history.npz", "native/parent.cpp.gz"):
            shutil.copyfile(STUDY / fixture, isolated / fixture)
        shutil.copyfile(STUDY / "figure.py", isolated / "figure.py")
        for name in INPUTS:
            (workspace / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / name, workspace / name)
        verify_inputs(workspace)
        cache = str(workspace / "cache")
        env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=cache, XDG_CACHE_HOME=cache,
                   OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        for name in SECTIONS:
            target = Path(name) / "results.json"
            output = dest / target
            output.parent.mkdir()
            args_run = [sys.executable, "-I", "-B", str(isolated / name / "check.py"),
                        "--output", str(output)]
            subprocess.run(args_run, cwd=dest, env=env, check=True)
            if args.verify:
                compare(json.loads(output.read_bytes()), json.loads((STUDY / target).read_bytes()),
                        (str(target),))
                print(f"Reproduced {target}", flush=True)
        figure = Path("plots/triggered-release.png")
        subprocess.run([sys.executable, "-I", "-B", str(isolated / "figure.py"),
                        "--output", str(dest / figure)], cwd=dest, env=env, check=True)
        if args.verify:
            compare_figure(dest / figure, STUDY / figure)
            print(f"Rebuilt {figure}", flush=True)


if __name__ == "__main__":
    main()
