"""Reweight individual encounters while holding an undressed simulation history fixed."""
import argparse
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import numpy as np


def measure(tape, weights):
    _, channel, x, a, incident_energy, jump, _ = tape.T
    impulse = a * jump
    summed = impulse.sum()
    gross = np.abs(impulse).sum()
    all_events = np.ones(len(tape), dtype=bool)
    unlike = channel == 0
    windows = {
        "all": all_events,
        "unchanged_like_charges": ~unlike,
        "unlike_below_0.9": unlike & (x < 0.9),
        "unlike_0.9_to_1.1": unlike & (x >= 0.9) & (x < 1.1),
        "unlike_1.1_to_5": unlike & (x >= 1.1) & (x < 5),
        "unlike_above_or_at_5": unlike & (x >= 5),
    }
    result = {}
    for group, mask in windows.items():
        weight = weights[mask]
        events = impulse[mask]
        delta = weight - 1.
        result[group] = {
            "events": int(mask.sum()),
            "min_differential_ratio": float(weight.min()) if len(weight) else None,
            "max_differential_ratio": float(weight.max()) if len(weight) else None,
            "born_share_of_signed_impulse": float(events.sum() / summed),
            "delta_event_rate_over_total_born_count": float(delta.sum() / len(tape)),
            "delta_shear_over_total_signed_born_impulse": float((delta * events).sum() / summed),
            "delta_absolute_shear_over_total_absolute_born_impulse":
                float((delta * np.abs(events)).sum() / gross),
        }
    return result


def run(opt):
    with tempfile.TemporaryDirectory(prefix="vector-history-reweight-") as temp:
        work = Path(temp)
        binary = work / "reweight"
        subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off",
                        "-I", str(opt.dressed), "-I", str(opt.born), str(Path(__file__).with_name("reweight.cpp")),
                        "-o", str(binary)], check=True)
        results = {}
        for label, filename in opt.case:
            output = work / "weights"
            subprocess.run([str(binary), str(opt.table), filename, str(output)], check=True)
            events = np.fromfile(filename, dtype="=f8").reshape(-1, 7)
            weights = np.fromfile(output, dtype="=f8").reshape(-1, 2)
            if not len(events) or len(events) != len(weights) or not np.isfinite(events).all():
                raise ValueError("Incomplete reference pulse tape")
            if label in results:
                raise ValueError("Duplicate pulse label")
            results[label] = {name: measure(events, w) for name, w in zip(("phase", "K"), weights.T)}
    parent = opt.born.resolve().parent
    endpoint = runpy.run_path(str(parent / "analysis/measure.py"))["endpoint"]
    angular = runpy.run_path(str(opt.axial / "triad/diagnose.py"))["angular"]
    final = {}
    for label, filename in opt.endpoint:
        if label in final:
            raise ValueError("Duplicate final snapshot label")
        with np.load(filename) as archive:
            final[label] = endpoint(archive["p"], angular)
    payload = {"reweighted_born_paths": results, "finest_final_distributions": final}
    opt.output.write_text(json.dumps(payload, sort_keys=True, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("table", "dressed", "born", "axial", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--case", action="append", nargs=2, required=True, metavar=("LABEL", "BORN_TAPE"))
    parser.add_argument("--endpoint", action="append", nargs=2, required=True, metavar=("LABEL", "SNAPSHOT"))
    run(parser.parse_args())
