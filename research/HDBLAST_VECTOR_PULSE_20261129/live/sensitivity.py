"""Compare matched simulations with all unlike-pair scattering in one energy interval removed."""
import argparse
import json
from pathlib import Path

import numpy as np


def pair(root, power, steps, seed):
    runs = []
    for model in ("full","veto"):
        label = f"{model}-p{power}-n{steps}-s{seed}"
        row = json.loads((root/label/"RESULT.json").read_bytes())
        if (row["model"],row["pairs"],row["steps"],row["seed"]) != (model,2**power,steps,seed):
            raise ValueError(f"Wrong run in {label}")
        runs.append(row)
    baseline, removed = runs
    if baseline["birth_tags_sha256"] != removed["birth_tags_sha256"]:
        raise ValueError("Inconsistent matched births")
    if removed["near_pole_band"]["events"] != 0:
        raise ValueError("Removed band contains accepted events")
    metrics = {
        "Q": [r["Q"] for r in runs],
        "largest_eigenpressure_over_energy": [r["final_pressures"][-1] for r in runs],
        "thermal_tv": [r["tv_to_matched_thermal"] for r in runs],
        "gas_conformal_energy": [r["gas"] for r in runs],
        "encounters_per_particle": [sum(r["events_counts"])/r["pairs"] for r in runs],
    }
    return dict(log2_pairs=power, steps=steps, collision_seed=seed,
                baseline_events=baseline["events_counts"], removed_events=removed["events_counts"],
                baseline_band_count=baseline["near_pole_band"]["events"],
                metrics={name:dict(full=float(v[0]),veto=float(v[1]),veto_minus_full=float(v[1]-v[0])) for name,v in metrics.items()})


def summarize(root):
    low = [pair(root,12,2048,s) for s in (18431,18437,18451,18461,18481)]
    # Fixed initial birth tags. The spread samples the sensitivity to collision randomness only.
    repeat_summary = {}
    for name in low[0]["metrics"]:
        shifts = np.array([row["metrics"][name]["veto_minus_full"] for row in low])
        repeat_summary[name] = dict(mean=float(shifts.mean()),standard_error=float(shifts.std(ddof=1)/len(shifts)**.5),
                                    minimum=float(shifts.min()),maximum=float(shifts.max()))
    return dict(window_open=[0.97851692957,0.98650347527], low_resolution_seed_pairs=low,
                low_resolution_paired_shifts=repeat_summary, medium=pair(root,13,4096,70163),
                fine=pair(root,14,8192,91283))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(summarize(args.root),indent=2,allow_nan=False)+"\n")
