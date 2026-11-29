"""Matched live outcomes for the Born control and two repaired spin-one models."""
import argparse
import json
from pathlib import Path

import numpy as np

MODELS=("born","phase","K")
SEEDS=(18431,18437,18451,18461,18481,18503,18517)


def triplet(root,power,steps,seed,rest):
    group={}
    for model in MODELS:
        label=f"{model}-p{power}-n{steps}-s{seed}"
        data=json.loads((root/label/"RESULT.json").read_bytes())
        if (data["model"],data["pairs"],data["steps"],data["seed"]) != (model,2**power,steps,seed):
            raise ValueError(f"Mislabeled run {label}")
        group[model]=data
    if len({r["schedule_hash"] for r in group.values()})!=1 or len({r["birth_tags_sha256"] for r in group.values()})!=1:
        raise ValueError("Unequal proposal clocks or birth tags")
    if len({tuple(r["proposals"]) for r in group.values()})!=1:
        raise ValueError("Unequal incoming charge proposal counts")
    metrics={}
    for model,row in group.items():
        weight=rest/(2*row["pairs"])
        final=row["Q"]*row["gas"]
        collision=row["all_events"]["comoving_shear_change"]*weight
        metrics[model]=dict(Q=row["Q"],Pmax=row["final_pressures"][-1],thermal_tv=row["tv_to_matched_thermal"],
                            gas=row["gas"],events=sum(row["events_counts"]),events_by_charge=row["events_counts"],
                            source_offset_fraction=-collision/(final-collision),collision_shear=collision,
                            final_shear=final,original_excess_window_events=row["near_pole_band"]["events"],
                            all_pair_ceiling=row["all_possible_collision_pair_ceiling_sqrt_s_over_M"])
    return dict(log2_pairs=power,steps=steps,seed=seed,schedule_hash=group["born"]["schedule_hash"],
                birth_hash=group["born"]["birth_tags_sha256"],charge_proposals=group["born"]["proposals"],
                results=metrics)


def summarize(root,history):
    with np.load(history) as h:
        rest=np.interp(7.05,h["t"],h["D"])
    repeats=[triplet(root,12,2048,seed,rest) for seed in SEEDS]
    high=[triplet(root,p,n,s,rest) for p,n,s in ((13,2048,70163),(13,4096,70163),(14,4096,91283),(14,8192,91283))]
    diffs={}
    for model in MODELS[1:]:
        diffs[model]={}
        for key in ("Q","Pmax","thermal_tv","events","gas","source_offset_fraction"):
            samples=np.array([r["results"][model][key]-r["results"]["born"][key] for r in repeats])
            diffs[model][key]=dict(mean=float(samples.mean()),paired_standard_error=float(samples.std(ddof=1)/len(samples)**.5),
                                   min=float(samples.min()),max=float(samples.max()))
    return dict(low_resolution_repeats=repeats,higher_resolution_groups=high,low_resolution_shifts_from_born=diffs)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","history","output"):
        p.add_argument("--"+arg,type=Path,required=True)
    args=p.parse_args()
    args.output.write_text(json.dumps(summarize(args.root,args.history),indent=2,allow_nan=False)+"\n")
