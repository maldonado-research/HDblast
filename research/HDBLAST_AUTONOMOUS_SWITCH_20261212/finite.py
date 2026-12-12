"""Check when a finite reflecting internal line can first signal the receiver."""
import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def limits(rows, research):
    post = runpy.run_path(str(research/"HDBLAST_RETURN_FEEDBACK_20261212/post/check.py"))
    box_test = runpy.run_path(str(HERE/"cost.py"))["tail_box"]
    out = []
    for row in rows:
        data = row["tail"]
        if row["after"]["status"] != "turned":
            continue
        if data["status"]!="closed" or "load_displacement" not in data:
            raise ValueError("Expected a closed donor with an internal line")
        box, delta = box_test(data)
        if (box not in ("I","II") or not 4.69 < data["R"] < 4.7
                or not .55 < -data["v"] < .85 or data["mu_s"]<=9.4):
            raise ArithmeticError("Outside the finite line comparison")
        sol = post["evolve"](data,True)
        turn, h = sol["bounce"], sol["horizon"]
        onset = (1-data["taper"])*data["target"]
        donor_cut = data["horizon"]*data["target"]
        echo_threshold = (donor_cut+h["proper_limit"]-onset)/2
        adjusted = turn["elapsed"]+data["coast"]
        if (not 0 < echo_threshold < .57 or not 0 < donor_cut-onset < .011 or h["speed_cap"]>=h["donor_speed"]
                or h["clock_limit"]>=h["turn_clock_lower"] or sol["min_lapse"]<=0
                or abs(row["after"]["turn"]-adjusted)>2e-6):
            raise ArithmeticError("Check the causal bounds")
        out.append(dict(f=row["f"],eta=row["eta"],energy=data["energy"],
                        region=box,excess=delta,turn_after_closure=adjusted,timing=h,sufficient_length_above=echo_threshold,
                        min_exterior_lapse=sol["min_lapse"],projected_mass_change=sol["mu_adjustment"]))
    if len(out)!=7:
        raise ArithmeticError("Recheck which line solutions turned")
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    cases = limits(json.loads(args.input.read_bytes()),HERE.parent)
    with args.output.open("x") as fp:
        fp.write(json.dumps(cases,indent=2,sort_keys=True,allow_nan=False)+"\n")
