"""Cross-check the ideal load against a matched internal line with its own displacement."""
import argparse
import json
from pathlib import Path
import runpy

model = runpy.run_path(str(Path(__file__).with_name("switch.py")))


def cases():
    lower = model["NEG"]
    for f in (lower,0.,1.,model["POS"]):
        for eta in (-1,1):
            yield f,eta,.01,1.25
    for energy in (.001,.003):
        for eta in (-1,1):
            yield lower,eta,energy,1.25
    for energy in (.002,.003):
        yield lower,1,energy,1.75


def calculate(n):
    exp,_ = model["inputs"]()
    data = []
    for f,eta,energy,horizon in cases():
        t = model["march"](exp.source(f),exp.p,exp.port,n,eta,exp.gap,
                           energy=energy,horizon=horizon,line=True)
        if (t["min_u"] < -1e-9 or t["max_H"]>=0 or t["min_rad"] < -1e-11
                or t["min_gap"]<=0 or t["min_control"]<0 or t["heat"]<0):
            raise ArithmeticError(("Illumination assumptions failed",f,eta,energy,horizon))
        after = model["classify"](exp,t)
        print(n,f,eta,energy,horizon,t["status"],after["status"],
              t["min_speed"],max(t["max_error"].values()),flush=True)
        data.append(dict(f=f,eta=eta,tail=t,after=after))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps",type=int,required=True,choices=(2048,4096,8192))
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    rows = calculate(args.steps)
    with args.output.open("x") as out:
        out.write(json.dumps(rows,sort_keys=True,allow_nan=False,indent=2)+"\n")
