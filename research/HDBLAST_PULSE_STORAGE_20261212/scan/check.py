"""Vary the coupling, particle momentum, bypass fraction and friction one at a time."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import runpy

solver=runpy.run_path(str(Path(__file__).resolve().parents[1]/"field/check.py"))
Parameters=solver["Parameters"]


def run(research):
    launch=solver["prepare"](research,"center")
    trials={
        "momentum":[.0001,.001,.003,.005,.01,.015,.02,.03,.05],
        "direct":[.001,.005,.01,.015,.02,.03,.05],
        "coupling":[3000,4000,4500,5000,6000,7000,9000],
        "damping":[.4,.6,.8,1.2,1.4,1.6,2.],
        "width":[.0009,.001,.0011,.0013,.0014,.0015,.0018],
    }
    results={}
    for key,values in trials.items():
        rows=[]
        for val in values:
            params=replace(Parameters(),**{key:val})
            trial=solver["model"](launch,params)
            endpoint=trial['exit']
            rows.append(dict(value=val,status=trial["status"],maximum_or_exit_phi=endpoint["phi"],
                             speed_squared= params.speed_squared(endpoint["a"],endpoint["phi"]),
                             exit_time=endpoint["t"],exit_constraint=endpoint["constraint"],
                             bounce_radius=trial.get("bounce",{}).get("a"),
                             bounce_time=trial.get("bounce",{}).get("t")))
        results[key]=rows
    results["joint"]=[]
    for name in ("center","half_positive"):
        source=solver["prepare"](research,name)
        for value in (.004,.008):
            params=replace(Parameters(),momentum=value,direct=value)
            trial=solver["model"](source,params,full=True,fine=True)
            results["joint"].append(dict(case=name, value=value, **trial))
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(args.research),sort_keys=True,indent=2,allow_nan=False)+"\n")
