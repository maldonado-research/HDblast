"""Let a reflected signal return to the source during switching."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
LENGTH = .0015
MESHES = (2048,4096,8192)


def check(rows):
    if [(r["steps"],r["reflection"]) for r in rows] != [(n,d) for n in MESHES for d in (-1,1)]:
        raise ArithmeticError("Missing mirror comparisons")
    for t in rows:
        n = t["steps"]
        e = t["max_error"]
        if (t["length"] != LENGTH or t["eta"] != 1 or t["energy"] != .002 or t["horizon"] != 2.
                or t["mixture"] != -1.134765625 or abs(t["front"]-t["target"]*2/3-2*LENGTH) > 1e-12):
            raise ArithmeticError("Echo settings")
        if (t["min_gap"] <= 0 or t["max_H"] >= 0 or min(t["min_rad"],t["min_u"],t["min_load"]) < -1e-10
                or max(e.values()) > 2e-5 or t["radial_error"] > 2e-5 or e["area"] > 1e-6
                or t["line_energy_error"] > {2048:1.5e-7,4096:5e-8,8192:1e-8}[n]
                or not t["reversal_times"][0] < t["front"] < t["reversal_times"][1]):
            raise ArithmeticError("Short channel energy or timing")
        if t["reflection"] == -1:
            if (t["status"] != "closed" or len(t["reversal_times"]) != 2
                    or not .011012 < t["closure"] < .011014 or not .423 < t["final_power"] < .425
                    or t["delayed_amplitude_error"] > 2e-5):
                raise ArithmeticError("Check delayed transmission")
        elif (t["status"] != "open_exit" or len(t["reversal_times"]) != 5
              or not .01580 < t["open_exit"] < .01582 or t["speed"] >= 0):
            raise ArithmeticError("Check free-end exit")


def calculate():
    model = runpy.run_path(str(HERE/"switch.py"))
    exp,_ = model["inputs"]()
    rows = []
    for n in MESHES:
        for sign in (-1,1):
            r = model["march"](exp.source(model["NEG"]), exp.p, exp.port, n, 1, exp.gap,
                               energy=.002, horizon=2., trace=True, line=True, mirror=(LENGTH,sign))
            history = r.pop("history")
            s = history[:,0]
            r.update(reflection=sign, length=LENGTH, mixture=model["NEG"])
            before = history[s <= r["front"]]
            if sign == -1:
                reference = before
                # Check the transmitted amplitude against the incident amplitude,
                # with no reference to the evolved internal-line displacement.
                delayed = s-2*LENGTH
                keep = delayed > r["closure"]+5*np.max(np.diff(s))
                incoming = CubicSpline(s,history[:,21])(delayed[keep])
                r["delayed_amplitude_error"] = np.max(abs(history[keep,12]+sign*r["eta"]*incoming))
            elif not np.array_equal(before,reference):
                raise ArithmeticError("Response to the mirror before causal contact")
            print(n,sign,r["status"],r["final_power"],r["line_energy_error"],
                  r.get("delayed_amplitude_error"),flush=True)
            rows.append(r)
    check(rows)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = calculate()
    with args.output.open("x") as fp:
        fp.write(json.dumps(results,indent=2,allow_nan=False,sort_keys=True)+"\n")
