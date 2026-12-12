"""Bracket first ascent with finite pair conversion at a selected comoving momentum."""
import argparse
import json
from math import exp, log
from pathlib import Path
import runpy

from scipy.integrate import quad


# Adjacent depth trials retained after a pilot search in each preparation.
BRACKETS = {
    "cases": {
        "center": {0.005:(949,950), 0.010:(568,569)},
        "half_positive": {0.005:(947,948), 0.010:(568,569)},
    },
    "depletion": {
        "center": {0.005:(23900,23950), 0.010:(31050,31150)},
        "half_positive": {0.005:(23850,23950), 0.010:(31250,31350)},
    },
}


def evaluate_case(live, field, launch, q, depth, depletion):
    coarse, _ = live["evolve"](field,launch,4.18,q,False,depth,depletion)
    row, evaluate = live["evolve"](field,launch,4.18,q,True,depth,depletion)
    pulse = row["pulse"]
    windows = pulse["windows"]
    if row["status"] != coarse["status"] or [w["mode"] for w in windows] != [0,-1]:
        raise ArithmeticError("Check first ascent or loss of spectral access")
    error = max(abs(coarse[event][key]-row[event][key])
                for event in ("tail","exit","bounce","last") if event in row
                for key in ("phi","H","a","u","t"))
    if error > 5e-7:
        raise ArithmeticError("Depth trial did not converge")

    # Verify the in-band loss by direct quadrature, independently of the energy ledger.
    def transmitted(s):
        _, y, ray = evaluate(s)
        g, particle, power = ray[1:4]
        optical = depth*(4.7*q/y[0])/particle
        survival = 1/(1+optical) if depletion else exp(-optical)
        return 2*power*g*survival
    edge = windows[0]["end"]
    numerator = quad(transmitted,0.,edge,epsabs=2e-13,epsrel=2e-11)[0]
    unconverted = numerator/pulse["delivered"]
    balance = abs(pulse["prompt_fraction"]-windows[1]["fraction"]-unconverted)
    if balance > 2e-10 or not (0 < unconverted < windows[0]["fraction"]):
        raise ArithmeticError("Prompt radiation integral disagrees with the ODE")
    survival = unconverted/windows[0]["fraction"]
    _, first, ray = evaluate(0.)
    result = dict(depth=depth, entered=row["entered"], status=row["status"],
                  initial_exposure=depth*4.7*q/(first[0]*ray[2]),
                  equivalent_exposure=(1/survival-1 if depletion else -log(survival)),
                  eligible_fraction=windows[0]["fraction"], eligible_missed_fraction=unconverted,
                  pair_fraction=1-pulse["prompt_fraction"], edge_time=edge,
                  peak_or_exit_field=row["exit"]["phi"], exit_speed=row["exit"]["u"],
                  quadrature_error=balance, refinement_error=error)
    if row["entered"]:
        result.update(bounce_time=row["bounce"]["t"], bounce_radius=row["bounce"]["a"])
    elif not (row["exit"]["phi"] < field["Parameters"]().width and abs(row["exit"]["u"]) < 1e-9):
        raise ArithmeticError("Expected reversal below the barrier")
    return result


def calculate(research):
    live = runpy.run_path(str(Path(__file__).resolve().parents[1]/"live/check.py"))
    field = live["previous"](research)
    data = {"ratio":4.18}
    for experiment, profiles in BRACKETS.items():
        runs = data[experiment] = {}
        for name, cases in profiles.items():
            launch = field["prepare"](research, name)
            runs[name] = {}
            for q, depths in cases.items():
                a,b = [evaluate_case(live,field,launch,q,d,experiment=="depletion") for d in depths]
                if a["entered"] or not b["entered"] or a["pair_fraction"] >= b["pair_fraction"]:
                    raise ArithmeticError("Depth endpoints fail to straddle a first-ascent switch")
                runs[name][str(q)] = {"failed":a,"passed":b}
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")
