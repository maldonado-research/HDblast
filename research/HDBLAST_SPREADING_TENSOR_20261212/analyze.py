"""Apply the recorded timing rule to the moving profiles and their disjoint sums."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
model = runpy.run_path(str(HERE/"spread.py"))
model["load"]()
local = model["LOCAL"]
ell = model["ORDERS"]
base = runpy.run_path(str(local/"response.py"))
times = base["WINDOWS"]["late"]
radii = np.arange(1000, 1461, 10)
masks = {"all": 192*(ell>0), "even": 384*((ell+1)%384 == 0),
         "odd": 384*((ell+1)%384 > 0), "half": 192*(ell < 24576)}


def spectrum():
    direct = base["direct_coefficients"]
    direct.__globals__["ELLS"] = ell
    coeff = np.column_stack([direct(a/1e6, 1.) for a in radii])
    weights = runpy.run_path(str(local/"weights.py"))["weights"]
    for i in (0, 23, 46):
        dense = weights(radii[i]/1e6, 192, 49151)
        np.testing.assert_allclose(coeff[:, i]**2, dense[ell], atol=2e-16, rtol=1e-9)
    return coeff**2


def summarize(file, weights):
    with np.load(file) as r:
        fine = int(r["steps"]) == 8192
        np.testing.assert_array_equal(ell[1::2] if fine else ell, r["ell"])
        if float(r["speed"]) != .5 or float(r["frozen_error"]) != 0:
            raise ValueError("Control failed")
        out = {k: r[k].item() for k in ("p", "sign", "steps", "speed", "eta_end",
                                        "min_R", "onset", "frozen_error", "cfl")}
        out["residuals"] = {k: float(abs(r[k]).max()) for k in
                            ("jump", "wall", "rate_error", "buffer")}
        fit = CubicSpline(r["t"], r["h"]*1e6, extrapolate=False)
    a, b = base["controls"](fit, times)
    negative_sign = -out["sign"]
    out["samples"] = {}
    for name, mask in masks.items():
        if fine and name in ("even","odd"):
            continue
        w = weights*mask[:, None]
        if fine:
            w = 2*w[1::2]
        numerator = base["product"](a, b, w)
        denom = base["product"](a, a, w)
        if not np.all(denom > 0):
            raise ValueError("Unresolved growth denominator")
        t = np.arange(1, 6)[:, None, None]/6
        g = np.concatenate([numerator[:1], t*numerator[:-1]+(1-t)*numerator[1:],
                            numerator[-1:]])/denom
        lo, hi = g.min(axis=(0, 1)), g.max(axis=(0, 1))
        actual = (fit(times)*fit(times, 1)) @ w
        signed = g*negative_sign
        items = []
        for i, radius in enumerate(radii):
            if signed[:, :, i].min() > 0:
                result = "pass"
            elif min(negative_sign*actual[:, i]) < 0:
                result = "fail"
            else:
                result = "unresolved"
            items.append(dict(radius_microrad=int(radius), min_growth=lo[i], max_growth=hi[i],
                              scaled_rate=actual[:, i].tolist(), status=result))
        out["samples"][name] = items
    return out


def calculate(work, n):
    weights = spectrum()
    histories = []
    for p in (0, 1):
        for s in (-1, 1):
            result = summarize(work/f"{n}-{p}-{s}.npz", weights)
            if (result["steps"], result["p"], result["sign"]) != (n, p, s):
                raise ValueError("Wrong history")
            histories.append(result)
    combined = {}
    for key in histories[0]["samples"]:
        combined[key] = {}
        for p in (0, 1):
            counts = dict(passed=[], failed=[], unresolved=[])
            for i, r in enumerate(radii):
                pair = [h["samples"][key][i]["status"] for h in histories if h["p"] == p]
                label = "failed" if "fail" in pair else ("passed" if pair == ["pass"]*2 else "unresolved")
                counts[label].append(int(r))
            combined[key][str(p)] = counts
    return dict(steps=n, times=times, combined=combined, histories=histories)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("steps", type=int, choices=(2048, 4096, 8192))
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    args.output.write_text(json.dumps(calculate(args.work, args.steps), indent=2, allow_nan=False)+"\n")
