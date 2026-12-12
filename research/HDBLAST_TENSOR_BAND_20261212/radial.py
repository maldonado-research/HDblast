"""Independent interpolation check using only radial-code receiver amplitudes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy

from scipy.interpolate import CubicSpline
import numpy as np

HERE = Path(__file__).resolve().parent
band = runpy.run_path(str(HERE/"window.py"))
STUDY, ORDERS = band["STUDY"], band["ORDERS"]


def replay(n,p,sign):
    path = STUDY/"radial/check.py"
    if sha256(path.read_bytes()).hexdigest() != (
            "6dc9ce1f34a140909248e356bd95d41469afb746794f0838ba7595a3566d3976"):
        raise ValueError("Unrecognized propagation code")
    mod = runpy.run_path(str(path))
    background = runpy.run_path(str(STUDY/"tensor.py"))["background"]
    m = n//32
    data = mod["gather"](n,sign,p,m,background)
    # Replace the summary function in this private instance to retain the
    # receiver history. No boundary rates from the first code enter the spline.
    evolve = mod["evolve"]
    evolve.__globals__["measure"] = lambda t,h: dict(clock=t,metric=h)
    r = evolve(data,m,6*m,ells=ORDERS)
    if (max(abs(r["jump"])) > 2e-7 or max(abs(r["wall"])) > 1e-7
            or max(r["buffer"]) > 1e-17):
        raise ArithmeticError("Interface residuals")
    result = []
    for values in r["metric"].T:
        pp = CubicSpline(r["clock"],values,extrapolate=False)
        result.append([*band["span"](pp), *band["span"](pp.derivative())])
    return np.array(result)


def compare(row, actual):
    ref = np.array([[v[k] for k in ("H_min","H_max","rate_min","rate_max")]
                    for v in row["modes"]])
    if not np.array_equal(np.sign(ref), np.sign(actual)):
        raise ArithmeticError("Signs disagree")
    error = abs(actual-ref)
    if not (error[:,:2].max() < 1.e-12 and error[:,2:].max() < 5.e-10):
        raise ArithmeticError("Inconsistent radial check")
    limit = None
    if row["sign"] == -1:
        limit = np.sqrt(min(-actual[2:,0]*actual[2:,3])/max(actual[:2,1]*actual[:2,3]))
        if not limit > .29:
            raise ArithmeticError("Mixture threshold")
    return dict(steps=row["steps"],p=row["p"],sign=row["sign"],
                amplitude_error=error[:,:2].max(),rate_error=error[:,2:].max(),
                sufficient_ratio=limit)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    results = []
    for n in (2048,4096):
        for r in json.loads((HERE/f"window-{n}.json").read_text())["rows"]:
            results.append(compare(r, replay(n,r["p"],r["sign"])))
            print(results[-1],flush=True)
    with args.output.open("x") as fp:
        json.dump(results,fp,indent=2,allow_nan=False)
        fp.write("\n")
