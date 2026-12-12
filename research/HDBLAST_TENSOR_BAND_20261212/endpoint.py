"""Optional 8192-step check of the particular two-order counterexample."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicHermiteSpline

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent/"HDBLAST_TENSOR_ECHO_20261212"


def mix(t, H, S, exponent):
    pp = CubicHermiteSpline(t,H,S,extrapolate=False)
    at = .0136125
    product = pp(at)*pp(at,1)
    if not product[0] > 0 > product[3]:
        raise ArithmeticError("Unexpected response")
    result = dict(steps=8192, p=exponent, time=at,
                  critical_weight=float(np.sqrt(-product[3]/product[0])),
                  product_030=float(product[3]+.30**2*product[0]),
                  product_0302=float(product[3]+.302**2*product[0]))
    if not result["product_030"] < 0 < result["product_0302"]:
        raise ArithmeticError("Check the two-order example")
    return result


def main():
    solver=runpy.run_path(str(STUDY/"tensor.py"))
    if solver["ELLS"][:4] != (2,256,1024,1000):
        raise ValueError("Check harmonic order")
    rows=[]
    for p in (0,1):
        wave,bg=solver["run"](8192,-1,p=p)
        rows.append(mix(bg["history"][:,1],wave.receiver,wave.shear,p))
    return rows


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    out=main()
    with args.output.open("x") as fp:
        json.dump(out,fp,indent=2,allow_nan=False)
        fp.write("\n")
