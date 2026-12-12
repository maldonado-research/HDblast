"""Conditional stride bounds and sampled geometry for the localized tensor response."""
import argparse
from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path
import runpy

import numpy as np


def conditional(duration, reach, stride):
    """Rational arithmetic checks. 3.14159 < pi."""
    T, b = F(duration), F(reach)
    c, K, R0, A = map(F, ('3.8', '23.1', '4.695', '4.700'))
    floor = R0-K*T/(2*c)
    if floor <= 0:
        raise ArithmeticError("Center no longer excluded")
    square = T*(K*T/c+2*(A-R0))/(c*floor**2)
    if not square < b*b or (F('.00146')+b)*stride >= F('3.14159'):
        raise ArithmeticError("Stride too large for this bound")
    return dict(duration=float(T), radius_floor=float(floor),
                reach=sqrt(float(square)), upper=float(b), stride=stride)


def sample(steps, p, sign, background):
    rows = []
    def record(q):
        k = q["k"]
        # C is minimal on the receiving face of a regular untrapped gap.
        c = min(q["C"][-1], q["bp"], q["beta"]+q["v"])
        rows.append([q["labels"][k], q["t"], q["R"], q["a"], c, q["ms"]])
    table = background(steps, sign, record, p=p)
    start = table["target"]*(1-1/3)
    s, tau, R, a, C, m = np.array(rows).T
    if np.min(np.diff(s)) <= 0 or np.min(np.diff(tau)) <= 0:
        raise ArithmeticError("Labels not monotone")
    i = np.searchsorted(s,start)-1
    j = np.searchsorted(tau,.0138875)
    if not (0 <= i < j < len(s) and s[i] <= start <= s[i+1]
            and tau[j-1] <= .0138875 <= tau[j]):
        raise ArithmeticError("Missing onset or receiver endpoint")
    min_R = min(R[i],R[i+1])
    max_K = 1+a[i:].max()**2
    if not (max_K <= 23.1 and a[i:].max() <= 4.7 and min_R >= 4.695
            and C[i:].min() >= 3.8 and m[i:].min() > 0
            and s[j]-start <= .0075 and s[-1]-start <= .0112):
        raise ArithmeticError("Background sample exceeds envelope")
    return dict(steps=steps, p=p, sign=sign, start_s=start, min_R_bracket=min_R,
                min_C=C[i:].min(), max_K=max_K, max_A=a[i:].max(),
                min_donor_mass=m[i:].min(), end_of_window_bracket_tau=tau[j],
                duration_to_bracket=s[j]-start, duration_to_end=s[-1]-start)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--research",type=Path,default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--steps",nargs="+",type=int,default=[2048,4096])
    args=ap.parse_args()
    model=runpy.run_path(str(args.research/"HDBLAST_TENSOR_ECHO_20261212"/"tensor.py"))
    result=dict(window=conditional(".0075",".002242",848),
                horizon=conditional(".0112",".003255",666),
                samples=[sample(n,p,sign,model["background"])
                         for n in args.steps for p in (0,1) for sign in (-1,1)])
    print(json.dumps(result,indent=2,allow_nan=False))
