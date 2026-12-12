"""Angular reach of a localized donor seed before the internal wave starts."""
import argparse
from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent/"HDBLAST_TENSOR_ECHO_20261212"


def bound():
    # Conservative input bounds for a conditional inequality, in AdS units.
    t, c, K = F("0.005542"), F(4), F("23.1")
    r0, r1 = F("4.69529"), F("4.69590")
    width = K*t/c
    minimum = r0-width/2
    cap = F(".00146")
    if minimum <= 0:
        raise ArithmeticError("Center can no longer be excluded")
    square = t*(width+2*(r1-r0))/(c*minimum**2)
    if not square < cap**2:
        raise ArithmeticError("Insufficient angular cap")
    # 3.14159 is below pi. Even the sum of the volumes of 1.5e9
    # such caps is below the volume of the unit three-sphere.
    fraction = 2*cap**3/(3*F("3.14159"))
    if 1_500_000_000*fraction >= 1:
        raise ArithmeticError("Volume estimate changed")
    return dict(radius_floor=float(minimum), angle_bound=sqrt(float(square)),
                cap=float(cap), volume_fraction_ceiling=float(fraction))


class EndOfSample(Exception):
    """Stop the background only after bracketing the onset."""


def sample(n, background):
    rows = []
    def record(q):
        k = q["k"]
        s = q["labels"][k]
        onset = (1-q["taper"])*q["target"]
        # C at the receiver is the minimum on each radial cut. Also
        # include the interior and the part ahead of the first return.
        lower = min(q["C"][-1], q["bp"], q["beta"]+q["v"])
        rows.append([s,q["R"],q["v"],q["a"],lower,onset])
        if s > onset+.00005:
            raise EndOfSample
    try:
        background(n,-1,record)
    except EndOfSample:
        pass
    s,R,v,a,C,onsets = np.array(rows).T
    onset = onsets[-1]
    if not s[0] == 0 < onset < s[-1]:
        raise ArithmeticError("Missing launch interval")
    end = float(CubicHermiteSpline(s,R,v)(onset))
    estimate = float(CubicSpline(s,C)(onset))
    if not (C.min() >= 4 and 1+a.max()**2 <= 23.1 and R[0] >= 4.69529
            and R[0] <= end <= 4.69590 and onset <= .005542):
        raise ArithmeticError("Sample violates assumed envelope")
    return dict(steps=n, start_R=R[0], onset_R=end, onset_s=onset,
                max_sampled_K=1+a.max()**2, min_sampled_C=C.min(),
                interpolated_C=estimate, last_sample_s=s[-1])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    model=runpy.run_path(str(STUDY/"tensor.py"))
    data = dict(conditional=bound(),samples=[sample(n,model["background"])
                                              for n in (2048,4096,8192)])
    with args.output.open("x") as file:
        json.dump(data,file,indent=2,allow_nan=False)
        file.write("\n")
