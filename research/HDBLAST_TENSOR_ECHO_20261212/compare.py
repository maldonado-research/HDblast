"""Compare two tensor evolutions, their baselines and both predictions."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
model = runpy.run_path(str(HERE/"tensor.py"))


def mixtures(rows):
    """Worst-case low/high amplitude ratio for the common source profile."""
    limits = []
    for row in rows:
        if any(row[name][5] != 0. for name in ("epoch","H_epoch","H","shear","peak_H")):
            raise ValueError("Nonzero null entry")
        products = np.multiply(row["epoch"][:5], row["H_epoch"][:5])
        low, high = products[:2], products[2:]
        if np.any(low <= 0) or np.any(row["sign"]*high <= 0):
            raise ArithmeticError("Norm test failed")
        if row["sign"] == -1:
            limits.append(np.sqrt(-max(high)/max(low)))
    if not min(limits) > .30:
        raise ArithmeticError("Less tolerance to long angular wavelengths")
    print("Smallest critical amplitude ratio", min(limits))


def check(main, radial):
    compare = model["compare"]
    original = json.loads((HERE/"results.json").read_text())
    compare(original, main)
    mixtures(original["rows"])
    ref = json.loads((HERE/"radial/results.json").read_text())
    # The exact-wave jump is a difference of numerical derivatives. The
    # 128-cell result moves by 1.42e-13 across NumPy SIMD paths. Compare this
    # diagnostic separately and still require a tenfold reduction at each level.
    prior = float("inf")
    for a, b in zip(ref["manufactured"], radial["manufactured"], strict=True):
        ref_jump = a["error_jump"]
        jump = b["error_jump"]
        if not (0 <= jump <= prior/10 and abs(jump-ref_jump) <= 5e-13):
            raise ArithmeticError(("Vacuum junction error", jump, ref_jump))
        prior = jump
        compare({k:v for k,v in a.items() if k != "error_jump"},
                {k:v for k,v in b.items() if k != "error_jump"})
    compare(ref["rows"], radial["rows"])
    limits = dict(epoch=2e-10, peak_time=1e-7, peak_H=2e-12, H=2e-12, shear=2e-10)
    errors = {key: 0. for key in limits}
    for a, b in zip(main["rows"], radial["rows"], strict=True):
        if [a[k] for k in ("steps", "p", "sign")] != [b[k] for k in ("steps", "p", "sign")]:
            raise ValueError("Mismatched background")
        if b["ell"] != list(model["ELLS"]) or abs(a["cut"]-b["t"]) > 1e-12:
            raise ValueError("Different modes or end time")
        for key, limit in limits.items():
            err = float(np.max(np.abs(np.array(a[key][:5])-b[key])))
            if not err <= limit:
                raise ArithmeticError((key, err))
            errors[key] = max(errors[key], err)
    print("Largest absolute differences", errors)
    for data in (main, radial):
        for n in (2048, 4096):
            for p in (0, 1):
                pair = [r for r in data["rows"] if (r["steps"], r["p"]) == (n,p)]
                if [r["sign"] for r in pair] != [-1, 1]:
                    raise ValueError("Missing pair")
                for item in model["score"](*pair):
                    if not (item["timing"] and item["opposite"]):
                        raise ArithmeticError(item)
    for a,b in zip(main["rows"][:4], main["rows"][4:], strict=True):
        for key, limit in (("epoch", 4e-8), ("peak_time", 3e-6)):
            if max(abs(np.subtract(a[key],b[key]))) > limit:
                raise ArithmeticError(("Resolution change", key))
    mixtures(main["rows"])
    fine = json.loads((HERE/"fine.json").read_text())
    mixtures(fine["rows"])
    for a, b in zip(main["rows"][4:], fine["rows"], strict=True):
        if (a["sign"], a["p"], 8192) != (b["sign"], b["p"], b["steps"]):
            raise ValueError("Missing extension")
        if (max(abs(np.subtract(a["epoch"], b["epoch"]))) > 5e-9
                or max(abs(np.subtract(a["peak_time"], b["peak_time"]))) > 5e-7):
            raise ArithmeticError("Fine extension")
    print("Two methods, two resolutions, four predicted comparisons verified")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--null", type=Path, default=HERE/"results.json")
    ap.add_argument("--radial", type=Path, default=HERE/"radial/results.json")
    args = ap.parse_args()
    check(json.loads(args.null.read_text()), json.loads(args.radial.read_text()))
