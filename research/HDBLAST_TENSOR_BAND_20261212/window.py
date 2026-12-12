"""Follow every angular order through the stated interval of clock uncertainty."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicHermiteSpline


HERE = Path(__file__).resolve().parent
STUDY = HERE.parent/"HDBLAST_TENSOR_ECHO_20261212"
ORDERS = (2, 256, *range(1000,1049))
CENTER = .01375
WINDOW = CENTER*.99, CENTER*1.01


def span(pp):
    """Extrema on the closed window, including every knot and stationary point."""
    lo, hi = WINDOW
    if not pp.x[0] <= lo < hi <= pp.x[-1]:
        raise ArithmeticError("No coverage")
    x = np.r_[pp.x, pp.derivative().roots(extrapolate=False)]
    t = np.r_[lo, hi, x[(x > lo) & (x < hi)]]
    values = pp(t)
    if not np.isfinite(values).all():
        raise ArithmeticError("Invalid interpolant")
    return float(min(values)), float(max(values))


def study(n, p, sign):
    manifest = {"tensor.py":"55c77c8d6822978005f1dca9910272fa2cb580acddfd42e51d91869052a3cd24",
                "inputs.sha256":"f6f6b9e675829aa6bc132698960fb8773b28aec4de407e9dce5203784dc78f6f"}
    for name, digest in manifest.items():
        if sha256((STUDY/name).read_bytes()).hexdigest() != digest:
            raise ValueError("Changed input "+name)
    # Set only the order list in a private instance of the pinned solver.
    # Wave reserves three trailing control channels. Exclude them from the band.
    solver = runpy.run_path(str(STUDY/"tensor.py"))["run"]
    solver.__globals__["ELLS"] = ORDERS
    wave, bg = solver(n,sign,p=p)
    expected = np.array(ORDERS)
    if (not np.array_equal(wave.angular[:-3], expected*(expected+2))
            or np.any(wave.receiver[:, -3]) or np.any(wave.shear[:, -3])):
        raise ValueError("Changed angular layout or nonzero null drive")
    t = bg["history"][:,1]
    keep = (t > .011) & (t < .017)
    samples = []
    for j,ell in enumerate(ORDERS):
        h = CubicHermiteSpline(t[keep], wave.receiver[keep,j], wave.shear[keep,j],
                               extrapolate=False)
        q = h.derivative()
        a,b = span(h)
        m,M = span(q)
        roots = q.roots(extrapolate=False)
        nearest = min(abs(roots-CENTER))/CENTER if len(roots) else None
        samples.append(dict(ell=ell, H_min=a, H_max=b, rate_min=m, rate_max=M,
                            nearest_zero_fraction=nearest, H=float(h(CENTER)),
                            rate=float(q(CENTER))))
    failures = [v["ell"] for v in samples if v["H_min"] <= 0 or
                (v["rate_min"] <= 0 if sign == 1 or v["ell"] < 1000
                 else v["rate_max"] >= 0)]
    limit = None
    if not failures and sign == -1:
        fine = min(v["H_min"]*(-v["rate_max"]) for v in samples[2:])
        broad = max(v["H_max"]*v["rate_max"] for v in samples[:2])
        limit = (fine/broad)**.5
    exact = runpy.run_path(str(HERE/"bernstein.py"))["products"](
        t, wave.receiver, wave.shear, sign, WINDOW)
    return dict(steps=n, p=p, sign=sign, failures=failures, bernstein=exact,
                sufficient_ratio=limit, modes=samples)


def calculate(n):
    data = []
    for p in (0,1):
        for sign in (-1,1):
            row = study(n,p,sign)
            print(n,p,sign,row["failures"],row["sufficient_ratio"],flush=True)
            data.append(row)
    return dict(center=CENTER, window=list(WINDOW), rows=data)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--steps",type=int,choices=(2048,4096),required=True)
    ap.add_argument("--check",action="store_true")
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    out = calculate(args.steps)
    if args.check:
        base = json.loads((HERE/f"window-{args.steps}.json").read_text())
        compare = runpy.run_path(str(STUDY/"tensor.py"))["compare"]
        compare(base,out)
        original = json.loads((STUDY/"results.json").read_text())
        for row, stored in zip(out["rows"],base["rows"],strict=True):
            for key in ("margin_030","witness_0302_at_start"):
                value = row["bernstein"][key]
                if value is not None and not np.isclose(
                        value, stored["bernstein"][key],rtol=1e-6,atol=1e-23):
                    raise ArithmeticError("Bernstein coefficient or witness mismatch")
            bound = row["bernstein"]
            if row["failures"] or not bound["passes_030"] or bound["margin_030"] <= 0:
                raise ArithmeticError("Rate or product sign changed")
            if row["sign"] == -1:
                if row["sufficient_ratio"] < .29 or not bound["witness_0302_at_start"] > 0:
                    raise ArithmeticError("Mixture test failed")
            match, = [r for r in original["rows"] if all(
                r[k] == row[k] for k in ("steps","p","sign"))]
            for j,ell in enumerate((2,256,1024,1000,1048)):
                v = row["modes"][ORDERS.index(ell)]
                if (abs(v["H"]-match["H_epoch"][j]) > 1.e-13 or
                        abs(v["rate"]-match["epoch"][j]) > 1.e-12):
                    raise ArithmeticError("Original controls changed")
    with args.output.open("x") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
