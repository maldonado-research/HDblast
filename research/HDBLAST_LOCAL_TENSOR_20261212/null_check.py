"""Compare two propagators for the weighted rate of a compact angular pattern."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline

HERE = Path(__file__).resolve().parent
ECHO = "HDBLAST_TENSOR_ECHO_20261212"
N = 2048
D_NULL, D_RADIAL = 512, 384
CUTOFF = 49152
TIMES = np.array([.0136125, .01375, .0138875, .016137, .01630, .016463])
RADII = (.001, .00123, .00146)


def null(study, sign):
    orders = np.arange(D_NULL, CUTOFF + 1, D_NULL) - 1
    solver = runpy.run_path(str(study / "tensor.py"))["run"].__globals__
    solver["ELLS"] = tuple(orders)
    wave = solver["Wave"](N)

    def observe(cut):
        if cut["t"] <= .0167:
            wave(cut)

    bg = solver["background"](N, sign, observe, p=0)
    if (not np.array_equal(wave.angular[:-3], orders*(orders + 2))
            or np.any(wave.receiver[:, -3]) or np.any(wave.shear[:, -3])):
        raise ArithmeticError("Angular layout or zero-drive test failed")
    clock = bg["history"][:, 1]
    keep = (clock > .011) & (clock < .01665)
    fit = CubicHermiteSpline(clock[keep], wave.receiver[keep, :-3],
                             wave.shear[keep, :-3], extrapolate=False)
    return orders, fit(TIMES), fit(TIMES, 1)


def radial(study, sign):
    """Use a second angular grid and include all orders in the null calculation."""
    orders = np.union1d(np.arange(D_NULL, CUTOFF + 1, D_NULL),
                        np.arange(D_RADIAL, CUTOFF + 1, D_RADIAL)) - 1
    solver = runpy.run_path(str(study / "radial" / "check.py"))
    background = runpy.run_path(str(study / "tensor.py"))["background"]
    m = N // 32
    data = solver["gather"](N, sign, 0, m, background)
    data = data[:np.searchsorted(data[:, 8], .0167) + 2]
    evolve = solver["evolve"]
    evolve.__globals__["measure"] = lambda t, h: {"clock": t, "amplitude": h}
    result = evolve(data, m, 6*m, ells=orders)
    fit = CubicSpline(result["clock"], result["amplitude"], extrapolate=False)
    diagnostics = {key: float(np.max(np.abs(result[key])))
                   for key in ("jump", "wall", "buffer", "rate_error", "cfl", "reach")}
    return orders, fit(TIMES), fit(TIMES, 1), diagnostics


def compare(wave, ref, coefficients):
    orders, h, r = wave
    other, oh, other_rate, diagnostics = ref
    match = np.searchsorted(other, orders)
    if not np.array_equal(other[match], orders):
        raise ArithmeticError("Missing reference order")
    result = {"radial_diagnostics": diagnostics, "mode_differences": [], "caps": []}
    cuts = (12288, 24576, 36864, CUTOFF)
    for a, b in zip((0, *cuts[:-1]), cuts):
        keep = (orders + 1 > a) & (orders + 1 <= b)
        result["mode_differences"].append({
            "n_above": a, "n_through": b,
            "max_abs_amplitude_difference": float(abs(h - oh[:, match])[:, keep].max()),
            "max_abs_rate_difference": float(abs(r - other_rate[:, match])[:, keep].max()),
        })
    for radius, weights in coefficients.items():
        rows = []
        for limit in cuts:
            def total(ell, y, dy, step):
                idx = ((ell + 1) % step == 0) & (ell + 1 <= limit)
                return (y[:, idx]*dy[:, idx]) @ (step*weights[ell[idx]])

            v = total(orders, h, r, D_NULL)
            same = total(other, oh, other_rate, D_NULL)
            fine = total(other, oh, other_rate, D_RADIAL)
            rows.append({"n_through": limit,
                         "null_512": v.tolist(),
                         "radial_512": same.tolist(),
                         "radial_384": fine.tolist(),
                         "max_abs_difference_same_orders": float(np.max(abs(v - same))),
                         "max_abs_difference_different_orders": float(np.max(abs(v - fine)))})
        result["caps"].append({"radius": radius, "sums": rows})
    return result


def calculate(research):
    study = research / ECHO
    manifest = {
        "tensor.py": "55c77c8d6822978005f1dca9910272fa2cb580acddfd42e51d91869052a3cd24",
        "inputs.sha256": "f6f6b9e675829aa6bc132698960fb8773b28aec4de407e9dce5203784dc78f6f",
        "radial/check.py": "6dc9ce1f34a140909248e356bd95d41469afb746794f0838ba7595a3566d3976",
    }
    for name, digest in manifest.items():
        if sha256((study / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Changed input " + name)
    weights = runpy.run_path(str(HERE / "weights.py"))["weights"]
    coefficients = {a: weights(a, 192, CUTOFF) for a in RADII}
    rows = []
    for sign in (-1, 1):
        data = compare(null(study, sign), radial(study, sign), coefficients)
        rows.append({"sign": sign, **data})
    return {"steps": N, "p": 0, "times": TIMES.tolist(), "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, default=HERE.parent)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(calculate(args.research), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    else:
        print(report, end="")
