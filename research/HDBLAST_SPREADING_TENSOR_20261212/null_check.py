"""Null-coordinate check of the spreading-pattern calculation at three times."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline

HERE = Path(__file__).resolve().parent
ECHO = HERE.parent / "HDBLAST_TENSOR_ECHO_20261212"
LOCAL = HERE.parent / "HDBLAST_LOCAL_TENSOR_20261212"
STEPS = 2048
STRIDE = 384
LIMITS = (12288, 24576, 36864, 49152)
ORDERS = np.arange(STRIDE, LIMITS[-1] + 1, STRIDE) - 1
TIMES = np.array([.016137, .01630, .016463])
RADII = (.001, .00123, .00146)
SPEED = .5


def verify_inputs():
    manifest = {
        ECHO / "tensor.py": "55c77c8d6822978005f1dca9910272fa2cb580acddfd42e51d91869052a3cd24",
        ECHO / "inputs.sha256": "f6f6b9e675829aa6bc132698960fb8773b28aec4de407e9dce5203784dc78f6f",
        ECHO / "results.json": "dd741b695254ae8d7b9be1aed913f1d41e57dc468071197c9578e0c71de3ab65",
        LOCAL / "weights.py": "362998eaa2d7fa504d488228b4f2f87d17e082c6a8ea807875e28d0955dcc3c4",
    }
    for path, digest in manifest.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Changed input " + path.name)


def conformal_step(previous, current, onset):
    """Integrate the cubic Hermite interpolant of 1/R, clipping to the onset."""
    s0, r0, v0 = previous
    s1, r1, v1 = current
    h = s1 - s0
    length = s1 - max(s0, onset)
    if not 0 < length <= h or min(r0, r1) <= 0:
        raise ArithmeticError("Invalid donor interval")

    def integrand(x):
        y = 1 - x
        return (y*y*(1 + 2*x)/r0 + x*x*(1 + 2*y)/r1
                + h*x*y*(-y*v0/r0**2 + x*v1/r1**2))

    # Two Gauss points on the possibly shortened interval, exact for a cubic.
    half = length / (2*h)
    mid = 1 - half
    d = half / np.sqrt(3.)
    return .5 * length * (integrand(mid - d) + integrand(mid + d))


def propagate(sign):
    path = ECHO / "tensor.py"
    source = path.read_text()
    anchor = "        drive[-3] = 0."
    if source.count(anchor) != 1:
        raise ValueError("Missing drive assignment")
    source = source.replace(anchor, anchor + "\n        drive[:-3] *= phase")
    solver = {"__file__": str(path), "__name__": "spreading_null"}
    exec(compile(source, str(path), "exec"), solver)
    solver["ELLS"] = tuple(ORDERS)
    wave = solver["Wave"](STEPS)
    eta = np.zeros(STEPS + 1)
    previous = None

    def observe(cut):
        nonlocal previous
        if cut["t"] > .0167:
            return
        k = cut["k"]
        s = cut["labels"][k]
        current = s, cut["R"], cut["v"]
        onset = (1 - cut["taper"]) * cut["target"]
        if s > onset:
            eta[k] = eta[k-1] + conformal_step(previous, current, onset)
            solver["phase"] = np.cos(SPEED * (ORDERS + 1) * eta[k])
        previous = current
        wave(cut)

    bg = solver["background"](STEPS, sign, observe, p=0)
    if (not np.array_equal(wave.angular[:-3], ORDERS*(ORDERS + 2))
            or np.any(wave.receiver[:, -3]) or np.any(wave.shear[:, -3])):
        raise ArithmeticError("Angular layout or zero-drive test failed")
    clock = bg["history"][:, 1]
    keep = (clock > .011) & (clock < .01665)
    fit = CubicHermiteSpline(clock[keep], wave.receiver[keep], wave.shear[keep],
                             extrapolate=False)
    # No replay is supplied, so the final control order 1024 keeps its old drive.
    control, = [row for row in json.loads((ECHO / "results.json").read_text())["rows"]
                if row["p"] == 0 and row["sign"] == sign and row["steps"] == STEPS]
    if (abs(fit(.01375)[-1] - control["H_epoch"][2]) > 1.e-13
            or abs(fit(.01375, 1)[-1] - control["epoch"][2]) > 1.e-12):
        raise ArithmeticError("Unmodulated control changed")
    eta_at_times = CubicSpline(clock[keep], eta[keep], extrapolate=False)(TIMES)
    return fit(TIMES)[:, :-3], fit(TIMES, 1)[:, :-3], eta_at_times


def coefficients():
    weights = runpy.run_path(str(LOCAL / "weights.py"))["weights"]
    return {a: STRIDE*weights(a, 192, LIMITS[-1])[ORDERS] for a in RADII}


def sums(amplitude, rate, weight):
    terms = amplitude * rate * weight
    return {str(limit): np.sum(terms[:, ORDERS < limit], axis=1).tolist()
            for limit in LIMITS}


def calculate():
    weights = coefficients()
    rows = []
    for sign in (-1, 1):
        h, dh, eta = propagate(sign)
        rows.append({"sign": sign, "eta": eta.tolist(),
                     "caps": [{"radius": a, "sums_by_n_cutoff": sums(h, dh, w)}
                              for a, w in weights.items()]})
    return {"steps": STEPS, "p": 0, "speed": SPEED, "stride": STRIDE,
            "times": TIMES.tolist(), "rows": rows}


def radial_values(path, sign, weights):
    """Use the radial study's even subgrid or re-evaluate the temporary histories."""
    if path.is_file():
        table = json.loads(path.read_text())
        np.testing.assert_array_equal(table["times"], TIMES)
        row, = [r for r in table["histories"]
                if (r["steps"], r["sign"], r["p"], r["speed"]) == (STEPS, sign, 0, SPEED)]
        return {r["radius_microrad"]/1e6: np.array(r["scaled_rate"])*1e-12
                for r in row["samples"]["even"]}
    with np.load(path / f"2048-0-{sign}.npz") as data:
        if (data["steps"], data["sign"], data["p"], data["speed"]) != (STEPS, sign, 0, SPEED):
            raise ValueError("Wrong radial history")
        idx = np.searchsorted(data["ell"], ORDERS)
        if not np.array_equal(data["ell"][idx], ORDERS):
            raise ArithmeticError("Missing radial orders")
        fit = CubicSpline(data["t"], data["h"][:, idx], extrapolate=False)
    h, dh = fit(TIMES), fit(TIMES, 1)
    return {a: np.array(sums(h, dh, w)[str(LIMITS[-1])]) for a, w in weights.items()}


def compare_radial(path, report):
    weights = {} if path.is_file() else coefficients()
    output = []
    for row in report["rows"]:
        sign = row["sign"]
        values = radial_values(path, sign, weights)
        for cap in row["caps"]:
            a = cap["radius"]
            radial = values[a]
            reference = np.array(cap["sums_by_n_cutoff"][str(LIMITS[-1])])
            output.append({"sign": sign, "radius": a, "radial": radial.tolist(),
                           "max_absolute_difference": float(np.max(abs(reference - radial))),
                           "same_sign": bool(np.all(np.sign(reference) == np.sign(radial)))})
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--radial", type=Path,
                        help="Compare saved null data to spread-2048.json or a directory of radial NPZ files")
    args = parser.parse_args()
    verify_inputs()
    if args.radial:
        result = compare_radial(args.radial, json.loads((HERE / "null.json").read_text()))
    else:
        result = calculate()
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(text, encoding="utf-8")
    else:
        print(text, end="")
