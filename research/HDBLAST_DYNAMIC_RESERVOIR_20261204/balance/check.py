"""Check pointwise energy transfer in the compiled two-field and Maxwell equations."""

import argparse
import cmath
import json
import math
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
BOOST = "HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/boost"
EMITTER = "HDBLAST_POLARIZATION_EMITTER_20261203/live"
GEOMETRY = "HDBLAST_CONTRACTING_CONTINUATION_20261203/live"
HEIGHT = 0.111
BARRIER = 0.0003
F = math.sqrt(12 * HEIGHT * BARRIER / (1 - 2 * BARRIER)) / 4


def step(x):
    if x.real <= 0:
        return 0.0
    if x.real >= 1:
        return 1.0
    z = 1 / (1 - x) - 1 / x
    if z.real < 0:
        return cmath.exp(z) / (1 + cmath.exp(z))
    return 1 / (1 + cmath.exp(-z))


def ramp(phi):
    return (
        step((phi - 0.004) / 0.008)
        - (0.05 / HEIGHT) * step((phi - 0.36) / 0.01)
        - (1 - 0.05 / HEIGHT) * step((phi - 0.5265) / 0.003)
    )


def potential(phi, q):
    x = q / F
    # Integral of x(x-b)(x-1), with zero value at x=1.
    return ramp(phi) * (
        HEIGHT
        + 12
        * HEIGHT
        / (1 - 2 * BARRIER)
        * x
        * x
        * (0.25 * x * x - (1 + BARRIER) * x / 3 + 0.5 * BARRIER)
    )


def axial(phi, q):
    return 4e5 * q * ramp(phi)


def gauge(phi):
    # On the retained probe states phi >= .003, the parent exponential is saturated.
    # The decreasing late gauge uses harmonic interpolation at fixed displacement.
    prepared = 0.04 + 3400 * step((phi - 0.36) / 0.01)
    progress = step((phi - 0.5265) / 0.003)
    return 1 / ((1 - progress) / prepared + progress / (0.04 + 2.5)) if progress != 0 else prepared


def gradient(function, phi, q):
    eps = 1e-22
    return (function(phi + 1j * eps, q).imag / eps, function(phi, q + 1j * eps).imag / eps)


def run(research):
    # Values before, during and after charging, preparation and the late fall.
    phis = (0.003, 0.006, 0.008, 0.010, 0.014, 0.362, 0.365, 0.368, 0.5274, 0.528)
    # Both orientations and scalar velocities are probed away from extrema.
    configurations = ((0.23, 0.07, -0.031, 0.012, -0.008), (0.71, -0.035, 0.022, -0.017, 0.013))
    states = [(phi, *c) for phi in phis for c in configurations]
    with tempfile.TemporaryDirectory(prefix="hdblast-reservoir-balance-") as tmp:
        work = Path(tmp)
        runpy.run_path(str(HERE.parent / "native/prepare.py"))["prepare"](
            research, work / "solver.cpp"
        )
        shutil.copyfile(HERE / "probe.cpp", work / "probe.cpp")
        compiler = os.environ.get("CXX", "g++")
        includes = ["-I" + str(research / d) for d in (BOOST, EMITTER, GEOMETRY)]
        command = [
            compiler,
            "-std=c++17",
            "-O2",
            *includes,
            work / "probe.cpp",
            "-o",
            work / "probe",
        ]
        subprocess.run(command, check=True)
        data = "".join(" ".join(map(str, s)) + "\n" for s in states)
        result = subprocess.run(
            [work / "probe"], input=data, text=True, capture_output=True, check=True
        )
    lines = result.stdout.splitlines()
    if len(lines) != len(states):
        raise ArithmeticError("Missing native probe records")
    errors, missing = {}, {}

    def check(name, defect, scale):
        value = abs(defect) / max(1.0, scale)
        errors[name] = max(errors.get(name, 0.0), value)

    for state, line in zip(states, lines):
        phi, x, pi, v, electric, magnetic = state
        q = F * x
        a, h, inc, radiation = 2.1, 0.12, -0.0027, 0.001
        cols = list(map(float, line.split()))
        if len(cols) != 16 or not all(map(math.isfinite, cols)):
            raise ArithmeticError("Invalid native data")
        k, e, p, dv = cols[:4]
        p0, v0, d0, _, _, _ = cols[4:10]
        pp, vv, dd, cc, rr, fill = cols[10:]
        wphi, wq = gradient(potential, phi, q)
        aphi, aq = gradient(axial, phi, q)
        dk = gauge(phi + 1j * 1e-22).imag / 1e-22
        sheet = 0.5 * k * (electric**2 + magnetic**2)
        w = potential(phi, q).real
        potential_from_energy = e - 0.5 * (v * v + pi * pi) - radiation - sheet
        check("potential", potential_from_energy - w, abs(w) + abs(e))
        check("gauge", k - gauge(phi).real, k)
        check("potential_phi", dv - wphi, abs(wphi))
        check("uncoupled_q", v0 + (3 * h + 4) * v + wq, abs(wq) + abs(v0))
        check(
            "uncoupled_phi",
            p0 + 3 * h * pi + wphi - 0.5 * dk * (electric**2 - magnetic**2),
            abs(wphi) + abs(p0) + abs(0.5 * dk * (electric**2 - magnetic**2)),
        )
        transfer_q = aq * electric * magnetic
        transfer_phi = aphi * electric * magnetic
        transfer_d = -(aq * v + aphi * pi) * magnetic
        for key, observed, expected in (
            ("q_force", vv - v0, transfer_q),
            ("phi_force", pp - p0, transfer_phi),
            ("electric_reaction", dd - d0, transfer_d),
        ):
            check(key, observed - expected, abs(expected) + abs(observed))
        check("fill_work", fill - wphi * pi, abs(fill))
        check("radiation", rr + 4 * h * radiation - 4 * v * v, abs(rr))
        sources = [
            pi * pp,
            v * vv,
            rr,
            wphi * pi,
            wq * v,
            electric * dd,
            0.5 * dk * pi * (magnetic**2 - electric**2),
            k * magnetic * (2 * cc / a - magnetic * h),
            3 * h * (e + p),
            -2 * (inc * inc - (electric - inc) ** 2),
        ]
        total = math.fsum(sources)
        scale = sum(map(abs, sources))
        check("wall_energy", total, scale)
        for name, removed in (
            ("omit_axial_phi_force", pi * transfer_phi),
            ("omit_potential_charging", pi * wphi),
        ):
            missing[name] = max(missing.get(name, 0.0), abs(total - removed) / max(1.0, scale))
    if max(errors.values()) > 3e-12 or min(missing.values()) < 1e-3:
        raise ArithmeticError(f"Local energy/negative-control test failed: {errors}, {missing}")
    return dict(
        sample_count=len(states), max_scaled_errors=errors, omitted_term_peak_defects=missing
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(run(HERE.parents[1]), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
