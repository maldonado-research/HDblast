"""Check two finite-pulse mechanisms and their no-drive controls in an independent clock."""

import argparse
import json
import math
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent


def calculation():
    ref = runpy.run_path(str(HERE.parent / "transition/model.py"))
    solve = runpy.run_path(str(HERE / "logclock.py"))["solve"]
    v0, records = ref["inputs"]()
    center = records["oct_mesh_center"]
    a0 = center["a"]
    k0 = 2 * center["sheet"] / (center["B"] ** 2 + center["X"] ** 2)
    runs = {}
    for label, b, axion, sigma in (
        ("axion", 0.0003, 2e5, 0.0),
        ("gauge", 0.0002, 0.0, 1.0),
    ):
        scale = math.sqrt(12 * v0 * b / (1 - 2 * b)) / 4
        for suffix, amplitude in (
            ("no_pulse", 0.0),
            ("pulse", 2e-5),
            ("reversed", -2e-5),
        ):

            def pulse(t):
                return (
                    amplitude * math.sin(2 * math.pi * t) ** 2 if 0 < t < 0.5 else 0.0
                )

            def coupling(x):
                y = math.tanh(x / b)
                k = k0 * math.exp(sigma * y)
                return k, k * sigma * (1 - y * y) / (scale * b)

            sol, fields = solve(center, v0, b, scale, 4.0, axion, pulse, coupling, 12.0)
            params = ref["Parameters"](
                barrier=b,
                excursion=sigma,
                axion_strength=axion,
                amplitude=amplitude,
                damping=4.0,
            )
            wall = ref["Wall"](center, v0, params)
            tp = wall.solve(end=12.0)
            if len(tp.t_events[0]) or tp.t[-1] < 12.0:
                raise ArithmeticError("Reference chart ended early")
            if bool(len(sol.t_events[0])) != bool(len(tp.t_events[1])):
                raise ArithmeticError("Inconsistent saddle crossing")
            if bool(len(sol.t_events[1])) != bool(len(tp.t_events[2])):
                raise ArithmeticError("Inconsistent radiation crossing")
            row = {}
            for label_event, i, j in (("saddle", 0, 1), ("radiation_majority", 1, 2)):
                if not len(sol.t_events[i]):
                    row[label_event] = None
                    continue
                n = sol.t_events[i][0]
                t = sol.y_events[i][0, 0]
                if (
                    abs(tp.t_events[j][0] - t) > 2e-7
                    or abs(tp.y_events[j][0, 0] - n) > 2e-7
                ):
                    raise ArithmeticError("Independently timed crossing disagrees")
                row[label_event] = dict(proper_time=t, efolds=n)
            sampled = []
            for n in np.linspace(0, sol.t[-1], 401):
                y = sol.sol(n)
                t, x = y[:2]
                actual = fields(n, y)
                a, radiation, e = actual.radius, actual.radiation, actual.energy
                inferred_u = actual.mass_density
                direct_u = y[7] * math.exp(-4 * n)
                v = tp.sol(min(t, 12.0))
                ref_e = wall.background(min(t, 12.0), v)[8]
                if (
                    abs(inferred_u - direct_u) > 6e-9
                    or abs(n - v[0]) > 2e-7
                    or abs(x - v[1] / scale) > 1e-5
                    or abs(radiation / e - v[3] / ref_e) > 3e-6
                    or abs(y[7] * a0**4 - v[6] * a**4) > 2e-4 * (1 + abs(y[7] * a0**4))
                ):
                    raise ArithmeticError(
                        f"Independent state mismatch in {label} at t={t}: "
                        f"gravity difference={inferred_u-direct_u:g}, scalar difference={x-v[1]/scale:g}, "
                        f"radiation-fraction difference={radiation/e-v[3]/ref_e:g}, "
                        f"mass difference={(direct_u-v[6])*a**4:g}"
                    )
                sampled.append(y[7] * a0**4)
            if min(sampled) <= 0:
                raise ArithmeticError("Mass became nonpositive")
            end = sol.y[:, -1]
            last = fields(sol.t[-1], end)
            row.update(
                end_efolds=sol.t[-1],
                end_radiation_share=last.radiation / last.energy,
                radiation_majority_efolds_to_end=(
                    sol.t[-1] - row["radiation_majority"]["efolds"]
                    if row["radiation_majority"]
                    else 0.0
                ),
                positive_mass_at_all_samples=True,
            )
            if len(tp.t_events[2]) not in (0, 1):
                raise ArithmeticError(
                    "A later majority crossing breaks the stated continuous interval"
                )
            runs[label + "_" + suffix] = row
    verify_emitter = runpy.run_path(str(HERE / "emitter.py"))["verify"]
    params = ref["Parameters"](
        barrier=0.0003, excursion=0.0, axion_strength=2e5, damping=4.0
    )
    runs["finite_emitter"] = verify_emitter(solve, center, v0, params)
    return runs


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(calculation(), sort_keys=True, indent=2, allow_nan=False) + "\n"
    )
