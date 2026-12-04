"""Reproduce the controlled late-shell classical barrier crossings."""

import argparse
import json
import math
import runpy
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

MODEL = runpy.run_path(str(Path(__file__).with_name("model.py")))
Wall, Parameters, inputs = (MODEL[k] for k in ("Wall", "Parameters", "inputs"))
AXIAL = Parameters(excursion=0.0, axion_strength=2e5)
EVEN = Parameters(excursion=1.0, barrier=0.0002)


def summarize(w, sol, end):
    t_end = sol.t[-1]
    stop = len(sol.t_events[0]) > 0
    if not stop and t_end != end:
        raise ArithmeticError("Episode ended without a registered stop")
    times = np.unique(np.r_[sol.t, np.linspace(0, t_end, 1001)])
    states = sol.sol(times).T
    fields = np.asarray([w.background(t, y) for t, y in zip(times, states)])
    a, V, slope, k, X, S, K, dust, e, p, H, I, O, J, Pn, pump = fields.T
    n, q, v, R, B, D, u, fin, fout, work, heat, expansion = states[:, :12].T
    balance = e - e[0] - fin + fout + expansion
    if max(abs(balance)) > 2e-9 or (min(R) < -1e-12) or min(k) <= 0:
        raise ArithmeticError("Wall fluid ledger or positivity check failed")
    min_mu = min(u * a**4)
    if not stop and min_mu <= 0:
        raise ArithmeticError("Nonpositive mass during an admitted run")

    def snap(t):
        y = sol.sol(t)
        f = w.background(t, y)
        return dict(
            time=float(t),
            efolds=float(y[0]),
            radius=f[0],
            field_over_F=y[1] / w.F,
            potential_over_initial=f[1] / w.V,
            new_radiation_fraction=y[3] / f[8],
        )

    majority = sol.t_events[2]
    majority_span = 0.0
    one_efold = None
    for j in range(0, len(majority), 2):
        t = majority[j]
        until = majority[j + 1] if j + 1 < len(majority) else t_end
        span = sol.sol(until)[0] - sol.sol(t)[0]
        majority_span = max(majority_span, span)
        if span >= 1 and one_efold is None:
            one_efold = snap(
                brentq(lambda u: sol.sol(u)[0] - sol.sol(t)[0] - 1, t, until)
            )
    return dict(
        status="mass_zero" if stop else "regular_to_deadline",
        saddle_time=sol.t_events[1][0] if len(sol.t_events[1]) else None,
        first_true_well_time=sol.t_events[3][0] if len(sol.t_events[3]) else None,
        first_radiation_majority=snap(majority[0]) if len(majority) else None,
        longest_majority_efolds=majority_span,
        after_one_majority_efold=one_efold,
        maximum_q_over_saddle=max(q) / w.qb,
        minimum_mass=0.0 if stop else min_mu,
        end=snap(t_end),
        two_sided_incident_fluence=fin[-1],
        two_sided_outgoing_fluence=fout[-1],
        scalar_work_density_integral=work[-1],
        radiation_source_integral=heat[-1],
        max_absolute_energy_ledger_error=max(abs(balance)),
        minimum_kinetic_function=min(k),
    )


def bracket(initial, v, lo, hi, criterion):
    """A local sign-change bracket; no global monotonicity extrapolation."""

    def passed(amplitude):
        w = Wall(initial, v, replace(AXIAL, amplitude=amplitude))
        sol = w.solve(0.5, max_step=0.005)
        return (
            len(sol.t_events[1]) != 0
            if criterion == "saddle_before_end_of_pulse"
            else len(sol.t_events[0]) != 0
        )

    if passed(lo) or not passed(hi):
        raise ArithmeticError(
            "Initial amplitude endpoints fail to bracket the transition"
        )
    for _ in range(12):
        mid = (lo + hi) / 2
        if passed(mid):
            hi = mid
        else:
            lo = mid
    if passed(lo) or not passed(hi):
        raise ArithmeticError("Ambiguous local transition bracket")
    return [lo, hi]


def compute():
    V, rows = inputs()
    out = {}
    for name, s in rows.items():
        cases = {}
        for label, p in (("axion", AXIAL), ("gauge_kinetic", EVEN)):
            for run, amplitude in (("pulse", 2e-5), ("no_pulse", 0.0)):
                w = Wall(s, V, replace(p, amplitude=amplitude))
                res = summarize(w, w.solve(12.0), 12.0)
                if (res["after_one_majority_efold"] is not None) != (
                    run == "pulse"
                ) or res["status"] != "regular_to_deadline":
                    raise ArithmeticError("Pulse/control classification changed")
                cases[label + "_" + run] = res
        out[name] = cases
    center = rows["oct_mesh_center"]
    controls = {}
    for label, p in [
        ("neither_operator", replace(AXIAL, axion_strength=0)),
        ("axion_reversed_pulse", replace(AXIAL, amplitude=-2e-5)),
        ("gauge_reversed_pulse", replace(EVEN, amplitude=-2e-5)),
        ("axion_weak_pulse", replace(AXIAL, amplitude=1e-5)),
        ("axion_doubled_pulse", replace(AXIAL, amplitude=4e-5)),
        ("gauge_higher_barrier", replace(EVEN, barrier=0.0003)),
        ("axion_no_dissipation", replace(AXIAL, damping=0)),
    ]:
        w = Wall(center, V, p)
        controls[label] = summarize(w, w.solve(6.0), 6.0)
    boundaries = {
        key: bracket(center, V, lo, hi, key)
        for key, lo, hi in (
            ("saddle_before_end_of_pulse", 1.5e-5, 2e-5),
            ("mass_zero_before_end_of_pulse", 3e-5, 4e-5),
        )
    }
    return dict(
        pulse_duration=0.5,
        benchmark_amplitude=2e-5,
        matched_trials=out,
        finest_center_controls=controls,
        local_amplitude_brackets=boundaries,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    path = p.parse_args().output
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(compute(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
