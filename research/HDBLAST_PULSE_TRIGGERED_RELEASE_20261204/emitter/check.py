"""Dynamically emitted and reflected waves driving the metastable wall."""

import argparse
import json
import runpy
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODEL = runpy.run_path(str(HERE / "circuit.py"))
TRANSITION = runpy.run_path(str(HERE.parents[0] / "transition/check.py"))
EmitterWall = MODEL["EmitterWall"]


def finite_trial(
    state, V, energy=0.0006, frequency=4.0, coupling=2.0, phase=0.0, end=12.0
):
    p = TRANSITION["AXIAL"]
    w = EmitterWall(state, V, p, energy, frequency, coupling, phase)
    sol = w.solve(end)
    summary = TRANSITION["summarize"](w, sol, end)
    times = np.unique(np.r_[np.linspace(0, sol.t[-1], 1201), sol.t])
    states = sol.sol(times)
    source = 2 * energy * (states[12] ** 2 + states[13] ** 2)
    far, wall, repair = states[14:17]
    discrepancy = source + far + wall - repair - 2 * energy
    scale = 2 * energy + abs(far) + abs(wall) + abs(repair) + source
    if max(abs(discrepancy) / scale) > 8e-9:
        raise ArithmeticError("Pooled finite-emitter energy ledger failed")
    saddle = summary["saddle_time"]

    def ledger(t):
        y = sol.sol(t)
        return dict(
            time=float(t),
            source_energy_two_copies=2 * energy * float(y[12] ** 2 + y[13] ** 2),
            outward_far_energy=y[14],
            net_energy_sent_to_wall=y[15],
            oscillator_expansion_work=y[16],
            incident_density_fluence=y[7],
        )

    signed_input = [w.incident(t, z) for t, z in zip(times, states.T)]
    if min(signed_input) >= 0 or max(signed_input) <= 0:
        # A stopped trajectory need not sample the ringdown's first polarity change.
        if summary["status"] != "mass_zero":
            raise ArithmeticError("Missing oscillatory source field")
    return dict(
        summary=summary,
        energy_per_copy=energy,
        angular_frequency=frequency,
        coupling=coupling,
        phase=phase,
        minimum_incident=min(signed_input),
        maximum_incident=max(signed_input),
        final_ledger=ledger(sol.t[-1]),
        saddle_ledger=ledger(saddle) if saddle is not None else None,
        emitter_balance_relative_error=max(abs(discrepancy) / scale),
    )


def compute():
    V, states = MODEL["MODEL"]["inputs"]()
    runs = {}
    for label, state in states.items():
        positive = finite_trial(state, V)
        half = finite_trial(state, V, energy=0.0003)
        if positive["summary"]["after_one_majority_efold"] is None or (
            (half["summary"]["after_one_majority_efold"] is not None)
            != ("half_positive" in label)
        ):
            raise ArithmeticError("Matched source energy tests changed classification")
        runs[label] = dict(benchmark=positive, half_energy=half)
    s = states["oct_mesh_center"]
    extras = {
        label: finite_trial(s, V, **args)
        for label, args in (
            ("opposite_displacement", dict(phase=np.pi)),
            ("same_energy_fast_mode", dict(frequency=64.0)),
            ("stronger_mass_stop", dict(energy=0.002, end=2.0)),
            ("shifted_frequency", dict(frequency=8.0, coupling=3.0)),
        )
    }
    return dict(paired_runs=runs, center_controls=extras)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    path = p.parse_args().output
    result = compute()
    result["finite_flight"] = runpy.run_path(str(HERE / "delay.py"))["check"]()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
