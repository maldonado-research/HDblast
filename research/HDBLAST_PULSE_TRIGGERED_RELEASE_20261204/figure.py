"""Rebuild the finite-source trigger and radiation figure from the initial records."""

import argparse
from pathlib import Path
import runpy

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    mod = runpy.run_path(str(HERE / "emitter/check.py"))
    V, rows = mod["MODEL"]["MODEL"]["inputs"]()
    fig, (barrier, radiation) = plt.subplots(
        1, 2, figsize=(10, 4), layout="constrained"
    )
    for energy, label, color in (
        (0.0006, "Full source energy", "#276778"),
        (0.0003, "Half source energy", "#aa5633"),
    ):
        w = mod["EmitterWall"](
            rows["oct_mesh_center"], V, mod["TRANSITION"]["AXIAL"], energy, 4.0, 2.0
        )
        sol = w.solve(12.0)
        crossings = sol.t_events[1]
        times = np.linspace(0, crossings[0] if len(crossings) else 1.5, 240)
        barrier.plot(times, sol.sol(times)[1] / w.qb, lw=2.3, color=color, label=label)
        if len(crossings):
            barrier.scatter(crossings[0], 1, s=23, color=color, zorder=3)
        times = np.linspace(0, 12, 650)
        y = sol.sol(times)
        fractions = [v[3] / w.background(t, v)[8] for t, v in zip(times, y.T)]
        radiation.plot(y[0], fractions, lw=2.3, color=color, label=label)
        if len(sol.t_events[2]):
            at_majority = sol.sol(sol.t_events[2][0])[0]
            radiation.axvspan(at_majority, at_majority + 1, color=color, alpha=0.08)
            radiation.text(
                at_majority + 0.5,
                0.20,
                "One e-fold",
                ha="center",
                fontsize=9,
                color=color,
            )
    barrier.axhline(1, color="#777", ls=":", lw=1)
    radiation.axhline(0.5, color="#777", ls=":", lw=1)
    barrier.set(
        xlabel="Elapsed shell time (model units)",
        ylabel="Field displacement / barrier displacement",
        xlim=(0, 1.5),
        ylim=(-0.22, 1.12),
        title="Does the field reach the barrier?",
    )
    radiation.set(
        xlabel="Expansion since launch (e-folds)",
        ylabel="New radiation / total shell energy",
        xlim=(0, 2.1),
        ylim=(-0.04, 1.06),
        title="Where does the released energy go?",
    )
    barrier.legend(frameon=False, fontsize=9, loc="lower right")
    for ax in (barrier, radiation):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
