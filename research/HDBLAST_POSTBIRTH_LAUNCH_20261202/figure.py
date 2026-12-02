"""Plot matched-age kinetic energy and directional pressures on the finest radial grid."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    folder = Path(__file__).resolve().parent
    raw = json.loads((folder / "particles/results.json").read_text())
    frames = json.loads((folder / "frame/results.json").read_text())
    budgets = json.loads((folder / "budget/results.json").read_text())
    fig, (energy, pressure) = plt.subplots(1, 2, figsize=(9.2, 3.8), layout="constrained",
                                          gridspec_kw={"width_ratios": [1.35, 1]})
    colors = ["#235782", "#ac491e"]
    labels = ["Original", "0.1% stronger"]
    positions = np.arange(3)
    for i, (launch, color, label) in enumerate(zip(["a1000_quad", "a1001_quad"], colors, labels)):
        time_row = next(r for r in raw["rows"] if r["history"] == launch and "series" in r)
        points = np.asarray(time_row["series"], dtype=float)
        energy.plot(points[:, 0], points[:, 3], color=color, label=label, lw=2.1)
        energy.plot(*points[-1, [0, 3]], "o", color=color, ms=4)
        frame = next(r for r in frames["rows"] if r["history"] == launch and "matched_expansion" in r)
        ps = frame["pooled"]["rest_principal_pressures_over_rest_energy"]
        pressure.bar(positions+(i-.5)*.36, ps, width=.36, color=color)
    bound = budgets["a1001_quad"]["full_interval_combined_ceiling"]["upper_bound"]
    energy.axhline(bound, color=colors[1], lw=1.2, ls="--", label="Stronger launch ceiling")
    energy.set(xlim=(0, .82), ylim=(0, None), xlabel="Shell time since first formation (model units)",
               ylabel="Local kinetic energy density (model units)", title="Energy in charged particles")
    energy.legend(frameon=False, fontsize=8, loc="upper right")
    pressure.set(xticks=positions, xticklabels=["Smallest", "Middle", "Largest"],
                 xlabel="Principal pressure at the endpoint", ylabel="Pressure / gas energy density",
                 title="Directions of particle motion", ylim=(0, 1.06))
    for index in (0, 1):
        pressure.text(index + .18, .018, "<0.001", ha="center", fontsize=7, color=colors[1])
    pressure.axhline(1/3, color="#666666", lw=1, ls=":")
    pressure.text(0, .36, "Hot isotropic limit", fontsize=8, color="#555555")
    for ax in (energy, pressure):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", color="#777777", alpha=.14)
        ax.set_axisbelow(True)
    fig.savefig(folder / "particles-after-formation.png", dpi=190, facecolor="white")


if __name__ == "__main__":
    main()
