"""Plot shell pressure and the pair-energy dependence of two elastic spin-one corrections."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(study, output):
    comparison = json.loads((study / "live/COMPARISON.json").read_text())
    finest = next(row["results"] for row in comparison["higher_resolution_groups"]
                  if (row["log2_pairs"], row["steps"]) == (14, 8192))
    kernel = json.loads((study / "kernel/KERNEL.json").read_text())
    rows = [r for r in kernel["cpp_vs_four_spinors"]["rows"] if r["x"] in [2, 5, 10, 30, 60]]
    models = ["born", "phase", "K"]
    colors = ["#434e60", "#167083", "#975112"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.3, 4.25), layout="constrained")
    values = [100*finest[m]["Pmax"] for m in models]
    left.bar(range(3), values, color=colors, width=0.59)
    for index, value in enumerate(values):
        left.text(index, value+1.8, f"{value:.2f}%", ha="center", fontsize=9)
    left.axhline(100/3, lw=1.2, ls=":", color="#202428")
    left.text(1., 100/3+2, "Isotropic ultrarelativistic gas", ha="center", fontsize=9,
              color="#202428", bbox={"facecolor":"white", "edgecolor":"none", "pad":1.6})
    left.set(xticks=range(3), xticklabels=["Original", "Phase", "K-matrix"], ylim=(0,100),
             ylabel="Largest pressure / gas energy density (%)", title="Pressure at the end of the pulse")
    energy = [r["x"] for r in rows]
    for key, name, color, symbol in (("phase", "Phase", colors[1], "o"), ("K", "K-matrix", colors[2], "s")):
        right.plot(energy, [100*r[key]["quadrupole_relative_change"] for r in rows],
                   label=name, color=color, lw=1.5, marker=symbol, fillstyle="none", ms=6)
    right.set_xscale("log")
    right.set(xticks=energy, xticklabels=[str(int(x)) for x in energy],
              xlabel="Pair energy / mediator rest energy",
              ylabel="Change in angular transport cross section (%)",
              title="Deflection at selected collision energies")
    right.legend(frameon=False, loc="upper left")
    right.axhline(0, lw=.8, ls="--", color="#666")
    for ax in (left,right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=.14)
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("dressed-vector-pulse.png"))
    args = parser.parse_args()
    draw(Path(__file__).resolve().parent, args.output)
