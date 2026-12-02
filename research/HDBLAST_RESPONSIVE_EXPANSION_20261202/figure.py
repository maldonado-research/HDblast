"""Plot the matched 8,192-step runs and the noncontracting-shell bound."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np


ROOT = Path(__file__).resolve().parent


def trajectory(rows, history, control):
    row, = (r for r in rows if r["history"] == history and r["control"] == control
            and r["steps"] == 8192 and r["log2_pairs"] == 13 and r["seed"] == 70163)
    return dict(zip(row["series_columns"], np.array(row["series"]).T, strict=True))


def main():
    rows = json.loads((ROOT / "live/results.json").read_text())["rows"]
    fixed = trajectory(rows, "a1000_quad", "fixed")
    original = trajectory(rows, "a1000_quad", "live")
    stronger = trajectory(rows, "a1001_quad", "live")
    if not np.array_equal(fixed["age"], original["age"]):
        raise ValueError("The two original-launch runs have different sample times")
    limits = json.loads((ROOT / "ceiling/results.json").read_text())
    upper = limits["a1001_quad"]["noncontracting"]["uniform_upper"]

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), layout="constrained")
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dce1e5", linewidth=0.8)
        ax.set_xlabel("Time since first particle formation (model units)")
        ax.set_xlim(0, 0.8)
        ax.xaxis.set_major_locator(MaxNLocator(5))
    colors = ["#126668", "#9a481e"]
    for key, name, color, linestyle in zip(["H", "radius"], ["Expansion rate H", "Radius"],
                                          colors, ["-", "--"], strict=True):
        shifts = 100 * (original[key] / fixed[key] - 1)
        axes[0].plot(original["age"], shifts, label=f"{name}  ({shifts[-1]:+.3f}% at end)",
                     color=color, linestyle=linestyle, linewidth=2.4)
    axes[0].set_title("Original launch", loc="left", fontweight="bold")
    axes[0].set_ylabel("Change from the prescribed expansion")
    axes[0].yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=1))
    axes[0].legend(loc="upper left", frameon=False)
    for row, name, color in zip([original, stronger], ["Original pulse", "0.1% stronger pulse"],
                                colors, strict=True):
        axes[1].plot(row["age"], row["local_kinetic_density"], label=name,
                     color=color, linewidth=2.4)
    axes[1].axhline(upper, color="#52596b", linestyle=":", linewidth=2,
                    label="Stronger-pulse upper limit")
    axes[1].set_title("Particle energy as the shell expands", loc="left", fontweight="bold")
    axes[1].set_ylabel("Local kinetic energy density (model units)")
    axes[1].set_ylim(bottom=0)
    axes[1].legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none",
                   fontsize=9)
    fig.savefig(ROOT / "responsive-expansion.png", dpi=170,
                metadata={"Software": "HDblast responsive expansion"})
    plt.close(fig)


if __name__ == "__main__":
    main()
