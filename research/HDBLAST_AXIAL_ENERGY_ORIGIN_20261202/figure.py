"""Show energy stored in the two dominant prebirth wall fields in the local proper-volume convention."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(history, output):
    t = history["t"]
    scalar = history["scalar_energy3"]
    axial = .5 * history["a"]**3 * history["K"] * (history["X"]**2 + history["B"]**2)
    pressure_work = -history["shell_pressure3"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.4), sharey=True, gridspec_kw={"width_ratios": [1.35, 1]})
    for ax, start, title in zip(axes, [t[0], 6.22], ["From launch to particle formation", "Energy transfer near particle formation"]):
        take = t >= start
        ax.plot(t[take], pressure_work[take], color="#51636a", ls="--", lw=1.4, label="Net pressure work on shell matter")
        ax.plot(t[take], scalar[take], color="#354b96", lw=2, label="Scalar field energy")
        ax.plot(t[take], axial[take], color="#ac4217", lw=2, label="Axial electromagnetic energy")
        ax.set_xlim(start, t[-1])
        ax.set_ylim(-2.5, 77)
        ax.set_title(title, fontsize=11, loc="left")
        ax.set_xlabel("Proper time on the shell (model units)")
        ax.ticklabel_format(axis="x", useOffset=False)
        ax.grid(axis="y", color="#e5e7e8", lw=.7)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Energy per unit angular volume (model units)")
    axes[1].set_xticks([6.220, 6.230, 6.240, 6.250])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.subplots_adjust(left=.085, right=.985, top=.91, bottom=.24, wspace=.14)
    fig.savefig(output, dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history", type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    with np.load(args.history) as h:
        draw(h, args.output)
