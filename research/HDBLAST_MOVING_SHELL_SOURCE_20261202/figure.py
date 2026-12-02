"""Plot the independent source decomposition. Source data come from origin/results.json."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

ROOT = Path(__file__).resolve().parent


def main():
    launches = json.loads((ROOT / "origin/results.json").read_text())["launches"]
    original = np.array(launches["a1000_quad"]["series"])
    stronger = np.array(launches["a1001_quad"]["series"])
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.3,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4), layout="constrained")
    total, emitter, wall, initial = "#177070", "#a04b13", "#324b83", "#805d80"
    for ax, data, limit, scale in zip(
        axes, [original, stronger], [0.03, 0.8], [1e3, 1e5], strict=True
    ):
        t = data[:, 0]
        mask = t <= limit
        ax.plot(
            t[mask],
            scale * data[mask, 4],
            color=total,
            linewidth=3.4,
            label="All incoming radiation",
        )
        ax.set_xlim(0, limit)
        ax.set_ylim(bottom=0)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dde3e5", linewidth=0.8)
        ax.set_xlabel("Time after first particle formation (model units)")
    mask = original[:, 0] <= 0.03
    axes[0].plot(
        original[mask, 0],
        1e3 * original[mask, 2],
        color=emitter,
        linestyle="--",
        linewidth=2.2,
        label="Outer source alone",
    )
    axes[0].set_title("Original launch · pulse arrival", loc="left", fontweight="bold")
    axes[0].set_ylabel(r"Incoming field magnitude ($10^{-3}$ model units)")
    axes[1].plot(
        stronger[:, 0],
        1e5 * stronger[:, 3],
        color=wall,
        linestyle="--",
        linewidth=1.9,
        label="Radiation from the shell alone",
    )
    axes[1].plot(
        stronger[:, 0],
        1e5 * stronger[:, 1],
        color=initial,
        linestyle=":",
        linewidth=1.5,
        label="Fields present at formation alone",
    )
    axes[1].set_title(
        "Stronger launch · outer source off", loc="left", fontweight="bold"
    )
    axes[1].set_ylabel(r"Incoming field magnitude ($10^{-5}$ model units)")
    for ax in axes:
        ax.legend(
            loc="upper center", bbox_to_anchor=(0.5, -0.19), frameon=False, fontsize=9
        )
    fig.savefig(
        ROOT / "moving-source.png",
        dpi=170,
        metadata={"Software": "HDblast moving source"},
    )
    plt.close(fig)


if __name__ == "__main__":
    main()
