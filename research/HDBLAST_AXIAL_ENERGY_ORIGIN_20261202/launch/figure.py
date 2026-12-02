"""Compare two runs on common-clock and formation-time slices."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = json.loads((HERE / "results.json").read_bytes())
    selected = {r["amplitude"]: r for r in rows
                if r["mesh"] == "quad_mesh" and r["final_gauge_increment"] == 2.5}
    fields = ("field", "proper_volume_energy", "local_energy_density")
    x = np.arange(len(fields))
    fig, ax = plt.subplots(figsize=(7.4, 4.3), layout="constrained")
    for when, color, symbol, dx in (("common", "#007363", "o", -.11), ("birth", "#a23a10", "D", .11)):
        def state(amplitude):
            rec = selected[amplitude][when]
            return rec if when == "common" else rec["left"]
        ratio = [state(1.001)[k] / state(1.)[k] for k in fields]
        label = "Same shell time" if when == "common" else "Each run at its first particle formation"
        ax.scatter(x+dx, ratio, s=65, color=color, marker=symbol, label=label, zorder=3)
        for ix, value in zip(x+dx, ratio):
            ax.annotate(f"{value:.3g}×", (ix, value), xytext=(0, 8), textcoords="offset points",
                        ha="center", color=color)
    ax.set(yscale="log", ylim=(.009, 65), xlim=(-.5,2.5),
           xticks=x, xticklabels=("Comoving energy\n$a^4\\rho$", "Proper energy per unit\nangular volume $a^3\\rho$",
                                   "Local energy density\n$\\rho$"),
           ylabel="Ratio to the benchmark", title="What changes when the launch amplitude rises by 0.1%?")
    ax.axhline(1, color="#59636c", linewidth=.9)
    ax.grid(axis="y", alpha=.22)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False, ncol=2, fontsize=9)
    ax.title.set_position((.5,1.13))
    # Leave space between the figure title and the legend.
    ax.set_title(ax.get_title(), pad=37, weight="bold")
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
