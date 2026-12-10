"""Plot the timing and transfer diagnostics from an isolated or archived replay."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def render(records, output):
    native = json.loads((records / "native/results.json").read_text())
    timing = native["timing"]
    times = [case["old_wall_event"] for case in timing["deadlines"].values()]
    fig, (clock, transfer) = plt.subplots(1, 2, figsize=(10.8, 4.4), layout="constrained")
    dark, warm, blue = "#253c50", "#ae572c", "#177382"
    for ax in (clock, transfer):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=10)

    clock.set_title("When can the source affect the shell?", loc="left", weight="bold", fontsize=13)
    clock.set_xscale("log")
    clock.set_xlim(0.0012, 1.9)
    clock.set_ylim(-0.4, 2.65)
    clock.set_yticks([])
    clock.spines["left"].set_visible(False)
    clock.grid(axis="x", which="major", color="#dfe6e9", zorder=0)
    clock.minorticks_off()
    clock.set_xticks([0.002, 0.01, 0.1, 1.0], ["0.002", "0.01", "0.1", "1.0"])
    clock.set_xlabel("Time on the receiving shell (model units, log scale)")
    clock.scatter(timing["old_radius_first_light"], 2, color=dark, s=40)
    clock.text(0.00152, 2.23, "Light from earlier launch radius  ·  0.00200", color=dark)
    clock.plot([min(times), max(times)], [1, 1], color=warm, lw=5, solid_capstyle="round")
    clock.text(0.00152, 1.23, "Earlier trigger times  ·  0.00216–0.00235", color=warm)
    clock.scatter(timing["front"], 0, color=blue, s=55, zorder=3)
    clock.text(1.4, 0.23, f'Deep source: first light  ·  {timing["front"]:.3f}', ha="right", color=blue)

    transfer.set_title("How much energy does the shell receive?", loc="left", weight="bold", fontsize=13)
    f = np.linspace(0, 1, 250)
    bound = native["bound"]["front_g"] * (1 - f / 2)
    transfer.plot(100*f, 100*bound, color=dark, label="Upper limit for any pulse shape")
    runs = [native["cases"][f"center_{fraction}"] for fraction in (0.01, 0.5, 0.9)]
    transfer.scatter([100*r["fraction"] for r in runs], [100*r["transfer_efficiency"] for r in runs],
                     s=54, color=blue, edgecolor="white", linewidth=0.8, zorder=3,
                     label="Calibrated two-mode pulse")
    transfer.annotate(f'{runs[1]["transfer_efficiency"]:.2%}', (50, 100*runs[1]["transfer_efficiency"]),
                      xytext=(5, 10), textcoords="offset points", color=blue, weight="bold")
    transfer.set(xlim=(-3, 103), ylim=(13, 37), xlabel="Each source’s initial energy sent toward shell (%)",
                 ylabel="Received / emitted energy (%)")
    transfer.grid(axis="y", color="#dfe6e9")
    transfer.legend(loc="lower left", frameon=False, fontsize=9)
    fig.savefig(output, dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=here, help="Directory containing native/results.json")
    parser.add_argument("--output", type=Path, default=here / "transport.png")
    args = parser.parse_args()
    render(args.records, args.output)
