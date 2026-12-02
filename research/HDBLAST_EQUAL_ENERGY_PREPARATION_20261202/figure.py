"""Draw the prescribed source profiles and the width-scan outcomes on the finest grid."""

import argparse
import json
from pathlib import Path
import runpy

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

SOURCE = runpy.run_path(str(Path(__file__).resolve().parent / "emitter/check.py"))
profile, STOP = SOURCE["profile"], SOURCE["STOP"]


def read(directory, component):
    return json.loads((directory / component / "results.json").read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-dir", type=Path, default=Path(__file__).resolve().parent
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cases = read(args.results_dir, "shape")["cases"]
    finest = next(
        case for case in cases if case["mesh"] == "quad_mesh" and case["amplitude"] == 1
    )
    matched = finest["runs"]["centroid_matched"]
    warp = matched["warp"]
    delay = matched["onset"] / finest["support_duration"]
    centroid = (
        finest["runs"]["forward"]["emitter"]["energy_centroid"]
        / finest["support_duration"]
    )
    scan = [
        row
        for row in read(args.results_dir, "scan")["rows"]
        if row["mesh"] == "quad_mesh" and row["onset"] == 0
    ]
    budgets = sorted({row["budget_amplitude"] for row in scan})
    widths = sorted({row["width_factor"] for row in scan})
    lookup = {(row["budget_amplitude"], row["width_factor"]): row for row in scan}

    fig, (source, outcomes) = plt.subplots(
        1,
        2,
        figsize=(10.8, 3.7),
        gridspec_kw={"width_ratios": [1, 1.32]},
        layout="constrained",
    )
    clock = np.linspace(0.0, 1.0 + delay, 800)
    phase = clock - delay
    forward = profile(STOP * clock)
    reversed_field = (1 + warp * (1 - 2 * phase)) * profile(
        STOP * (1 - phase) * (1 - warp * phase)
    )
    source.plot(
        clock, forward / forward.max(), color="#176375", lw=2.4, label="Original"
    )
    source.plot(
        clock,
        reversed_field / forward.max(),
        color="#a34718",
        lw=2.4,
        ls="--",
        label="Delayed reversal",
    )
    source.axvline(centroid, color="#655f59", ls=":", lw=1.4, label="Mean time")
    source.set(
        xlabel="Source proper time / pulse duration",
        ylabel="Field / original peak",
        xlim=(0, 1.0 + delay),
        ylim=(0, 1.07),
        title="Profiles with the same mean emission time",
    )
    source.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=3,
        fontsize=8,
    )
    source.spines[["right", "top"]].set_visible(False)
    for y, budget in enumerate(budgets):
        for x, width in enumerate(widths):
            row = lookup[budget, width]
            birth = row["birth"]
            color = "#216d76" if birth else "#ebe9e2"
            fill = "white" if birth else "#48463f"
            outcomes.add_patch(
                Rectangle(
                    (x - 0.48, y - 0.44), 0.96, 0.88, facecolor=color, edgecolor="none"
                )
            )
            label = f't = {birth["left"]["t"]:.2f}' if birth else "cutoff"
            outcomes.text(x, y, label, color=fill, ha="center", va="center", fontsize=9)
    outcomes.set(
        xlim=(-0.5, len(widths) - 0.5),
        ylim=(len(budgets) - 0.5, -0.5),
        xticks=range(len(widths)),
        xticklabels=[f"{100*(w-1):+.1f}%" if w != 1 else "0%" for w in widths],
        yticks=range(len(budgets)),
        yticklabels=[f"A = {a:g}" for a in budgets],
        xlabel="Change in original pulse duration",
        title="First charged particles on the finest grid",
    )
    outcomes.tick_params(length=0)
    outcomes.spines[:].set_visible(False)
    outcomes.text(
        0.5,
        -0.24,
        "Times use model units. Cutoff is the shell radius a = 120.",
        transform=outcomes.transAxes,
        ha="center",
        fontsize=8.5,
    )
    args.output.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(args.output, dpi=170, metadata={"Software": "HDblast"})


if __name__ == "__main__":
    main()
