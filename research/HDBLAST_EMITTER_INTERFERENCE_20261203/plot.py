"""Plot the first-barrier source forecast and the coupled event classifications."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("response", "angles", "runs", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    response = json.loads(args.response.read_bytes())
    search = json.loads(args.angles.read_bytes())
    histories = json.loads(args.runs.read_bytes())["rows"]
    cases = [
        "reflected_minus",
        "maximum_minus",
        "original",
        "maximum_plus",
        "reflected_plus",
    ]
    labels = [
        "Reflected, −",
        "Area maximum, −",
        "Original",
        "Area maximum, +",
        "Reflected, +",
    ]
    height = response["step_height"]
    forecast = response["frozen_angular_scan"]
    by_case = {r["case"]: r for r in histories if r["grid"] == "quad_mesh"}
    if set(by_case) != set(cases):
        raise ValueError(
            "The five original preparations are required on the fourfold grid"
        )
    fig = plt.figure(figsize=(10, 4.6), layout="constrained")
    axes = fig.add_gridspec(2, 2, height_ratios=[2, 1])
    contrast = fig.add_subplot(axes[:, 0])
    theory = fig.add_subplot(axes[0, 1])
    trials = fig.add_subplot(axes[1, 1], sharex=theory)
    colors = {
        "forecast": "#875329",
        "coupled": "#194d79",
        "cross": "#146c50",
        "turn": "#9e4335",
    }

    for n, case in enumerate(cases):
        value = response["rows"][by_case[case]["label"]]
        for method, marker, color, offset in (
            ("isolated_emitter", "s", colors["forecast"], 0.09),
            ("live", "o", colors["coupled"], -0.09),
        ):
            energy = value[method]["gate_kinetic"]
            contrast.scatter(energy, n + offset, marker=marker, c=color, s=38)
    contrast.axvline(height, color="#555555", lw=1, ls="--")
    contrast.text(
        height,
        1.6,
        "Barrier height",
        ha="right",
        va="center",
        rotation=90,
        color="#555555",
        fontsize=8,
    )
    contrast.set(
        title="Five equal-energy preparations",
        xlabel="Scalar kinetic energy density at φ = 0.0005",
        yticks=np.arange(len(labels)),
        yticklabels=labels,
        ylim=(-0.55, 4.55),
    )
    contrast.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="s",
                linestyle="",
                color=colors["forecast"],
                label="Stationary forecast",
            ),
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                color=colors["coupled"],
                label="Coupled shell (4×)",
            ),
        ],
        frameon=False,
        loc="upper right",
        fontsize=8,
    )

    degrees = np.rad2deg(forecast["angle_grid"])
    theory.plot(
        degrees,
        np.array(forecast["gate_energy_minus_step"]) / height * 100,
        color=colors["forecast"],
        lw=2,
    )
    theory.axhline(0, color="#555555", lw=1)
    for theta in np.rad2deg(forecast["threshold_angles"]):
        theory.axvline(theta, color="#888", ls=":", lw=1)
        trials.axvline(theta, color="#888", ls=":", lw=1)
    theory.set(title="Predicted energy margin", ylabel="Margin above barrier (%)")
    theory.tick_params(labelbottom=False)

    for n, (mesh, label) in enumerate(
        [("double_mesh", "2×"), ("quad_mesh", "4×"), ("oct_mesh", "8×")]
    ):
        rows = search["meshes"][mesh]["trials"]
        for crossed, marker, color in [
            (True, "o", colors["cross"]),
            (False, "x", colors["turn"]),
        ]:
            angles = [np.rad2deg(r["angle"]) for r in rows if r["crossed"] == crossed]
            trials.scatter(
                angles, np.full(len(angles), n), marker=marker, color=color, s=23, lw=1
            )
    for trial in search["matched_sign_test"]["oct_mesh"].values():
        crossed = trial["crossed"]
        trials.scatter(
            np.rad2deg(trial["angle"]),
            3,
            marker="o" if crossed else "x",
            color=colors["cross"] if crossed else colors["turn"],
            s=28,
        )
    trials.set(
        xlabel="Source displacement angle (degrees)",
        yticks=[0, 1, 2, 3],
        yticklabels=["2×", "4×", "8×", "Pair, 8×"],
        ylabel="Radial grid",
        ylim=(-0.6, 3.6),
    )
    trials.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                color=colors["cross"],
                label="Crossed first barrier",
            ),
            Line2D(
                [],
                [],
                marker="x",
                linestyle="",
                color=colors["turn"],
                label="Turned back",
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.95),
        ncol=2,
        frameon=False,
        fontsize=8,
    )
    for axis in (contrast, theory, trials):
        axis.spines[["right", "top"]].set_visible(False)
        axis.grid(axis="y", alpha=0.14)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
