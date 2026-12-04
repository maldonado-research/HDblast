"""Draw the late coverage bound and early central-flash frequency shift."""

import argparse
import json
from pathlib import Path
import runpy

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import ScalarFormatter, MaxNLocator

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    coverage = runpy.run_path(str(HERE / "coverage/check.py"))
    parent = coverage["PARENT"]
    threshold = coverage["continuous_threshold"]
    v = json.loads((parent / "plateau.json").read_text())["plateau_potential"]
    state = next(
        x["final"]
        for x in json.loads((parent / "holdout.json").read_text())["rows"]
        if x["label"] == "oct_mesh_center"
    )
    a0 = state["a"]
    fig, (late, early) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    fractions = np.linspace(0.02, 0.993, 90)
    sites = [threshold(a0, v, q) / 1000 for q in fractions]
    late.plot(100 * fractions, sites, lw=2.5, color="#206375")
    for q, label, offset in (
        (0.5, "Half the shell", (5, -19)),
        (1 - 0.5 * np.exp(-2), "One e-fold", (0, -21)),
    ):
        n = threshold(a0, v, q) / 1000
        late.scatter(100 * q, n, color="#206375", s=25)
        late.annotate(
            label,
            (100 * q, n),
            xytext=offset,
            textcoords="offset points",
            ha="right" if q > 0.9 else "left",
            fontsize=9,
        )
    late.set(
        xlabel="Shell volume that must be reached (%)",
        ylabel="Necessary late sites (thousands)",
        title="Point sources starting at shell radius 120",
        xlim=(0, 100),
        ylim=(0, 450),
    )
    s = v * (2 + v)
    a = np.geomspace(1.001 / np.sqrt(s), 360, 250)
    shift = 1 / ((1 + v) * a + np.sqrt(s * a * a - 1))
    early.plot(a, 100 * shift, lw=2.5, color="#9b552f")
    received = 1 / ((1 + v) * a0 + np.sqrt(s * a0 * a0 - 1))
    early.scatter(a0, 100 * received, color="#9b552f", s=25)
    early.annotate(
        "0.52% at radius 120",
        (a0, 100 * received),
        xytext=(8, 18),
        bbox=dict(facecolor="white", edgecolor="none", alpha=.88, pad=1.3),
        textcoords="offset points",
        ha="right",
        fontsize=9,
    )
    early.set(
        xscale="log",
        yscale="log",
        xlabel="Shell radius at arrival (model units)",
        ylabel="Photon energy received / emitted (%)",
        title="Early central flash in pure anti-de Sitter space",
    )
    early.set_xticks([3, 10, 30, 120, 300])
    early.xaxis.set_major_formatter(ScalarFormatter())
    early.set_yticks([0.2, 1, 5, 20, 50])
    early.yaxis.set_major_formatter(ScalarFormatter())
    late.yaxis.set_major_locator(MaxNLocator(6))
    for ax in (late, early):
        ax.grid(axis="y", alpha=0.2)
        ax.spines[["right", "top"]].set_visible(False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
