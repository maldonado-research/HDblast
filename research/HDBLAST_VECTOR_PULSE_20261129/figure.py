"""Plot measured pressure histories and the spin-one probability test."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(study, output):
    cases = json.loads((study / "live/PULSE.json").read_text())["runs"]
    waves = json.loads((study / "spin/WAVES.json").read_text())
    band = waves["unlike_j1_real_limit_band"]
    fig, (pressure, amplitude) = plt.subplots(1, 2, figsize=(10.3, 4.25), layout="constrained")
    colors = {"pole": "#8b541e", "full": "#17697c"}
    for model, name in (("pole", "Resonance alone"), ("full", "Resonance + exchange")):
        history = cases[f"{model}-p14-n8192-s91283"]["history"]
        pressure.plot([r["time"] for r in history], [r["pressures"][-1] for r in history],
                      lw=2, color=colors[model], label=name)
    pressure.axhline(1/3, color="#535963", ls=":", lw=1.4, label="Isotropic, ultrarelativistic gas")
    pressure.set(xlabel="Shell time in model units", ylabel="Largest pressure / gas energy density",
                 title="Momentum keeps a preferred direction", ylim=(0.26, 1.025))
    pressure.legend(loc="center right", frameon=False, fontsize=9)
    data = np.asarray(waves["scan"])
    near = (data[:, 0] >= 0.967) & (data[:, 0] <= 0.998)
    amplitude.plot(data[near, 0], data[near, 1], color=colors["full"], lw=2)
    amplitude.axvspan(band["lower"], band["upper"], color="#b5533e", alpha=0.14)
    amplitude.axhline(0.5, lw=1.3, ls="--", color="#535963", label="Quantum probability limit")
    amplitude.plot(band["peak"], band["peak_real"], marker="o", ms=4, color="#953e29")
    amplitude.annotate("0.5139", (band["peak"], band["peak_real"]), xytext=(3, 6),
                       textcoords="offset points", ha="center", fontsize=9)
    amplitude.set(xlabel="Pair energy / mediator rest energy", ylabel="Largest real spin-one amplitude",
                  title="The excess occurs just below resonance", ylim=(0., 0.551))
    amplitude.legend(loc="lower left", frameon=False, fontsize=9)
    for axis in (pressure, amplitude):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=0.16)
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("narrow-vector-pulse.png"))
    options = parser.parse_args()
    draw(Path(__file__).resolve().parent, options.output)
