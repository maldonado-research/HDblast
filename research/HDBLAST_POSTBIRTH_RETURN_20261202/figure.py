"""Render the returning-wave test and the scalar constraint balance."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    root = Path(__file__).resolve().parent
    bulk = json.loads((root / "bulk/results.json").read_text())["runs"]
    gravity = json.loads((root / "gravity/results.json").read_text())
    fig, (wave, balance) = plt.subplots(1, 2, figsize=(9.6, 3.75), layout="constrained")
    x = np.arange(2)
    measured, ceiling = [], []
    for name in ("a1000_quad", "a1001_quad"):
        measured.append(100*bulk[name]["matched_test_wave_peak_ratio"])
        ceiling.append(100*bulk[name]["signed_characteristic_gain"]["I_peak_over_E_peak_upper"])
    wave.bar(x, ceiling, width=.55, color="white", edgecolor="#274e70", lw=1.6, label="Upper limit for any pulse")
    wave.bar(x, measured, width=.55, color="#5285a8", label="Smooth test pulse")
    for i,value in enumerate(measured):
        wave.text(i, value-.009, f"{value:.4f}%", color="white", ha="center", fontsize=9)
    wave.set(xticks=x, xticklabels=["Original launch","0.1% stronger"], ylabel="Returned amplitude / peak wall change (%)",
             ylim=(0, .114),title="How much electric field returns?")
    handles, labels = wave.get_legend_handles_labels()
    wave.legend(handles, labels, loc="upper center", frameon=False, fontsize=8)
    baseline = gravity["a1000_quad-13-4096-70163"]["with_return"]
    values = 100*np.array([baseline[key] for key in ("delta_matter_term_over_H2_final",
                          "delta_mass_term_over_H2_final", "fractional_H2_residual_final")])
    colors = ["#5285a8","#b35b36","#3c4046"]
    balance.bar(np.arange(3), values, color=colors, width=.6)
    for i, value in enumerate(values):
        balance.text(i, value + (.45 if value>0 else -.45), f"{value:+.2f}%", ha="center",
                     va="bottom" if value>0 else "top", fontsize=9)
    balance.axhline(0, color=".35", lw=1)
    balance.set(xticks=np.arange(3),xticklabels=["Shell matter","Bulk mass","Net"],
                ylabel="Change relative to original H² (%)",ylim=(-9.2,11),
                title="Gravity balance at original launch endpoint")
    for axis in (wave,balance):
        axis.spines[["top","right"]].set_visible(False)
        axis.grid(axis="y",color=".6",alpha=.2)
        axis.set_axisbelow(True)
    fig.savefig(root/"radiation-and-gravity.png",dpi=180,facecolor="white")


if __name__ == "__main__":
    main()
