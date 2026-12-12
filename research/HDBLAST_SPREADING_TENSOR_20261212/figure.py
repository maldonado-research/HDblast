"""Compare the same sizes and times before and after allowing the patch to spread."""
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(__file__).resolve().parent
STILL = json.loads((ROOT.parent/"HDBLAST_LOCAL_TENSOR_20261212/response-4096.json").read_text())
MOVING = json.loads((ROOT/"spread-4096.json").read_text())
assert STILL["windows"]["late"] == MOVING["times"]
BLUE, ORANGE, INK, MUTED = "#176E82", "#B54822", "#122E42", "#456172"
fig, axes = plt.subplots(1, 2, figsize=(11, 4.75), sharey=True)
fig.subplots_adjust(left=.086, right=.981, top=.75, bottom=.21, wspace=.092)
x = np.arange(1000, 1461, 10)/1000
for j, ax in enumerate(axes):
    ax.set_title(["Pattern stays in place", "Pattern spreads at half light speed"][j],
                 color=INK, loc="left", pad=9, fontsize=12)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DFE7EC", lw=.8)
    ax.axhline(0, color=INK, lw=1)
    for sign, color in [(-1, BLUE), (1, ORANGE)]:
        if j == 0:
            profiles = [r["late"]["cases"][:47] for r in STILL["rows"] if r["sign"] == sign]
        else:
            profiles = [r["samples"]["all"] for r in MOVING["histories"] if r["sign"] == sign]
        lo = np.min([[q["min_growth"] for q in row] for row in profiles], axis=0)
        hi = np.max([[q["max_growth"] for q in row] for row in profiles], axis=0)
        assert np.allclose([q["radius_microrad"]/1000 for q in profiles[0]], x)
        ax.vlines(x+.002*sign, lo, hi, color=color, lw=1.7)
    ax.set(xlim=(.989, 1.471), ylim=(-176, 151), xticks=[1, 1.10, 1.20, 1.30, 1.40, 1.46],
           yticks=[-150, -100, -50, 0, 50, 100, 150])
    ax.tick_params(axis="both", length=0, pad=5, labelsize=9, colors=MUTED)
    ax.spines[:].set_visible(False)
axes[0].set_ylabel("Fractional growth rate", labelpad=8, fontsize=10, color=INK)
fig.text(.526, .077, "Initial source radius (milliradians)", ha="center", fontsize=10, color=INK)
fig.text(.086, .909, "A spreading source changes the timing test", fontsize=14, weight="bold", color=INK)
fig.legend([Line2D([], [], color=c, lw=4) for c in (BLUE, ORANGE)],
           ["Fixed end", "Free end"], frameon=False, ncol=2, loc="upper right",
           bbox_to_anchor=(.985, .993), fontsize=11, labelcolor=INK)
fig.text(.086, .017, "Each bar spans 0.01630 ±1% in model time and both channel laws. Rates above zero mean growth. The two colors are offset for clarity.",
         color=MUTED, fontsize=9)
fig.savefig(ROOT/"comparison.png", dpi=185, facecolor="white")
