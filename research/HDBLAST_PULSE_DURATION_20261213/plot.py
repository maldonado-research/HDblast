"""Render the two companion plots from estimates.csv. Requires Matplotlib."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base = Path(__file__).resolve().parent
mpl.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                     "svg.hashsalt": "hdblast.duration", "font.size": 10,
                     "axes.edgecolor": "#cfdee5", "axes.axisbelow": True,
                     "text.color": "#132c46", "axes.labelcolor": "#41586e",
                     "xtick.color": "#41586e", "ytick.color": "#41586e"})
data = np.loadtxt(base / "estimates.csv", delimiter=",", skiprows=1)
t = np.unique(data[:, 0])
n, energy, ratio = np.array([data[data[:, 0] == T][2, 5:8] for T in t]).T
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.25))
fig.subplots_adjust(left=.07, bottom=.15, top=.78, right=.98, wspace=.22)
for panel in (ax,bx):
    panel.grid(axis="y", color="#d8e4ea", lw=.8)
    panel.tick_params(length=0, pad=6)
    panel.set_xlabel("Pulse duration in model units", labelpad=9)
    panel.set_xscale("log", base=2)
    panel.set_xticks([8,16,32,64,128,256], ["8","16","32","64","128","256"])
    panel.set_yscale("log")
ax.set_title("Final densities", loc="left", pad=39, weight="bold")
ax.plot(t, n, "o-", color="#007669", label="Particle count")
ax.plot(t, energy, "s--", color="#bc461a", label="Excitation energy")
ax.legend(loc="lower left", bbox_to_anchor=(-.02, 1.01), frameon=False, ncol=2, fontsize=9)
bx.set_title("Particle count / local estimate", loc="left", pad=39, weight="bold")
bx.text(0, 1.055, "The peak electric field stays fixed at 0.04081.", transform=bx.transAxes)
bx.plot(t, ratio, "o-", color="#132c46")
bx.axhline(1, color="#bc461a", ls=":", lw=1.5)
bx.set_yticks([1,10,100,1000], ["1","10","100","1,000"])
bx.annotate("2,583 ×", xy=(8,ratio[0]), xytext=(11,-2), textcoords="offset points", weight="bold")
bx.annotate("1.11 ×", xy=(256,ratio[-1]), xytext=(-5,19), ha="right", textcoords="offset points", weight="bold")
fig.savefig(base / "duration.svg", metadata={"Date": None})
svg = base / "duration.svg"
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
