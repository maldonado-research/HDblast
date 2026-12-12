"""Plot the energy ledger and turnaround from the published or rebuilt field records."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter


def plot(records, output):
    data = json.loads((records/"field/results.json").read_bytes())
    run = data["cases"]["center"]
    milestones = ["tail", "crest", "bounce", "radiation_equality", "late"]
    names = ["Pulse ends", "Field crosses crest", "Expansion starts", "Radiation reaches half", "Time 5,000"]
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11.5,4.65), layout="constrained",
                                  gridspec_kw={"width_ratios":[1.22,1]})
    colors = ["#147b81","#82b5b2","#565880","#c46a31"]
    shares = []
    for key in milestones:
        row = run[key]
        shares.append(np.array([row["V"], .5*row["u"]**2, row["B"], row["r"]]) / row["e"])
    left = np.zeros(len(milestones))
    for column, label, color in zip(np.array(shares).T,
                                    ["Field potential","Field motion","Particles","Radiation"],colors):
        ax.barh(names, column, height=.62, left=left, color=color, label=label)
        left += column
    for i,s in enumerate(shares):
        v = s[0] if i<3 else s[3]
        ax.text(.03 if i<3 else .97,i,f"{100*v:.2f}%" if i!=4 else "99.997%",
                color="white", ha="left" if i<3 else "right", va="center", weight="bold")
    ax.set_xlim(0,1)
    ax.invert_yaxis()
    ax.set_title("Where the energy goes", loc="left", weight="bold", pad=12)
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel("Share of local material energy")
    ax.legend(loc="upper left",bbox_to_anchor=(0,-.20),ncol=2,frameon=False,fontsize=9)
    rows = [run["tail"]]+run["trace"]+[run["bounce"]]
    rows = sorted((r for r in rows if r["t"]<=8.2),key=lambda r:r["t"])
    curve.plot([r["t"] for r in rows],[r["a"] for r in rows], lw=2.5, color=colors[0])
    point = run["bounce"]
    curve.scatter(point["t"],point["a"],color=colors[0],edgecolor="white",s=70,zorder=4)
    curve.annotate(f'Minimum radius {point["a"]:.4f}',xy=(point["t"],point["a"]),
                   xytext=(0,64),textcoords="offset points",ha="center",fontsize=10)
    curve.set_title("The shell turns outward",loc="left",weight="bold",pad=12)
    curve.set(xlabel="Time after pulse ends (model units)",ylabel="Shell radius",xlim=(0,8))
    curve.grid(axis="y",color="#d4dbde")
    for panel in (ax,curve):
        panel.spines[["top","right","left"]].set_visible(False)
        panel.tick_params(axis="y",length=0)
    fig.savefig(output,dpi=165,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    here=Path(__file__).resolve().parent
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records",type=Path,default=here)
    parser.add_argument("--output",type=Path,default=here/"storage.png")
    options=parser.parse_args()
    plot(options.records,options.output)
