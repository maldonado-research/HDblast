"""Plot early reservoir filling and tested late-source outcomes from regenerated records."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter


def draw(output):
    data = output.parent.parent
    early = json.loads((data/"native/results.json").read_bytes())
    late = json.loads((data/"density/results.json").read_bytes())
    teal, brick = "#276778", "#aa5633"
    fig, (left,right) = plt.subplots(1,2, figsize=(10.3,4.35), layout="constrained")
    for tag, label, color in [("gated","Coupled fields",brick),("disabled","Interaction off",teal)]:
        rows = np.asarray(early["center_fine_curves"][f"oct_mesh_center_{tag}"])
        use = rows[:,0] <= 0.07000001
        left.plot(rows[use,0], rows[use,5]/0.111, color=color, lw=2.2, label=label)
    cross = early["runs"]["oct_mesh_center_gated"]["first_saddle"]
    left.scatter(cross["time"],cross["W"]/0.111,s=30,color=brick,zorder=3)
    left.annotate("First crossing",xy=(cross["time"],cross["W"]/0.111),xytext=(.003,.34),
                  arrowprops={"arrowstyle":"->","color":"#5c6161","lw":.8},fontsize=9)
    left.set(xlabel="Shell time since the original launch",ylabel="Stored potential / plateau energy",
             title="Original pulse during reservoir filling",ylim=(-.045,1.07))
    left.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    left.legend(loc="center right",frameon=False,fontsize=9)
    for name,label,color,mark,shift in [("center","Center preparation",teal,"o",-3),
                                        ("half_positive","Positive-offset preparation",brick,"D",3)]:
        rows = late["fixed_budget"]["oct_mesh_"+name]["phase_grid"]
        phases = np.arange(8)*45
        e_folds = [rows[str(i)]["majority_efolds"] for i in range(8)]
        right.scatter(phases+shift,e_folds,label=label,marker=mark,s=42,color=color,zorder=3)
    right.set(xlabel="Source phase at the original launch (degrees)",
              ylabel="Expansion while radiation is the majority (e-folds)",
              title="Late release at fixed initial source energy",xlim=(-15,330),
              ylim=(-.07,1.29),xticks=np.arange(8)*45)
    right.axhline(1,ls="--",lw=1,color="#808989")
    right.legend(loc="center",frameon=False,fontsize=9)
    for ax in (left,right):
        ax.grid(axis="y",lw=.6,color="#dde3e3")
        ax.spines[["top","right"]].set_visible(False)
        ax.title.set_fontsize(12)
        ax.tick_params(labelsize=9)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    draw(parser.parse_args().output)
