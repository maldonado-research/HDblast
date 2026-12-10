"""Plot both finite launches with decay active at first absorption."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def render(records, path):
    runs=json.loads((records/"continuous/results.json").read_bytes())
    fig, (turn, material) = plt.subplots(1,2,figsize=(10.4,4.0), layout="constrained")
    for name, label, color in [("compact","Compact pulse","#ac532b"),
                               ("calibrated","Calibrated source","#117281")]:
        row=runs[name]
        trace=row["trace"]
        t=np.array([s["t"] for s in trace])
        a=np.array([s["a"] for s in trace])
        share=np.array([s["rad_share"] for s in trace])
        bounce=row["events"]["bounce"][0]
        x=t/bounce["t"]
        turn.plot(x[x<=2.3],a[x<=2.3]/a[0],lw=2.5,color=color,label=label)
        turn.scatter(1,bounce["a"]/a[0],s=44,color=color,edgecolor="white",zorder=3)
        material.semilogx(t[t>=.01],100*share[t>=.01],lw=2.5,color=color,label=label)
        eq=row["events"]["radiation_equals_vacuum"][0]
        material.scatter(eq["t"],50,color=color,s=40,edgecolor="white",zorder=3)
    turn.axhline(1.,color="#92a3ae",lw=1,ls="--")
    turn.set(xlim=(0,2.13),ylim=(.918,1.018),xlabel="Time since pulse end / time to minimum radius",
             ylabel="Shell radius / radius at pulse end")
    turn.set_title("Contraction and turnaround",loc="left",weight="bold")
    material.axhline(50,color="#92a3ae",lw=1,ls="--",zorder=0)
    material.set(xlim=(.01,2000),ylim=(0,104),xlabel="Time since pulse end (model units, log scale)",
                 ylabel="Radiation share of the shell material (%)")
    material.set_title("Stored energy decays into radiation",loc="left",weight="bold")
    for ax in (turn,material):
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",color="#dce5e9",lw=.7)
    turn.legend(loc="upper left",frameon=False)
    fig.savefig(path,dpi=160,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    here=Path(__file__).resolve().parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--records",type=Path,default=here)
    p.add_argument("--output",type=Path,default=here/"turnaround.png")
    args=p.parse_args()
    render(args.records,args.output)
