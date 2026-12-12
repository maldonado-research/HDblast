"""Graph receiver rates for the fine grid."""
import argparse
import json
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt

HERE=Path(__file__).resolve().parent
red, teal, ink, muted = "#AF3B1B", "#006C68", "#122D43", "#436076"


def draw(path):
    rows=json.loads((HERE/"window-4096.json").read_text())["rows"]
    mpl.rcParams.update({"text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,
                         "ytick.color":muted,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.spines.left":False,"axes.edgecolor":"#c7d4df","font.size":11})
    fig=plt.figure(figsize=(11,7.2))
    fig.text(.07,.935,"HDBLAST     /     CLOCK UNCERTAINTY                                     MODEL TEST     •     4,096 STEPS",
             fontsize=10.5,color=teal,weight="bold")
    fig.text(.07,.86,"The two echoes stay distinct across 49 angular orders",fontsize=18,weight="bold")
    fig.text(.07,.81,"Each vertical bar spans every rate on the interpolated curve within 1% of receiver time 0.01375.",
             fontsize=11.5,color=muted)
    ax=fig.add_axes([.09,.235,.86,.484])
    ax.grid(axis="y",color="#e3e9ef",lw=1)
    ax.axhline(0,c=ink,lw=1)
    ax.set_axisbelow(True)
    for i,r in enumerate(rows):
        c = red if r["sign"]<0 else teal
        a = r["modes"][2:]
        x = [v["ell"] + (.14 if r["p"] else -.14) for v in a]
        ax.vlines(x,[v["rate_min"]*1e6 for v in a],[v["rate_max"]*1e6 for v in a],
                  color=c,alpha=.55 if r["p"] else 1,lw=2.3)
    ax.set(xlim=(998,1050),ylim=(-15.6,13.6),xticks=range(1000,1049,8),
           yticks=(-15,-10,-5,0,5,10),xlabel="Angular order on the source sphere")
    ax.tick_params(length=0,pad=6)
    ax.text(999,12,"Free end  /  Growing",color=teal,weight="bold")
    ax.text(999,-12.2,"Fixed end  /  Fading",color=red,weight="bold")
    fig.text(.07,.75,"Rate of change of the receiver distortion  ×  10⁶",weight="bold")
    fig.text(.07,.10,"Each pair shows a channel of constant length (left) and a channel that stretches with the source (right).",fontsize=10)
    fig.text(.07,.062,"The rates use model units per unit stress coupling. The ranges show clock uncertainty only.",color=muted,fontsize=10)
    fig.savefig(path,dpi=160)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    draw(ap.parse_args().output)
