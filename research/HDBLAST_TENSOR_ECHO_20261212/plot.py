"""Plot the pilot and the four held-out comparisons from the checked tables."""
import argparse
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
navy, gray, fixed, free = "#102d41", "#426076", "#b44220", "#006c6b"
mpl.rcParams.update({"text.color":navy, "axes.labelcolor":gray, "axes.edgecolor":"#b3c6ce",
                     "axes.spines.top":False, "axes.spines.right":False, "font.size":11,
                     "xtick.color":gray, "ytick.color":gray, "axes.spines.left":False})


def draw(path):
    data = json.loads((ROOT/"results.json").read_text())
    minus, plus, m1, p1 = data["rows"][-4:]
    fig = plt.figure(figsize=(12.4,7.1), facecolor="white")
    fig.text(.065,.934, "HDBLAST     /     TENSOR RESPONSE                                          MODEL TEST     •     4,096 STEPS",
             fontsize=11,weight="bold",color=free)
    fig.text(.065,.862,"An echo shifts the peak of a shell’s distortion",
             fontsize=20,weight="bold")
    fig.text(.065,.807, "We changed how a wave reflects inside the source. We assumed a small directional stress there sends a wave to the shell.",
             color=gray,fontsize=12)
    ax = fig.add_axes([.08,.27,.418,.394])
    bx = fig.add_axes([.64,.27,.315,.394])
    fig.text(.066,.716,"A    When does the distortion peak?",fontsize=13,weight="bold")
    fig.text(.565,.716,"B    Is it growing at the chosen time?",fontsize=13,weight="bold")
    for a in (ax,bx):
        a.set_axisbelow(True)
        a.tick_params(length=0,pad=7)
        a.grid(axis="y",color="#e0e9ee",lw=.9)
    for item, color in ((minus,fixed),(plus,free)):
        x, y, _, _, _ = np.array(item["curves"]).T
        ax.plot(x*1e3,y*1e6,color=color,lw=2.8)
        ax.scatter(item["peak_time"][2]*1e3,item["peak_H"][2]*1e6,s=74,fc=color,ec="white",zorder=5)
    ax.axvline(data["epoch_tau"]*1e3,c=navy,lw=1.1,ls="--")
    ax.set(xlim=(12,16),ylim=(.438,.530),xticks=[12,13,13.75,15,16],
           xticklabels=["12","13","13.75","15","16"], yticks=[.44,.46,.48,.50,.52])
    ax.set_xlabel("Receiver time  ×  1,000",labelpad=10)
    ax.text(.02,.94,"Amplitude  ×  10⁶",transform=ax.transAxes,fontsize=10,color=gray)
    ax.text(14.47,.520,"Free end",color=free,weight="bold")
    ax.text(12.7,.472,"Fixed end",color=fixed,weight="bold")
    bx.axvline(0,c=navy,lw=1)
    for i,(m,p,j) in enumerate([(minus,plus,3),(minus,plus,4),(m1,p1,3),(m1,p1,4)]):
        y = 3-i
        for item, color, d in ((m,fixed,-1),(p,free,1)):
            v = item["epoch"][j]*1e6
            bx.plot([0,v],[y,y],color=color,lw=2.5)
            bx.scatter(v,y,s=65,fc=color,ec="white",zorder=5)
            bx.text(v+.85*d,y,f"{v:+.1f}".replace("-","−"),ha="right" if d<0 else "left",
                    va="center",color=color,weight="bold",fontsize=10)
    bx.set(xlim=(-19,16),ylim=(-.5,3.7),yticks=range(4),
           yticklabels=["Stretch · 1048","Stretch · 1000","Constant · 1048","Constant · 1000"],
           xticks=[-15,-10,-5,0,5,10,15])
    bx.set_xlabel("Rate at time 0.01375  ×  10⁶",labelpad=10)
    bx.tick_params(axis="y", labelsize=9)
    bx.text(-13,3.47,"Falling",color=fixed,weight="bold",ha="center",fontsize=10)
    bx.text(9,3.47,"Rising",color=free,weight="bold",ha="center",fontsize=10)
    fig.text(.065,.121, "Pilot at angular order 1024, constant channel length. Dots mark peaks.",fontsize=9.1,color=gray)
    fig.text(.565,.121, "Four predictions across two channel laws and two angular orders.",fontsize=9.1,color=gray)
    fig.text(.065,.054, "All values use model units and the response per unit coupling. These are simulated distortions on the shell, with no detector data.",
             color=navy,fontsize=10.5)
    fig.savefig(path,dpi=160)


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    draw(ap.parse_args().output)
