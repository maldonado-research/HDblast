"""Draw the matched grid and zoom in on the two additional comparisons."""
from pathlib import Path
import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
INK, BLUE, TEAL, RED, GRAY = "#122d45", "#3564ae", "#007568", "#b54b2b", "#496176"


def figure(path):
    study = json.loads((ROOT/"scan/results.json").read_bytes())
    grid = study["grid"]
    plt.rcdefaults()
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,
                         "axes.labelcolor":GRAY,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#b4c4ce","xtick.color":GRAY,"ytick.color":GRAY})
    fig = plt.figure(figsize=(13,6.3),facecolor="white")
    fig.text(.057,.934,"HDblast    /    GRAVITATIONAL FEEDBACK",color=TEAL,weight="bold",fontsize=11)
    fig.text(.056,.854,"When a reflected pulse changes the source",fontsize=23,weight="bold")
    ax = fig.add_axes([.078,.246,.405,.421])
    fig.text(.057,.746,"A    Earlier turns on the original grid",fontsize=14,weight="bold")
    fig.text(.057,.702,"Time to expansion from the end of each pulse",fontsize=11,color=GRAY)
    successful = [row for row in grid if row["coupled"]["status"]=="turned"]
    failed = [row for row in grid if row["coupled"]["status"]=="fell_back"]
    ax.grid(axis="y",color="#e3eaef")
    ax.set_axisbelow(True)
    for r in successful:
        ax.vlines(r["factor"],r["coupled"]["turn"],r["fixed"]["turn"],color=GRAY,lw=1.2)
    for key, label, marker, color in (("fixed","Fixed input","o",BLUE),
                                       ("coupled","Feedback","s",TEAL)):
        ax.scatter([r["factor"] for r in successful],[r[key]["turn"] for r in successful],
                   s=43 if key=="fixed" else 27,marker=marker,color=color,label=label,zorder=3)
    ax.axhspan(3.045,3.133,color="#fbf0e9")
    ax.scatter([r["factor"] for r in failed],[3.09]*len(failed),color=RED,marker="X",s=53)
    ax.text(.37,3.09,"Field fell back in both runs",color=RED,ha="center",va="center",fontsize=10)
    ax.set(xlim=(-1.68,2.68),ylim=(3.04,3.73),yticks=[3.2,3.3,3.4,3.5,3.6,3.7],
           xticks=[-1.5,-1,-.5,0,.5,1,1.5,2,2.5])
    ax.set_xlabel("Source mixture  $f$",labelpad=7)
    ax.tick_params(length=0,pad=7)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,.13),ncol=2,frameon=False,
              handlelength=.8,fontsize=10)
    fig.text(.546,.746,"B    Two additional mixtures",fontsize=14,weight="bold")
    fig.text(.546,.702,"Each pair uses the same source settings.",fontsize=11,color=GRAY)
    for side, y in (("negative",.574),("positive",.343)):
        example = study["edges"][side]["comparison"]
        f = example["factor"]
        first,second = example["fixed"]["1"],example["coupled"]["8192"]
        if (first["status"],second["status"]) != ("turned","fell_back"):
            raise ArithmeticError("Review comparison")
        shift = (1-second["W"]/first["W"])*100
        fig.text(.546,y+0.048,f"Mixture  {f:g}",weight="bold",size=12.2)
        fig.text(.953,y+0.048,f"{shift:.3f}% less incident energy",ha="right",size=10.5,color=GRAY)
        for dy,label,value,col in [(0,"Fixed input",f"Shell turned at {first['turn']:.3f}",BLUE),
                  (-.06,"Feedback","Field fell back below the crest",RED)]:
            fig.text(.557,y+dy-.009,label,color=col,weight="bold",size=10.7)
            fig.text(.684,y+dy-.009,value,size=10.7)
        fig.add_artist(plt.Line2D([.546,.953],[y-.109]*2,color="#cedbe3",lw=1,transform=fig.transFigure))
    fig.text(.057,.098,"Both calculations let energy escape. Only the feedback calculation lets it change the incoming wave.",
             weight="bold",fontsize=11.8)
    fig.text(.057,.046,"Times are in model units. The two extra examples were selected after searching near the boundaries of the 12 successful grid points.",
             color=GRAY,fontsize=10.5)
    fig.savefig(path,dpi=150,metadata={"Software":"HDblast"})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    figure(parser.parse_args().output)
