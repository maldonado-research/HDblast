"""Plot two load histories for a common launch and initial switch energy."""
import argparse
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np


def build(file):
    model = runpy.run_path(str(Path(__file__).with_name("switch.py")))
    exp,_ = model["inputs"]()
    colors = ["#B14117","#006E65"]
    labels = ["Ideal absorber","Internal wave channel"]
    ink = "#16334A"
    gray = "#4B687C"
    plt.rcParams.update({"font.size":12,"text.color":ink,"axes.labelcolor":gray,
                         "xtick.color":gray,"ytick.color":gray,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.spines.left":False,"axes.edgecolor":"#BCCDD6"})
    fig,(ax,bx) = plt.subplots(2,1,figsize=(11.4,7.9),sharex=True,gridspec_kw={"height_ratios":[1.2,1]})
    fig.subplots_adjust(left=.115,right=.94,top=.789,bottom=.16,hspace=.25)
    fig.text(.054,.935,"Same switch, different outcomes",fontsize=24,weight="bold")
    fig.text(.055,.886,"Each source starts with the same energy. Only the way it stores the returning wave changes.",fontsize=13)
    ax.set_ylim(-.5,1.85)
    ax.set_xlim(.63,1.75)
    ax.set_yticks([-.5,0,.5,1,1.5])
    ax.axhspan(0,1,color="#EAF1F5")
    ax.text(.65,1.14,"Fully closed",color=gray,fontsize=11)
    ax.text(.65,-.32,"Fully open",color=gray,fontsize=11)
    ax.set_ylabel("Fraction of switch travel",labelpad=10)
    bx.set_ylabel("Switch speed",labelpad=10)
    bx.set_xlabel("Source time divided by the original pulse duration",labelpad=9)
    bx.set_ylim(-.63,1.17)
    bx.set_yticks([-.5,0,.5,1])
    bx.set_xticks([.7,.85,1,1.15,1.3,1.45,1.6,1.75])
    for a in (ax,bx):
        a.axhline(0,color=gray,linewidth=1)
        a.tick_params(length=0,pad=7)
        a.axvline(1,color="#8093A2",ls=":",lw=1.6)
    ax.axhline(1,color=gray,linewidth=1)
    for line in (1,0):
        row = model["march"](exp.source(model["NEG"]),exp.p,exp.port,4096,1,exp.gap,
                             energy=.002,horizon=1.75,trace=True,line=bool(line))
        data,t = row["history"],row["target"]
        style = dict(color=colors[line],lw=2.8,ls="-" if line else (0,(5,2)))
        ax.plot(data[:,0]/t,3*data[:,5]/t-2,label=labels[line],**style)
        bx.plot(data[:,0]/t,data[:,6],**style)
        event = (row["closure"] if line else row["open_exit"])/t
        ax.plot(event,line,marker="o",color=colors[line],ms=8,mec="white",mew=1.4)
        ax.text(event+.014,line-.18 if line else line+.095,
                ("Closes" if line else "Returns to open")+f" at {event:.3f}",color=colors[line],
                weight="bold",fontsize=11)
        for time in row["reversal_times"]:
            bx.plot(time/t,0,marker="o",color=colors[line],ms=7,mec="white",mew=1.1)
    bx.text(1.19,.13,"Second reversal",color=colors[1],fontsize=11)
    bx.annotate("",xy=(1.079,.018),xytext=(1.18,.15),arrowprops=dict(arrowstyle="->",color=colors[1]))
    handles,names = ax.get_legend_handles_labels()
    fig.legend(handles[::-1],names[::-1],loc="upper left",bbox_to_anchor=(.047,.867),frameon=False,ncol=2,fontsize=12)
    fig.text(.055,.032,"HDblast   /   Model units      •      Lower mixture   −1.134765625      •      Dual interaction (+)      •      Switch budget   0.002",
             color=gray,fontsize=10.5)
    fig.savefig(file,dpi=160,metadata={"Software":"HDblast"})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    build(p.parse_args().output)
