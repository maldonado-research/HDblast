"""Rebuild activation.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "What the outgoing field remembers about a pulse"
site = "https://maldonado-research.github.io/HDblast/arrival/#activation"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_ACTIVATION_20261228/")
ink, grey, teal, rust = "#123448", "#405966", "#00665E", "#A53E19"
rule, mist, warm = "#CADBD8", "#EBF5F3", "#FBEFE7"
mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "text.color": ink,
                     "axes.labelcolor": ink, "xtick.color": grey, "ytick.color": grey})


def put(x, y, s, size=11, c=ink, bold=False, **kwargs):
    fig.text(x, y, s, fontsize=size, weight="bold" if bold else "normal", color=c,
             va="top", linespacing=1.42, **kwargs)


def line(y):
    fig.add_artist(mpl.lines.Line2D([.09, .91], [y, y], transform=fig.transFigure,
                                    lw=1, color=rule))


def page(n, tag, heading):
    global fig
    fig = plt.figure(figsize=(8.27, 10.8))
    put(.09, .948, "HDBLAST     /     "+tag, 10, teal, True)
    put(.91, .948, "28 DECEMBER 2026", 10, grey, True, ha="right")
    put(.088, .898, heading, 21, ink, True)
    line(.082)
    put(.09, .059, "Ricardo Maldonado", 9, grey, True)
    put(.375, .059, "Study", 9, teal, url=repo+"README.md")
    put(.495, .059, "Derivation", 9, teal, url=repo+"phase.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 4", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="phase.md"):
    put(.09, y, s, 14.5, teal, True, url=repo+link)


def finish():
    fig.canvas.draw()
    boxes = []
    for item in fig.texts:
        bb = item.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0 > .05*fig.bbox.width and bb.x1 < .95*fig.bbox.width, item.get_text()
        assert bb.y0 > .02*fig.bbox.height and bb.y1 < .98*fig.bbox.height, item.get_text()
        assert not any(bb.overlaps(prev) for prev in boxes), item.get_text()
        boxes.append(bb)
    pdf.savefig(fig)
    plt.close(fig)

def axes(xlabel, ylabel):
    ax = fig.add_axes([.173, .463, .71, .215])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=rule, lw=.7)
    ax.tick_params(length=0, pad=6, labelsize=9)
    ax.set_xlabel(xlabel, fontsize=10, labelpad=7)
    ax.set_ylabel(ylabel, fontsize=10, labelpad=7)
    return ax


import csv


def read(name):
    with (base/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

with PdfPages(base/"activation.pdf",metadata={"Title":title,"Author":"Ricardo Maldonado",
                                             "CreationDate":None}) as pdf:
    page(1,"SOURCE OR RECEIVER?","What does the field remember?")
    para(.835,"Two equal-energy pulses excite a quantum field on an expanding shell. An energy\nmeasurement can easily tell the simulations apart when the receiver also changes.\nWith identical receivers the same question becomes much harder.")
    put(.09,.726,"Chance of identifying the source from one energy measurement",10,teal,True)
    ax=axes("Threshold factor for B","Success (%)")
    tests=[r for r in read("decisions") if r["measure"]=="E"]
    k=np.arange(len(tests))
    ax.bar(k-.17,[100*float(t["accuracy"]) for t in tests],.32,bottom=0,color=rust,label="A fixed, one cut")
    ax.bar(k+.17,[50*(1+float(t["TV_vs_A_common"])) for t in tests],.32,color=teal,label="Same receiver, optimal")
    ax.set_xticks(k,["0.90252","0.91000","0.91884","1.00000"])
    ax.set_ylim(0,111)
    ax.axhline(50,color=ink,lw=1,ls="--")
    ax.set_yticks([0,25,50,75,100])
    ax.legend(frameon=False,fontsize=8,loc="upper right",bbox_to_anchor=(1.09,.94))
    section(.365,"What the 97% comparison measures","counts.md")
    para(.321,"In rust, choose A if the free conformal energy is 122 or less. A has the reference\nreceiver. The three reduced thresholds for B give at least 96.77% success on this\ngrid. In green, A and B share the indicated receiver. Even the best energy rule\nscores just 50.01% to 51.85%. The dashed line marks random guessing.")
    para(.188,"These are model probabilities for equally likely alternatives at shell radius 4.\nThe measurement accesses the entire quantum field on a simulated mean\ngeometry. No astronomical data or real detector are involved.")
    finish()

    page(2,"SWITCHING","A brief interruption in the interaction")
    para(.835,"Two receiver settings reproduce the reference change in expansion between\nradii 3.5 and 4. One keeps the interaction on through a trough in the wave.\nIn the other, a short free interval divides the response in two.")
    put(.09,.726,"The extra mass term is present above zero",10,teal,True)
    ax=axes("Receiving radius in model units","Threshold excess X")
    paths=read("paths")
    for label,color,style,legend in [("lower",teal,"-","Lower match"),("upper",rust,"--","Upper match")]:
        pts=np.array([(float(a["R"]),float(a["X"])) for a in paths if a["case"]==label])
        ax.plot(*pts.T,style,color=color,label=legend,lw=1.7)
    ax.axhline(0,color=ink,lw=1)
    ax.set_xlim(2,4)
    ax.set_xticks([2,2.5,3,3.5,4])
    ax.legend(frameon=False,fontsize=8,loc="upper right")
    section(.365,"Why counting samples can fail","fold.md")
    para(.321,"Near a threshold factor of 0.91127 the trough touches zero. Just above it the\ngap in radius grows like 2.047 times the square root of the threshold increase.\nA short enough gap can fall entirely between two numerical samples. Searching\nfor extrema within each step recovered both crossings in a near-tangent test.")
    para(.188,"The threshold moves as we change the number of harmonic levels. The law is\nlocal to the computed branch. A free interval preserves existing excitations,\nso the return to zero does not empty the field.")
    finish()

    page(3,"RELATIVE PHASE","Information that counting misses")
    para(.835,"Configurations with the same total energy can have different relative phases.\nFree evolution rotates them together. A coherent measurement can use this\ninformation even without knowing the elapsed time after the pulse.")
    put(.09,.726,"Lower threshold match shared by both sources",10,teal,True)
    ax=axes("Last harmonic level used in the coherent measurement","Success (%)")
    rows=[a for a in read("witness") if a["case"]=="lower" and a["cells"]=="320"
          and a["modes"]=="512" and a["refine"]=="1"]
    sizes=[int(a["size"]) for a in rows]
    ax.plot(np.arange(8),[100*float(t["accuracy"]) for t in rows],"o-",color=teal,
            lw=2,ms=4,label="Fixed coherent test")
    ax.axhline(float(rows[0]["number_bound"])*100,color=rust,ls="--",lw=1.7,
               label="Counting ceiling, all 512 levels")
    ax.set_xticks(np.arange(8),list(map(str,sizes)))
    ax.set_ylim(49,60)
    ax.legend(frameon=False,fontsize=8,loc="lower right")
    section(.365,"A test that survives grid changes","phase.md")
    para(.321,"At 64 levels the coherent test scores 58.67%. Any decision based on counting\neach standing wave separately is bounded above by 57.57%. Applying the same\nmeasurement on a finer grid preserves the advantage. The test assumes access\nto coherent combinations of many configurations across the sphere.")
    para(.188,"The advantage depends strongly on the receiver. At the unmodified threshold,\neven an ideal measurement with a phase reference and access to all 512 levels\nreaches only 50.12%. The comparison concerns the field alone.")
    finish()

    page(4,"LIMITS","Two checks before claiming a plasma")
    section(.824,"1   Keep the squared field nonnegative","support.md")
    para(.776,"In this model an initially empty field cannot shift the first activation through\nintrinsic vacuum fluctuations at linear order. After the pulse first excites the\nfield, the later response can be sensitive to those fluctuations.")
    para(.662,"At the threshold where the gap opens, the normalized squared field has a\nbaseline of one. The linearized quantum observable gives a width of 4.28 and\nskewness of −0.031. Any nonnegative variable with that mean and width needs\nskewness of at least 4.05 to the displayed precision.")
    put(.09,.524,"The linear result cannot supply the probability of an interruption.",11,teal,True)
    line(.477)
    section(.449,"2   Follow the full energy distribution","counts.md")
    para(.400,"Across eight simulated histories the energy distribution stays at least 0.318\nin total variation from a global thermal law at any positive temperature. This\nbound also holds after accounting for the even energy of the produced pairs.\nCollisions confined to fixed energy sectors preserve the discrepancy.")
    para(.267,"A small subsystem could still relax. The next test is to follow specific modes\nthrough interactions and expansion while tracking which phases survive and\nwhere energy goes. The wave, the material response and the initial geometry\nare assumptions. These calculations give no observational evidence that a\nhigher-dimensional event caused the Big Bang.")
    finish()
