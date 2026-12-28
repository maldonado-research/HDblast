"""Rebuild delay.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Can a passive receiver hide the origin of a pulse?"
site = "https://maldonado-research.github.io/HDblast/arrival/#receiver-delay"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_RECEIVER_DELAY_20261228/")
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
    put(.495, .059, "Derivation", 9, teal, url=repo+"model.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 4", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="model.md"):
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
    ax.grid(axis="y", color=rule, lw=.7)
    ax.tick_params(length=0, pad=6, labelsize=9)
    ax.set_xlabel(xlabel, fontsize=10, labelpad=7)
    ax.set_ylabel(ylabel, fontsize=10, labelpad=7)
    return ax


import csv

with (base/"profiles.csv").open() as stream:
    rows=list(csv.DictReader(stream))


def trace(key,col):
    return np.array([float(x[col]) for x in rows if x["law"]==key])


blue="#315BA3"
r=trace('direct','R')
with PdfPages(base/"delay.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                         "CreationDate":None}) as pdf:
    page(1,"RADIATION","Can the receiver hide the pulse’s origin?")
    para(.83,"Two emitters start with the same energy. Their waves arrive at an expanding\n"
             "shell. At radius 3.75 the normalized radiation density can be higher for A or\n"
             "higher for B, depending on how the receiving shell handles energy.")
    put(.09,.722,"Immediate",10,teal,True)
    put(.35,.722,"Half stored",10,rust,True)
    put(.63,.722,"Wave memory",10,blue,True)
    ax=axes("Receiver radius","A relative to B (%)")
    ax.axhline(0,color=grey,lw=.8)
    ax.axvline(3.75,color=grey,lw=.8,ls=":")
    for key,col,style in [('direct',teal,'-'),('half',rust,'--'),('phase',blue,'-.')]:
        y=trace(key,'D')
        ax.plot(r,y,color=col,lw=2,ls=style)
        ax.scatter([3.75],[y[75]],c=col,s=32)
    ax.set_xlim(3,4)
    ax.set_xticks(np.linspace(3,4,5))
    section(.373,"At radius 3.75")
    para(.325,"The immediate response gives +0.106%. Holding half the available power\n"
              "for later heating gives +0.072%. A filter that changes the phase of the\n"
              "returned wave gives −0.047%. Its steady power reflectance is unchanged.")
    para(.217,"Each density is divided by its own value at radius 3. The curves compare\n"
              "these ratios on a 320-cell grid. They describe a model in five dimensions.\n"
              "The calculation assumes a conversion law and contains no observations.")
    finish()

    page(2,"ENERGY BUDGET","When the shell controls the signal")
    para(.83,"Let the shell store all the available power. Give it a ceiling on how much\n"
             "it can release into radiation. If both stores can keep up, the ceiling alone\n"
             "determines the density at a given radius, even before normalization.")
    put(.09,.722,"Immediate B",10,blue,True)
    put(.35,.722,"Fitted A and B",10,teal,True)
    put(.63,.722,"Simple ceiling",10,rust,True)
    ax=axes("Receiver radius","Radiation density × 1,000")
    ax.plot(r,1000*trace('direct','rhoB'),color=blue,lw=3.5)
    ax.plot(r,1000*trace('fit','rhoA'),color=teal,lw=2,ls='--')
    ax.plot(r,1000*trace('fit','rhoB'),color='white',lw=.8,ls=':')
    ax.plot(r,1000*trace('simple','rhoA'),color=rust,lw=2)
    ax.set_xlim(3,4)
    ax.set_xticks(np.linspace(3,4,5))
    section(.373,"Two distinct tests","reserve.md")
    para(.325,"A simple ceiling gives a new curve for both emitters. Its peak near radius\n"
              "3.996 follows from the chosen law. The second ceiling was deliberately\n"
              "fitted to the original B simulation. The top curves overlap at this scale.")
    para(.217,"At radius 4 in the fitted A run, the receiver has taken in about 0.23952\n"
              "energy units per solid angle. About 0.17667 is radiation, 0.05517 went\n"
              "into work, 0.00768 remains stored and less than 0.000001 was returned.")
    finish()

    page(3,"FAILURE TESTS","A shortfall can leave a lasting trace")
    para(.83,"Stored energy cannot be released faster than the model allows. At each\n"
             "moment, compare the prescribed power with the maximum possible power,\n"
             "the release rate times the current reserve. The smaller value sets the output.")
    put(.09,.722,"Fitted law at rate 64",10,teal,True)
    put(.52,.722,"Same law at rate 32",10,rust,True)
    ax=axes("Receiver radius","A relative to B (%)")
    ax.plot(r,trace('fit','D'),color=teal,lw=2)
    ax.plot(r,trace('slow','D'),color=rust,lw=2,ls='--')
    ax.set_xlim(3,4)
    ax.set_xticks(np.linspace(3,4,5))
    section(.373,"The failure happens before the graph begins","checks.md")
    para(.325,"At rate 32 both preparations fall short near radius 2.93. They recover,\n"
              "but the accumulated deficit survives. Even after normalization at 3,\n"
              "the curves differ by about 0.046% at 3.75.")
    para(.217,"The simulated rate needed to maintain the fitted curve through radius 4\n"
              "is about 35 for A and 36 for B. These estimates come from sampled times.\n"
              "Even at rate 64, A falls short near 4.178 after the fitted interval ends.")
    finish()

    page(4,"GRAVITY","Look for a second measurement")
    para(.83,"The shell responds to stored energy and to the pressure of the waves.\n"
             "Even when the radiation curves coincide, gravity can still respond differently.\n"
             "The example below uses the fitted ceiling at rate 64.")
    put(.09,.722,"Expansion rate",10,blue,True)
    put(.52,.722,"Radiation density",10,teal,True)
    ax=axes("Receiver radius","A relative to B (ppm)")
    ax.axhline(0,color=grey,lw=.8)
    ax.plot(r,10000*trace('fit','dk'),color=blue,lw=2)
    ax.plot(r,1e6*(trace('fit','rhoA')/trace('fit','rhoB')-1),color=teal,lw=2,ls='--')
    ax.set_xlim(3,4)
    ax.set_xticks(np.linspace(3,4,5))
    section(.373,"About 17 parts per million at radius 3.75","onset.md")
    para(.325,"This is the simulated difference in expansion rate. Close to launch, a\n"
              "separate calculation shows that the two expansion histories first differ\n"
              "at cubic order in receiver age. The initial difference is extremely small.")
    para(.217,"Adjusting reflection can match that early expansion term. For the calibrated\n"
              "sources it cannot also match total energy uptake. This test needs a way to\n"
              "measure hidden energy, and its size is sensitive to the source calibration.")
    finish()
