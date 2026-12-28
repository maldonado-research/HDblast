"""Rebuild angles.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Can a tiny change inside the emitter reverse the echo response?"
site = "https://maldonado-research.github.io/HDblast/arrival/#angular-response"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_ANGULAR_RESPONSE_20261228/")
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


def table(name):
    return np.genfromtxt(base/(name+".csv"), delimiter=",", names=True)


blue = "#315BA3"
with PdfPages(base/"angles.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                         "CreationDate":None}) as pdf:
    page(1, "SHELL DYNAMICS", "A small rotation can reverse the signal")
    para(.835, "Two prepared emitters can launch the same wave in the ideal calculation.\n"
               "A faint echo once appeared to tell them apart. A change in the starting\n"
               "orientation of just one internal field can erase that difference in sign.")
    put(.09,.729,"A   /   10⁻¹² rad",10,blue,True)
    put(.368,.729,"A   /   10⁻⁸ rad",10,teal,True)
    put(.65,.729,"B   /   10⁻⁸ rad",10,rust,True)
    w=table("receiver")
    ax=axes("Receiver radius  R", "Density change (%)")
    ax.axhline(0,color=grey,lw=1)
    ax.axvline(4.5,color=grey,lw=1,ls=":")
    for name, color, ls in [("small5", blue, "--"), ("A", teal, "-"), ("B", rust, "-.")]:
        c=100*(w[name+"_echo"]/w[name+"_control"]-1)
        ax.plot(w["radius"],c,color=color,lw=2.2,ls=ls)
        ax.plot(4.5,c[50],"o",mec="white",ms=7,color=color)
    ax.set_xlim(4.,4.8)
    section(.365,"Read the three dots at radius 4.50")
    para(.319, "For material A the change goes from +0.31437% to −0.12773%. For B it is\n"
               "−0.03490% at the larger angle. Comparing at the receiver age of each\n"
               "control preserves all three signs. The response also depends on radius.")
    section(.225,"What the chart compares", "checks.md")
    para(.181, "Each curve compares the density with a weak reflection against its own\n"
               "absorbing control. The wall returns 0.25% of incident characteristic power.\n"
               "The 81 radii sample simulated histories in units of the bulk curvature radius.")
    finish()

    page(2, "ANGULAR MOTION", "Growth starts before the wave returns")
    para(.835, "The emitter carries a pattern on a three-dimensional sphere. A second\n"
               "pattern can grow inside the same field while the total stress stays spherical.\n"
               "The angle measures internal orientation. Neither shell needs to buckle.")
    put(.09,.729,"A   /   coefficient 0",10,teal,True)
    put(.49,.729,"B   /   coefficient 200",10,rust,True)
    a=table("growth")
    ax=axes("Source proper age  u", "Linear gain  (log scale)")
    ax.semilogy(a["age"],a["k0_r0_l5"],color=teal,lw=2.3)
    ax.semilogy(a["age"],a["k200_r0_l5"],color=rust,lw=2.1,ls="--")
    ax.set_xlim(0,.52)
    ax.set_yticks(10.**np.arange(0,13,3))
    ax.axvline(.222409,color=grey,ls=":",lw=1.2)
    ax.text(.232,2.e9,"First possible return", color=grey, fontsize=9)
    section(.365,"A factor of 347 without reflection","angular.md")
    para(.319, "At age 0.220 the degree-five perturbation has grown by 346.65 times in A\n"
               "and 1.0144 times in B. These are derivatives at zero initial angle. The later\n"
               "values on this graph cannot be applied directly to a finite disturbance.")
    section(.225,"A finite test with the same starting energy","pair.md")
    para(.181, "We rotated the source through 0.001 rad and adjusted the clock speed to\n"
               "balance its energy. At age 0.220 the angle had grown to 0.342 rad in A\n"
               "and 0.00101 rad in B. Both runs include gravity and shell motion.")
    finish()

    page(3, "PREDICTION TEST", "A second rule fails at a larger angle")
    para(.835, "At radius 4.00, a response below −0.36% picked out material A in the first\n"
               "nine trials. We kept that cutoff and tested three larger angles. The final\n"
               "case crossed the line. The selection was exploratory and unblinded.")
    put(.09,.729,"A    /    circles",10,teal,True)
    put(.36,.729,"B    /    crosses",10,rust,True)
    put(.645,.729,"Cutoff    /    dashed",10,grey,True)
    a=table("scan")
    ax=axes("Initial angle in radians  (log scale)", "Density change (%)")
    ax.axvspan(10**-7.5,10**-4.7,color=mist,zorder=-5)
    ax.axhline(-.36,color=grey,ls="--",lw=1.2)
    for k, color, marker in [(0,teal,"o"),(200,rust,"x")]:
        b=a[(a["cells"]==320)&(a["radius"]==4)&(a["k"]==k)]
        ax.semilogx(b["seed"],b["percent"],color=color,marker=marker,ls="",ms=6,mew=1.3)
    ax.text(1.e-7,.10,"Extra trials",color=grey,fontsize=9)
    ax.set_xlim(10**-12.3,10**-4.7)
    ax.set_xticks(10.**np.arange(-12,-4))
    section(.365,"Independent numerical check","checks.md")
    para(.319, "At 10⁻⁵ rad two different radial solvers give +0.22179% and +0.22177% for A.\n"
               "B stays near −0.24925%. This failure rules out the chosen cutoff. It leaves\n"
               "open whether measurements at several ages could separate the materials.")
    section(.225,"Where the calculation stops","checks.md")
    para(.181, "A late linear conservation check loses accuracy at very high gain. The wall\n"
               "assumes radiation pressure for deposited energy. Plasma formation and a\n"
               "higher-dimensional origin of the Big Bang remain unestablished.")
    finish()

    page(4, "ONE HISTORY", "One more measurement can help")
    para(.835, "Suppose we can observe only one simulated history. Divide the density at\n"
               "radius 4 by its value at radius 3. The ratio cancels a constant calibration.\n"
               "Can a change in the fraction of the wave returned by the wall hide the source?")
    put(.09,.729,"A    /    circles",10,teal,True)
    put(.36,.729,"B    /    crosses",10,rust,True)
    put(.645,.729,"Cutoff    /    dashed",10,grey,True)
    a=table("two_radii")
    ax=axes("Reflection amplitude", "Density ratio   4 to 3")
    ax.axhline(.63325,color=grey,ls="--",lw=1.2)
    data=table("scan")
    for k, color, marker in [(0,teal,"o"),(200,rust,"x")]:
        b=a[(a["cells"]==320)&(a["degree"]==5)&(a["k"]==k)]
        v=data[(data["cells"]==320)&(data["k"]==k)&(data["seed"]==1.e-12)&(data["radius"]==4)]
        x=np.append(b["eta"],.05)
        y=np.append(b["ratio"],v["ratio4_over_3_echo"])
        i=np.argsort(x)
        ax.plot(x[i],y[i],color=color,marker=marker,lw=1.2,ms=6,mew=1.3)
    ax.set_xticks([.01,.025,.05,.075,.1],["0.01","0.025","0.05","0.075","0.10"])
    ax.set_xlim(.005,.105)
    section(.365,"The reflection can hide the difference","ratios.md")
    para(.319, "Both curves use the same tiny initial angle of 10⁻¹² rad. The cutoff fails at\n"
               "the two weakest reflections. With amplitude 0.05 in B, fitting about 0.0154\n"
               "in A makes both ratios equal to about 0.63446. Lines connect samples.")
    section(.225,"Test a point left out of the fit","ratios.md")
    para(.181, "At radius 3.5, the density relative to radius 3 is about 0.053% lower in A.\n"
               "Two solvers agree on this small difference for the fitted pair. The next test\n"
               "is whether a time-dependent reflection can erase the remaining difference.")
    finish()
