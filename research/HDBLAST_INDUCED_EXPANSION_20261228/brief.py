"""Rebuild induced.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Can the expanding shell distinguish two pulses amid quantum fluctuations?"
site = "https://maldonado-research.github.io/HDblast/arrival/#induced-expansion"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_INDUCED_EXPANSION_20261228/")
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
    put(.495, .059, "Derivation", 9, teal, url=repo+"response.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 4", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="response.md"):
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


ref={r['quantity']:r for r in read('pairs')
     if (r['cells'],r['modes'],r['refine'])==('320','512','1')}
with PdfPages(base/"induced.pdf",metadata={"Title":title,"Author":"Ricardo Maldonado",
                                          "CreationDate":None}) as pdf:
    page(1,"EXPANSION HISTORY","Can expansion distinguish the pulses?")
    para(.834,"Two equal-energy sources send scalar waves to a gravitating shell. A field on the\nshell starts in its vacuum. The pulse excites it, and its fluctuations feed\nback on the shell. We compare the resulting expansion histories in a simulation.")
    put(.09,.722,"Difference in expansion rates, A minus B, with one field on each shell",10,teal,True)
    ax=axes("Receiving radius in model units","Rate difference  ×  10⁶")
    r=np.arange(2.25,4.01,.25)
    rows=[ref['k' if j==6 else 'k_'+str(j)] for j in range(8)]
    delta=np.array([float(v['gap']) for v in rows])*1.e6
    spread=np.array([float(v['scatter']) for v in rows])*1.e6
    ax.axhline(0,color=grey,lw=.85)
    ax.plot(r,delta,lw=1.2,color=teal)
    ax.errorbar(r,delta,yerr=spread,fmt='o',capsize=4,color=teal,markersize=5)
    ax.set_xticks(r)
    ax.set_ylim(-260,210)
    section(.364,"The rates change order","comparison.md")
    para(.317,"The bars show the predicted root-mean-square fluctuation of each difference.\nAt radius 3.75 the gap is only 0.42 times this width. Source A gives faster\nexpansion at 3.5, then slower expansion at 4. Connecting lines guide the eye.")
    para(.204,"Following the change across both radii gives a much larger contrast at the\nreference coupling. It depends strongly on how the receiver responds. All the\nresults here are conditional model calculations. There is no observational fit.")
    finish()

    page(2,"VACUUM RESPONSE","Why the two readings work together")
    para(.834,"Use the percent change in each history, P = 100 [k(4) / k(3.5) − 1]. It cancels\na constant calibration factor. The rates fall by 0.3357% for A and 0.2709% for B.\nThe difference is 0.06485 percentage points, with a model width of 0.00371.")
    put(.09,.722,"Absolute difference divided by its predicted fluctuation at the reference coupling",10,teal,True)
    ax=axes("Ratio for two independent histories","")
    ax.set_position([.351,.463,.53,.215])
    x=[float(ref[n]['ratio']) for n in ('k','rho','m','shape')]
    ax.grid(False)
    ax.set_xlim(0,21)
    ax.set_xticks([0,5,10,15,20])
    ax.barh(range(4),x,color=[grey,teal,teal,rust],height=.55)
    ax.set_yticks(range(4),["Rate at 3.75","Density at 3.75","Mass at 3.75","Two-radius change"])
    for i,v in enumerate(x):
        ax.text(v+.42,i,f"{v:.2f}",va='center',fontsize=9,color=ink)
    ax.invert_yaxis()
    section(.364,"The same fluctuations reach both radii")
    para(.317,"Within a history the endpoint responses are about 92% correlated. Much of\ntheir fluctuation cancels in the ratio. We differentiated the coupled motion,\nincluding the time when the shell reaches each radius and the field’s reaction.")
    para(.204,"We chose the two radii after inspecting the simulation. The ratio of 17.49\nmeasures one source of noise. It has no interpretation as a detection level.\nA second radial solver checked selected derivatives and the change in rate.")
    finish()

    page(3,"MATERIAL UNCERTAINTY","Two thresholds imitate the same pulse")
    para(.834,"Hold A at the reference setting. Change the field amplitude at which B starts\nproducing particles. Two threshold values let B match A’s mean percent change.\nThe crossings remain close when we double the number of radial cells.")
    put(.09,.722,"The receiver can change the answer even with the incoming preparation held fixed",10,teal,True)
    ax=axes("B threshold as a fraction of the reference value","Expansion change (%)")
    scan=read('threshold')[:-1]
    ax.plot([float(r['factor']) for r in scan],[float(r['shape']) for r in scan],
            'o-',color=teal,ms=3,lw=1.4,label="B")
    a=float(ref['shape']['A'])
    ax.axhline(a,color=rust,lw=1.4,ls='--',label="A at reference")
    for f in read('matches'):
        v=float(f['factor'])
        ax.scatter([v],[a],color=rust,zorder=6)
        ax.annotate(f"{v:.4f}",(v,a),xytext=(-44 if v<.91 else 7,-12),
                    textcoords="offset points",size=9,color=rust)
    ax.set_xlim(.879,1.003)
    ax.set_ylim(-.375,-.244)
    ax.legend(frameon=False,fontsize=9,loc='upper left',ncol=2)
    section(.364,"What happens if both receivers are identical?","comparison.md")
    para(.317,"Use the lower threshold on both shells. The mean difference remains about\n0.07 points but the width grows to 0.132 points. The ratio drops to 0.53.\nAt the other matched threshold the ratio is 0.62. Both results survive refinement.")
    para(.204,"The interaction now extends into the measurement interval. The large response\nmakes nonlinear checks especially important. An independent estimate of the\nreceiver threshold could help distinguish an emitter change from a material one.")
    finish()

    page(4,"JOINT MEASUREMENTS","A limit on a single combined reading")
    para(.834,"Keep A fixed. Combine the percent change, the rate at 3.75 and the adjacent\nbulk mass inferred from the rate and matter density. Use the same weights for\n15 choices of B’s threshold. How large can the worst signed contrast be?")
    put(.09,.722,"Reference grid   /   Best worst-case ratio with independent rate errors",10,teal,True)
    ax=axes("Assumed error in parts per million","Worst-case ratio")
    import sys
    sys.path.insert(0,str(base))
    from certificate import solutions
    xs=[r[0] for r in solutions if r[0]%100==0]
    ys=[float(r[3]) for r in solutions if r[0]%100==0]
    ax.set_xlim(-60,260)
    ax.set_ylim(0,1.5)
    ax.set_xticks(xs)
    ax.bar(xs,ys,width=48,color=[teal,teal,rust])
    ax.axhline(1,color=grey,lw=1.1,ls='--')
    for x,y in zip(xs,ys):
        ax.text(x,y+.04,f"{y:.3f}",ha='center',fontsize=10)
    section(.364,"What the bound covers","design.md")
    para(.317,"Exact arithmetic bounds the best fixed linear combination on the saved tables.\nOn both grids its worst ratio crosses one near 140 parts per million.\nThe error model assumes perfectly known density, tension and radii.")
    para(.204,"The bound leaves other measurements and nonlinear rules open. It depends\non a finite quantum model and a chosen pulse source. We have no evidence\nhere for a thermal plasma or a higher-dimensional origin of our Universe.")
    finish()
