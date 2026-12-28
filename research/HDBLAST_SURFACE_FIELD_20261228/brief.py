"""Rebuild surface.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Can a pulse create radiation without a thermal plasma?"
site = "https://maldonado-research.github.io/HDblast/arrival/#surface-field"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_SURFACE_FIELD_20261228/")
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
    put(.495, .059, "Derivation", 9, teal, url=repo+"action.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 4", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="action.md"):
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


def read(name):
    with (base/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


spectrum=[r for r in read("spectra") if r["source"]=="A" and r["label"]=="coupled"]
n=np.arange(1.,513.)
def fractions(key):
    f=np.array([float(r[key]) for r in spectrum])*n**3
    return 100*f/f.sum()


hist=[r for r in read('histories') if r['source']=='A']
def series(key):
    return np.array([float(r[key]) for r in hist])


def labels(name1,name2):
    put(.09,.722,name1,10,teal,True)
    put(.525,.722,name2,10,rust,True)


with PdfPages(base/"surface.pdf",metadata={"Title":title,"Author":"Ricardo Maldonado",
                                           "CreationDate":None}) as pdf:
    page(1,"PARTICLE CREATION","Radiation before a thermal plasma")
    para(.830,"A pulse reaches an expanding shell and changes the mass of a quantum field.\n"
              "The field starts in its vacuum. Once the interaction ends, the new particles\n"
              "exert the pressure of radiation. Their energies reveal a different story.")
    labels("Produced by pulse A","Thermal at the same energy")
    ax=axes("Frequency level on the sphere","Share of energy (%)")
    ax.plot(n,fractions('occupation'),color=teal,marker='o',ms=3,lw=1.9)
    ax.plot(n,fractions('planck'),color=rust,ls='--',lw=1.9)
    ax.set_xlim(1,40)
    ax.set_ylim(bottom=0)
    ax.set_xticks([1,5,10,15,20,25,30,35,40])
    section(.373,"3.73 particles where a thermal bath would have 8.49","feedback.md")
    para(.325,"These are expected counts for one field over the entire three-sphere. The\n"
              "produced spectrum peaks at level 10. The thermal spectrum peaks at 4.\n"
              "The plot shows 40 levels, with shares computed over all 512 levels.")
    para(.217,"The radiation pressure follows from free propagation. No scattering is\n"
              "needed for that pressure. The simulation leaves a pure squeezed state\n"
              "and provides no observational evidence for a higher-dimensional blast.")
    finish()

    page(2,"ENERGY CONSERVATION","The pulse can take energy back")
    para(.830,"A field on the receiving shell stores and reflects the incident wave. It also\n"
              "changes the frequencies of quantum oscillators. As they respond, their\n"
              "stress and reaction force change the shell and the returning wave.")
    labels("Transfer into the quantum field","Reverse transfer")
    ax=axes("Receiver radius","Power density (× 1,000)")
    r=series('R')
    f=1000*series('transfer')
    ax.axhline(0,color=grey,lw=.85)
    for y,c in [(np.maximum(f,0),teal),(np.minimum(f,0),rust)]:
        ax.fill_between(r,0,y,color=c,alpha=.23)
        ax.plot(r,np.where(y!=0,y,np.nan),color=c,lw=1.65)
    ax.set_xlim(2,3.35)
    section(.373,"Feedback reduces the calculated energy by 72%","feedback.md")
    para(.325,"Propagating the oscillators on the original shell history gives 127.78 in\n"
              "conformal energy units. When the components evolve together the result\n"
              "falls to 35.63. The comparison removes the free redshift from expansion.")
    para(.217,"For A, reverse flow totals about 15% of the forward transfer after weighting\n"
              "by the growing volume and integrating over proper time. Expansion also\n"
              "does work. At radius 4 the new field holds 4.32% of the wall matter energy.")
    finish()

    page(3,"RELAXATION","What can elastic scattering repair?")
    para(.830,"Consider every way to move energy between levels while preserving both\n"
              "the mean energy and the mean particle count. How close could the result\n"
              "get to a Planck spectrum with zero chemical potential?")
    ax=axes("Fraction of the energy distribution unmatched (%)","")
    ax.barh([1,0],[56.475,32.049],height=.48,color=[teal,rust])
    ax.set_xlim(0,65)
    ax.set_ylim(-.55,1.55)
    ax.set_yticks([])
    ax.grid(False)
    for y,label in [(1,"After the pulse       56.47%"),(0,"Best possible       32.05%")]:
        ax.text(1.6,y,label,va='center',color='white',size=10,weight='bold')
    put(.09,.722,"Pulse A   /   Same 512 levels in both comparisons",10,teal,True)
    section(.373,"A shortage of particles places a lower bound","relaxation.md")
    para(.325,"Start with the thermal distribution. The most efficient way to cut the count\n"
              "moves energy from the lowest occupied levels to the very highest. Even\n"
              "that extreme redistribution has to move 32.05% of the energy.")
    para(.217,"On a round sphere, the exactly resonant part of a weak quartic interaction\n"
              "preserves both quantities. The bound applies to that limit. Other reactions\n"
              "can change the count. We have yet to compute their rates.")
    finish()

    page(4,"LIMITS AND NEXT TEST","How reliable is the smooth shell?")
    para(.830,"Two emitters give almost identical quantum energies with this receiver.\n"
              "A different interaction threshold changes the answer dramatically. More\n"
              "fundamentally, the stress that drives the shell can fluctuate.")
    put(.09,.722,"Independent copies on a common prescribed history",10,teal,True)
    ax=axes("Number of identical fields","Relative deviation (%)")
    m=np.arange(1,211)
    ax.plot(m,108.5667/np.sqrt(m),color=teal,lw=2)
    ax.axhline(10,color=rust,lw=1.35,ls='--')
    ax.scatter([1,118],[108.5667,108.5667/np.sqrt(118)],s=30,color=rust,zorder=5)
    ax.text(10,103,"One field   109%",color=ink,size=10)
    ax.text(115,22,"118 fields   <10%",color=ink,size=10)
    ax.set_xticks([1,50,100,150,200])
    ax.set_xlim(-3,207)
    ax.set_ylim(0,120)
    section(.373,"For one field the deviation exceeds the mean","relaxation.md")
    para(.325,"This estimate concerns the total free energy. Holding the combined weight\n"
              "fixed and using independent copies reduces its fractional uncertainty.\n"
              "Local pressure and correlations induced by gravity could behave differently.")
    para(.217,"The next calculation should follow stress fluctuations during creation and\n"
              "propagate them into the shell motion. The finite model also needs a test\n"
              "of its vacuum subtraction before an extrapolation to a continuum theory.")
    finish()
