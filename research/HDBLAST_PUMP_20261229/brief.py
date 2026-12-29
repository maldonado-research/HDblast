"""Rebuild pump.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Who powers particle production on an expanding shell?"
site = "https://maldonado-research.github.io/HDblast/arrival/#pump"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_PUMP_20261229/")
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
    put(.91, .948, "29 DECEMBER 2026", 10, grey, True, ha="right")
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


def values(data, key):
    return np.array([float(x[key]) for x in data])
def caption(s):
    put(.09,.383,s,9.1,grey)


def key(y, text, color):
    put(.09,y,text,10,color,True)


with PdfPages(base/"pump.pdf",metadata={"Title":title,"Author":"Ricardo Maldonado",
                                       "CreationDate":None}) as pdf:
    page(1,"ENERGY SOURCE","Who pays for the new particles?")
    para(.835,"A wave arrives at an expanding shell. It sets a classical field in motion. This pump\nchanges the frequencies of a quantum field, creating excitations. Both start empty.\nThe wave triggers production, but the net energy source depends on the coupling.")
    key(.73,"Proper work on the pump and field     /     Source B, coupling 10",teal)
    ax=axes("Work contribution","Energy per weight")
    r={x["run"]:x for x in read("runs")}
    for x,d,col,label in [(-.17,"B10_base",teal,"Evolving radius"),
                          (.17,"B10_base_fixed",rust,"Fixed interaction scale")]:
        u=r[d]
        work=[float(u['net_trace']),float(u['pdv']),float(u['H'])/4]
        ax.bar(np.arange(3)+x,work,.31,color=col,label=label)
        for i,v in enumerate(work):
            ax.text(i+x,v+np.sign(v)*.2,f"{v:+.2f}",color=col,fontsize=9,ha='center',
                    va='top' if v<0 else 'bottom')
    ax.axhline(0,color=ink,lw=.7)
    ax.set_ylim(-5.5,6.25)
    ax.set_xticks(range(3),["Net from wave","Pressure work","Sum at radius 4"])
    ax.legend(frameon=False,fontsize=8,loc="lower right")
    caption("Proper energy per solid angle divided by the common weight of 0.0001. The shell expands in both runs.")
    section(.332,"Expansion supplies the difference")
    para(.291,"In the main model the wave delivers 15.65 units and takes back 19.72. Negative\npressure during the drive lets expansion supply 4.79 units of net work. This leaves\n0.73 units in the added fields. The incoming pulse alone does not fund the result.")
    section(.201,"A change to the interaction reverses both signs")
    para(.16,"Hold the radius factor in the coupling at 2.5. The pressure now drains energy and\nthe wave supplies it. This control changes the forces too. Both results are simulations\nof a five-dimensional gravity model, without a fit to cosmological observations.")
    finish()

    page(2,"QUANTUM CONSISTENCY","Can one quantum pump afford this state?")
    para(.835,"At strong coupling the classical pump appears to convert nearly all the added energy.\nA quantum pump must also pay for its own fluctuations. We let its state vary freely\nand ask how much energy the predicted pure field would require at radius 3.05.")
    key(.73,"Above the interacting ground state     /     Coupling 10, both launch histories",teal)
    ax=axes("Retained harmonic levels","Conformal energy")
    b=[v for v in read("budget") if v["run"] in ("B10_low","B10_base","B10_high")]
    levels=np.arange(3)
    for i,(e,H) in enumerate(zip(values(b,"gap_milli")/1000,values(b,"H"))):
        ax.bar(i,H,.5,color=teal)
        ax.bar(i,e-H,.5,bottom=H,color=rust)
        ax.text(i,H/2,f"{H:.3f}\navailable",color="white",fontsize=9,ha='center',va='center')
        ax.text(i,e+.1,f"≥ {e:.3f} needed",color=rust,fontsize=9,ha="center",va="bottom")
    ax.set_xticks(levels,["128","256","512"])
    ax.set_ylim(0,5.3)
    caption("Bars show source B. The lower bounds agree for both sources. The allowance stays below 2.923.")
    section(.332,"Even the most favorable pump falls short","quantum.md")
    para(.291,"An exactly pure field cannot be correlated with the pump. At 256 levels every state\nwith this field costs at least 10.633. A correlated trial state puts the ground at or below\n6.500. Subtracting gives a minimum cost of 4.133 above the interacting ground.")
    section(.201,"What the comparison excludes","spectrum.md")
    para(.16,"One canonical pump with the stated subtraction and energy budget cannot support\nthe exact simulated field. Independent spectral calculations agree. The bound leaves\nroom for similar mixed states, additional pump modes or different launch work.")
    finish()

    page(3,"PHASE AND EXPANSION","One expansion history, different yields")
    para(.835,"Once the drive ends, pressure depends only on the combined energy. Keep the\ngeometry, pump and initial particle counts fixed. Change the relative phase of each\nsqueezed oscillator. The field can then return far more energy to the pump.")
    key(.73,"Share in the quantum field at radius 4     /     Source B, coupling 10",teal)
    ax=axes("Quantum share (%)","")
    data={x['state']:x for x in read("forks") if x['run']=='B10_base'}
    for i,state in enumerate(("original","max","inverted","min")):
        v=100*float(data[state]['E4'])/float(data[state]['H'])
        ax.barh(i,v,.58,color=rust if state=='min' else teal)
        ax.text(v-1.3,i,f"{v:.2f}%",va="center",ha="right",color="white",fontsize=9)
    ax.set_yticks(range(4),["Original","Max.","Inverted","Min."])
    ax.invert_yaxis()
    ax.set_xlim(0,100)
    caption("Max. and Min. optimize the initial transfer rate. The four cases share the same initial energy of 2.877.")
    section(.332,"A high mean share can hide mostly empty outcomes","forks.md")
    para(.291,"In the original history, measuring the quantum field at radius 4 gives the vacuum\nabout 76% of the time. Large outcomes carry the mean. Treating this semiclassical\nmean as a guaranteed yield would overstate what the calculation shows.")
    section(.201,"At weak coupling the sign becomes predictable","transfer.md")
    para(.16,"At unit coupling the field gains more than a factor of three in energy for any allowed\nredistribution of the starting excitation. Keeping the simulated spectrum and varying\nonly the phases keeps its share below 1.52% in the numerical bounds.")
    finish()

    page(4,"LOCAL MEASUREMENT","Seven consistent fits can still fail")
    para(.835,"A short detector measurement can suggest a temperature. Take one simulated pump\nhistory and ask which initial thermal field would give the same response. Repeating\nthe fit at seven detector gaps gives almost the same answer every time.")
    key(.73,"Energy required by the fitted thermal field     /     Source B, coupling 6",teal)
    ax=axes("Detector gap × conformal duration","Conformal energy")
    data=[v for v in read("probe") if v['run']=='B6_base']
    H=float(r["B6_base"]["H"])
    ax.axhspan(0,H,color=mist)
    ax.axhline(H,color=teal,lw=1.2)
    ax.text(5.5,H-.22,"Total available to both fields   3.125",ha="center",color=teal,fontsize=9,va="top")
    ax.scatter(values(data,"h"),values(data,"fitted_E"),color=rust,s=30)
    ax.text(5.5,4.74,"Thermal fits   4.50–4.52",ha="center",color=rust,fontsize=9)
    ax.set_ylim(2,5.3)
    ax.set_xlim(-.6,11.6)
    caption("Each dot is a separate initial temperature fit. The pump trajectory is held fixed in this diagnostic.")
    section(.332,"The fitted field alone exceeds the total energy","probe.md")
    para(.291,"A detector samples correlations over a finite interval. Even the vacuum can excite it.\nAt coupling 10, letting the comparison field drive its own pump reverses the sign of\nthe response difference. A detector reading by itself cannot establish equilibrium.")
    section(.201,"The next test needs a correlated quantum launch","quantum.md")
    para(.16,"Start the two fields in their interacting ground state. Follow the work supplied during\nthe pulse, then compare the affordable states with the detector data. The model here\ncontains a neutral scalar field. Visible plasma formation remains untested.")
    finish()
