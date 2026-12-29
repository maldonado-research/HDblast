"""Rebuild pair.pdf with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import PercentFormatter
import numpy as np

root = Path(__file__).resolve().parent
title = "Can a pulse excite a quantum pump without moving its center?"
site = "https://maldonado-research.github.io/HDblast/arrival/#pair"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_PAIR_20261229/"
ink, gray, green, rust = "#123448", "#425D68", "#00665E", "#A53E19"
rule, mint, ice = "#CADBD8", "#EAF5F2", "#F0F5F7"
mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "text.color": ink,
                     "axes.labelcolor": ink, "xtick.color": gray, "ytick.color": gray})


def read(key):
    with (root / (key+".csv")).open() as f:
        return list(csv.DictReader(f))


def column(rows, name):
    return np.array([float(row[name]) for row in rows])


def put(x, y, label, size=10.7, color=ink, bold=False, **kwargs):
    fig.text(x, y, label, fontsize=size, color=color, va="top", linespacing=1.39,
             weight="bold" if bold else "normal", **kwargs)


def line(y):
    fig.add_artist(mpl.lines.Line2D([.085, .915], [y, y], transform=fig.transFigure,
                                    lw=.9, color=rule))


def tint(bottom, top, color=mint):
    fig.add_artist(mpl.patches.Rectangle((.085, bottom), .83, top-bottom,
                                         transform=fig.transFigure, ec="none", fc=color))


def page(n, topic, heading, cite, data):
    global fig
    fig = plt.figure(figsize=(8.27, 10.8))
    put(.085, .947, "HDBLAST    /    "+topic, 9.5, green, True, url=site)
    put(.915, .947, "29 DECEMBER 2026", 9.5, gray, True, ha="right")
    line(.913)
    put(.082, .89, heading, 20, ink, True)
    line(.084)
    put(.085, .061, "Ricardo Maldonado", 9, gray, True)
    for x, link, name in [(.39, "README.md", "Study"), (.51, cite, "Methods"),
                          (.655, data, "Data"), (.76, "brief.py", "Code")]:
        put(x, .061, name, 9, green, url=repo+link)
    put(.915, .061, f"{n} / 4", 9, gray, True, ha="right")


def finish():
    fig.canvas.draw()
    boxes = []
    for item in fig.texts:
        bb = item.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0 > .054*fig.bbox.width and bb.x1 < .946*fig.bbox.width, item.get_text()
        assert bb.y0 > .02*fig.bbox.height and bb.y1 < .98*fig.bbox.height, item.get_text()
        assert not any(bb.overlaps(prev) for prev in boxes), item.get_text()
        boxes.append(bb)
    pdf.savefig(fig)
    plt.close(fig)


def section(y, label, text):
    put(.085, y, label, 13.6, green, True)
    put(.085, y-.037, text)


def axes(x, y, w, h):
    ax = fig.add_axes([x, y, w, h])
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=rule, lw=.7)
    ax.tick_params(length=0, pad=6, labelsize=9)
    return ax


results = {row["run"]: row for row in read("results")}
mean = {(int(r["M"]), int(r["g"]), int(r["b"])): r for r in read("mean")}
spectra = {}
for row in read("schmidt"):
    spectra.setdefault((row["run"], row["stage"]), []).append(float(row["value"]))
mix = {r["run"]: r for r in read("mixing")}
thermal = {(r["run"], r["stage"]): r for r in read("thermal")}


def fraction(M, g, quantized):
    if quantized:
        row = results[f"B{g}b1_"+("base" if M==1 else "wide")]
        return (float(row["chi"])-float(row["chi0"]))/float(row["H"])
    row = mean[M, g, 1]
    return float(row["chi"])/float(row["H"])


def gap(run):
    p, q = (np.array(spectra[run, stage]) for stage in ("ground", "final"))
    delta = np.cumsum(q/q.sum()-p/p.sum())
    assert abs(max(delta)-float(mix[run]["gap"])) < 1e-10
    return delta


with PdfPages(root/"pair.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                         "CreationDate":None, "ModDate":None}) as pdf:
    page(1, "QUANTUM RESPONSE", "Can a pulse excite a quantum pump\nwithout moving its center?",
         "limits.md", "pulses.csv")
    put(.085, .781, "Yes, in this model. A wave reaching an expanding shell changes the stiffness of a\n"
        "spring. The oscillator, called the pump, starts with a spread of quantum positions.\n"
        "The pulse changes that spread and does work even when the mean stays at zero.")
    rows = [r for r in read("pulses") if r["run"]=="B10b0_base"]
    R = column(rows, "R")
    m, s = column(rows, "mean"), column(rows, "Y2")
    h = column(rows, "H0")
    assert max(abs(m)) < 1.e-10 and float(mean[1,10,0]["H"])==0.
    for x, data, label, color in [(.085, s-m*m, "Pump position variance", green),
                                  (.531, h, "Joint excitation energy", rust)]:
        put(x, .675, label, 11.2, color, True)
        ax = axes(x+.052, .462, .311, .155)
        ax.plot(R, data, color=color, lw=2.6)
        ax.fill_between(R, data, alpha=.09, color=color)
        ax.set_xlabel("Shell radius", fontsize=9.5, labelpad=5)
        ax.set_xlim(2,4)
        ax.set_xticks([2,2.5,3,3.5,4], ["2","2.5","3","3.5","4"])
        top = .6 if color==green else .36
        ax.set_ylim(0,top)
        ax.set_yticks([0,.2,.4,.6] if color==green else [0,.1,.2,.3])
        ax.text(3.94,data[-1]+(.107 if color==green else .055)*top,f"{data[-1]:.3f}",fontsize=10,
                color=color, weight="bold", ha="right")
    put(.085, .383, "Source B   /   Centered spring, coupling 10, one field oscillator. Energy excludes the temporary spring\n"
        "term and is measured above the interacting ground in conformal oscillator units.", 9, gray)
    section(.305, "Where the energy comes from",
            "The pump and field affect the shell through their average stress. By radius four,\n"
            "expansion has done 0.735 units of conformal work. The wave has taken back\n"
            "0.461 net, leaving 0.274. A classical pump initially at rest stays at zero here.")
    tint(.108, .181)
    put(.104, .164, "These are finite simulations of a five-dimensional gravity model. They provide\n"
        "no observational evidence that a higher-dimensional event caused the Big Bang.", 10, ink, True)
    finish()

    page(2, "ENERGY SHARING", "How much of the gain goes to the field?",
         "mean.py", "results.csv")
    put(.085, .827, "Now the pulse also moves the spring’s preferred position. The pump changes the\n"
        "field frequencies. The classical pump and the quantum pump give very different\n"
        "answers at strong coupling, even with the same source and retained field level.")
    put(.085, .723, "Field’s share of the total excitation gain", 11, green, True)
    ax = axes(.156, .46, .728, .213)
    levels = [1,3,6,10]
    for dx, quantum, color, label in [(-.19,False,rust,"Classical pump"),
                                      (.19,True,green,"Quantum pump")]:
        vals = [fraction(1,g,quantum) for g in levels]
        for j,v in enumerate(vals):
            ax.bar(j+dx,v,.34,color=color,label=label if j==0 else None)
            ax.text(j+dx, v+.026, f"{v:.1%}", color=color, fontsize=9, ha="center",
                    bbox=dict(fc="white",ec="none",pad=.3))
    ax.set_xticks(range(4),levels)
    ax.set_xlabel("Pump–field coupling", fontsize=10, labelpad=6)
    ax.set_ylim(0,1.13)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(loc="upper left",frameon=True,framealpha=1.,edgecolor="none",fontsize=9.3)
    put(.085, .38, "Source B   /   Displaced spring, one oscillator, radius four. Each model starts in its own ground state\n"
        "and evolves its own shell history. All shares use the same frequency-dependent subtraction.", 9, gray)
    section(.309, "At coupling 10 the pump retains most of the gain",
            f"The field term rises by 0.115 out of 3.591 units with a quantum pump, a share\n"
            f"of {fraction(1,10,True):.2%}. The classical pump gives {fraction(1,10,False):.2%}. "
            "The field term includes its interaction\n"
            "with the pump. This fraction alone cannot determine the number of free particles.")
    section(.188, "The number of modes matters",
            f"Adding a second harmonic level brings the field to five oscillators. The quantum\n"
            f"share becomes {fraction(2,10,True):.2%} and the classical one {fraction(2,10,False):.2%}. "
            "This sensitivity leaves the limit\n"
            "of many levels unresolved.")
    finish()

    page(3, "ENTANGLEMENT", "Can random pump motion explain the result?",
         "mixing.py", "mixing.csv")
    put(.085, .827, "Suppose a random external force causes a unitary evolution acting on the pump\n"
        "alone. Averaging such evolutions cannot concentrate any more probability\n"
        "in the largest eigenvalues of its density matrix. The centered pulse breaks that limit.")
    put(.085, .723, "Change in the sum of the largest k probabilities", 11, green, True)
    ax = axes(.167, .46, .71, .214)
    for run, color, label, marker in [("B10b0_wide",green,"Centered","o"),
                                      ("B10b1_wide",rust,"Displaced","s")]:
        delta = gap(run)
        ax.plot(range(1,6),delta[:5],color=color,lw=2,marker=marker,ms=5,label=label)
        ax.text(1.13,delta[0],f"{delta[0]:+.4f}",color=color,weight="bold",fontsize=9.5,
                ha="left",va="center")
    ax.axhline(0,c=ink,lw=.8,zorder=1)
    ax.set_xticks(range(1,6))
    ax.set_xlabel("Number of probabilities included, k", fontsize=10, labelpad=6)
    ax.set_yticks([-.12,-.08,-.04,0,.04])
    ax.set_ylim(-.144,.065)
    ax.legend(loc="lower right",frameon=True,framealpha=1.,edgecolor="none",fontsize=9.4)
    put(.085, .38, "Source B   /   Coupling 10, five field oscillators. The pump and field share the same nonzero density\n"
        "matrix eigenvalues because the full state is pure. The chart shows the first five cumulative changes.", 9, gray)
    section(.309, "An exact distance test for finite spectra",
            "The largest cumulative increase over all k is the minimum trace distance to any\n"
            "such mixture. Trace distance is the greatest possible gap in probability for one\n"
            "measurement event. For the centered drive it reaches 0.0481 already at k = 1.")
    section(.188, "Changing the drive changes the verdict",
            "For the displaced drive the distance vanishes within numerical precision. Passing\n"
            "this test leaves random motion possible. Failing it still permits other mechanisms,\n"
            "including energy exchange with an environment or measurement feedback.")
    finish()

    page(4, "THERMAL TESTS", "Would a detector see a thermal field?",
         "thermal.md", "thermal.csv")
    put(.085, .827, "Imagine switching the coupling off suddenly at radius four. The unchanged field\n"
        "state allows only even occupation of each real oscillator. A free thermal state of\n"
        "the same energy would often give an odd count in the lowest oscillator.")
    run = "B10b1_wide"
    t = thermal[run,"final"]
    p = float(t["largest"])
    tint(.608,.717)
    put(.105, .696, "Odd count in the lowest oscillator", 10, green, True)
    put(.105, .657, "Model     0%", 14.5, ink, True)
    put(.43, .657, f"Thermal at equal energy    {float(t['matched_odd']):.2%}", 13.5, ink, True)
    put(.085,.578, "Minimum mismatch with the simulated field", 12.5, green, True)
    for i, (label, bound, link) in enumerate([
        ("Any one Gaussian state, even with squeezing", (1-p)/(2-p), "independent.md"),
        ("Free thermal joint counts at any temperature", int(t["count_ppm"])/1e6, "thermal.md"),
        ("Free thermal state after any field unitary", int(t["unrestricted_ppm"])/1e6, "thermal.md")]):
        y = .537-i*.046
        if i!=1:
            tint(y-.033,y+.008,ice)
        put(.103,y,label,10.6,url=repo+link)
        put(.893,y,f"≥ {np.floor(bound*1e4)/1e4:.4f}",10.8,green,True,ha="right")
    put(.085,.39, "Source B   /   Displaced spring, coupling 10, five oscillators. Bounds use trace distance for states and\n"
        "total variation for counts. Each row tests a different comparison. Values round down.",9,gray)
    section(.321, "Why the Gaussian test works",
            "Evenness and the largest field weight λ give a distance of at least (1 − λ)/(2 − λ)\n"
            "from every Gaussian state. This test already gives 0.1034 in the ground state.\n"
            "A statistical mixture of different Gaussians can evade the test.")
    section(.197, "What remains open",
            "The simulated pulse leaves the coupling on. A real release would need its own\n"
            "energy budget. The next test is whether scattering into additional modes erases\n"
            "the even-count restriction fast enough for a plasma to form during expansion.")
    finish()
