"""Render active.pdf with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from decimal import Decimal
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

if not __debug__ or len(sys.argv) > 2:
    raise SystemExit("Use python3 -IB brief.py [STUDY_DIRECTORY]")
here = Path(__file__).resolve().parent
root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else here
sys.path.insert(0, str(root))
import odd
import work

title = "Can the switch imitate the pulse?"
site = "https://maldonado-research.github.io/HDblast/arrival/#active"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_ACTIVE_20261230/"
study = repo.replace("/blob/", "/tree/").rstrip("/")
ink, gray, green, rust = "#103348", "#47616E", "#00655C", "#AA3D13"
rule, mint, ice = "#C8DAD9", "#E7F4F1", "#F0F5F7"
mpl.rcdefaults()
mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "text.color": ink,
                     "axes.labelcolor": ink, "xtick.color": gray, "ytick.color": gray})


def read(name):
    with (root / (name + ".csv")).open() as f:
        rows = list(csv.DictReader(f))
    vals = {r["run"]:r for r in rows}
    assert len(vals) == len(rows)
    return vals


def put(x, y, label, size=10.6, color=ink, bold=False, **kwargs):
    fig.text(x, y, label, fontsize=size, color=color, va="top", linespacing=1.36,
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
    put(.915, .947, "30 DECEMBER 2026", 9.5, gray, True, ha="right")
    line(.913)
    put(.082, .89, heading, 20.5, ink, True)
    line(.084)
    put(.085, .061, "Ricardo Maldonado", 9, gray, True)
    for x, label, url in [(.366,"Study",study),(.468,"Methods",repo+cite),
                          (.607,"Data",repo+data),(.698,"Code",repo+"brief.py"),(.79,"Site",site)]:
        put(x, .061, label, 9, green, url=url)
    put(.915, .061, f"{n} / 3", 9, gray, True, ha="right")


def finish():
    fig.canvas.draw()
    boxes = []
    for item in fig.texts:
        bb = item.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0 > .067*fig.bbox.width and bb.x1 < .933*fig.bbox.width, item.get_text()
        assert bb.y0 > .02*fig.bbox.height and bb.y1 < .98*fig.bbox.height, item.get_text()
        assert not any(bb.overlaps(prev) for prev in boxes), item.get_text()
        boxes.append(bb)
    pdf.savefig(fig)
    plt.close(fig)


def heading(y, label):
    put(.085, y, label, 12.7, green, True)


def axes(x, y, w, h, grid="y"):
    ax = fig.add_axes([x, y, w, h])
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis=grid, color=rule, lw=.7)
    ax.tick_params(length=0, pad=6, labelsize=9)
    return ax


def callout(text, url):
    tint(.106, .173)
    put(.105, .159, text, 9.9, ink, True, url=repo+url)


grids = ("pilot","time","mesh","middle","shift","wide")
stages = ("centered","control","offset")
names = ("Centered","Switch only","Offset")
colors = (green,gray,rust)
wide = ["wide_"+s for s in stages]
scores, pairs = read("score"), read("pairs")
assert scores.keys() == pairs.keys() == {g+"_"+s for g in grids for s in stages}
states = read("states")
assert states.keys() == scores.keys()
for g in grids:
    for stage, multiple in [("centered",30), ("offset",6)]:
        r = states[g+"_"+stage]
        assert float(r["W"]) > multiple*float(r["H"]) > 0
    assert any(r["grid"] == g and r["case"] == "equal8" and {r["A"],r["B"]} == {"centered","offset"}
               for r in odd.read(root/"crossings.csv"))
C, L = odd.curves(root/"odd_gram.csv"), work.curves(root/"work_modes.csv")


def score(run, d):
    return (.575*odd.at(C[run,.15], d) + odd.at(L[run,.15], d)
            - .330*odd.at(C[run,.20], d) - .800*odd.at(L[run,.20], d))


for run, row in scores.items():
    assert abs(score(run,0)-float(row["S0"])) < 1.e-7
    assert abs(abs(C[run,.20][28])-float(row["z28"])) < 1.e-8
    r = pairs[run]
    assert 0 < float(r["prob"]) < 1 and float(r["minimum"]) < 0
    assert float(r["lo"]) > .04
    assert Decimal(r["hi"])-Decimal(r["lo"]) == Decimal("0.0000002")
    assert 0 < float(r["p"]) < 1


def gap(run, d):
    return score(run,d) - score(wide[0],d)


def crossing(run):
    a, b = 0., .10
    assert gap(run,a) > 0 > gap(run,b)
    for _ in range(50):
        t = (a+b)/2
        if gap(run,t) > 0:
            a = t
        else:
            b = t
    assert abs(gap(run,t)) < 1.e-8
    return t


with PdfPages(here/"active.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                          "CreationDate":None, "ModDate":None}) as pdf:
    page(1, "TIMING", title, "score.py", "score.csv")
    put(.085,.837,
        "In HDblast a five-dimensional wave drives a source on an expanding shell. The\n"
        "centered pulse changes its stiffness. The offset pulse also moves its center.\n"
        "Switching alone excites the field. The release work exceeds launch excitation\n"
        "energy by a factor above 30 in centered runs and above 6 in offset runs.",
        10.4,url=repo+"states.csv")
    put(.085,.735,"The earlier score assumed level 4 was empty",12.7,green,True,
        url="https://doi.org/10.5281/zenodo.25743776")
    put(.085,.702,
        "Now the source couples to all four levels. Apply a weak quartic probe to two\n"
        "identical preparations at the same delay. For probe area θ, the probability of\n"
        "odd counts at both levels 2 and 4 starts as Cθ². Work on the field starts as Lθ.\n"
        "Keep the original weights for durations 0.15 and 0.20 in conformal units.")
    tint(.56,.614,ice)
    put(.5,.598,r"$S = 0.575\,C_{0.15} + L_{0.15} - 0.330\,C_{0.20} - 0.800\,L_{0.20}$",
        13,ha="center")
    put(.085,.538,"Score relative to the centered pulse",11,green,True)
    put(.915,.537,"Wide grid",9.5,gray,True,ha="right")
    d = np.linspace(0,.10,501)
    ax = axes(.148,.318,.74,.154)
    ax.axhline(0,color=green,lw=1.1)
    for i,style in [(1,"--"),(2,"-")]:
        values = [gap(wide[i],t) for t in d]
        ax.plot(d,values,label=names[i]+" minus centered",c=colors[i],lw=1.9,ls=style)
        x = crossing(wide[i])
        ax.scatter([x],[0],s=45,fc="white",ec=colors[i],lw=1.6,zorder=5)
    ax.set_xlim(0,.10)
    ax.set_xticks(np.linspace(0,.10,6),["0","0.02","0.04","0.06","0.08","0.10"])
    ax.legend(loc="lower center",bbox_to_anchor=(.50,1.025),ncols=2,frameon=False,fontsize=9,borderpad=.1)
    put(.52,.279,"Delay after release   /   conformal time",9.5,gray,ha="center")
    x,y = map(crossing,wide[1:])
    for stage,root_d in zip(stages[1:],(x,y)):
        values = [float(r["d"]) for r in odd.read(root/"crossings.csv")
                  if r["grid"] == "wide" and r["case"] == "raw"
                  and {r["A"],r["B"]} == {"centered",stage}]
        assert len(values) == 1 and abs(root_d-values[0]) < 1.e-9
    put(.085,.248,
        f"At delay {x:.5f} the switch matches the centered score. At {y:.5f} the offset\n"
        "pulse matches it too. Individual readings can differ. Even after mixing each\n"
        "released field state with vacuum to fix the mean free energy at 8, the centered\n"
        "and offset scores still cross on every grid.",10.2,url=repo+"crossings.csv")
    m = work.moments(root/"work_modes.csv")[wide[0]]
    low = odd.at(work.work(m["low"],.20),0)
    total = odd.at(L[wide[0],.20],0)
    assert low > 0 > total
    callout("Including level 4 in the probe can reverse the work. At zero delay and duration\n"
            f"0.20, L changes from +{low:.2f} to −{abs(total):.2f} for the same centered preparation.","work.md")
    finish()

    page(2, "COHERENCE", "A signal that survives a fixed delay", "high.md", "score.csv")
    put(.085,.828,
        "The weak odd-count coefficient C oscillates with delay d. Its fastest possible term\n"
        "in this four-level model has angular frequency 28. Its complex amplitude z₂₈ links\n"
        "states differing by two quanta at level 2 and six at level 4.")
    heading(.738,"Fifteen rotations isolate one term")
    put(.085,.702,
        "Repeat the same preparation and delay. Before the probe, rotate levels 2 and 4\n"
        "by φ and 2φ. Weight the fifteen readings by their phases and average. Taking\n"
        "the magnitude cancels the common delay phase. Timing drift can spoil this test.")
    tint(.553,.614,ice)
    put(.5,.608,r"$\varphi_j=j\pi/15\qquad\frac{1}{15}\sum_{j=0}^{14} e^{-14i\varphi_j} C(d,\varphi_j)=e^{28id}z_{28}$",
        12.5,ha="center")
    put(.085,.525,"Amplitude |z₂₈| at duration 0.20",11,green,True)
    put(.915,.524,"Six launch grids",9.5,gray,True,ha="right")
    ax = axes(.188,.300,.674,.163,"x")
    for stage,name,c,marker in zip(stages,names,colors,["o","s","D"]):
        z = [float(scores[g+"_"+stage]["z28"]) for g in grids]
        ax.scatter(z,range(6),label=name,c=c,s=30,marker=marker,zorder=4)
        ax.annotate(f"{z[-1]:.3f}",(z[-1],5),xytext=(8,0),textcoords="offset points",
                    va="center",weight="bold",fontsize=9,color=c)
    ax.set_yticks(range(6),[g.title() for g in grids])
    ax.set_ylim(5.5,-.5)
    ax.set_xlim(0,2.7)
    ax.legend(loc="lower center",bbox_to_anchor=(.50,1.03),ncols=3,frameon=False,
              handletextpad=.2,fontsize=9,borderpad=.1)
    put(.085,.254,
        "Changing the oscillator basis in the shift run moves all three values. Each grid tests\n"
        "the same model with different numerical settings. Labels give the wide-grid values.",9.6,gray)
    put(.085,.202,"Erasing coherence between different level-4 counts makes this term vanish.",10.5,green,True)
    callout("The switch alone produces a signal. Independent squeezed states can also give\n"
            "a nonzero amplitude. Testing entanglement takes a separate calculation.","high.md")
    finish()

    page(3,"ENTANGLEMENT","How much timing variation matters?", "pairs.md","pairs.csv")
    put(.085,.828,
        "Before probing, trace out the source and levels 1 and 3. At levels 2 and 4, keep\n"
        "the vacuum and the first rotationally invariant pair in each. The resulting two\n"
        "qubits are entangled in all 18 calculations, including every switch-only control.")
    heading(.740,"A fixed delay changes only local phases")
    put(.085,.704,
        "Transpose the level-4 indices of the projected density matrix. A negative minimum\n"
        "eigenvalue proves entanglement. For two qubits, a positive semidefinite partial\n"
        "transpose also suffices to prove separability.")
    put(.085,.618,"Wide grid",11,green,True)
    put(.915,.617,"Before normalization",9.5,gray,True,ha="right")
    tint(.546,.585,ice)
    put(.103,.575,"Preparation",9.5,ink,True)
    cols = (.415,.58,.745,.897)
    for x, label in zip(cols,["Kept","Minimum","Width","Weight p"]):
        put(x,.575,label,9.5,ink,True,ha="right")
    for i,(run,name,c) in enumerate(zip(wide,names,colors)):
        y = .533-.038*i
        put(.103,y,name,10,c,True)
        r = pairs[run]
        values = (f"{float(r['prob']):.1%}",f"−{abs(float(r['minimum'])):.5f}",
                  f"{float(r['hi']):.5f}",f"{float(r['p']):.4f}")
        for x,value in zip(cols,values):
            put(x,y,value,10,c,True,ha="right")
    line(.424)
    put(.085,.407,
        "Kept is the probability of passing the local filters. Minimum is the smallest eigenvalue\n"
        "at fixed delay. Width is a rounded upper bound in conformal time. Test with full data.",9.6,gray)
    heading(.338,"Random delays can erase the projected entanglement")
    put(.085,.301,
        "Every distribution of delays within an interval narrower than the critical width\n"
        "preserves entanglement. At the upper bound, mixing the earliest and latest delays\n"
        "with probabilities p and 1 − p makes the projection separable. The full field can\n"
        "still be entangled. A fixed delay alone cannot produce this effect.")
    put(.085,.202,"All 18 stay entangled through width 0.04. Threshold bounds differ by 0.0000002.",
        9.9,green,True,url=repo+"jitter.py")
    widths = [float(pairs[g+"_offset"]["hi"]) for g in grids]
    callout(f"Offset widths vary from {min(widths):.5f} to {max(widths):.5f} across grids. These model tests\n"
            "cannot establish thermalization or identify the origin of the Big Bang.","README.md")
    finish()
