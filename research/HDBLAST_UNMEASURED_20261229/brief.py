"""Rebuild unmeasured.pdf with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

root = Path(__file__).resolve().parent
title = "Can a short interaction erase the pair signal?"
site = "https://maldonado-research.github.io/HDblast/arrival/#unmeasured"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_UNMEASURED_20261229/"
study = repo.replace("/blob/", "/tree/").rstrip("/")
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
        put(x, .061, name, 9, green, url=study if name == "Study" else repo+link)
    put(.915, .061, f"{n} / 6", 9, gray, True, ha="right")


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


names = ("Centered", "Offset", "Ground control")
colors = (green, rust, gray)
keys = (("B10b0_full", "pulse"), ("B10b1_full", "pulse"), ("B10b1_full", "ground"))


def chosen(source, levels):
    rows = read(source)
    return [[r for r in rows if (r["run"], r["stage"]) == key
             and int(r["M"]) == levels] for key in keys]


def triplet(source, levels):
    groups = chosen(source, levels)
    assert all(len(g) == 1 for g in groups)
    return [g[0] for g in groups]


def lower(x, places=4):
    from decimal import Decimal, ROUND_FLOOR
    return format(Decimal(str(x)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_FLOOR), "f")


def table(y, headers, values, positions=(.50,.70,.90)):
    tint(y-.034, y+.005, ice)
    put(.10,y-.004,"Preparation",10,ink,True)
    for x, label in zip(positions, headers):
        put(x,y-.004,label,10,ink,True,ha="right")
    for j, (c, name) in enumerate(zip(colors,names)):
        yy = y-.047-.038*j
        put(.10,yy,name,10,c,True)
        for x, values_j in zip(positions, values):
            put(x,yy,values_j[j],10.4,c,True,ha="right")
    line(y-.155)


def callout(y, text, **kwargs):
    tint(y-.020*len(text.splitlines())-.006, y+.013)
    put(.104, y, text, 9.9, ink, True, **kwargs)


three = triplet("speed", 3)
five = triplet("speed", 5)
assert np.all(column(three, "area_1pct") > column(five, "area_1pct"))
assert min(column(three, "area_1pct")) > .009279
assert len(read("speed")) == 84
for r in read("speed"):
    top = float(r["top"])
    assert abs(float(r["global_mixture"]) - (1-top)/2) < 1.e-9
    assert abs(float(r["global_centered"]) - (1-top)/(2-top)) < 1.e-9
    assert abs(float(r["global_gaussian"]) - (3-top-np.hypot(2, 1-top))/2) < 1.e-9

with PdfPages(root/"unmeasured.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                               "CreationDate":None, "ModDate":None}) as pdf:
    page(1, "QUANTUM RELAXATION", title.replace(" erase", "\nerase"), "speed.md", "speed.csv")
    put(.085,.787,"In HDblast, a five-dimensional pulse drives a quantum source on a growing shell. Once\n"
        "the source disconnects, can scattering erase traces of how the particles formed?\n"
        "We let the particles interact without measuring their initial energy or number. A\n"
        "specific pair can survive even when the interaction changes both quantities.")
    put(.085,.658,"How strong must the interaction be?",12.1,green,True)
    put(.085,.622,"Minimum required integrated strength to approach free thermal mixtures on level two",9.8,gray)
    ax=axes(.158,.404,.724,.149)
    for rows,dx,label,c in [(three,-.18,"Three levels",green),(five,.18,"Five levels",rust)]:
        pos=np.arange(3)+dx
        values=column(rows,"area_1pct")
        ax.bar(pos,values,color=c,width=.32,label=label)
        for x,v in zip(pos,values):
            ax.text(x,v+.0004,lower(v,6),ha="center",va="bottom",fontsize=8.8,color=c,weight="bold")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,
              handlelength=1.1,fontsize=9,borderpad=.1)
    ax.set_ylim(0,.016)
    ax.set_yticks([0,.005,.01,.015],["0","0.005","0.010","0.015"])
    ax.set_xticks(range(3),names)
    put(.085,.353,"Necessary lower bounds rounded down, with trace distance at most 0.01 as the target. The two extra\n"
        "levels start in vacuum. All three preparations use the finest recorded grid and release duration 0.15.\n"
        "The offset drive shifts the source’s center. The ground control repeats the release without a wave.",9,gray)
    section(.281,"What these numbers mean",
        "At three levels the offset field needs at least 0.009279 of integrated absolute\n"
        "coupling. The expanding shell leaves less than 0.36 conformal time after release\n"
        "on the assumed branch. The mean absolute coupling would have to exceed\n"
        "0.02577. Even a stronger interaction might fail to erase the pair signal.")
    callout(.144,"Adding empty levels weakens the bound. Another test survives at any finite\n"
        "number of levels, but it requires access to the whole field.")
    finish()

    page(2, "LOCAL AND GLOBAL TESTS", "What can four oscillators reveal?", "speed.md", "speed.csv")
    put(.085,.826,"At frequency two, four oscillators share a rotationally symmetric two-particle state.\n"
        "Look for this pair with every other level empty. Its probability p is a lower bound\n"
        "on seeing the pair when we ignore those other levels. A free thermal mixture has\n"
        "pair probability at most 16 / 729, even if its temperature varies between trials.")
    tint(.632,.715)
    put(.105,.699,"The speed limit at three harmonic levels",10.8,green,True)
    put(.105,.663,"Absolute change in arcsin √(p / λ)   ≤   √279  ×  integrated absolute coupling",11,ink,True)
    put(.085,.606,"Here λ is the field’s largest initial eigenvalue. The interaction is a real coupling\n"
        "times the angular average of the normal-ordered fourth power of the field. Its\n"
        "matrix elements out of the pair state have squared norm 279. At three levels,\n"
        "level two also stays even, strengthening the thermal comparison on page one.")
    put(.085,.482,"How far must the entire field stay from common comparison states?",11.2,green,True)
    table(.435,("Mixtures","Centered Gaussian","Any Gaussian"),
          [[lower(r[k],5) for r in three] for k in ("global_mixture","global_centered","global_gaussian")],
          (.416,.688,.90))
    put(.085,.261,"Trace distance gives the largest difference in probability for a yes-or-no measurement. The first column\n"
        "allows mixtures of free thermal products or coherent states. The other columns test one Gaussian state\n"
        "at a time, including squeezed states. All floors use the recorded numerical inputs.",9,gray)
    put(.085,.178,"The quartic interaction preserves even total particle count and unitary evolution\n"
        "preserves the eigenvalues. Together these facts exclude the targets above. Local\n"
        "observables may still relax. Conditioning a thermal state on parity changes the test.")
    finish()

    page(3, "INSTANTANEOUS INTERACTION", "The field can give energy back", "kick.md", "kick_match.csv")
    rows=[r for r in read("kick_match") if float(r["theta"])==.005]
    assert len(rows)==24 and min(column(rows,"gap_lo"))>.0005
    data=sorted([r for r in rows if r["run"]=="B10b1_full"],key=lambda r:int(r["M"]))
    levels=column(data,"M")
    assert np.array_equal(levels,np.arange(3,9))
    for k in ("pulse_work","ground_work"):
        assert np.all((column(rows,k)<0)==(column(rows,"M")<=5))
    put(.085,.826,"After release, wait 0.15 conformal time. Apply the same instantaneous interaction\n"
        "of area 0.005 to the offset field and its ground control. The sudden change shifts\n"
        "field momenta. The resulting work on the field has a term linear in area, which can\n"
        "be negative, and a positive quadratic term that grows as we include more levels.")
    put(.085,.71,"Change in free conformal energy of the field",11.6,green,True)
    ax=axes(.145,.447,.725,.199)
    ax.axhline(0,color=ink,lw=.9)
    for k,dx,label,c in [("pulse_work",-.18,"Offset",rust),("ground_work",.18,"Ground control",gray)]:
        ax.bar(levels+dx,column(data,k),color=c,width=.32,label=label)
    ax.legend(loc="upper left",frameon=False,handlelength=1.1,fontsize=9.4,borderpad=.2)
    ax.set_ylim(-.77,3.05)
    ax.set_yticks([-.5,0,1,2,3],["−0.5","0","1","2","3"])
    ax.set_xticks(levels)
    ax.set_xlabel("Number of complete harmonic levels",fontsize=9.4,labelpad=6)
    put(.085,.38,"Finest preparation grid   /   In both cases the field loses energy with three through five levels and gains\n"
        "energy with six through eight. This sign reversal occurs on all four preparation grids tested.",9,gray)
    section(.302,"A different signal survives this change of sign",
        "The chance of an odd count at frequency one is higher in the offset field than in\n"
        "the control. At three levels on the finest grid, the gap is between 0.0535 and\n"
        "0.0580 percentage points. Across all 24 comparisons it exceeds 0.050 percentage\n"
        "points. These bounds on the sudden interaction use recorded numerical moments.")
    assert float(data[0]["gap_lo"])>.000535 and float(data[0]["gap_hi"])<.000580
    callout(.153,"A difference between the preparations survives, even when both lose energy.\n"
        "The sign of the work depends on how many empty levels the model admits.")
    finish()

    page(4, "FINITE DURATION", "A first measurement changes the answer", "smooth.md", "paths.csv")
    paths=[r for r in read("paths") if int(r["cut"])==40]
    assert len(paths)==72 and min(column(paths,"low"))/(1+1024/19683)>.0127
    gates=[r for r in paths if float(r["area"])==.005]
    assert len(gates)==24
    for r in gates:
        if float(r["T"])==.15:
            assert float(r["hi0"])<float(r["lo_joint"])
        else:
            assert float(r["lo0"])>float(r["hi_joint"])
    put(.085,.826,"Keep three harmonic levels and replace the impulse with a smooth pulse of area\n"
        "0.005 starting at release completion. Measure the pair with every other level empty.\n"
        "Repeat after first measuring the total free energy and particle number and ignoring\n"
        "the outcomes. That first measurement destroys coherence between sectors.")
    put(.085,.71,"Pair probability without and with the initial measurement",11.5,green,True)
    put(.085,.674,"Without minus with   /   percentage points on the finest preparation grid",9.7,gray)
    ax=axes(.163,.425,.71,.181)
    ax.axhline(0,color=ink,lw=.85)
    for t,dx,col,mark in [(.15,-.125,rust,"s"),(.30,.125,green,"o")]:
        data=[next(r for r in gates if (r["run"],r["stage"])==k and float(r["T"])==t) for k in keys]
        mid=100*(column(data,"p0")-column(data,"joint"))
        lo=100*(column(data,"lo0")-column(data,"hi_joint"))
        hi=100*(column(data,"hi0")-column(data,"lo_joint"))
        ax.errorbar(np.arange(3)+dx,mid,yerr=(mid-lo,hi-mid),color=col,
                    marker=mark,linestyle="none",markersize=5,capsize=4,
                    lw=1.4,label=f"Duration {t:.2f}")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,
              handlelength=1.1,fontsize=9,borderpad=.1)
    ax.set_xlim(-.45,2.45)
    ax.set_ylim(-.112,.18)
    ax.set_yticks([-.1,-.05,0,.05,.1,.15],["−0.10","−0.05","0","0.05","0.10","0.15"])
    ax.set_xticks(range(3),names)
    put(.085,.38,"The difference switches sign on all four grids. Bars account for propagation error and omitted states\n"
        "above free energy 40 in the three levels. They exclude floating-point and preparation errors.",9,gray)
    section(.307,"What happens without the first measurement?",
        "On the finest grid, extending the pulse from 0.15 to 0.30 reverses the change\n"
        "from the initial pair probability. At 0.30 the centered case rises from 9.226%\n"
        "to about 9.331%. With the first measurement it falls to 9.181%. The offset case\n"
        "on the coarsest grid stays below its starting value in both protocols.")
    callout(.161,"Without an initial measurement, level two stays more than 0.0127 in trace\n"
        "distance from free thermal mixtures. This covers 72 settings at areas 0.005,\n"
        "0.015 and 0.030 and every delay with delay plus duration at most 0.36.")
    finish()

    page(5, "HIGH FREQUENCIES", "Smooth edges can still cost energy", "uv.md", "uv.csv")
    put(.085,.826,"Now include the entire tower of harmonic levels. Count events with exactly four\n"
        "particles in the initially empty levels from four upward. At first order, making all\n"
        "four particles takes the entire quartic interaction and leaves the lower levels alone.\n"
        "Coherence in those levels cannot cancel this contribution.")
    put(.085,.708,"Energy coefficient from four particles in the empty levels",11.6,green,True)
    ax=axes(.17,.445,.716,.202)
    m=np.arange(8.,100001.)
    c=(m**4-145*m*m)/8+42*m+324
    c[0]=6
    z=.36*m
    cosine=np.pi**2*np.sin(z)/(z*(np.pi**2-z**2))
    beta=105*((15-6*z**2)*np.sin(z)+(z**3-15*z)*np.cos(z))/z**7
    for f,col,lab in [(cosine,rust,"Squared cosine"),(beta,green,"Cubic edges")]:
        y=np.cumsum(2*m*c*f**2)
        ax.plot(m,y,color=col,label=lab,lw=1.9)
    uv=read("uv")
    assert float(uv[0]["beta_W4_lo"]) < y[-1] < float(uv[0]["beta_W4_hi"])
    ax.legend(loc="upper left",frameon=False,handlelength=1.6,fontsize=9.3,borderpad=.15)
    ax.set_xscale("log")
    ax.set_xlim(8,100000)
    ax.set_ylim(0,56000)
    ax.set_yticks([0,15000,30000,45000],["0","15,000","30,000","45,000"])
    ax.set_xticks([10,100,1000,10000,100000],["10","100","1,000","10,000","100,000"])
    ax.tick_params(which="minor",length=0)
    ax.set_xlabel("Largest m in the sum over energies 2m   /   logarithmic scale",fontsize=9.2,labelpad=6)
    put(.085,.375,"Duration 0.36, unit integral for both profiles. Divide the energy contribution by the square of the signed\n"
        "area and take the weak limit before summing over modes. These are coefficients of that expansion.",9,gray)
    section(.30,"Why the curves diverge",
        "The squared cosine reaches zero with zero slope at both ends. It gives a finite\n"
        "probability coefficient, yet each decade at high energy adds almost the same\n"
        "energy cost. The sum diverges logarithmically. The page four pulse uses u³(1 − u)³,\n"
        "scaled to the chosen area. Time u runs from zero to one. Its second derivative\n"
        "vanishes at the endpoints. Its energy coefficient here converges to about 18,070.")
    callout(.15,"This counts energy in one outgoing channel. Other channels may take energy\n"
        "from occupied levels, so the total work can differ.")
    finish()

    page(6, "DURATION AND WORK", "A cost that pulse shaping cannot avoid", "uv.md", "uv.csv")
    put(.085,.827,"Every pulse of nonzero area puts energy into the empty high frequencies\n"
        "in the weak expansion of this continuum model. Area is the time integral of the\n"
        "coupling, allowing changes of sign. Short pulses have broad spectra. The number\n"
        "of ways to make four particles grows rapidly with their energy.")
    put(.085,.714,"Strict lower bounds for four particles in levels four and above",11.6,green,True)
    tint(.632,.672,ice)
    put(.104,.66,"Maximum duration",10,ink,True)
    put(.631,.66,"Probability coefficient",10,ink,True,ha="right")
    put(.899,.66,"Energy coefficient",10,ink,True,ha="right")
    for j,row in enumerate(uv[:6]):
        yy=.619-.035*j
        for x,field in [(.104,"T"),(.631,"strict_lower_P4"),(.899,"strict_lower_W4")]:
            put(x,yy,row[field] if field=="T" else f"{int(row[field]):,}",10.4,
                green if j==0 else ink,j==0,ha="left" if field=="T" else "right")
    line(.414)
    put(.085,.396,"The first duration uses the expanding shell bound after release. The second uses an auxiliary radiation\n"
        "model. A shorter pulse satisfies every longer duration limit. Integer matrix checks verify the bounds.",9,gray)
    section(.324,"Where the calculation ends",
        "A wall with finite thickness or a source unable to respond at high frequencies\n"
        "could change the spectrum. Multiplying these coefficients by a finite area squared\n"
        "does not give a reliable prediction at strong coupling. The three-level thresholds\n"
        "on page one and the infinite tower here belong to different models.")
    callout(.178,"Next, derive how the wall couples at each frequency. Evolve the source and the\n"
        "field together, tracking work and pair survival on the same expansion clock.\n"
        "The calculations establish neither a thermal plasma nor a cosmological origin.")
    finish()
