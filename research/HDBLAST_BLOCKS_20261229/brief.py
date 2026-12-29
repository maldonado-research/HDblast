"""Rebuild blocks.pdf with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

root = Path(__file__).resolve().parent
title = "Can resonant scattering thermalize the released field?"
site = "https://maldonado-research.github.io/HDblast/arrival/#blocks"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_BLOCKS_20261229/"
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


def chosen(source, mode=None):
    rows = read(source)
    return [[r for r in rows if (r["run"], r["stage"]) == key
             and (mode is None or r["mode"] == mode)] for key in keys]


def triplet(source, mode=None):
    groups = chosen(source, mode)
    assert all(len(g) == 1 for g in groups)
    return [g[0] for g in groups]


def lower(x, places=4):
    from decimal import Decimal, ROUND_FLOOR
    return format(Decimal(str(x)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_FLOOR), "f")


def upper(x, places=4):
    assert float(x) > 0
    return lower(-float(x), places).lstrip("-")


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


obs = triplet("obstruction")
local = triplet("local")
shift = triplet("dark", "shifted")
prepared = triplet("dark", "prepared")
dephased = triplet("dark", "dephased")
assert len(read("obstruction")) == len(read("local")) == 12
for r in read("obstruction"):
    assert 0 < float(r["singlet"]) < float(r["flat"]) < 1
    assert float(r["p22"]) < min(float(r["p24"]),float(r["p26"]))
    assert abs(float(r["level2_thermal"])-float(r["pair_weight"])*19683/20707) < 2e-10
for r in read("dark"):
    bound = 1 - float(r["dark_30"]) - float(r["dark_32_60"])
    assert abs(bound-float(r["odd_max"])) < 1e-12
    assert 0 < bound < 1
    if r["mode"] == "shifted":
        err = .15*float(r["phase_linear"]) + .15**2*float(r["phase_quadratic"])
        assert abs(bound+err-float(r["odd_max_phase15"])) < 1e-12
assert min(column(read("local"),"ratio_min")) > 15.10
assert min(column(read("local"),"p022")) > .03
assert 6*np.cos(.72)**2 > 3.391

with PdfPages(root/"blocks.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                          "CreationDate":None, "ModDate":None}) as pdf:
    page(1, "QUANTUM RELAXATION", title.replace(" the released", "\nthe released"),
         "higher.md", "higher.csv")
    put(.085,.787, "In the HDblast model a wave in five dimensions changes the stiffness of a quantum\n"
        "spring on an expanding shell. The offset drive also shifts its center. We disconnect\n"
        "the spring from the field and allow pairs to scatter in both directions. Four modes\n"
        "keep a record of pair production, even in the control released without a wave.")
    put(.085,.659,"How far from thermal equilibrium must those four modes stay?",11.6,green,True)
    put(.085,.624,"Lower bounds on trace distance from any mixture of free thermal states",9.6,gray)
    ax=axes(.142,.409,.741,.148)
    d=column(obs,"level2_thermal")
    extra=triplet("higher")
    w=column(obs,"pair_weight")
    assert max(abs(w-column(extra,"pair"))) < 1.e-9
    C=1024/19683
    extended=column(extra,"thermal")
    assert max(abs(extended-np.maximum(w-16/729,(w-C*(1-column(extra,"even")))/(1+C)))) < 2.e-9
    assert min(extended) > .0499
    for col,shift_x,label,c in [(d,-.18,"Three levels",green),
                                (extended,.18,"Additional levels initially empty",rust)]:
        positions=np.arange(3)+shift_x
        ax.bar(positions,col,color=c,width=.318,label=label)
        for x,v in zip(positions,col):
            ax.text(x,v+.004,lower(v),ha="center",va="bottom",fontsize=9.2,color=c,weight="bold")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,
              handlelength=1.1,fontsize=9,borderpad=.1)
    ax.set_ylim(0,.14)
    ax.set_yticks([0,.04,.08,.12],["0","0.04","0.08","0.12"])
    ax.set_xticks(range(3),names)
    put(.085,.362,"Finest grid   /   Source B, coupling 10 and release duration 0.15. Both tests require conservation of free\n"
        "energy and particle number sector by sector, and preservation of the O(4) singlet. The added levels start\n"
        "in vacuum after release. The preparation itself still uses only the first three harmonic levels.",9,gray)
    section(.275,"How the four modes reveal a difference",
        "Trace distance is the largest possible difference in outcome probability for a\n"
        "yes-or-no test. A pair measurement at frequency two separates the centered field\n"
        "from every free thermal mixture by at least ten percentage points even with extra\n"
        "levels. Temperature and chemical potential may vary between trials.")
    callout(.145,"The separation persists for arbitrary scattering with these symmetries. A short\n"
        "local pulse can change particle number, so the conclusion needs a fresh test there.")
    finish()

    page(2, "PHASE CONTROL", "A phase shift protects the pairs", "dark.md", "dark.csv")
    put(.085,.826,"The field has one, four and nine oscillators at frequencies 1, 2 and 3. Initially the\n"
        "level counts t₁, t₂ and t₃ are even. The exchange trades two frequency-2 quanta\n"
        "for one each at frequencies 1 and 3, and back. This can make level one odd.")
    tint(.659,.742)
    put(.105,.730,"Two conserved quantities",10.6,green,True)
    put(.105,.698,"Particle count    N = t₁ + t₂ + t₃",10.6,ink,True)
    put(.488,.698,"Free energy    E = t₁ + 2t₂ + 3t₃",10.6,ink,True)
    section(.625,"One superposition resists the exchange",
        "Within each group at fixed N and E, a particular superposition of pair states has\n"
        "zero exchange amplitude to every neighboring odd state. Its coefficients alternate\n"
        "in sign as t₁ increases by two. Projecting onto this stationary state gives an upper\n"
        "bound on the odd probability at every interaction strength and duration.")
    put(.085,.491,"Upper limits on the probability of an odd count at level one",11.4,green,True)
    table(.442,("Prepared","Shift by π/2","With phase error"),
          [[upper(r[k],6) for r in data] for data,k in
           [(prepared,"odd_max"),(shift,"odd_max"),(shift,"odd_max_phase15")]],(.455,.665,.90))
    put(.085,.269,"Finest grid   /   Upper limits rounded up. Every omitted sector above N = 60 may contribute odd counts.\n"
        "The last column allows an error of up to 0.15 radians in the imposed phase, at any exchange area.",
        9,gray,url=repo+"phase_check.py")
    put(.085,.207,"Rotating only level one by π/2 inserts the alternating signs while preserving all\n"
        "initial count probabilities. A free delay gives every state in a group the same phase\n"
        "and cannot achieve this. The selective rotation is a proposed intervention. Even\n"
        "with the stated error, every ceiling in the last column lies below the corresponding\n"
        "prepared probability at exchange area 0.15 on the next page.")
    finish()
    page(3, "FINITE EXCHANGE", "The mean count reverses direction", "flow.py", "paths.csv")
    put(.085,.826,"Exchange area θ integrates the interaction strength over conformal time. We evolve\n"
        "454 sectors and bound what the remaining sectors can add. The results below use\n"
        "the finest grid. The area 0.15 is independent of the release duration 0.15.")
    groups = [chosen("paths", mode) for mode in ("prepared","dephased","shifted")]
    series = [[sorted(group,key=lambda r:float(r["theta"])) for group in mode] for mode in groups]
    for mode in series:
        for rows in mode:
            assert np.allclose(column(rows,"theta"),np.arange(1,7)/20)
            assert np.min(column(rows,"covered")) > .997
            assert np.all(column(rows,"odd_min") <= column(rows,"odd_max"))
    put(.085,.741,"Probability of an odd count at level one after exchange",11.5,green,True)
    ax=axes(.151,.505,.554,.184)
    ax.axvline(.15,color=gray,lw=1,ls="--")
    for j,rows in enumerate(series[0]):
        low,high=(np.r_[0,100*column(rows,k)] for k in ("odd_min","odd_max"))
        center=(high+low)/2
        ax.errorbar(np.arange(7)/20,center,yerr=(high-low)/2,
                    color=colors[j],marker=("o","^","s")[j],markersize=4,capsize=2.7,lw=1.6)
        ax.text(.313,center[-1],names[j],color=colors[j],weight="bold",fontsize=9.7,va="center")
    ax.set_xticks(np.arange(7)/20,["0","0.05","0.10","0.15","0.20","0.25","0.30"])
    ax.set_yticks([0,5,10,15,20],["0","5%","10%","15%","20%"])
    ax.set_xlim(-.006,.306)
    ax.set_ylim(-.5,20.5)
    ax.set_xlabel("Exchange area θ",fontsize=9.4,labelpad=5)
    put(.085,.434,"Odd probability at θ = 0.15 for three choices of initial phase",11.4,green,True)
    def percent(row,digits):
        return lower(100*float(row["odd_min"]),digits)+"–"+upper(100*float(row["odd_max"]),digits)+"%"
    sample=[[mode[j][2] for j in range(3)] for mode in series]
    for j,(p,d,s) in enumerate(zip(*sample)):
        assert float(p["odd_min"]) > float(d["odd_max"])
        assert float(d["odd_min"]) > float(s["odd_max"])
        assert float(d["odd_max"]) <= float(dephased[j]["odd_max"])
        assert float(p["odd_min"]) > float(shift[j]["odd_max_phase15"])
    table(.39,("Prepared","Randomized","Shift by π/2"),
          [[percent(r,p) for r in rows] for rows,p in zip(sample,(2,2,4))],(.435,.65,.90))
    put(.085,.218,"Randomization removes coherence between different level counts. Plot markers use prepared midpoints.\n"
        "Bars and ranges bound omitted sectors only. Lines guide the eye. These are numerical calculations\n"
        "with no allowance for propagation or preparation error.",9,gray,url=repo+"intervals.py")
    row=sample[0][0]
    assert 0 < float(row["delta_min"]) < float(row["delta_max"])
    callout(.145,"The centered mean count at level one starts by falling as −0.11383 θ². At area\n"
        f"0.15 it has risen by {lower(row['delta_min'],5)} to {upper(row['delta_max'],5)} above its starting value.",
        url=repo.replace("HDBLAST_BLOCKS","HDBLAST_PROBE")+"correlations.csv")
    finish()

    page(4, "DISTINGUISHING STATES", "What counts as thermal?", "obstruction.md", "obstruction.csv")
    put(.085,.827,"In three levels the frequency-2 modes have even total count because E − N = t₂ + 2t₃\n"
        "stays even. When E = N + 2 there are two possible outcomes. A single frequency-3\n"
        "quantum cannot be a rotational singlet. That leaves a unique frequency-2 pair\n"
        "invariant under rotations, a coherent sum over the four modes.")
    section(.715,"A direct comparison on those modes",
        "Let w be the weight of E = N + 2 through N = 60. The chance of that pair\n"
        "is at least w. In a free thermal mixture it is at most C times the odd probability,\n"
        "with C = 1024 / 19683. A test accepting this pair and accepting any other even\n"
        "outcome with probability C / (1 + C) separates the states by at least w / (1 + C).")
    put(.085,.574,"Trace distance for the full three-level field",11.6,green,True)
    table(.531,("All states","Singlets","Inversion"),
          [[lower(r[k]) for r in obs] for k in ("flat","singlet","inversion")])
    put(.085,.358,"Floors rounded down. The first two columns allow any mixture of sectors uniform over all constituent\n"
        "states or only over the rotational singlets, respectively. The third tests thermal singlet mixtures.",9,gray)
    put(.085,.292,"Each even triple initially carries one radial state. Unitary exchange preserves the\n"
        "rank of each sector, giving the first two bounds. Even after averaging over unknown\n"
        "interactions, the inversion at N = 2 survives. Both E = 4 and E = 6 are more likely\n"
        "than E = 2. Positive-temperature singlet Gibbs mixtures forbid that ordering.")
    put(.085,.202,"Why the pair survives extra levels",11.6,green,True,url=repo+"higher.md")
    put(.085,.167,"A quantum of frequency four or higher costs at least three units of E − N. The pair at\n"
        "E − N = 2 stays protected. Its thermal probability is at most 16 / 729. Page one takes the\n"
        "larger of w − 16 / 729 and the bound from the pair test above adjusted for possible\n"
        "odd counts. The linked derivation gives the explicit parity bound.",9.8,ink,url=repo+"higher.md")
    finish()

    page(5, "LOCAL INTERACTION", "The short pulse opens other channels", "local.md", "local.csv")
    put(.085,.826,"Can a local interaction produce just the desired exchange? Test a nonnegative pulse\n"
        "multiplying the normal-ordered fourth power of the field. Resolve N and E before\n"
        "and after the pulse, preserving the coherence inside each sector. Compare two\n"
        "outcomes in the limit of vanishing pulse strength.")
    tint(.609,.706)
    put(.105,.69,"R",12,green,True)
    put(.156,.688,"An odd level-one count at unchanged energy and particle number.",10.3)
    put(.105,.65,"L",12,rust,True)
    put(.156,.648,"An extra level-two pair, adding four energy units and two particles.",10.3)
    put(.085,.581,"Weak-pulse coefficients with three harmonic levels",11.6,green,True)
    table(.529,("R","L at least","L / R at least"),
          [[lower(r[k],2) for r in local] for k in ("odd","leakage_min","ratio_min")])
    put(.085,.354,"Divide each probability by the squared area and take the weak limit. Values use initial sectors through\n"
        "N = 30, with no renormalization. Each entry is rounded down separately. These coefficients cannot\n"
        "be used as probabilities at a fixed area such as 0.15.",9,gray)
    section(.271,"The clock prevents destructive cancellation",
        "Under the assumed expansion with nonnegative density and mass, less than 0.36\n"
        "units of conformal time remain after release. The extra-pair phase sweeps at\n"
        "most 1.44 radians. Positive pulse weights keep at least a fraction cos(0.72) of its\n"
        "zero-frequency amplitude, regardless of pulse shape.")
    assert min(column(read("local"),"ratio_min_prior")) > 15.12
    callout(.145,"In three levels, L through N = 60 and the recorded unrestricted R give L / R above\n"
        "15.12 in all twelve runs. With finite moments and R > 0 the analytic floor is 3.391.")
    finish()

    page(6, "RETURN AND LIMITS", "Elastic shifts change the return", "local.md", "local.csv")
    put(.085,.826,"Keep every energy-conserving term of the quartic interaction in the three levels.\n"
        "Elastic terms change the evolution even at fixed N and E. For even N from four\n"
        "upward, the three-state groups at E = N + 4 now return at area 2π.")
    put(.085,.736,"Chance of an odd level-one count in the N = 4, E = 10 group",11.6,green,True)
    h=np.array([[10.,4.,0],[4.,8.,np.sqrt(6)],[0,np.sqrt(6),9.]])
    e,v=np.linalg.eigh(h)
    assert np.max(abs((e-9)**3-23*(e-9)+6)) < 1.e-10
    grid=np.linspace(0,2*np.pi,801)
    chance=abs((v[2]*v[0])@np.exp(-1j*np.outer(e,grid)))**2
    assert abs(chance[-1]-.28848093035491) < 1.e-12
    ax=axes(.145,.499,.614,.19)
    ax.plot(grid/np.pi,chance,lw=1.65,color=green)
    ax.plot(2,chance[-1],marker="o",color=rust)
    ax.text(2.05,chance[-1],f"{chance[-1]:.2%}\nat 2π",va="center",fontsize=10,color=rust,weight="bold")
    ax.set_xlim(0,2.02)
    ax.set_ylim(0,.86)
    ax.set_yticks([0,.2,.4,.6,.8],["0","20%","40%","60%","80%"])
    ax.set_xticks([0,.5,1,1.5,2],["0","π/2","π","3π/2","2π"])
    ax.set_xlabel("Resonant area θ",fontsize=9.4,labelpad=4)
    put(.085,.433,"Conditional on this group, the initial state has counts (0, 2, 2). It reaches (1, 0, 3) through an intermediate\n"
        "state. The group carries more than 3% of each of the twelve simulated preparations.",9,gray)
    put(.085,.365,"Here the two successive energy gaps of the interaction matrix have an irrational\n"
        "ratio. Exact cancellation would require all three phases to agree. This rules out\n"
        "a perfect global return to even counts at nonzero area, while allowing close returns.")
    section(.27,"What the shell still needs",
        "The release switch supplies energy even in the ground control. Its stress, the\n"
        "subsequent interaction strength and the available area need a common physical\n"
        "model. Additional levels, number-changing reactions and coupling to a bath can\n"
        "change the tests. The calculation establishes no plasma or cosmological origin.")
    callout(.145,"Next, evolve the local interaction without first removing energy-changing terms.\n"
        "Track the work source and compare equilibration to expansion on the same clock.")
    finish()
