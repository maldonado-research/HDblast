"""Rebuild probe.pdf with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

root = Path(__file__).resolve().parent
title = "What can a local detector learn from a quantum pulse?"
site = "https://maldonado-research.github.io/HDblast/arrival/#probe14"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_PROBE_20261229/"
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


def contrast(tag, b, delay):
    """Leading response difference by direct 40-node quadrature of the local probe."""
    run = f"B10b{b}_{tag}_150"
    rows = [r for r in moments if r["run"] == run]
    field = {(r["stage"], int(r["n"])): np.array([float(r[k]) for k in ("Q", "P", "C")])
             for r in rows}
    t, w = np.polynomial.legendre.leggauss(40)
    t = .03*(1+t)
    w = .03*w*np.sin(np.pi*t/.06)**2*np.exp(1j*t)
    out = 0.
    for n in range(1, len(field)//2+1):
        q, p, c = field["pulse", n] - field["ground", n]
        phi = n*(t + np.asarray(delay)[..., None])
        x = np.cos(phi)@w
        y = np.sin(phi)@w/n
        out += n*n*(q*abs(x)**2+p*abs(y)**2+2*c*(x.conjugate()*y).real)
    return out*1000


def crossing(tag):
    lo, hi = 0., .24
    for _ in range(35):
        mid = (lo+hi)/2
        if contrast(tag, 0, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


moments = read("moments")


def series(name, tag="three"):
    data = {(r["run"], r["stage"]): r for r in read(name)}
    return [data[f"B10b{b}_{tag}_150", state] for b, state in
            [(0, "ground"), (0, "pulse"), (1, "pulse")]]


def response(tag):
    return 1000 * np.array([column(series("detector", tag), field)
                            for field in ("U0", "extra", "U1", "U2")]).T


names = ("Ground", "Centered", "Offset")
colors = (gray, green, rust)
markers = ("s", "o", "^")
base, other = series("release"), series("release", "adapt")
alternate = [r for r in read("alternate") if int(r["steps"]) == 192]
control = response("three")
evidence = {r["run"]: r for r in read("reversal")}
for b in (0, 1):
    for tag in ("three", "adapt", "full"):
        test = evidence[f"B10b{b}_{tag}_150"]
        sign = 2*b-1
        assert int(test["direction"]) == sign and float(test["shift_margin"]) > 0
        assert float(test["early_lower"]) > 0 and sign*float(test["late_bound"]) > 0
c1, c2, c3 = map(crossing, ("three", "adapt", "full"))
assert 0 < c2 < c1 < .06 and abs(c3-c2) < .0001
refined = evidence["B10b0_full_150"]
early = np.floor(float(refined["first_possible"])*10000)/10000
late = np.ceil(float(refined["last_possible"])*10000)/10000
assert early < c3 < late
imitators = {(r["run"], r["stage"], int(r["H"])): int(r["matched"])
             for r in read("imitation") if int(r["settings"]) == 4}
for b, h in ((0,9), (1,8)):
    run = f"B10b{b}_three_150"
    assert imitators[run, "pulse", h] == 1
    assert imitators[run, "pulse", 9] == 1
    assert float(series("detector")[b+1]["fifth_floor"]) > 0

for tag in ("three", "adapt", "full"):
    u = response(tag)
    assert u[1, 0] > u[0, 0] and np.all(u[1, 1:] < u[0, 1:]) and np.all(u[2] > u[0])
    for r in series("witness", tag):
        assert r["single"] == "0" and r["calibrated"] == "1" and float(r["gain"]) == 1
assert max(column(alternate, "energy_error")) < 2.45e-5
assert max(abs(column(base+other, "defect"))) < 4.e-6
delta = {k:float(base[2][k])-float(base[0][k]) for k in ("free","H","W","K")}
assert delta["free"] > delta["H"] > 0
assert float(base[1]["W"]) < float(base[0]["W"])

with PdfPages(root/"probe.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                          "CreationDate":None, "ModDate":None}) as pdf:
    page(1, "LOCAL MEASUREMENT", "What can a local detector learn\nfrom a quantum pulse?",
         "detector.md", "detector.csv")
    put(.085, .78, "In a five-dimensional simulation, a wave changes the stiffness of a quantum spring\n"
        "on an expanding shell. It can also shift the spring’s center. After disconnecting\n"
        "the spring from the field, we compare the detector to a control without the wave.")
    put(.085, .68, "Detector response after the pulse minus the ground control", 11.5, green, True)
    put(.085, .647, "Difference in response coefficient, multiplied by 1,000", 9.5, gray)
    ax = axes(.163, .419, .57, .19)
    delay = [0, .06, .12, .24]
    ax.axhline(0, color=gray, lw=1.2, ls="--")
    grid = np.linspace(0,.24,200)
    for j in (1, 2):
        for tag,style in (("three","-"),("adapt","--")):
            u = response(tag)
            d = u[j]-u[0]
            assert np.max(abs(contrast(tag,j-1,delay)-d)) < 1.e-9
            ax.plot(grid, contrast(tag,j-1,grid), ls=style, color=colors[j], lw=1.8)
        d = control[j]-control[0]
        ax.plot(delay, d, ls="none", marker=markers[j], color=colors[j], ms=6)
        ax.text(.25, d[-1], names[j]+f"\n{d[-1]:+.3f}", fontsize=10,
                weight="bold", color=colors[j], va="center")
    ax.set_xlim(-.007,.245)
    ax.set_xticks(delay, ["0", "0.06", "0.12", "0.24"])
    ax.set_ylim(-.8,.8)
    ax.set_yticks([-.8, -.4, 0, .4, .8])
    ax.set_xlabel("Conformal delay after release", fontsize=9.5, labelpad=5)
    put(.085, .351, "Source B   /   14 field oscillators, coupling 10, release duration 0.15. The solid curves and points use\n"
        "the baseline basis. Dashes show the changed basis. Each delay uses a fresh copy. The leading click\n"
        "probability equals the coefficient times the squared detector coupling.", 9, gray)
    section(.267, "The centered drive crosses the control exactly once",
            "From delay 0 to 0.24 the centered difference falls through zero. The offset\n"
            "difference starts positive and grows. With these field moments this holds for any\n"
            "nonnegative window of positive area within 0.06 and gap magnitude below π/0.12.")
    tint(.108, .163)
    put(.103, .153, f"At unit gap the sine-squared probe crosses at {c1:.4f} in the baseline and {c3:.4f} after\n"
        f"refinement. The refined crossing lies within {early:.4f} to {late:.4f} for every allowed probe.",
        9.6, ink, True, url=repo+"reversal.md")
    finish()

    page(2, "ENERGY ACCOUNTING", "The switch itself excites the field", "alternate.md", "release.csv")
    put(.085, .827, "The spring acts as a pump for the field. The control starts in their joint ground\n"
        "state. Turning off the coupling on the same schedule costs energy even here.\n"
        "The field energy left after release therefore includes an apparatus contribution.")
    put(.085, .731, "Energy before and after release", 12.3, green, True)
    put(.085, .695, "Initial joint excitation  +  calibrated switch work  =  final pump energy  +  free field energy",
        9.8, gray)
    for y, data, label in ((.648,base,"Baseline"), (.479,other,"Changed basis")):
        tint(y-.032, y+.005, ice)
        put(.098, y-.004, label, 10, ink, True)
        for x, text in zip((.45,.59,.735,.895), ("Initial","Work","Pump","Field")):
            put(x, y-.004, text, 10, ink, True, ha="right")
        for j,r in enumerate(data):
            yy = y-.045-.035*j
            put(.098, yy, names[j], 10, colors[j], True)
            for x, field in zip((.45,.59,.735,.895), ("H","W","K","free")):
                put(x, yy, f"{float(r[field]):.3f}", 10.4, colors[j], ha="right", bold=field=="W")
    line(.33)
    put(.085, .317, "Conformal oscillator units. Both calculations use the same number of basis states. The second changes\n"
        "the reference frequencies used to represent them. Entries are rounded independently.", 9, gray)
    section(.251, "Why the field can gain more than the pulse supplied",
            f"In the baseline offset case the field gains {delta['free']:.3f} over the control. The pulse left\n"
            f"{delta['H']:.3f} in the joint system. The switch adds {delta['W']:.3f} more than in the control and\n"
            f"the pump retains {delta['K']:.3f} more. The centered drive reduces switch work.")
    off = next(r for r in alternate if r["run"]=="B10b1_three_150" and r["stage"]=="pulse")
    put(.085, .133, f"Offset work   /   Mass term {float(off['bare']):.3f}, frequency subtraction +{float(off['shift']):.3f}, "
        f"ground calibration +{float(off['G']):.3f}.", 9, green, True, url=repo+"alternate.csv")
    finish()

    page(3, "RESOLUTION", "Two cutoffs change the answer", "emit.py", "release.csv")
    put(.085, .826, "The first cutoff selects which oscillators exist in the field model. The second\n"
        "limits how many quantum states represent each group of oscillators. They test\n"
        "different uncertainties. Both change the amount of energy released.")
    for x, label in [(.085,"Ground control"), (.5,"Fixed set of 14 oscillators")]:
        put(x, .728, label, 11.4, green, True)
        put(x, .698, "Free field energy after release", 9.4, gray)
    ax = axes(.13, .462, .285, .192)
    val = [float(series("release", tag)[0]["free"]) for tag in ("one", "five", "three")]
    ax.bar(range(3), val, color=gray, width=.57)
    for i,v in enumerate(val):
        ax.text(i, v+.42, f"{v:.2f}", ha="center", color=gray, weight="bold", fontsize=9)
    ax.set_xticks(range(3), ["1","5","14"])
    ax.set_yticks([0, 4, 8, 12])
    ax.set_ylim(0, 12)
    ax.set_xlabel("Field oscillators retained", fontsize=9.4, labelpad=5)
    ax = axes(.55, .462, .262, .192)
    states = [6, 9, 12, 18, 24]
    field = [column(series("release", tag), "free") for tag in ("thin", "three", "thick", "deep", "long")]
    for j, vals in enumerate(np.array(field).T):
        ax.plot(states, vals, marker=markers[j], color=colors[j], lw=2, ms=5)
        ax.text(25, vals[-1], names[j], va="center", color=colors[j], weight="bold", fontsize=9)
    ax.set_xticks(states)
    ax.set_xlim(5,25)
    ax.set_yticks([0, 4, 8, 12, 16])
    ax.set_ylim(0, 16)
    ax.set_xlabel("Radial states at level three", fontsize=9.4, labelpad=5)
    put(.085, .39, "Left   /   One, two and three complete harmonic levels at their respective numerical resolutions.\n"
        "Right   /   The lower two levels keep 12 and 9 states. The pump grid and time step stay fixed.", 9, gray)
    radial_shift = field[-1][0]-field[-2][0]
    basis_shift = float(other[0]["free"])-float(base[0]["free"])
    assert 0 < radial_shift < basis_shift/100
    final = column(series("release","full"),"free")
    assert max(abs(final-column(other,"free"))) < .014
    section(.319, "Convergence in one test can hide sensitivity in another",
            "Increasing the third level from 18 to 24 states changes the control energy by\n"
            f"only {radial_shift:.3f}. Yet changing reference frequencies in the baseline calculation\n"
            f"shifts it by {basis_shift:.3f}. Refining that changed basis to 127 pump points and 18, 14,\n"
            f"16 radial states gives {final[0]:.3f} ground, {final[1]:.3f} centered and {final[2]:.3f} offset.")
    tint(.104, .182)
    put(.104, .17, "A second solver reproduces the baseline release energies to within 0.000025.\n"
        "It shares the finite basis and shell histories, so this checks the time evolution\n"
        "without resolving the cutoff dependence.", 9.9, ink, True, url=repo+"alternate.md")
    finish()

    page(4, "EXPERIMENT DESIGN", "How long can the detector listen?", "clock.md", "clock.csv")
    clocks = read("clock")
    assert min(column(clocks,"horizon_low")) > .50045
    assert max(column(clocks,"horizon_high")) < .50047
    assert min(column(clocks,"margin")) > 0
    put(.085, .827, "At shell radius four, suppose the bulk flux stops and the remaining wall energy\n"
        "evolves as radiation. In this continuation the shell has only 0.50045 to 0.50047\n"
        "units of conformal time left. A clock drawing on the wall can pay for the switch.")
    put(.085, .73, "Time needed for the last measurement", 11.5, green, True)
    ax = axes(.122, .535, .753, .155)
    ax.grid(False)
    ax.axvspan(.50046,.74,color=ice)
    for y,t in [(1,.15),(0,.4)]:
        for x,width,c,text in [(0,t,green,"Release"),(t,.24,gray,"Delay"),(t+.24,.06,rust,"")]:
            ax.barh(y, width, left=x, height=.52, color=c)
            ax.text(x+width/2,y,text,color="white",weight="bold",ha="center",va="center",fontsize=9)
        ax.text(t+.065+.24,y,f"{t+.3:.2f}",va="center",fontsize=8.5,weight="bold")
    ax.axvline(.50046, color=ink, ls="--", lw=1.3)
    ax.set_xlim(0,.76)
    ax.set_yticks([])
    ax.set_xticks([0,.15,.30,.40,.50046,.60,.70],["0","0.15","0.30","0.40","Limit","0.60","0.70"])
    ax.set_xlabel("Conformal time since radius four", fontsize=9.4, labelpad=5)
    put(.085,.463,"The orange segment marks a 0.06 detector window with a sine-squared profile and unit conformal gap.\n"
        "A 0.15 release fits the full schedule. A 0.40 release runs out of time at the longest delay.",9,gray)
    put(.085, .396, "Can another field imitate these readings?", 13.6, green, True)
    put(.085, .36, "Oscillations in levels four and five alone fail. Extending through level nine can\n"
        "fit all four vacuum-subtracted readings for each baseline pulse at unchanged\n"
        "field energy with levels one through three stationary.", url=repo+"imitation.csv")
    target = series("witness","full")[2]
    odds = float(target["X"])-2*float(target["Y"])
    cap = int(target["hot_floor_micro"])/1.e6
    joint = float(target["total"])
    reserve = float(next(r["budget"] for r in clocks if r["run"] == "B10b1_full"))
    assert abs(odds-float(target["d"])) < 1e-10 and joint < cap < reserve
    put(.085, .283, "A mix of two temperatures fits the refined offset occupations after phase\n"
        f"averaging. Its hotter field has mean energy {cap:.2f}, above the pump and field\n"
        f"mean of {joint:.2f}. That mean imposes no cap on individual preparations. The\n"
        f"wall budget is {reserve:.1f} in this example. The fit alone cannot establish thermalization.",
        10.7, ink, url=repo+"witness.csv")
    tint(.102, .187)
    put(.103, .175, "Parity test   /   Let X and Y be the first two mean occupations per oscillator.\n"
        f"Any calibrated mix of common-temperature Gibbs states matching X and Y gives\n"
        f"P(odd count in level one) = X − 2Y ≈ {odds:.4f}. The pair model predicts zero.",
        9.8, ink, True, url=repo+"witness.md")
    finish()

    page(5, "RESONANT EXCHANGE", "Correlations can reverse the transfer", "scattering.md", "correlations.csv")
    put(.085, .825, "After release, suppose two quanta of level two can convert to one each of levels\n"
        "one and three, and back. This conserves particle number and free field energy.\n"
        "The exchange pulse area θ integrates its coupling over conformal time. The mean\n"
        "count at level one changes by R times θ², up to terms of order θ⁴.")
    sizes = ("three","adapt","large","full")
    states = [series("correlations",tag) for tag in sizes]
    forward = np.array([column(r,"forward") for r in states])
    reverse = np.array([column(r,"reverse") for r in states])
    change = forward-reverse
    parity = np.array([column(r,"odd") for r in states])
    decoupled = np.array([column(r,"independent") for r in states])
    assert np.all(change[:,:2] < 0) and np.all(change[:,2] > 0)
    assert np.all(decoupled > 0) and np.all(parity > 0)
    assert np.all(forward+reverse > 0)
    assert np.allclose(parity,forward+reverse+2*np.array([column(r,"cross_re") for r in states]),
                       atol=1.e-9,rtol=0)
    put(.085, .711, "Initial curvature coefficient R   /   Forward minus inverse", 11.6, green, True, url=repo+"exchange.py")
    ax = axes(.17, .503, .54, .167)
    ax.axhline(0, ls="--", color=gray, lw=1.15)
    for j in (0,1,2):
        y = change[:,j]
        ax.plot(np.arange(4),y,color=colors[j],lw=1.7,marker=markers[j],ms=5.5)
        ax.text(3.13,y[-1]+(-.022,.023,0)[j],f"{names[j]}  {y[-1]:+.4f}",
                fontsize=9.4,color=colors[j],weight="bold",va="center")
    ax.text(3.13,0,"Thermal  0",fontsize=9.4,color=ink,weight="bold",va="center")
    ax.set_xticks(range(4),["Baseline","Changed basis","Larger grid","Finest grid"])
    ax.set_xlim(-.1,3.08)
    ax.set_ylim(-.165,.165)
    ax.set_yticks([-.15,-.075,0,.075,.15])
    put(.085, .456, "Source B   /   Pump coupling 10 before the 0.15 release. Common-temperature thermal states give zero\n"
        "by detailed balance. Independent calculations in radial and Cartesian bases agree on these states.",
        9, gray, url=repo+"cartesian.py")
    ratio = change[-1,2]/forward[-1,2]
    put(.085, .389, f"On the finest grid the offset terms {forward[-1,2]:.4f} and {reverse[-1,2]:.4f} nearly cancel. Only\n"
        f"{ratio:.2%} of the forward term remains. Refining the changed basis moves R from\n"
        f"{change[1,2]:.4f} to {change[-1,2]:.4f}. For the centered pulse, keeping each level’s state while erasing\n"
        f"correlations between levels reverses the sign of R from {change[-1,1]:+.4f} to {decoupled[-1,1]:+.4f}.")
    section(.28,"What happens to the parity test?",
            "Each simulated pair state gains a chance of an odd count at level one. For the\n"
            f"finest offset state the coefficient of θ² in that probability is {parity[-1,2]:.2f}. Dephasing\n"
            f"the levels independently removes interference, leaving {forward[-1,2]+reverse[-1,2]:.2f} and preserving R.")
    tint(.103,.171)
    put(.103, .157, "Exchange adds zero mean work here. Release still costs work and consumes time.\n"
        "Without a physical coupling, transfer within the remaining clock time is unknown.",
        9.8, ink, True, url=repo+"clock.md")
    finish()

    page(6, "FINITE EXCHANGE", "Can exchange restore even parity?", "finite.md", "sectors.csv")
    put(.085, .827, "For these simulated states the chance of an odd count at level one stays positive\n"
        "at every nonzero exchange area. Solving small groups of states exactly gives a\n"
        "lower bound even when the approximation on page five no longer applies.")

    sectors = read("sectors")
    groups = {}
    for row in sectors:
        groups.setdefault((row["run"], row["stage"]), []).append(row)
    for block in groups.values():
        assert [int(r["N"]) for r in block] == list(range(4,21,2))
        assert sum(float(r["pp"])+float(r["qq"]) for r in block) <= 1
        for r in block:
            n = int(r["N"])
            f, g = np.sqrt([6*(n-3),4*(n-2)])
            omega2 = float(r["omega2"])
            assert omega2 == 10*n-26
            amp = float(r["amp"])
            p,q,c = (float(r[k]) for k in ("pp", "qq", "c"))
            assert 0 < amp <= p+q+1e-14 and c*c <= p*q+1e-14
            assert abs(amp-(f*f*p+g*g*q+2*f*g*c)/omega2) < 1.e-12
            # Reconstruct the exact middle-state weight via the three eigenvectors.
            energy, v = np.linalg.eigh([[0,f,0],[f,0,g],[0,g,0]])
            density = np.array([[p,0,c],[0,0,0],[c,0,q]])
            for angle in (.15,.4,.6):
                middle = (v[1]*np.exp(-1j*angle*energy))@v.T
                weight = middle@density@middle.conj()
                assert abs(weight-amp*np.sin(np.sqrt(omega2)*angle)**2) < 1.e-12

    put(.085, .733, "Lower bound on the probability of an odd count", 11.6, green, True)
    ax = axes(.149, .503, .51, .192)
    grid = np.arange(601)/1000
    ax.axvline(.15,ls="--",lw=1.0,color=gray)
    examples = [("B10b1_full","ground"), ("B10b0_full","pulse"), ("B10b1_full","pulse")]
    put(.71, .688, "At area 0.15", 10.4, ink, True)
    for j,key in enumerate(examples):
        block = groups[key]
        floor = column(block,"amp") @ np.sin(np.outer(np.sqrt(column(block,"omega2")),grid))**2
        ax.plot(grid,100*floor,color=colors[j],lw=1.8,ls=("--","-","-.")[j])
        assert round(100*floor[150],3) == (2.557,2.437,2.619)[j]
        put(.71, .642-.045*j, names[j], 9.7, colors[j], True)
        put(.915,.642-.045*j, f"{floor[150]:.3%}", 9.7, colors[j], True, ha="right")
    ax.set_xlim(0,.6)
    ax.set_ylim(0,5)
    ax.set_xticks([0,.15,.30,.45,.60],["0","0.15","0.30","0.45","0.60"])
    ax.set_yticks(range(6),[f"{i}%" for i in range(6)])
    ax.set_xlabel("Exchange pulse area θ", fontsize=9.4, labelpad=4)
    put(.085, .438, "Finest grid   /   Each curve sums nine selected groups. Other groups may add probability. Comparing\n"
        "the lower bounds alone cannot rank the actual probabilities. Pulse area measures integrated coupling.",
        9, gray, url=repo+"finite.py")
    section(.371, "How the bound works",
            "For even total count N from 4 to 20 and free energy N + 4, rotational symmetry\n"
            "selects three states with counts (N − 4 + j, 4 − 2j, j) for j = 0, 1, 2. Only the middle\n"
            "state has odd count at level one. Its two couplings are √(6(N − 3)) and √(4(N − 2)).")
    put(.085, .252, "Each group contributes a positive weight times sin²(θ √(10N − 26)). For N = 4\n"
        "and 6 the frequencies have irrational ratio √(14/34). Their zeros coincide only at\n"
        "θ = 0. The bound still approaches zero for arbitrarily small nonzero areas.")
    tint(.103,.167)
    put(.103,.155, "Exchange area 0.15 and conformal release time 0.15 are different quantities.\n"
        "These selected states give neither the total probability nor a physical rate.", 9.8, ink, True)
    finish()
