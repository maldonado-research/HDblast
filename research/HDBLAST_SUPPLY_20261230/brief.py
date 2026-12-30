"""Render supply.pdf beside this file with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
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
title = "Can the incoming wave pay for release?"
site = "https://maldonado-research.github.io/HDblast/arrival/#supply"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SUPPLY_20261230/"
study = repo.replace("/blob/", "/tree/").rstrip("/")
prior = "https://doi.org/10.5281/zenodo.25775931"
ink, gray, green, rust = "#103348", "#47616E", "#00655C", "#AA3D13"
rule, mint, ice = "#C8DAD9", "#E7F4F1", "#F0F5F7"
mpl.rcdefaults()
mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "text.color": ink,
                     "axes.labelcolor": ink, "xtick.color": gray, "ytick.color": gray,
                     "mathtext.fontset": "dejavusans", "axes.unicode_minus": True})


def read(name):
    with (root/(name + ".csv")).open() as f:
        rows = list(csv.DictReader(f))
    vals = {r["run"]: r for r in rows}
    assert len(vals) == len(rows)
    return vals


def put(x, y, label, size=10.4, color=ink, bold=False, **kwargs):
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
    put(.085, .947, "HDBLAST    /    " + topic, 9.5, green, True, url=site)
    put(.915, .947, "30 DECEMBER 2026", 9.5, gray, True, ha="right")
    line(.913)
    put(.082, .89, heading, 20.4, ink, True)
    line(.084)
    put(.085, .061, "Ricardo Maldonado", 9, gray, True)
    for x, label, url in [(.36, "Study", study), (.466, "Methods", repo+cite),
                          (.604, "Data", repo+data), (.694, "Code", repo+"brief.py"), (.788, "Site", site)]:
        put(x, .061, label, 9, green, url=url)
    put(.915, .061, f"{n} / 4", 9, gray, True, ha="right")


def finish():
    fig.canvas.draw()
    boxes = []
    for item in fig.texts:
        bb = item.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0 > .069*fig.bbox.width and bb.x1 < .931*fig.bbox.width, item.get_text()
        assert bb.y0 > .02*fig.bbox.height and bb.y1 < .98*fig.bbox.height, item.get_text()
        assert not any(bb.overlaps(prev) for prev in boxes), item.get_text()
        boxes.append(bb)
    pdf.savefig(fig)
    plt.close(fig)


def heading(y, label, side=""):
    put(.085, y, label, 12.3, green, True)
    if side:
        put(.915, y-.002, side, 9.4, gray, True, ha="right")


def axes(x, y, w, h, grid="y"):
    ax = fig.add_axes([x, y, w, h])
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis=grid, color=rule, lw=.7)
    ax.tick_params(length=0, pad=6, labelsize=9)
    return ax


def callout(text, url):
    tint(.106, .165)
    put(.105, .154, text, 9.8, ink, True, url=repo+url)


def table(top, labels, columns, records):
    tint(top-.035, top, ice)
    put(.101, top-.009, labels[0], 9.4, ink, True)
    for x, label in zip(columns, labels[1:], strict=True):
        put(x, top-.009, label, 9.4, ink, True, ha="right")
    for i, values in enumerate(records):
        y = top-.048-.034*i
        put(.101, y, values[0], 10, ink, True)
        for x, num in zip(columns, values[1:], strict=True):
            put(x, y, num, 10, green, True, ha="right")
    line(top-.037-.034*len(records))


cases = ("disabled", "centered", "offset")
names = ("Drive off", "Centered", "Offset")
res, wall, charge = map(read, ("results", "wall", "charge"))
grids = [g for g in ("pilot", "time", "mesh", "middle", "shift", "wide") if g+"_disabled" in res]
assert "pilot" in grids
assert res.keys() == wall.keys() == {g+"_"+c for g in grids for c in cases}
assert all(0 < float(r["neutral"]) < .45 < float(r["old_work"]) for r in charge.values())
with (root/"share.csv").open() as source:
    shares = list(csv.DictReader(source))
assert {r["run"] for r in shares} == {g+"_"+c for g in ("pilot", "time", "middle", "shift") for c in cases}
for r in shares:
    assert r["status"] == ("complete" if r["run"].endswith("_centered") else "boundary")
with (root/"moments.csv").open() as source:
    moments = list(csv.DictReader(source))
pilot = [res["pilot_"+c] for c in cases]
mesh = [charge["mesh_"+c] for c in cases]
for key, row in res.items():
    w = wall[key]
    terms = [r for r in moments if r["run"] == key]
    assert sorted(int(r["n"]) for r in terms) == [1, 2, 3, 4]
    rec = 0.
    for term in terms:
        n,Q,P,C = (float(term[z]) for z in "nQPC")
        assert P*Q-C*C > .25-1e-8
        rec += n*n*((P+n*n*Q)/2-n*np.sqrt(P*Q-C*C))
    assert 0 < rec < float(row["free"]) and abs(rec-float(row["recoverable"])) < 1e-7
    assert float(w["initial"]) == 0 and float(row["stroke"]) == .145
    assert abs(float(w["D"])-float(row["D"])) < 1e-6
    assert 0 < float(row["W"]) < float(row["D"])
    assert float(row["pmin"]) > 0 and float(row["minD"]) > 0
    assert float(w["Xlate"]) < 0 and float(w["etaMax"]) > float(row["etaEnd"])
    assert abs(float(row["D"])-float(row["W"])-float(row["left"])) < 1e-6
    assert abs(float(row["K"])+float(row["free"])-float(row["H"])-float(row["W"])) < .01


def column(name, data=pilot):
    return np.array([float(r[name]) for r in data])


meta = {"Title": title, "Author": "Ricardo Maldonado",
        "Subject": "Energy storage and quantum release on a self-gravitating shell in five dimensions",
        "Keywords": "HDblast, brane, scalar field, energy transfer, finite quantum model",
        "CreationDate": None, "ModDate": None}
with PdfPages(here/"supply.pdf", metadata=meta) as pdf:
    page(1, "ENERGY TRANSFER", title, "reservoir.md", "results.csv")
    put(.085,.834,
        "Yes, in this model. A wave in five dimensions reaches an expanding shell. A pair of\n"
        "fields on the shell starts at rest, stores energy during the pulse and later spends\n"
        "some of it to turn off a coupling between a quantum source and the field it drives.")
    heading(.749, "What the reservoir pays", "Pilot grid   /   conformal energy")
    d, paid, left = map(column, ("D", "W", "left"))
    ax = axes(.224,.519,.642,.143,"x")
    y = np.arange(3)
    ax.barh(y, paid, color=green, height=.61, label="Release work")
    ax.barh(y, left, left=paid, color="#B9E2D9", height=.61, label="Reserve left")
    for j in range(3):
        for x, val, color in [(paid[j]/2, paid[j], "white"), (paid[j]+left[j]/2, left[j], ink)]:
            ax.text(x, j, f"{val:.1f}", ha="center", va="center", color=color, weight="bold", size=9)
        ax.annotate(f"{d[j]:.1f}", (d[j],j), xytext=(6,0), textcoords="offset points",
                    va="center", color=gray, weight="bold", size=9)
    ax.set_yticks(y, names)
    ax.set_ylim(2.55,-.55)
    ax.set_xlim(0,40)
    ax.set_xticks([0,10,20,30,40])
    ax.legend(loc="lower center",bbox_to_anchor=(.47,1.045),ncols=2,frameon=False,fontsize=9.5,borderpad=.1)
    put(.085,.468,
        "All three runs use the same incident data. The centered drive stiffens the source.\n"
        "The offset drive also moves its center. With the direct drive off, the pulse can still\n"
        "load the reservoir. Labels at the bar ends show the amount stored before release.")
    heading(.389, "The quantum energy balance", "Pilot grid")
    table(.349, ("Direct drive","Before","Work","Free field","Source","Recoverable"),
          (.345,.455,.597,.719,.898),
          [(name, *[f"{float(r[k]):.2f}" for k in ("H","W","free","K","recoverable")]) for name,r in zip(names,pilot)])
    put(.085,.201,"Before + work ≈ free field + source. Recoverable energy is part of the free field. It is the work\n"
        "an ideal squeeze could extract from the post-release oscillator state in the full mode space.",
        9.1,gray,url=repo+"moments.csv")
    callout(f"With the direct drive off, {float(pilot[0]['recoverable']):.2f} of {float(pilot[0]['free']):.2f} free-field units are recoverable.\n"
            "A thermal equilibrium state of these oscillators would give zero.","moments.csv")
    finish()

    page(2, "CONSTRAINTS", "Why a late transfer falls short", "charge.md", "charge.csv")
    put(.085,.833,
        "The earlier launch assigned energy to a clock at radius four. At that point, the\n"
        "surface field carries substantial kinetic energy in an internal rotation. A switch with\n"
        "no rotation charge can take only a small part of that energy in a single impulse.",
        url=prior)
    heading(.749, "How much kinetic energy is available?", "Previous launch   /   mesh grid")
    table(.705, ("Direct drive","Kinetic","Required","Available","Old work"),
          (.40,.561,.735,.898),
          [(name, *[f"{float(r[k]):.4f}" if k=="neutral" else f"{float(r[k]):.2f}"
                     for k in ("kinetic","locked","neutral","old_work")]) for name,r in zip(names,mesh)])
    put(.085,.544,
        "Keep the surface field continuous and the radius fixed. Assume bounded bulk flux\n"
        "and no new carrier of the charge L. With moment of inertia A, conservation requires\n"
        "at least L²/(2A) of kinetic energy. Subtract it from the initial kinetic energy K.")
    tint(.395,.462,ice)
    put(.5,.446,r"$D_{\mathrm{available}}= K - L^2/(2A)$",14,ha="center")
    heading(.363, "Could a different release schedule cost less?")
    put(.085,.322,
        "On six grids the earlier centered state needs more than 0.95 units of peak extra energy\n"
        "to release within 0.15 conformal time. Both the pilot and mesh grids give\n"
        "centered ceilings below 0.26. A single late withdrawal cannot cover the cost.",
        url=repo+"speed.md")
    put(.085,.243,
        "The bound limits how fast the field can expand with a given energy budget. It allows\n"
        "pauses and reversals of the same coupling. Additional forces would change the test.",
        10.0,gray,url=repo+"speed.py")
    callout("These limits apply to the earlier states. Charging during the wave changes the\n"
            "trajectory, so the new run must include the force back on the surface field.","charge.md")
    finish()

    page(3, "MECHANISM", "How the shell retains energy", "reservoir.md", "wall.csv")
    put(.085,.836,
        "Let s be the difference of two homogeneous scalar fields. Their common shift is a\n"
        "symmetry. Each kinetic density is proportional to the square of the usual kinetic term.\n"
        "In conformal time η, the speed u = ds/dη sets the stored energy D = 5u⁴.")
    heading(.748, "Closing the connection during the pulse")
    put(.085,.714,
        "Use the surface intensity I = |Φ|² / 0.0055². A term linear in u transfers energy with\n"
        "equal and opposite work on Φ. Its strength w decreases from one to zero as s moves\n"
        "from 0.026 to 0.056. Write x for the fraction of that distance already covered.")
    x = np.linspace(0,1,501)
    ax = axes(.151,.444,.73,.133)
    ax.plot(x, (1-x)**3*(1+3*x+6*x*x), color=green, lw=2.2, label="Connection w")
    ax.plot(x, 30*x*x*(1-x)**2, color=rust, ls="--", lw=2.2, label="Weight  −dw/dx")
    ax.set_xlim(0,1)
    ax.set_xticks(np.linspace(0,1,6),["0","0.2","0.4","0.6","0.8","1"])
    ax.set_ylim(0,2)
    ax.set_yticks([0,.5,1,1.5,2])
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,fontsize=9.4,borderpad=.1)
    put(.516,.404,"Fraction x of the closing distance",9.4,gray,ha="center")
    put(.085,.369,
        "Starting from rest, the final speed cubed is a weighted mean of the intensity cubed.\n"
        "The weight integrates to one and peaks halfway through the closing distance.")
    tint(.264,.317,ice)
    put(.5,.315,r"$u_{\mathrm{loaded}}^3=\int_0^1 I(x)^3\,30x^2(1-x)^2\,dx$",12.5,ha="center")
    put(.085,.24,
        "The reservoir adds pressure equal to one third of its density. Its force changes the\n"
        "returning wave, so the calculation evolves the shell, its gravity and the wave together.",
        9.9,gray,url=repo+"current.md")
    callout("Leave the connection fully open and let Φ return to zero. All the energy goes\n"
            "back. Retention here depends on the assumed gate and its overlap with the wave.","identities.py")
    finish()

    page(4, "NUMERICAL CHECKS", "How sensitive is the release?", "discharge.py", "results.csv")
    put(.085,.834,
        "At s = 0.640 the coupling begins falling from 10 to zero over a distance of 0.145.\n"
        "The reservoir slows as it pays for release. The computation evolves a quantum\n"
        "source with 30 real oscillators grouped into four frequency levels.")
    heading(.754,"Reserve remaining after release", "Conformal energy")
    ax = axes(.208,.46,.661,.215,"x")
    for stage,label,color,marker in zip(cases,names,(gray,green,rust),("s","o","D")):
        val = [float(res[g+"_"+stage]["left"]) for g in grids]
        ax.scatter(val, range(len(grids)), color=color, marker=marker, s=32, label=label, zorder=3)
        for i, num in enumerate(val):
            ax.annotate(f"{num:.1f}", (num,i), xytext=(7,0), textcoords="offset points",
                        va="center",weight="bold",fontsize=8.9,color=color,
                        bbox={"boxstyle":"square,pad=0.06", "facecolor":"white", "edgecolor":"none"})
    ax.set_yticks(range(len(grids)), [g.title() for g in grids])
    ax.set_ylim(len(grids)-.5,-.5)
    ax.set_xlim(0, max(column("left",res.values()))*1.14)
    ax.legend(loc="lower center",bbox_to_anchor=(.50,1.03),ncols=3,frameon=False,
              handletextpad=.2,fontsize=9.3,borderpad=.1)
    t = column("T",res.values())
    floor = min(column("minD",res.values()))
    defect = max(column("maxDef",res.values()))
    put(.085,.409,
        f"Across {len(res)} runs the stroke takes {min(t):.4f} to {max(t):.4f} in conformal time. The smallest\n"
        f"sampled reserve is {floor:.2f}. The largest recorded mismatch in the combined energy\n"
        f"during release is about {defect:.6f}. The grids vary time steps, mesh or basis.")
    put(.085,.33,
        "Give the switch half the reserve at the same initial speed. On four grids,\n"
        "only the centered run finishes. In the other runs a numerical step loses positive speed.\n"
        "The method stops there. This test cannot prove that the exact motion stalls.",
        9.8,gray,url=repo+"share.csv")
    heading(.253, "Sources and physical context")
    for y, label, link in [
        (.224, "W. Israel (1966)   ·   Junctions across thin shells", "https://doi.org/10.1007/BF02710419"),
        (.203, "J. Garriga and V. Mukhanov (1999)   ·   Scalar kinetic terms and sound speed", "https://arxiv.org/abs/hep-th/9904176"),
        (.182, "Y. Himemoto and T. Tanaka (2003)   ·   A separate model with dissipation", "https://arxiv.org/abs/gr-qc/0212114")]:
        put(.085, y, label, 9.1, green, url=link)
    callout("Coherent energy can have radiation pressure. Spatial stability at rest, thermalization\n"
            "and any connection to the origin of the Big Bang remain open.","README.md")
    finish()
