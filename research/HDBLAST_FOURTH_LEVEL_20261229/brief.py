"""Rebuild fourth-level.pdf with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

root = Path(__file__).resolve().parent
title = "What changes when the fourth level opens?"
site = "https://maldonado-research.github.io/HDblast/arrival/#fourth-level"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_FOURTH_LEVEL_20261229/"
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


names = ("Centered", "Offset", "Switch only")
colors = (green, rust, gray)
keys = (("B10b0_full", "pulse"), ("B10b1_full", "pulse"), ("B10b1_full", "ground"))


def triplet(source, **spec):
    rows = read(source)
    out = []
    for key in keys:
        choices = [r for r in rows if (r["run"], r["stage"]) == key
                   and all(float(r[k]) == v for k, v in spec.items())]
        assert len(choices) == 1
        out.append(choices[0])
    return out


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


beta = triplet("odd", T=.20, delay=0)
sine = triplet("odd_filter", T=.20, delay=0)
energy = triplet("filter_recoil", T=.20)
for name in ("odd","odd_filter","filter_recoil"):
    rows=[r for r in read(name) if float(r["T"]) == .20 and float(r.get("delay",0)) == 0]
    assert len(rows) == 12
    for r in rows:
        offset = r["run"].startswith("B10b1_") and r["stage"]=="pulse"
        delta = -float(r["W1"]) if name=="filter_recoil" else float(r["coefficient"])-float(r["vacuum"])
        assert delta * (1 if offset else -1) > 0

with PdfPages(root/"fourth-level.pdf", metadata={"Title":title, "Author":"Ricardo Maldonado",
                                                "CreationDate":None, "ModDate":None}) as pdf:
    page(1, "PARTICLE COUNTS", title.replace(" the fourth","\nthe fourth"), "odd.md", "odd_filter.csv")
    put(.085,.787,"In HDblast a five-dimensional wave drives a source on an expanding shell. Its field\n"
        "has 1, 4 and 9 oscillators in the first three harmonic levels. Adding another 16 in\n"
        "vacuum after release allows an odd count at level two if level four is also odd.\n"
        "Spatial inversion keeps their combined particle count even.")
    put(.085,.659,"Which preparation makes joint odd counts more likely than vacuum?",11.3,green,True)
    put(.085,.623,"Change in the weak probability coefficient relative to free vacuum at duration 0.20",9.8,gray)
    ax=axes(.163,.409,.718,.147)
    ax.axhline(0,color=ink,lw=.8)
    for rows,dx,label,c in [(beta,-.18,"Polynomial pulse",green),(sine,.18,"Sine to the fourth power",rust)]:
        pos=np.arange(3)+dx
        values=column(rows,"coefficient")-column(rows,"vacuum")
        ax.bar(pos,values,color=c,width=.32,label=label)
        for x,v in zip(pos,values):
            ax.text(x,v+np.sign(v)*1.3,f"{v:+.2f}".replace("-","−"),ha="center",
                    va="bottom" if v>0 else "top",fontsize=9.3,color=c,weight="bold")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,
              handlelength=1.1,fontsize=9,borderpad=.1)
    ax.set_ylim(-43,22)
    ax.set_yticks([-30,-15,0,15],["−30","−15","0","+15"])
    ax.set_xticks(range(3),names)
    put(.085,.361,"Finest grid, immediate start   /   Divide the joint odd probability by the square of the interaction area\n"
        "and take the weak limit. Subtract the same quantity for all 30 oscillators initially in free vacuum. The\n"
        "release switch alone leaves excitations even without a wave.",9,gray,url=repo+"odd.csv")
    section(.278,"Only the offset preparation exceeds vacuum",
        "Both drives change the stiffness of the source. The offset drive also shifts its\n"
        "center. It gives the largest odd response on all four preparation grids. Yet for\n"
        "the sine profile it is the only one of the three to give energy back to the switch\n"
        "at leading order. More odd counts can accompany a loss of energy.")
    callout(.145,"These are predictions for particular field preparations and a specified coupling.\n"
        "A joint odd count alone cannot identify a higher-dimensional wave.")
    finish()

    page(2, "TIMING", "Longer pulses give opposite trends", "odd.md", "odd_plot.csv")
    timing=read("odd_timing")
    assert len(timing)==12
    assert min(column(timing,"onset_dmin"))>0 and max(column(timing,"center_dmax"))<0
    for r in timing:
        off=r["run"].startswith("B10b1_") and r["stage"]=="pulse"
        assert (float(r["vacuum_cross_T"])<.192 if off else float(r["vacuum_cross_T"])>.238)
    put(.085,.826,"Use a local interaction proportional to the fourth power of the field. Keep its area\n"
        "fixed by holding the time integral of the coupling constant. A longer pulse can then\n"
        "sample later phases or spread the interaction more widely around the same instant.")
    put(.085,.732,"Joint odd coefficient for the offset field and free vacuum",11.6,green,True)
    data=[r for r in read("odd_plot") if (r["run"],r["stage"])==keys[1]]
    assert len(data)==151
    x=column(data,"T")
    assert np.allclose(x,np.linspace(.15,.30,151))
    ax=axes(.148,.448,.729,.215)
    ax.axvspan(.192,.238,color=mint)
    for k,c,n,style in [("onset",rust,"Start at 0","-"),("midpoint",green,"Midpoint at 0.15","-"),
                        ("vacuum",gray,"Free vacuum","--")]:
        y=column(data,k)
        assert np.all(np.diff(y)*(1 if k=="onset" else -1)>0)
        ax.plot(x,y,color=c,label=n,ls=style,lw=1.9)
    ax.set_xticks([.15,.18,.21,.24,.27,.30],[f"{q:.2f}" for q in [.15,.18,.21,.24,.27,.30]])
    ax.set_ylim(50,195)
    ax.set_yticks([60,90,120,150,180])
    ax.set_xlim(.15,.30)
    ax.set_xlabel("Pulse duration in conformal time",fontsize=9.4,labelpad=6)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=3,frameon=False,
              handlelength=1.4,fontsize=9,borderpad=.1)
    put(.085,.379,"Polynomial profile 140u³(1 − u)³, with u running from zero to one during the interaction. The shaded\n"
        "range from 0.192 to 0.238 was selected after the scan. With an immediate start, only the offset field\n"
        "exceeds vacuum throughout that interval on all four grids.",9,gray,url=repo+"odd_timing.csv")
    section(.286,"Why the two timing choices matter",
        "At fixed start the offset coefficient grows from 65.01 to 168.03. At fixed midpoint\n"
        "it falls from 183.29 to the same final value. The shorter pulse then starts 0.075\n"
        "after release. All twelve preparations show these opposing trends. The vacuum\n"
        "curve is independent of delay and slopes down in either comparison.")
    callout(.15,"A measurement before the pulse changes the answer. At duration 0.15 and zero\n"
        "delay, resolving initial free energy raises the offset coefficient to about 1,136.",url=repo+"odd.csv")
    finish()

    page(3, "RETURNING ENERGY", "The spring fails to reset", "filter.md", "filter_recoil.csv")
    recoil=triplet("filter_floor")
    assert min(column(read("filter_floor"),"speed_position_norm_min"))>.00342
    assert np.allclose(column(energy,"W1"),40*column(energy,"q1"))
    put(.085,.826,"Give a spring on the shell a moving equilibrium. A clock displaces it by one unit\n"
        "for one natural period T, then restores it. With no field force, the displacement q\n"
        "traces one cycle of 1 − cos(2πt / T) and returns to zero. Let the local quartic\n"
        "interaction grow as q². Its normalized profile is (8/3) sin⁴(πu) in this limit.")
    tint(.611,.709)
    put(.105,.696,"The clock pays for both changes of equilibrium",10.9,green,True)
    put(.105,.658,"Clock energy lost   =   40 × final displacement of the spring",11.8,ink,True)
    put(.085,.583,"The identity holds with the field force included. If the spring returns exactly to\n"
        "rest at the origin, the net field work must vanish. Test that return by computing\n"
        "the first-order displacement and velocity left after each cycle.")
    put(.085,.482,"Linear field work per unit nominal area, immediate start",11.6,green,True)
    linear=[triplet("filter_recoil",T=t) for t in (.15,.20,.30)]
    assert min(column(linear[0],"W1"))>0 and max(column(linear[2],"W1"))<0
    table(.438,("T = 0.15","T = 0.20","T = 0.30"),
          [[f"{w:+.2f}".replace("-","−") for w in column(r,"W1")] for r in linear],(.484,.685,.896))
    put(.085,.268,"Finest grid   /   Positive values mean energy transferred into the field. The nominal area is the coupling\n"
        "integrated without the field force. The actuator has stiffness 40 and a different inertia for each T.",9,gray)
    put(.085,.2,"At T = 0.15, delaying the start can cancel the linear work. The velocity then survives.\n"
        "For every positive period and nonnegative delay adding to at most 0.36, at least\n"
        "one of the two recoil coefficients stays nonzero on all twelve recorded inputs.\n"
        "This rules out a first-order reset within this family of commands.",url=repo+"filter_floor.csv")
    finish()

    page(4, "VACUUM RESPONSE", "The energy cost of empty modes", "filter.md", "filter_vacuum.csv")
    vacuum=read("filter_vacuum")
    assert [float(r["T"]) for r in vacuum]==[.15,.20,.30,.35]
    assert min(column(vacuum,"W1_lo")-column(vacuum,"W4_hi"))>0
    put(.085,.826,"Put the entire field in free vacuum. The linear work now vanishes. The first energy\n"
        "cost is quadratic in nominal area because a single quartic interaction can create\n"
        "four particles. Coupling to q gives a logarithmically divergent cost across all levels.\n"
        "Coupling to q² makes the cost finite, but four levels miss much of it.")
    put(.085,.709,"Vacuum energy coefficient for the sine profile",11.6,green,True)
    ax=axes(.198,.442,.687,.2)
    durations=column(vacuum,"T")
    for k,label,c in [("M4_W1_lo","Four levels",green),("W1_lo","All levels",rust)]:
        vals=column(vacuum,k)
        assert max(column(vacuum,k[:-2]+"hi")-vals)<.001
        ax.scatter(durations,vals,color=c,s=45,marker="o" if c==green else "s",label=label,zorder=3)
    ax.vlines(durations,column(vacuum,"M4_W1_lo"),column(vacuum,"W1_lo"),color=rule,lw=2)
    ax.set_yscale("log")
    ax.set_ylim(100,1.e8)
    ax.set_yticks([1.e2,1.e3,1.e4,1.e5,1.e6,1.e7,1.e8],["100","1,000","10,000","100,000",
                 "1 million","10 million","100 million"])
    ax.tick_params(which="minor",length=0)
    ax.set_xticks(durations,["0.15","0.20","0.30","0.35"])
    ax.set_xlabel("Pulse duration in conformal time",fontsize=9.4,labelpad=6)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,
              handlelength=1.1,fontsize=9,borderpad=.1)
    put(.085,.374,"Logarithmic scale   /   Divide the energy by the square of the nominal area and take the weak limit at\n"
        "fixed cutoff before summing. The plotted lower endpoints differ from the upper ones by less than 0.001.",9,gray)
    assert float(vacuum[1]["W1_lo"])/float(vacuum[1]["M4_W1_hi"])>2100
    section(.297,"How much does the fourth level capture?",
        "At duration 0.20 the four-level coefficient is about 2,341. Summing every level\n"
        "gives about 5.05 million. Events with all four particles in levels four and above\n"
        "contribute 3.89 million on their own. The same channel occurs on the prepared\n"
        "inputs, where other channels can also extract energy.")
    callout(.15,"A finite weak coefficient gives no assurance that a physical source can supply\n"
        "the work. The spring stability check covers three and four levels only.")
    finish()

    page(5, "FINITE INTERACTION", "Four modes retain a radial signal", "clock.md", "clock.csv")
    put(.085,.826,"Return to the polynomial pulse and consider a finite interaction area of 0.005.\n"
        "Measure the four oscillators at frequency two. At each positive even count they\n"
        "have just one state invariant under rotations of those oscillators. Finding that\n"
        "radial state too often rules out uniform populations at fixed count.")
    clock=read("clock")
    levels=np.arange(4,9)
    groups=[[r for r in clock if int(r["M"])==m] for m in levels]
    assert all(len(g)==108 for g in groups)
    assert [sum(column(g,"margin")>0) for g in groups]==[108,108,108,104,84]
    put(.085,.706,"Trace distance from states uniform within each count",11.6,green,True)
    ax=axes(.15,.446,.74,.194)
    for key,dx,label,c in [("distance_now",-.18,"Immediate start",green),
                          ("distance_all",.18,"Allow any delay in the window",rust)]:
        dist=[min(float(r[key]) for r in g if float(r["area"])==.005) for g in groups]
        pos=levels+dx
        ax.bar(pos,dist,color=c,width=.305,label=label)
        for x,v in zip(pos,dist):
            ax.text(x,v+.006,lower(v,3) if v else "0",ha="center",va="bottom",fontsize=8.8,color=c,weight="bold")
    assert np.all(np.array(dist[:3])>[.03174,.01909,.00796]) and dist[3:]==[0.,0.]
    ax.set_ylim(0,.225)
    ax.set_yticks([0,.05,.10,.15,.20],["0","0.05","0.10","0.15","0.20"])
    ax.set_xticks(levels)
    ax.set_xlabel("Number of harmonic levels",fontsize=9.4,labelpad=6)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=2,frameon=False,
              handlelength=1.1,fontsize=9,borderpad=.1)
    put(.085,.375,"Lower bounds rounded down over twelve preparations and durations 0.15, 0.20 and 0.30. The window\n"
        "allows delay plus duration up to 0.36. Zero means the bound leaves the comparison undecided.",9,gray)
    section(.309,"A measurable separation through six levels",
        "Trace distance gives the largest probability difference for a yes-or-no test. Even\n"
        "allowing delays, the lower bound exceeds 0.03174 at four levels and 0.00796 at six.\n"
        "It applies to free thermal mixtures, including those conditioned on an even count\n"
        "at level two. Other restricted ensembles may give different predictions.")
    callout(.164,"Through six levels, the clock on an auxiliary radiation shell has enough energy\n"
        "for all 108 settings per cutoff, including areas 0.015 and 0.030. On that shell,\n"
        "less than 0.35047 of conformal time remains after release.")
    finish()

    page(6, "DIRECT EVOLUTION", "Does the original pair survive?", "four.md", "pair.csv")
    pairs=[r for r in read("pair") if int(r["cut"])==26]
    areas=(.001,.005,.015,.030)
    cases=[[r for r in pairs if float(r["area"])==a] for a in areas]
    assert all(len(group)==36 for group in cases)
    floors=[min(column(g,"low")) for g in cases]
    cap=16/729
    errors=[r for r in read("four_error") if float(r["T"])==.20 and int(r["cut"])==26 and float(r["area"])==.005]
    assert len(errors)==1 and int(errors[0]["dim"])==3063
    v=errors[0]
    odd0=float(v["odd_from_pair"])
    odd_min=max(0,np.sqrt(odd0)-float(v["leakage"])-float(v["defect"]))**2
    put(.085,.826,"Evolve all 30 oscillators with the polynomial pulse. Look for the radial pair at\n"
        "frequency two with every other level empty. A free thermal mixture allows at most\n"
        "16 / 729, about 2.195%, for that pair even when the other levels are unrestricted.")
    put(.085,.726,"Pair probability after a pulse of duration 0.20",11.6,green,True)
    ax=axes(.153,.459,.741,.207)
    top=0
    for area,dx,col,marker in [(.001,-.115,green,"o"),(.005,.115,rust,"s")]:
        subset=triplet("pair",cut=26,area=area,T=.20)
        mid,lo,hi=[100*column(subset,k) for k in ("p0","lo0","hi0")]
        top=max(top,max(hi))
        ax.errorbar(np.arange(3)+dx,mid,yerr=(mid-lo,hi-mid),marker=marker,linestyle="none",
                    ms=5.4,lw=1.35,capsize=4,color=col,label=f"Area {area:.3f}")
    ax.axhline(100*cap,color=gray,ls="--",lw=1.3,label="Thermal ceiling")
    ax.set_xticks(range(3),names)
    ax.set_xlim(-.48,2.48)
    ymax=int(np.ceil((top+.4)/3)*3)
    ax.set_ylim(0,ymax)
    ax.set_yticks(range(0,ymax+1,3),[f"{i}%" for i in range(0,ymax+1,3)])
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncols=3,frameon=False,
              handlelength=1.2,fontsize=9,borderpad=.1)
    put(.085,.408,"Immediate start on the finest grid   /   The calculation retains 3,063 singlet states through free energy 26.\n"
        "Bars cover omitted occupations and time integration. They exclude preparation and rounding errors.",9,gray,url=repo+"four_error.csv")
    assert min(floors[:2]) > cap and max(floors[2:]) == 0.
    assert odd_min > .0014
    section(.332,"Including every delay in the window",
        f"Across 36 cases per area, pair probability exceeds {lower(100*floors[0],3)}% at 0.001 and {lower(100*floors[1],3)}%\n"
        "at 0.005. The test is inconclusive at 0.015 and 0.030. A separate calculation starts\n"
        "from a pure pair. At duration 0.20 and area 0.005 the chance of joint odd counts\n"
        f"is about {100*odd0:.3f}%, with a lower bound of {lower(100*odd_min,3)}% after the same error checks.")
    callout(.17,"The controls retain pair structure too. The next test is to prepare the field with\n"
        "the higher levels active from the outset and follow the source energy through\n"
        "release. This calculation establishes no plasma or cosmological origin.")
    finish()
