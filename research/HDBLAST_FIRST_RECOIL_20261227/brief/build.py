"""Rebuild recoil.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent.parent
title = "Can a scalar pulse deliver the required recoil at first light?"
site = "https://maldonado-research.github.io/HDblast/arrival/#first-recoil"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_FIRST_RECOIL_20261227/")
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
    put(.91, .948, "27 DECEMBER 2026", 10, grey, True, ha="right")
    put(.088, .898, heading, 21, ink, True)
    line(.082)
    put(.09, .059, "Ricardo Maldonado", 9, grey, True)
    put(.375, .059, "Study", 9, teal, url=repo+"README.md")
    put(.495, .059, "Derivation", 9, teal, url=repo+"force.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 5", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="force.md"):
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


def ceiling():
    ax = fig.add_axes([.166, .407, .732, .202])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="y", lw=.7, color=rule)
    ax.tick_params(length=0, pad=6, labelsize=9.5)
    mu = np.sqrt(1300000**2-1)/1.8
    cross = np.pi*np.sqrt(.000438*(2-.000438))/(2*mu)*1.e9
    t = np.linspace(0., 75., 751)
    d = 1.e6*(1-np.sqrt(1-(2*mu*t*1.e-9/np.pi)**2))
    assert 264.28 < d[500] < 264.29 and 64.365 < cross < 64.366
    ax.axvspan(0, cross, color=warm, zorder=-2)
    ax.axhline(438, color=teal, ls="--", lw=1.6)
    ax.axvline(cross, color=grey, ls=":", lw=1.1)
    ax.text(1, 469, "Target requires more than 438", color=teal,
            weight="bold", fontsize=9.6)
    ax.plot(t, d, color=rust, lw=2.7)
    ax.plot([50, cross], [d[500], 438], "o", ms=6, color=rust)
    ax.text(48, 277, "Scalar limit at 50", color=rust, weight="bold",
            fontsize=9.6, ha="right")
    ax.text(cross+1.2, 31, "64.37", color=grey, weight="bold", fontsize=9.6)
    ax.set(xlim=(0, 75), ylim=(0, 620), yticks=[0, 150, 300, 450, 600],
           xticks=[0, 10, 20, 30, 40, 50, 60, 70])
    ax.set_xlabel("Elapsed source time in billionths of one AdS light crossing time",
                  fontsize=9.6, labelpad=6)
    ax.set_ylabel("Deficit in parts per million", fontsize=9.6, labelpad=7)


def directions():
    ax = fig.add_axes([.092, .531, .81, .139])
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    def arrow(x, y, u, v, color):
        ax.annotate("", xy=(u,v), xytext=(x,y),
                    arrowprops={"color": color, "arrowstyle":"-|>",
                                "lw":2.2, "mutation_scale":13, "shrinkA":0})
    ratio = .139*fig.get_figheight()/(.81*fig.get_figwidth())
    for x, angled in [(.06,False),(.55,True)]:
        ax.plot([x,x],[.08,.94], color=grey, lw=3.4)
        length, height = (np.sqrt(.325**2-(.69*ratio)**2),.69) if angled else (.325,0.)
        if angled:
            ax.plot([x+length,x+length],[.18,.18+height],":",lw=1.2,color=grey)
            arrow(x,.18,x+length,.18,teal)
        arrow(x,.18,x+length,.18+height,rust if angled else teal)
        ax.text(x+.022,.94,"At an angle" if angled else "Purely radial",
                weight="bold",fontsize=10.2,va="top")
        ax.text(x+.016,.05,"Normal component" if angled else "Full momentum",
                fontsize=9.8,color=teal,va="top")


def tail_budget():
    ax = fig.add_axes([.09, .409, .82, .151])
    ax.set(xlim=(0, 11.5), ylim=(-.37,1.83))
    ax.axis("off")
    for y, value, text, label, color in [
        (1, 1.236, "Below 1.236", "Allowed by the thermal spectrum", teal),
        (0, 8.33, "Above 8.33", "Needed for the requested recoil", rust),
    ]:
        ax.barh(y,value,height=.27,color=color)
        ax.text(0,y+.23,label,fontsize=10.1,weight="bold",color=ink)
        ax.text(value+.21,y,text,va="center",fontsize=10,weight="bold",color=color)


def load():
    ax = fig.add_axes([.09, .555, .82, .102])
    ax.set(xlim=(0,1),ylim=(0,1))
    ax.axis("off")
    for x, w, name, color in [(0,.17,"Hot input",ink),(.29,.16,"Filter",ink),
                              (.57,.19,"Guide",teal)]:
        ax.add_patch(mpl.patches.Rectangle((x,.19),w,.62,fc=color,ec="none"))
        ax.text(x+w/2,.50,name,color="white",weight="bold",ha="center",
                va="center",fontsize=10)
    for a,b in [(.17,.29),(.45,.57)]:
        for x,y,u,c in [(a,.66,b,teal),(b,.34,a,rust)]:
            ax.annotate("",xy=(u,y),xytext=(x,y),
                        arrowprops={"color":c,"arrowstyle":"-|>","lw":1.7})
    ax.plot([.89,.89],[.10,.9],ls="--",lw=1.4,color=grey)
    ax.annotate("",xy=(.99,.5),xytext=(.76,.5),
                arrowprops={"color":teal,"arrowstyle":"-|>","lw":1.9})
    ax.text(.89,.95,"Section",color=grey,ha="center",va="bottom",fontsize=9.5)


with PdfPages(base/"recoil.pdf", metadata={"Title": title, "Author": "Ricardo Maldonado",
                                          "CreationDate": None, "ModDate": None}) as pdf:
    page(1, "FIRST RECOIL", "Can a scalar pulse deliver the required\nrecoil at first light?")
    para(.784, "The HDblast model asks a hot spherical shell to release energy in a narrow\n"
               "beam. At the start, a free massless scalar field carrying the same energy\n"
               "pushes too hard. This follows from a limit on how quickly angular variations\n"
               "can develop from zero. Changing the shell pressure opens a different path.")
    section(.658, "How far below radial momentum can the pulse go?")
    ceiling()
    put(.09, .331, "The deficit is one minus outward normal impulse divided by emitted energy. A radial\n"
                   "light beam has zero deficit. Here the highest harmonic index is 1,300,000. Shading\n"
                   "marks the excluded interval. Crossing the dashed line does not establish a solution.",
        9.5, grey)
    put(.09, .231, "Below 264.29", 17, rust, True)
    put(.52, .231, "Above 438", 17, teal, True)
    put(.09, .194, "Scalar deficit at time 50, in ppm", 10.1)
    put(.52, .194, "Required deficit, in ppm", 10.1)
    para(.142, "These are predictions for the specified source, with light speed and the\n"
               "anti-de Sitter (AdS) radius set to one. There is no observational detection.")
    finish()

    page(2, "SURFACE STRESS", "Why the first push is too strong")
    para(.834, "Take a fixed shell of radius 1.8 in five-dimensional Einstein gravity with\n"
               "a regular AdS core. Its prescribed mass loss sets the outward power. The\n"
               "junction between the core and a changing exterior also fixes the normal\n"
               "stress for the chosen surface pressure. Both conditions must hold.")
    section(.706, "The original beam carries some momentum sideways")
    directions()
    put(.09, .505, "Two rays of equal energy leave one patch of the shell. The angled ray has a smaller\n"
                   "normal component, shown in green. Angles are exaggerated.",
        9.5, grey)
    section(.425, "The scalar needs time to build angular gradients")
    para(.380, "Let v be the time derivative of the field ψ on the shell and F the negative\n"
               "outward derivative. On harmonic index n, write μ = √(n² − 1) / 1.8. Sum\n"
               "over harmonics and integrate over time. For any real c, normal impulse I\n"
               "and emitted energy E satisfy the scalar stress identity")
    put(.5, .263, r"$2(I-cE)=\Vert F-cv\Vert^2+(1-c^2)\Vert v\Vert^2-\Vert\mu\psi\Vert^2$",
        14, teal, ha="center")
    para(.198, "Starting from zero, ψ is the time integral of v. Integration over a duration T\n"
               "has norm 2T / π. Write m for the largest μ. Then I ≥ cE with\n"
               "c = √[1 − (2mT / π)²] when 2mT ≤ π. No radial wave model is needed.")
    finish()

    page(3, "HIGH HARMONICS", "Can finer structure close the gap?")
    para(.834, "Now allow every harmonic. Very fine angular features could build a larger\n"
               "gradient during turn-on. Their thermal inputs start at high frequencies,\n"
               "where little power is available. This second test puts a separate limit\n"
               "on the supply to each index.")
    section(.706, "The first 0.4 billionths of an AdS light crossing time", "tail.md")
    para(.662, "Split the sum at index 185 million. Below and including that index the\n"
               "time integral still limits the deficit. Above it, the energy in the exterior\n"
               "limits how large the field on the surface can be.")
    tail_budget()
    put(.09, .372, "Bounds on the sum of angular wave number μ times power available at each higher index,\n"
                   "in units of 10⁻¹⁵ in the model. The required supply is more than six times the allowance.",
        9.5, grey)
    section(.291, "With all indices, the deficit stays below 357 ppm", "tail.md")
    para(.246, "This holds if the energy matches the prescribed ramp from zero, for every\n"
               "opening duration up to the time shown. It assumes no prepared field, a\n"
               "thermal ceiling at temperature 1.41 million and a bound on the growth of\n"
               "exterior field energy. Redirecting energy from lower indices could violate\n"
               "the supply assumption. The force gap is small and the interval is short.")
    finish()

    page(4, "A SEPARATE WAVE TEST", "What reaches a nearby section?")
    para(.834, "Freeze the parameters at source age 0.10001. Start a filter and a straight\n"
               "guide empty, with the radius fixed at 1.8 throughout the guide. Multiply\n"
               "every thermal input by the same envelope. Test whether the emitted\n"
               "power follows that envelope squared times the stationary target power.")
    section(.702, "Include the wave that comes back to the filter", "front/README.md")
    load()
    para(.524, "For the capped filter family in the study, the first 50 billionths already\n"
               "send over 1.79 times the target energy past a section 2 millionths away,\n"
               "allowing for light travel time. This counts net energy beyond the section,\n"
               "including energy still in the field there. Permanent escape is unresolved.")
    section(.386, "The same device can look viable in steady operation", "numerical/README.md")
    para(.341, "Numerical stationary fits at this age meet the power, recoil and storage\n"
               "tests for either orientation of the capped filter. At fixed forward settings,\n"
               "reversing the device changes the power by about 186 parts per million.")
    line(.237)
    para(.212, "A short excess at the front can be tiny compared with an entire pulse.\n"
               "This guide test rules out one way of starting the device. The curved\n"
               "shell allows a different experiment. Keep the power history and let the\n"
               "surface pressure respond to the force of the departing field.")
    finish()

    page(5, "RESPONSIVE PRESSURE", "How changing the pressure helps")
    para(.834, "Return to the gravitating shell at age zero. Keep its radius and luminosity\n"
               "history fixed. Adjust the pressure to the scalar field’s actual push. The\n"
               "five-dimensional Einstein and wave equations then admit a local solution\n"
               "through age 0.1, the end of the ramp. The exterior geometry evolves too.")
    section(.706, "Which fields leave the shell enough stored work?", "nonlinear/README.md")
    para(.659, "Test one angular index n at a time. Equal amplitudes in a complete set of\n"
               "independent scalar fields keep their combined stress spherical. The shell\n"
               "needs a work reserve of at least 5 in the units below.")
    ax = fig.add_axes([.09, .383, .82, .175])
    ax.set(xlim=(0, 1), ylim=(0, 4))
    ax.axis("off")
    ax.add_patch(mpl.patches.Rectangle((0,3),1,1,fc=ink,ec="none"))
    ax.add_patch(mpl.patches.Rectangle((0,0),1,1,fc=mist,ec="none"))
    for x, label, align in [(.035,"Index n","left"),(.505,"Work at age 0.1","right"),
                             (.58,"Reserve through ramp","left")]:
        ax.text(x,3.5,label,ha=align,va="center",fontsize=10.1,weight="bold",color="white")
    for idx, amount, outcome, color in [(1,"−127.81","Fails",rust),
                                         (2,"−55.39","Fails",rust),
                                         (3,"+65.05","Passes",teal)]:
        y = 3.5-idx
        ax.text(.035,y,str(idx),fontsize=11.2,weight="bold",va="center",color=ink)
        ax.text(.505,y,amount,fontsize=11.2,ha="right",va="center",color=ink)
        ax.text(.58,y,outcome,fontsize=11.2,weight="bold",va="center",color=color)
    ax.plot([0,1],[2,2],color=rule,lw=1.)
    put(.09, .355, "The middle column gives numerical endpoint estimates of work density in millionths of\n"
                   "a model unit. A negative value would require work the shell does not have. Separate\n"
                   "inequalities prove the signs for n = 1 and 2 and a lower bound of 9 throughout for n = 3.",
        9.5, grey)
    section(.246, "How long can it work?", "nonlinear/later.md")
    para(.201, "An ideal controller sets the outgoing wave using the returning field. In\n"
               "longer numerical runs index 3 loses the reserve near age 0.19627. Its own\n"
               "thermal channels supply less than one part in 10¹⁴ of the required energy.\n"
               "The drive, receiver and plasma remain open problems.")
    finish()
