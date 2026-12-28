"""Rebuild response.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Can a returning wave reveal what powers the shell?"
site = "https://maldonado-research.github.io/HDblast/arrival/#autonomous-source"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_AUTONOMOUS_SOURCE_20261228/")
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
    put(.495, .059, "Derivation", 9, teal, url=repo+"material.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 3", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="material.md"):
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


def chart(density):
    ax = fig.add_axes([.16, .447, .73, .21])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="y", lw=.7, color=rule)
    ax.tick_params(length=0, pad=6, labelsize=9.5)
    ax.axhline(0,lw=1.1,color=grey)
    put(.16,.718,"Model A    /    coupling coefficient 0",9,teal,True)
    put(.55,.718,"Model B    /    coefficient 200",9,rust,True)
    if density:
        r,a,b,c,d=np.loadtxt(base/'wall.csv',delimiter=',',skiprows=2).T
        x=r
        y1,y2=100*(b/a-1),100*(d/c-1)
        ax.set(xlim=(2,5.2),ylim=(-.81,.42),xticks=[2,2.5,3,3.5,4,4.5,5],
               yticks=[-.75,-.5,-.25,0,.25],xlabel="Receiver radius")
        ax.axvline(4.5,color=grey,ls=':',lw=1.2)
        ax.plot([4.5],[y1[249]],'o',ms=6,color=teal)
        ax.plot([4.5],[y2[249]],'s',ms=5,color=rust)
        ax.text(4.41,.278,'+0.314%',color=teal,ha='right',fontsize=10,weight='bold')
        ax.text(4.49,-.43,'−0.035%',color=rust,ha='center',fontsize=10,weight='bold')
        unit = 'Change in modeled radiation density (%)'
    else:
        t=np.loadtxt(base/'source.csv',delimiter=',',skiprows=1).T
        x=t[0]
        y1,y2=1e6*(t[5]-t[1]),1e6*(t[13]-t[9])
        ax.set(xlim=(0,.52),ylim=(-110,390),yticks=[-100,0,100,200,300],
               xlabel="Source proper age")
        unit = 'Change in emitter radius (millionths of a model length)'
    ax.plot(x,y1,lw=2.5,color=teal)
    ax.plot(x,y2,lw=2.3,ls='--',color=rust)
    put(.16,.687,unit,9.5,grey)
    ax.xaxis.label.set_size(10)


with PdfPages(base/'response.pdf',metadata={'Author':'Ricardo Maldonado','Title':title,
        'CreationDate':None,'ModDate':None}) as pdf:
    page(1,'A RETURNING WAVE','One outgoing pulse, two responses')
    para(.831, 'Imagine two spherical emitters sending almost identical waves toward an expanding\n'
              'wall. Without an echo, their effect on the wall looks the same. Now let the wall\n'
              'return 0.25% of the incident characteristic power. Can the echo distinguish them?')
    chart(True)
    section(.352,'Compare at the same receiver size','gravity.md')
    para(.309,'For each material we subtract its own zero-return result and divide by that same\n'
              'reference. At radius 4.5, the two shifts have opposite signs. At radius 4.0 both\n'
              'are negative. A measurement at one size can miss the difference in the histories.')
    section(.215,'What this means','checks.md')
    para(.17,'The curves come from a five-dimensional gravity model. The receiver converts\n'
             'energy to radiation by assumption. These results give a test within the model.\n'
             'They provide no observational evidence for a higher-dimensional Big Bang.')
    finish()
    page(2,'THE EMITTER','A clock inside the material')
    para(.831,'Each shell has a clock field, a phase that can exchange charge with the wave and\n'
              'an angular pattern that costs energy. We used the same target pulse to set three\n'
              'functions of the clock. We then let the source radius and luminosity evolve freely.')
    chart(False)
    section(.352,'Where the two materials differ')
    para(.309,'An extra term in the surface potential penalizes deviations from the fitted field.\n'
              'It is zero with zero slope on the design path. Changing its coefficient affects the\n'
              'response after a return. At age 0.52 the shifts are about +208 and −34 millionths.')
    section(.215,'A stability warning')
    para(.17,'The clock law is deliberately fitted. The initial angular pattern can lower its energy\n'
             'through a small deformation with geometry held fixed. Testing that deformation\n'
             'alongside gravity is necessary before claiming a stable source.')
    finish()
    page(3,'ENERGY AND ENTROPY','What can pay for the pulse?')
    para(.831,'The coherent source starts with ordered kinetic energy. Replacing this energy\n'
              'with heat changes the problem because the emitting material must also account\n'
              'for its entropy. Here are three separate tests in the same gravitational units.')
    section(.71,'01    A thermal limit on coherent output','thermal.md')
    para(.663,'For the specified stiff thermal component and work store, an entropy-free signal\n'
              'exhausts the available budget by source age 0.26461 at the latest. To reach 0.52\n'
              'through the assumed one-way bosonic channels, fluctuations must carry more\n'
              'than 3.65% of the emitted energy. Other reservoirs change this requirement.')
    section(.535,'02    Two windows can supply a particle beam','kinetic.md')
    para(.488,'Allow the angular distribution to change. Two bands of thermal radiation can\n'
              'supply the target power through age 0.8 in the ideal particle calculation. The\n'
              'work store decreases throughout. Instantaneous filtering is assumed. A free\n'
              'scalar wave starting from zero cannot copy that beam exactly at the first instant.')
    section(.36,'03    Deposited energy and expansion work','gravity.md')
    para(.314,'With the coherent drive and no reflected characteristic, both faces deposit\n'
              '0.302435 energy units per solid angle by source age 0.52. Expansion accounts\n'
              'for 0.114343. The modeled radiation retains 0.188092. Particle production and\n'
              'thermal relaxation relative to expansion still require a separate calculation.')
    line(.198)
    put(.09,.174,'Verification',10.5,teal,True,url=repo+'checks.md')
    put(.09,.144,'Two radial schemes agree on the signs. Their density shifts at radius 4.5 differ by less than\n'
              '0.0003 percentage points on the finest grids. The comparison uses a common material table.',9.4,grey)
    finish()
