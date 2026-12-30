"""Render report.pdf beside this file with Matplotlib 3.10.8 and NumPy 2.3.5."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

if not __debug__ or len(sys.argv) > 2:
    raise SystemExit("Use python3 -IB report.py [STUDY_DIRECTORY]")
here = Path(__file__).resolve().parent
root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else here
title = "Can echoes distinguish a wave from particles?"
site = "https://maldonado-research.github.io/HDblast/arrival/#echo-test"
repo = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_ECHO_TEST_20261230/"
study = repo.replace("/blob/", "/tree/").rstrip("/")
prior = "https://doi.org/10.5281/zenodo.25776799"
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
    put(.082, .89, heading, 18.4, ink, True)
    line(.084)
    put(.085, .061, "Ricardo Maldonado", 9, gray, True)
    for x, label, url in [(.36, "Study", study), (.466, "Methods", repo+cite),
                          (.604, "Data", repo+data), (.694, "Code", repo+("track.py","test_tracks.py","thermal.py","collision.py")[n-1]), (.788, "Site", site)]:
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


def load_times(name):
    with (root/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


rows=load_times('inference')
mass=load_times('massive')
heat=read('thermal')
col=read('collision')
assert len(rows)==54 and len(mass)==18 and len(heat)==len(col)==15
meta=dict(Title=title,Author='Ricardo Maldonado',CreationDate=None,
          Subject='Two probes in an evolving five-dimensional gap and quantum tests of heating')
with PdfPages(here/"report.pdf",metadata=meta) as pdf:
    page(1,'TWO MOVING PROBES',title,'witness.md','inference.csv')
    put(.085,.834,
        'Timing two freely falling probes can reveal a pressure difference that light paths\n'
        'alone cannot determine. The calculation works in a short-time limit. In a simulation\n'
        'with finite observation times, even the sign can be wrong.')
    heading(.746,'What the shell could measure','Idealized experiment   /   schematic')
    ax=fig.add_axes([.095,.50,.80,.214])
    ax.set(xlim=(-.16,1.34),ylim=(-.45,.78))
    ax.axis('off')
    ax.plot([0,0],[-.33,.72],lw=4,color=ink)
    ax.text(-.08,.20,'Shell',ha='center',va='center',rotation=90,fontsize=10,weight='bold')
    for x,y,c,label in [(.83,.60,rust,'Oblique launch'),(.96,-.27,green,'Radial launch')]:
        ax.plot([0,x],[-.27,y],lw=2,color=c)
        ax.scatter([x],[y],s=55,color=c)
        ax.text(x+.04,y,label,va='center',fontsize=9,color=c,weight='bold')
        for start,end,step in [(0,x,.03),(x,0,-.03)]:
            ax.annotate('',xy=(end,y+step),xytext=(start,y+step),
                        arrowprops=dict(arrowstyle='-|>',color=c,ls='dashed',lw=1))
    ax.text(.36,.67,'Light out and back',ha='center',fontsize=9,color=gray)
    ax.text(.36,-.41,'Light out and back',ha='center',fontsize=9,color=gray)
    put(.085,.472,
        'Both probes start with half the speed of light in the normal direction. One also\n'
        'moves sideways. Synchronized receivers time light scattered by the probes.\n'
        'Comparing their paths to a reference built from shell motion and stress gives\n'
        'two components of curvature. The probes carry no clocks.')
    heading(.36,'The test for a free particle source')
    tint(.268,.318,ice)
    put(.5,.308,r'$2L=A-3C+6P-4$',14,ink,True,ha='center')
    put(.085,.247,
        'L is the sum of four bulk pressures minus the energy density. A and C measure\n'
        'curvature in two planes containing the normal. P is pressure against the shell.\n'
        'Free particles have L ≤ 0. The simulated scalar wave has L > 0 at all test launches.',10.0)
    callout('The proposed experiment assumes access to the extra dimension. Even a true\n'
            'positive trace would leave other fields and interacting matter as possibilities.','witness.md')
    finish()

    page(2,'ACCURACY','Where the echo test fails','experiment.md','massive.csv')
    put(.085,.833,
        'At radius 4.125 the same procedure can overestimate the trace on the coarse grid\n'
        'and underestimate it on the finer one. A trial geometry with a local massive-particle\n'
        'match gives a false positive. No particle history was evolved in this comparison.')
    heading(.742,'One radius, three sources','Direct drive off   /   AdS units')
    def select(kind,grid):
        data=mass if kind=='massive' else rows
        row,=[r for r in data if r['grid']==grid and r['comparison']==kind
             and r['case']=='disabled' and float(r['R'])==4.125]
        return [float(row[k]) for k in ('L','Lfit')]
    ax=axes(.222,.512,.667,.16,'x')
    ax.axvline(0,color=gray,lw=1.0)
    for y,k in [(2,'wave'),(1,'zero'),(0,'massive')]:
        vals=[select(k,'pilot')[0],select(k,'pilot')[1],select(k,'mesh')[1]]
        for delta,x,color,marker,label in zip([.18,0,-.18],vals,[ink,rust,green],['D','s','o'],
                                          ['Input','Coarse fit','Finer fit']):
            ax.scatter(x*1000,y+delta,s=37,c=color,marker=marker,label=label if y==2 else None)
    ax.set(xlim=(-2.5,5.25),ylim=(-.45,2.45),xticks=range(-2,6),yticks=[0,1,2])
    ax.set_yticklabels(['Massive','Zero','Wave'])
    ax.legend(frameon=False,ncols=3,loc='lower center',bbox_to_anchor=(.5,1.01),fontsize=9)
    ax.set_xlabel('Stress trace in thousandths',labelpad=6,fontsize=9)
    put(.085,.432,
        'The massive control has trace −0.000727 on the coarse grid. Its fitted value is\n'
        '+0.000249. At this radius a rapid variation in shell pressure falls within the timing\n'
        'window. The coincidence warrants a separate test of the error source.',10)
    heading(.348,'What happens with a shorter window?')
    table(.313,['Last receipt','Coarse error','Finer error','Clock error bound'],[.49,.67,.899],[
        ('0.108','0.000976','0.001236','0.000114'),
        ('0.036','0.000253','0.000073','0.002967')])
    put(.085,.199,'Peak errors across the first three controls and drives. Each timestamp may vary by 10⁻¹³.',8.8,gray)
    callout('A shorter window can reduce bias while making clock error much worse.\n'
            'A sign estimate needs both uncertainties before it can identify a source.','experiment.md')
    finish()

    page(3,'QUANTUM STATE','Can the whole field be thermal?','thermal.md','thermal.csv')
    put(.085,.833,
        'Energy alone does not tell us whether the field has reached equilibrium. Here the\n'
        'combined state of the pump and the field is pure. The number of quantum states\n'
        'in the pump limits how mixed the field can become.')
    heading(.744,'How many states can carry 90% of the thermal probability?')
    keys=sorted(heat,key=lambda k:int(heat[k]['rank90']))
    ax=axes(.18,.495,.71,.18)
    ax.scatter(range(15),[int(heat[k]['rank90']) for k in keys],s=27,c=rust,label='Required rank')
    ax.scatter(range(15),[int(heat[k]['pumpRankMax']) for k in keys],s=25,c=green,marker='s',label='Pump capacity')
    ax.set_yscale('log')
    ax.set(ylim=(10,1e12),xticks=[0,4,9,14],yticks=[1e2,1e5,1e8,1e11])
    ax.set_xticklabels(['1','5','10','15'])
    ax.set_xlabel('Runs sorted by required rank',labelpad=5,fontsize=9)
    ax.legend(frameon=False,ncols=2,bbox_to_anchor=(.5,1),loc='lower center',fontsize=9)
    put(.085,.421,
        'The thermal target is the free Gibbs state at each recorded mean energy. Any state\n'
        'within 0.10 in trace distance must cover at least 90% of its probability. The largest\n'
        'eigenvalues give the most favorable possible choice of support.')
    heading(.330,'Even the easiest comparison exceeds the pump capacity')
    tint(.234,.29,ice)
    put(.5,.275,'190,588 required     /     79 available',14,ink,True,ha='center')
    put(.085,.215,'The smallest bound on trace distance across all 15 tests exceeds 0.729. The numbers\n'
        'depend on the finite pump and reference energy. They do not bound a larger environment.',9.4)
    callout('A small part of a pure quantum system can still look thermal. The next test\n'
            'therefore examines just one oscillator.','thermal.md')
    finish()

    page(4,'LOCAL EQUILIBRATION','Can collisions change one oscillator?','collision.md','collision.csv')
    put(.085,.833,
        'The lowest oscillator starts with an even particle count. An equilibrium measurement\n'
        'would sometimes give an odd count. Can a resonant interaction produce those\n'
        'outcomes before expansion limits the available time?')
    heading(.744,'Probability of an odd count','Unit coupling   /   15 releases')
    keys=sorted(col,key=lambda k:float(col[k]['requiredOdd']))
    ax=axes(.159,.49,.735,.18)
    for name,c,m,label in [('requiredOdd',ink,'D','Target floor'),('fullUpper',rust,'o','All channels'),
                           ('singleUpper',green,'s','Single channel')]:
        ax.scatter(range(15),[float(col[k][name])*100 for k in keys],s=24,marker=m,c=c,label=label)
    ax.set(xlim=(-.5,14.5),ylim=(0,32),yticks=[0,10,20,30],xticks=[0,4,9,14])
    ax.set_yticklabels(['0%','10%','20%','30%'])
    ax.set_xticklabels(['1','5','10','15'])
    ax.set_xlabel('Runs sorted by target floor',labelpad=6,fontsize=9)
    ax.legend(frameon=False,ncols=3,loc='lower center',bbox_to_anchor=(.5,1),fontsize=8.8)
    put(.085,.416,
        'The floor is the thermal probability minus ten percentage points. Colored dots give\n'
        'upper bounds for two different models. Both fall below the floor in every run, even\n'
        'using the entire remaining conformal time allowed by the expansion bound.')
    heading(.32,'What would it take to pass?')
    put(.085,.278,
        'In this normalization, even the most favorable run needs a coupling magnitude\n'
        'above 1.62 for the full resonant interaction or 16.13 for the isolated forward and\n'
        'inverse channel. Stronger coupling alone does not guarantee equilibration.')
    callout('This test assumes continued regular expansion and nonnegative mass and\n'
            'excess density. Other interactions could change the result.','collision.md')
    finish()
