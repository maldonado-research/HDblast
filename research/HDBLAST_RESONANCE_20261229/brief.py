"""Rebuild resonance.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

base = Path(__file__).resolve().parent
title = "Scattering and the cost of switching on an expanding shell"
site = "https://maldonado-research.github.io/HDblast/arrival/#resonance"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_RESONANCE_20261229/")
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
    put(.91, .948, "29 DECEMBER 2026", 10, grey, True, ha="right")
    put(.088, .898, heading, 21, ink, True)
    line(.082)
    put(.09, .059, "Ricardo Maldonado", 9, grey, True)
    put(.375, .059, "Study", 9, teal, url=repo+"README.md")
    put(.495, .059, "Derivation", 9, teal, url=repo+"moments.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 5", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s, link="moments.md"):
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

def axes(xlabel, ylabel):
    ax = fig.add_axes([.173, .463, .71, .215])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=rule, lw=.7)
    ax.tick_params(length=0, pad=6, labelsize=9)
    ax.set_xlabel(xlabel, fontsize=10, labelpad=7)
    ax.set_ylabel(ylabel, fontsize=10, labelpad=7)
    return ax


import csv


def read(name):
    with (base/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def samples(name):
    return sorted((r for r in read(name) if r['grid']=='320_512_1'
                   and int(r.get('cutoff',512))==512),key=lambda r:(r['src'],
                   ['nominal','lower','middle','upper'].index(r['case'])))


def values(data, key):
    return np.array([float(x[key]) for x in data])


def groups(ax):
    ax.set_xticks(np.arange(8),['A orig.','A low','A mid','A high','B orig.','B low','B mid','B high'])
    ax.axvline(3.5,color=rule,lw=.8)
    ax.set_xlim(-.55,7.55)


def caption(s):
    put(.09,.383,s,9.1,grey)


def key(y, text, color):
    put(.09,y,text,10,color,True)


with PdfPages(base/"resonance.pdf",metadata={"Title":title,"Author":"Ricardo Maldonado",
                                             "CreationDate":None}) as pdf:
    page(1,"QUANTUM SCATTERING","Can collisions make the field look thermal?")
    para(.835,"A pulse excites a quantum field on an expanding shell. At release, counting particles\nin the lowest wave always gives an even number. A thermal field with the same mean\nenergy would give odd counts about 34–42% of the time. Can scattering close the gap?")
    key(.729,"Odd counts by radius 4     /     Eight simulated histories",teal)
    ax=axes("Preparation and receiver threshold","Probability (%)")
    d=samples('sectors')
    x=np.arange(8)
    cap=100*values(d,'unit_ceiling')
    needed=100*(values(d,'thermal_odd')-.01)
    ax.set_yscale('log')
    ax.minorticks_off()
    ax.set_ylim(1.e-4,110)
    ax.vlines(x,cap,needed,color=rule,lw=3)
    ax.scatter(x,needed,color=rust,s=30,zorder=3)
    ax.scatter(x,cap,color=teal,s=30,zorder=3)
    groups(ax)
    caption("Orange marks the minimum needed for the thermal test. Green marks the largest probability\nallowed by our bound at unit coupling. The vertical scale is logarithmic.")
    section(.301,"Every history misses the target","projector.md")
    para(.258,"For the resonant quartic interaction λφ⁴/4!, the largest bound at |λ| = 1 is 0.0525%. The\nbest case requires a coupling magnitude above 29.85 to get within one percentage\npoint of the target. Such a strength offers no guarantee of success.")
    put(.09,.155,"The calculation uses one real scalar field in a five-dimensional shell model. It does not show\nthat a plasma formed or establish a higher-dimensional origin for the Universe.",9.6,grey)
    finish()

    page(2,"TIME AVAILABLE","How long does scattering have?")
    para(.835,"Two prepared emitters, A and B, send waves toward a gravitating receiver. Above a\nthreshold, a wave gives the surface field a changing mass. We follow the interval after\nthat effect ends. Lowering the threshold can leave much less time for collisions.")
    key(.729,"Conformal duration after release     /     Original and modified thresholds",teal)
    ax=axes("Preparation and receiver threshold","Conformal time")
    L=values(d,'eta')
    ax.bar(x,L,color=[teal]*4+[rust]*4,width=.62)
    groups(ax)
    ax.set_ylim(0,.153)
    for k,y in enumerate(L):
        ax.text(k,y+.005,f"{y:.3f}",size=8.5,ha="center",color=ink)
    caption("The conformal clock integrates proper time divided by the shell radius. Durations use the\noriginal coupled trajectories. Subsequent scattering is tested on those fixed backgrounds.")
    section(.301,"Two paths to an odd count","block.md")
    para(.258,"Resonant collisions conserve free energy and particle number. Different pairs can\nreach the same final configuration. The amplitudes can cancel at first and add later.\nAn exact three-state example displays this reversal and returns to its starting state.")
    put(.09,.155,"The speed limit on page 1 uses the full initial variance after removing phases invisible to\ncounting. It holds for the entire resonant evolution, including coherent returns.",9.6,grey)
    finish()

    page(3,"SHORT INTERACTIONS","The phase signal needs no initial bath")
    para(.835,"Switch the quartic on and off smoothly, including terms discarded by resonance. Flip\nthe sign of the lowest squeeze amplitude. Every initial number probability stays fixed,\nyet the leading odd-count response changes by a factor of up to 524.")
    key(.729,"Response after the phase flip divided by the original response",teal)
    ax=axes("Preparation and receiver threshold","Ratio")
    d=samples('triplets')
    y=values(d,'ratio')
    yy=values(d,'control_ratio')
    ax.bar(x-.17,y,width=.32,color=teal)
    ax.bar(x+.17,yy,width=.32,color=rust)
    groups(ax)
    ax.set_ylim(0,610)
    for k,v in enumerate(y):
        ax.text(k,max(v,yy[k])+16,f"{v:.1f}",size=8.6,ha="center")
    caption("Green uses the full prepared field. Orange leaves only the lowest wave excited. Bars compare\ncoefficients of coupling squared near zero. The flip is defined relative to a fixed clock.")
    section(.301,"The higher modes can start empty","triplets.md")
    para(.258,"Emptying the higher modes removes over 97% of the incoming excitation energy.\nThe ratio changes by less than 0.175% on all four grids. The interaction can excite three\nwaves from vacuum together with the lowest wave. No initial bath is required.")
    put(.09,.155,"This control changes the incident energy while holding the geometry fixed. Its close agreement\nmakes the phase ratio a poor indicator of collisions among already populated modes.",9.6,grey)
    finish()

    page(4,"VACUUM CONTROL","Who pays for the switch?")
    para(.835,"Begin with no particles. A controller that turns the interaction on and off can still create\nfour quanta. For one real field with no frequency cutoff, we can bound the leading\nprobability of leaving the vacuum for any smooth pulse of fixed duration and area.")
    key(.729,"Shorter pulses cost more     /     Same mean coupling",teal)
    ax=axes("Conformal duration","Excitation coefficient")
    d=samples('switching')
    order=np.argsort(L)
    for col,color in [('continuum_p',rust),('infimum',teal)]:
        ax.plot(L[order],values(d,col)[order],'o-',ms=4,lw=1.2,color=color)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.minorticks_off()
    ax.set_xticks([.02,.03,.04,.06,.08,.1,.13],['.02','.03','.04','.06','.08','.10','.13'])
    ax.minorticks_off()
    caption("Green gives the lower bound and orange the finite-work pulse. Both axes are logarithmic.\nLines connect the simulated durations. Coefficients above one cannot be used as probabilities.")
    section(.301,"A constraint on the energy source","switching.md")
    para(.258,"At short durations the minimum coefficient grows as the inverse cube of the available\ntime. The minimizing shape has divergent mean work at this order. The smoother pulse\nused here has finite work. The controller must supply that energy in a closed model.")
    put(.09,.155,"The next test supplies energy from a finite quantum system. Its initial state determines both\nthe available energy and whether distinct energy transfers can interfere.",9.6,grey)
    finish()

    page(5,"ENERGY CONSERVATION","A high ratio can hide rare events")
    para(.835,"Keep only the lowest wave excited. Replace the external drive with a finite quantum\nsystem that loses exactly what the field gains. If its energy levels lack mutual coherence,\nthe two squeeze signs give identical counts. A coherent source can distinguish them.")
    key(.729,"Minimum highest energy level needed in the source",teal)
    ax=axes("Preparation and receiver threshold","Conformal energy")
    d=samples('battery')
    y=values(d,'cap')
    yy=values(d,'match_cap')
    ax.bar(x-.17,y,width=.32,color=teal)
    ax.bar(x+.17,yy,width=.32,color=rust)
    groups(ax)
    ax.set_ylim(0,610)
    for k,v in enumerate(yy):
        ax.text(k+.17,v+10,f"{v:.0f}",size=8,ha="center")
        ax.text(k-.17,y[k]+10,f"{y[k]:.0f}",size=8,ha="center")
    caption("Green requires at least the external phase ratio. Orange requires both response coefficients\nwithin 10% of the external values. Each test can choose its own initial controller state.")
    section(.301,"Compare absolute responses too","battery.md")
    para(.258,"For B at the upper threshold, energy levels through 50 allow a ratio near 595. Both\nresponses are then tiny. Matching their magnitudes needs levels through 270. These\nnumbers concern the highest available level. Mean expenditure is a separate question.")
    put(.09,.155,"The controller uses a prescribed scattering operator. A local model must still generate those\ntransitions in time and account for the effect of the controller and field on gravity.",9.6,grey)
    finish()
