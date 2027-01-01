"""Build report.pdf from the saved background and scale checks.

Run with Python 3.12 and Matplotlib 3.10.8 next to or within the study.
"""
import csv
from math import exp, log, sqrt
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
STUDY = ROOT if (ROOT/'response.csv').is_file() else ROOT/'study'
TITLE = 'Can a wall absorb a pulse that pushes it?'
SITE = 'https://maldonado-research.github.io/HDblast/coupling/'
REPO = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_COUPLING_20270101'
INK, GRAY, TEAL, RUST = '#103348', '#47616E', '#00655C', '#AA3D13'
RULE, MINT, PEACH, FAINT = '#C8DAD9', '#E7F4F1', '#FCEDE5', '#F2F6F6'
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42,
                     'text.color': INK, 'axes.labelcolor': INK,
                     'xtick.color': GRAY, 'ytick.color': GRAY})


def put(x, y, label, size=10., color=INK, bold=False, **kwargs):
    return fig.text(x, y, label, va='top', color=color, fontsize=size,
                    weight='bold' if bold else 'normal', linespacing=1.4, **kwargs)


def rule(y, start=.084, end=.916, color=RULE, lw=.8):
    fig.add_artist(Line2D([start, end], [y, y], color=color, lw=lw,
                          transform=fig.transFigure))


def box(x, y, w, h, color):
    fig.add_artist(Rectangle((x, y), w, h, color=color, lw=0,
                             transform=fig.transFigure))


def section(y, label):
    put(.084, y, label, 12.5, TEAL, True)


def page(label, title):
    global fig
    fig = plt.figure(figsize=(8.27, 10.8), dpi=100)
    n = pdf.get_pagecount()+1
    put(.084, .947, 'HDBLAST     /     '+label, 9.5, TEAL, True)
    put(.916, .947, f'1 JANUARY 2027 UTC     /     {n} OF 5', 9.1, GRAY, True, ha='right')
    rule(.914)
    put(.081, .892, title, 19, INK, True)
    rule(.067)
    put(.084, .051, 'Ricardo Maldonado    /    HDblast    /    AI-assisted study', 8.3, GRAY)
    put(.77, .051, 'Study files', 8.3, TEAL, True, url=REPO, ha='right')
    put(.916, .051, 'Interactive', 8.3, TEAL, True, url=SITE, ha='right')


def save():
    fig.canvas.draw()
    boxes = []
    for t in fig.texts:
        b = t.get_window_extent().transformed(fig.transFigure.inverted())
        if b.x0 < .077 or b.x1 > .925 or b.y0 < .015 or b.y1 > .98:
            raise ValueError((t.get_text(), b.bounds))
        for other, label in boxes:
            if b.overlaps(other):
                raise ValueError((t.get_text(), label))
        boxes.append((b, t.get_text()))
    pdf.savefig(fig)
    plt.close(fig)


def axes(pos):
    ax = fig.add_axes(pos)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color=RULE, lw=.7)
    ax.tick_params(length=0, labelsize=8.8, pad=5)
    ax.minorticks_off()
    return ax


def cells(y, values, ends, header=False, emphasis=False, size=9.4):
    for i, (x, text) in enumerate(zip(ends, values, strict=True)):
        put(x, y, text, size, GRAY if header else INK, header or emphasis,
            ha='left' if i == 0 else 'right')


def load(file):
    with (STUDY/file).open(newline='') as stream:
        return list(csv.DictReader(stream))


def link(file):
    return REPO.replace('/tree/', '/blob/') + '/' + file

def references(*links):
    for i,(label,src) in enumerate(links):
        put(.084+.281*i,.101,label+'  ↗',9,TEAL,True,url=link(src))


def first():
    page('01   /   RECEIVER PHYSICS', TITLE)
    put(.084,.836,'HDblast asks whether energy arriving from a higher dimension could initiate a hot era on\n'
                   'an expanding shell. The earlier model assumes that a pulse can push a field on the shell\n'
                   'and leave no returning wave. Here we test the interaction required for that assumption.')
    box(.084,.627,.832,.105,MINT)
    put(.109,.713,'98.02%',23,TEAL,True)
    put(.339,.716,'Minimum direct return of incident power for the full force\n'
                   'with all damping available, in a fixed, instantaneous,\n'
                   'reciprocal receiver with the field held still.',9.5,INK,True)
    ax = axes([.15,.379,.733,.197])
    x = [i/1000 for i in range(600,1001)]
    for g,c,style in [(10.,RUST,'-'),(10.05,TEAL,'--')]:
        ax.plot([100*v for v in x],[100*max(0,20*v*v/g-1)**2 for v in x],
                color=c,ls=style,lw=2.3,label=f'Drag {g:g}')
    ax.set(xlim=(60,100),ylim=(-4,104),yticks=(0,25,50,75,100))
    ax.set_xlabel('Requested fraction of the original drive  (%)',fontsize=9)
    ax.set_ylabel('Min. return  (%)',fontsize=9)
    ax.legend(loc='upper left',frameon=False,fontsize=9)
    section(.303,'Why the field cannot simply absorb everything')
    put(.084,.267,'Reciprocity links two experiments. If a wave pushes the field, moving the field launches\n'
                   'a wave back into the same channel. With zero direct return, the drive can reach at most\n'
                   '70.89% of the original value. Motion would still send power back into the bulk.')
    put(.084,.181,'The bound concerns the idealized wall. It measures neither the reflected energy over\n'
                   'a moving trajectory nor an observed signal. The initial shell is already expanding.',9.5,GRAY)
    references(('Reciprocity proof','reciprocity.md'),('Prior work','sources.md'))
    save()


def second():
    page('02   /   ALTERNATIVES','Two ways to prevent a return wave')
    section(.834,'Route the wave in one direction')
    put(.084,.798,'A circulator sends energy around three ports in a fixed order. Its stationary boundary\n'
                   'action conserves energy. Reversing the bias reverses the order.')
    box(.084,.641,.832,.079,MINT)
    put(.5,.699,'Incident wave     →     Field terminal     →     Bath     →     Bulk',12,TEAL,True,ha='center')
    put(.084,.615,'The field receives the intended drive even when its motion changes. This assumes a quiet\n'
                   'bath input. Any incoming bath wave goes back into the bulk, even if its average amplitude\n'
                   'is zero. The model still needs a microscopic source of directionality.')
    section(.511,'Program the receiver for one known history')
    put(.084,.475,'Alternatively, vary a reciprocal coupling as the pulse arrives. The exact program starts\n'
                   'at twice the usual coupling drag and follows the predicted field motion. A mechanical\n'
                   'guide can encode it on a stationary patch if an extra clock prevents retracing.')
    box(.084,.253,.832,.13,FAINT)
    ends = [.108,.552,.889]
    cells(.369,['Clock lag','Energy returned','Relative force error'],ends,True)
    rows=load('timing.csv')
    for j, r in enumerate(rows[2:5]):
        cells(.338-.031*j,[r['delay'],f"{100*float(r['reflected']):.6f}%",
                             f"{100*float(r['force_rms_relative']):.3f}%"],ends,emphasis=j==1)
    put(.084,.229,'The test delays only the program. It holds both the wave and motion fixed, and compares\n'
                   'energy and force over the same time window. The returned energy starts at second order\n'
                   'in the mismatch. The force can already change at first order.')
    put(.084,.143,'A perturbed shell would require evolving the returning wave and the geometry together.',9,GRAY)
    references(('Circulator action','junction.md'),('Matched schedule','schedule.md'),('Guide and clock','guide.md'))
    save()


def third():
    page('03   /   RESPONSE TIME','A short delay changes how long inflation lasts')
    put(.084,.833,'Add a spring to the directional receiver. It stores energy while the field responds.\n'
                   'The force relaxes toward the instantaneous drive over a time τ. This differs from\n'
                   'delaying a clock. We evolve the field, spring, expansion and radiation together.')
    data = [(float(r['tau']),float(r['gain'])) for r in load('response.csv')
            if float(r['eta'])==1 and float(r['tau'])<=.1]
    ax = axes([.154,.481,.719,.216])
    ax.axhline(60,c=RUST,ls='--',lw=1.3)
    ax.text(.098,61.4,'60 e-folds',ha='right',fontsize=9,color=RUST)
    ax.plot(*zip(*data),c=TEAL,lw=1.5,marker='o',ms=4.4)
    ax.set(ylim=(20,68),xlim=(-.003,.103),yticks=[20,30,40,50,60])
    ax.set_ylabel('Accelerating e-folds',fontsize=9)
    ax.set_xlabel('Response time τ in bulk light-crossing units',fontsize=9)
    put(.084,.408,'Dots mark simulations. Connecting lines guide the eye. The largest connected interval of\n'
                   'acceleration is measured through H = 0.01. One e-fold multiplies the radius by 2.718.',9,GRAY)
    section(.335,'From 63.70 e-folds to 45.47 with the same source')
    put(.084,.296,'With instantaneous coupling the field stays high on its potential for 63.70 accelerating\n'
                   'e-folds. At τ = 0.01 that drops to 60.56 and at τ = 0.05 to 45.47. Independent integrations\n'
                   'place a local crossing of 60 between 0.0116913 and 0.0116915.')
    put(.084,.205,'All three examples use a fully aligned wave and the same pressure schedule at the source.\n'
                   'These times depend on that pulse and the wall parameters. The model assumes a coherent\n'
                   'wave and immediate conversion of the outgoing bath power into retained radiation.',9.4,GRAY)
    references(('Equations','response.md'),('Simulation table','response.csv'),('Independent solver','crosscheck.py'))
    save()


def fourth():
    page('04   /   COSMOLOGICAL SCALES','The initial fluctuations change the verdict')
    put(.084,.834,'A larger universe today helps with the curvature test. It also means a shorter initial\n'
                   'wavelength for the same observed mode. Can a history pass both tests while matching\n'
                   'one reference amplitude for the primordial fluctuations?')
    data=[r for r in load('scales.csv') if float(r['X'])==2 and .002<=float(r['tau'])<=.006]
    ax=axes([.145,.485,.735,.214])
    ax.axhspan(0,1,color=MINT)
    ax.axhline(1,ls='--',c=GRAY,lw=1)
    for key,den,c,label in [('chi',1,TEAL,'Momentum / limit'),('K',.001,RUST,'Curvature / limit')]:
        ax.plot([1000*float(r['tau']) for r in data],[float(r[key])/den for r in data],
                c=c,label=label,marker='o',ms=4,lw=1.6)
    ax.set(xlim=(1.9,6.1),ylim=(0,2.85),yticks=[0,.5,1,1.5,2,2.5])
    ax.set_xlabel('Response time τ  (thousandths)',fontsize=9)
    ax.legend(frameon=False,loc='upper left',fontsize=9)
    put(.084,.413,'Both points must fall in the shaded band at the same response time. Selected runs with\n'
                   'a massless spectator prepared at twice the expansion rate. Lines guide the eye.',9,GRAY)
    section(.336,'A candidate for a stronger test')
    put(.084,.296,'At τ = 0.00343 the shell accelerates for 62.66 e-folds. The cold estimate misses both tests.\n'
                   'The spectator calculation gives a curvature magnitude of 0.000530 and a launch momentum\n'
                   'of 0.900 times the trial five-dimensional Planck scale at 0.20 per Mpc.')
    put(.084,.205,'About 98.4% of that proxy variance comes from the assumed initial state. We still need to\n'
                   'derive the state and evolve field, fluid and gravity together. These results provide no\n'
                   'observational evidence that a higher-dimensional event caused the Big Bang.',9.5,GRAY)
    references(('Scale tests','scales.md'),('Noise and seeds','spectator.md'),('All calibrations','scales.csv'))
    save()


def fifth():
    page('05   /   QUANTUM CONSISTENCY','The original noise model fails a quantum test')
    put(.084,.831,'The previous page treats the fluctuations classically. If they describe a canonical quantum\n'
                   'mode, its field and momentum must obey an uncertainty bound at every time. Starting in\n'
                   'the assumed vacuum is insufficient. The evolution must maintain the bound.')
    box(.084,.616,.832,.11,PEACH)
    put(.107,.705,'32 of 32',21,RUST,True)
    put(.351,.710,'All finite-momentum examples fall below the bound\n'
                   'after 0.05 e-fold. At response time 0.00343 and initial\n'
                   'momentum twice the expansion rate, the normalized\n'
                   'determinant falls to 0.436. It must be at least 1.',9.2,INK,True)
    section(.587,'A different noise law changes the inferred length')
    put(.084,.546,'We add a second pair of quantum variables to represent the delayed force and supply\n'
                   'noise to both field and momentum. A matrix identity proves that the new Gaussian\n'
                   'evolution is completely positive. The mean drift of the field still follows the same law.')
    box(.084,.332,.832,.112,FAINT)
    ends=[.105,.55,.717,.895]
    cells(.427,['At response time 0.00343','Length¹','Curvature','Momentum²'],ends,True,size=9.1)
    cells(.393,['Classical prescription','2.97','0.000530','0.900'],ends)
    cells(.360,['One consistent Gaussian model','4.24','0.000371','0.848'],ends,emphasis=True)
    put(.084,.314,'¹ Dimensionless length in millions.   ² In units of the trial bulk Planck scale at launch.\n'
                   'Each row fits the same reference amplitude with initial momentum twice the expansion rate.',8.7,GRAY)
    section(.245,'What remains open')
    put(.084,.208,'This example shows how to maintain uncertainty. The new noise has an energy cost.\n'
                   'It still needs a physical source compatible with absorption, and the stress it creates\n'
                   'must be included in the gravitational equations. The example provides no detection.',9.6)
    base=REPO.replace('HDBLAST_COUPLING_20270101','HDBLAST_STATE_TEST_20270101')
    put(.084,.101,'Proof and derivation  ↗',9,TEAL,True,url=base)
    put(.398,.101,'Data  ↗',9,TEAL,True,url=base.replace('/tree/','/blob/')+'/state.csv')
    save()


if __name__=='__main__':
    with PdfPages(STUDY/'report.pdf',metadata={'Title':TITLE,'Author':'Ricardo Maldonado',
                                             'CreationDate':None}) as pdf:
        first()
        second()
        third()
        fourth()
        fifth()
