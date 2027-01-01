"""Build source.pdf from the saved source and control checks.

Run with Python 3.12 and Matplotlib 3.10.8 next to or within the study.
"""
import csv
from math import exp
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
STUDY = ROOT if (ROOT/'source').is_dir() else ROOT/'follow'
TITLE = 'Can the source supply the pulse?'
SITE = 'https://maldonado-research.github.io/HDblast/arrival/#ignition'
REPO = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_PULSE_SOURCE_20270101'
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
    put(.916, .947, f'1 JANUARY 2027 UTC     /     {n} OF 1', 9.1, GRAY, True, ha='right')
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


def cells(y, values, ends, header=False, emphasis=False, size=9.4):
    for i, (x, text) in enumerate(zip(ends, values, strict=True)):
        put(x, y, text, size, GRAY if header else INK, header or emphasis,
            ha='left' if i == 0 else 'right')


def load(file):
    with (STUDY/file).open(newline='') as stream:
        return list(csv.DictReader(stream))

def draw():
    data = {r['event']:r for r in load('source/events.csv')}
    page('PULSE DELIVERY','Can the source supply the pulse?')
    put(.084,.842, 'A stationary emitting shell cannot supply the fast pulse in the first example.\nA longer pulse can start sustained acceleration in a revised model. The outcome\ndepends strongly on how the receiving shell absorbs the energy.',11.4)
    section(.746,'What the pressure of the source allows')
    put(.084,.707,'The source starts with mass parameter 8. Its pressure cannot exceed its surface energy\ndensity. That constraint sets a lower limit on the mass left at wall time 0.05.',10.2)
    for j,(caption,value,color) in enumerate([('Required by fast pulse',.54657,RUST),('Minimum mass allowed',8*exp(-79/30*.05),TEAL)]):
        top=.644-j*.044
        put(.084,top,caption,10.,INK,True)
        box(.333,top-.019,.488,.019,FAINT)
        box(.333,top-.019,.488*value/8,.019,color)
        put(.914,top,f'{value:.4f}',10.4,color,True,ha='right')
    section(.538,'A source that stays below its pressure limit')
    put(.084,.501,'The longer pulse ends at wall time 2.653 with 0.934 mass remaining on each side.\nA field climbs, turns and rolls back. Its motion feeds radiation on the shell.',10.2)
    ends=(.084,.472,.70,.916)
    cells(.431,['Event','Wall time','E-folds from launch','Radiation share'],ends,True)
    rule(.406)
    for j,(k,name) in enumerate([('start','Acceleration begins'),('off','Last light arrives'),('turn','Field turns'),('exit','Acceleration ends'),('cut','Final sample')]):
        s=data[k]
        cells(.393-j*.029,[name,format(float(s['t']),'.3f'),format(float(s['N']),'.3f'),format(float(s['share']),'.4%')],ends)
    section(.226,'Why the conversion law matters')
    put(.084,.190,'At the largest force allowed by the assumed passive coupling, acceleration lasts 63.70\ne-folds. Reducing that force coefficient by 0.2% at fixed emission cuts the duration to\n59.19 e-folds. The layer pressures and conversion law are prescribed. This example\nassumes an existing expanding shell and does not establish a cosmic origin.',10.2)
    save()

if __name__=='__main__':
    with PdfPages(STUDY/'source.pdf', metadata={'Title':TITLE,'Author':'Ricardo Maldonado'}) as pdf:
        draw()
