"""Build report.pdf from the receiver study and the numerical scan.

Run with Python 3.12 and Matplotlib 3.10.8 next to or within the study.
"""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
STUDY = ROOT if (ROOT/'scan.csv').is_file() else ROOT/'study'
TITLE = 'Can one receiver do both?'
SITE = 'https://maldonado-research.github.io/HDblast/coupling/#joint'
REPO = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_JOINT_20270101'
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
    page('RESEARCH NOTE', TITLE)
    put(.084,.835, 'A pulse from a fifth dimension could deposit energy on an expanding shell.\n'
        'The same connection could let heat escape. We tested a fixed interface\n'
        'that must admit the pulse and still leave a hot shell.', 11)
    box(.084,.613,.832,.112,MINT)
    for x,number,label in [(.106,'62.79','accelerated e-folds'),(.385,'99.73%','radiation retained'),(.66,'99.73%','radiation share')]:
        put(x,.707,number,19,TEAL,True)
        put(x,.653,label,9.1)
    put(.084,.593,'One numerical history with filter time 0.035 and coupling 12. The percentages round\n'
        'to the same number. Retention compares two times. Share measures one time.',9.4,GRAY)
    section(.511,'A fixed receiver can meet all five model tests')
    put(.084,.469,'Seven of 19 selected settings gave more than 60 consecutive e-folds of\n'
        'acceleration, over 99% retention and over 99% radiation share. They also\n'
        'passed two size checks for a chosen length and thermal history. We selected\n'
        'these settings during exploration. The count cannot measure probability.',10.3)
    section(.34,'What that establishes')
    put(.084,.299,'This is a conditional example of energy transfer in the HDblast hypothesis.\n'
        'The shell is already expanding at launch. We prescribe the incoming signal\n'
        'and assume a device that directs reflected power into heat. We have yet to\n'
        'show that a physical event in a fifth dimension can produce these conditions\n'
        'or predict a distinctive observable in our Universe.',10.3)
    references(('Read the study','README.md'),('All histories','scan.csv'),('Prior work','sources.md'))
    save()


def second():
    page('01    /    WHERE ENERGY GOES','Long acceleration can leave a cold shell')
    put(.084,.837,'In a reciprocal receiver the field can send energy back through the same line\n'
        'that brought the pulse in. Gravity responds to energy outside the shell too.\n'
        'Counting expansion alone misses where the energy ended up.',10.4)
    section(.73,'Three histories without independent thermal leakage')
    ends=[.084,.523,.681,.91]
    cells(.681,['Route for the reflection','Hot lag','E-folds','Radiation share'],ends,header=True)
    for i,r in enumerate(load('drive.csv')):
        y=.641-.049*i
        rule(y+.01)
        cells(y,['Shell bath' if int(r['routed']) else 'Bulk',r['h'],f"{float(r['gain']):.2f}",
                 f"{float(r['cut_share']):.4%}"],ends,emphasis=i==2)
    put(.084,.488,'Same local source prescription, mechanical coupling 10 and hot coupling 0.05.\n'
        'We stop when the expansion rate H first falls to 0.01. No wave comes back.',9.3,GRAY)
    section(.408,'A limit for every pulse with equal response times')
    box(.084,.273,.832,.081,FAINT)
    put(.50,.338,r'$\mathrm{hot\ output}+\mathrm{hot\ spring\ energy}\ \leq\ '
        r'\frac{4\gamma\Gamma}{(\gamma+\Gamma)^2}\,\mathrm{incident\ energy}$',13,TEAL,ha='center')
    put(.084,.25,'For the last row the limit is 1.98015% of local incident energy. Only one\n'
        'combination of the lines can drive the field. The orthogonal combination\n'
        'obeys its own energy balance. This works even for a nonlinear passive field\n'
        'that starts without available energy. It assumes no incoming hot wave.',10)
    references(('Proof','passivity.md'),('Wave histories','drive.md'),('Computed values','drive.csv'))
    save()


def third():
    page('02    /    THE FILTER','What a slower filter changes')
    put(.084,.836,'An inertial layer and a spring pass the slower pulse and reflect most of the\n'
        'thermal spectrum. Behind the filter, a biased junction routes the field’s return\n'
        'into the bath. The same filter acts on heat headed back out.',10.4)
    data=[x for x in grid if x['gamma']==12]
    for i,(key,label,cut,ticks) in enumerate([('gain','Accelerated e-folds',60,[57,60,63,66,69]),
                                             ('W','Comoving radiation retained (%)',99,[98,98.5,99,99.5,100])]):
        y=.509-.298*i
        put(.086,y+.221,label,11,TEAL,True)
        ax=axes([.169,y,.718,.174])
        ax.axhline(cut,color=RUST,linestyle='--',lw=1.25)
        ax.plot([x['d'] for x in data],[(100 if i else 1)*x[key] for x in data],
                color=TEAL,marker='o',lw=1.3,ms=4)
        ax.set_xticks([.02,.025,.03,.035,.04,.045,.05])
        ax.set_yticks(ticks)
        ax.set_xlim(.019,.051)
        if i:
            ax.set_xlabel('Filter time in bulk units',size=9)
    put(.084,.143,'Dots show simulations at coupling 12. Dashed lines mark the two targets.',9,GRAY)
    references(('Filter equations','filter.md'),('Thermal moments','screen.py'),('Simulation','scan.py'))
    save()


def fourth():
    page('03    /    PHYSICAL SCALES','A larger shell has a cost')
    put(.084,.835,'More expansion today can hide curvature. It also raises the momentum at\n'
        'launch of a mode observed at a fixed wavelength today. Assuming this mode\n'
        'already existed, the two tests leave only 0.6604 e-folds of room in radius.',10.4)
    ends=[.084,.328,.51,.681,.91]
    cells(.717,['Filter time','E-folds','Curvature','Momentum','Decision'],ends,header=True)
    rows=[r for r in grid if r['gamma']==12 and .0345<=r['d']<=.037]
    for i,r in enumerate(rows):
        y=.67-.046*i
        ok=r['all_five']
        if ok:
            box(.076,y-.025,.848,.045,MINT)
        cells(y,[f"{r['d']:.4f}", f"{r['gain']:.2f}",f"{r['K']:.6f}",f"{r['chi']:.3f}",
                 'All five pass' if ok else 'Too large' if r['chi']>1 else 'Too small'],ends)
    put(.084,.386,'Curvature magnitude must be below 0.001 and momentum in five-dimensional\n'
        'Planck units below 1. All six rows pass the three acceleration and radiation tests.',9.3,GRAY)
    section(.305,'Sensitivity to entropy produced later')
    put(.084,.262,'At fixed present temperature the radius grows with the cube root of the\n'
        'added entropy factor. With the opening conditions in the study, the 0.0350\n'
        'example tolerates a factor of 1.11 and the 0.0365 example tolerates 6.20.\n'
        'These are sufficient margins. We assume no increase for the table.',10.1)
    references(('Length proof','ruler.md'),('Rational checks','ruler.py'),('Full scan','scan.csv'))
    save()


def fifth():
    page('04    /    WHAT TO TEST NEXT','Can the heat survive returning waves?')
    put(.084,.838,'The simulations let escaped waves leave. A separate calculation allows\n'
        'repeated visits after acceleration if they contribute only absorbed heat and\n'
        'positive normal pressure. It does not need their exact paths.',10.4)
    section(.726,'Lower limits from the late energy balance')
    ends=[.084,.62,.91]
    cells(.679,['Emission ceiling','Retention','Radiation share'],ends,header=True)
    for i,values in enumerate([['Model rate','99.511%','99.503%'],['1.5 times','99.267%','99.257%'],
                               ['Twice','99.022%','99.011%']]):
        y=.633-i*.045
        rule(y+.013)
        cells(y,values,ends,emphasis=i==2)
    put(.084,.491,'From H = 0.12886 to H = 0.01 with filter time at least 0.035. The proof assumes a\n'
        'specified opening state, regular expansion, nonnegative bulk energy, no further\n'
        'coherent forcing and an upper limit on instantaneous thermal emission.',9.3,GRAY)
    section(.391,'The critical unknown comes earlier')
    put(.084,.349,'In a stationary test with filter time 0.035 and temperature 112 in bulk units,\n'
        'the clamped field sees 99.83% of the local force variance from a fully reflected\n'
        'hot input. For a spatially uniform wave it sees 72.33%. The fluctuations of a\n'
        'moving field could change how long the shell accelerates.',9.9)
    box(.084,.144,.832,.096,PEACH)
    put(.1,.224,'Next test     Evolve the field, thermal noise and bulk reflections together.\n'
        'Check whether the shell still reaches the required temperature and radius\n'
        'before applying the late bounds.',9.5,RUST,True)
    references(('Late proof','bound.md'),('Force variance','noise.md'),('Reproduction','README.md'))
    save()


if __name__=='__main__':
    grid=[{k:float(v) for k,v in row.items()} for row in load('scan.csv')]
    with PdfPages(STUDY/'report.pdf',metadata={'Title':TITLE,'Author':'Ricardo Maldonado',
                                             'CreationDate':None}) as pdf:
        first()
        second()
        third()
        fourth()
        fifth()
