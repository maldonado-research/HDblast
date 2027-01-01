"""Build report.pdf from the heat bounds and reference ray calculations.

Run with Python 3.12 and Matplotlib 3.10.8 next to or within the study.
"""
import csv
from decimal import Decimal
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
STUDY = ROOT if (ROOT/'retention.csv').is_file() else ROOT/'study'
TITLE = 'Can the shell keep its heat?'
SITE = 'https://maldonado-research.github.io/HDblast/coupling/#returns'
REPO = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_RETURNS_20270101'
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
    page('RETURNING RADIATION', TITLE)
    put(.084,.826,'A higher-dimensional pulse might heat an expanding shell. But the same\n'
        'connection could let that heat escape. How much radiation would remain\n'
        'on the shell, even if some rays return many times?',11.8)
    box(.084,.552,.401,.148,PEACH)
    box(.505,.552,.411,.148,MINT)
    for x,word,num,limit,col in [(.105,'Immediate response','98.79%','Less than',RUST),
                                  (.526,'Delayed response','99.38%','More than',TEAL)]:
        put(x,.681,word,10.3,col,True)
        put(x,.648,limit,9.2)
        put(x,.627,num,20,col,True)
        put(x,.582,'of initial comoving radiation energy',9.1)
    section(.512,'One change in the receiver')
    put(.084,.476,'Both models have the same connection to a massless field in the bulk. In the\n'
        'second, the hot bath also takes time to respond. It emits less energy overall, even\n'
        'though it recovers a smaller share of what it emits. The response time changes\n'
        'which frequencies and directions can carry energy across the boundary.',10.3)
    section(.364,'How to read the limits')
    put(.084,.329,'We compare the radiation at shell time 228 with that at the first subsequent\n'
        'expansion rate H = 0.01. Multiplying its energy density by the fourth power of\n'
        'the radius compensates for dilution and redshift. We chose 99% as a design test.\n'
        'The delayed example has a hot response time of 0.00343 in bulk time units.',10.3)
    rule(.207)
    put(.084,.187,'The bounds assume a regular evolving geometry and a local thermal scattering law.\n'
        'The shell is already expanding. The calculation leaves the origin of the initial pulse open.',
        9.7,GRAY)
    references(('Study guide','README.md'),('Receiver model','opacity.md'),('Response bounds','channels.md'))
    save()


def second():
    page('GEOMETRY','Only grazing rays can make it back in time')
    put(.084,.83,'To meet the expanding shell again, a ray has to keep moving toward larger radii.\n'
        'A ray that travels too steeply into the interior misses the deadline. The permitted\n'
        'range of directions narrows as the shell expands.',10.6)
    section(.733,'Maximum share of grey emission eligible to return')
    put(.084,.701,'At each launch radius, as a percentage of power emitted at that instant',9.5,GRAY)
    ax=axes([.148,.418,.73,.232])
    x=[1+i*.005 for i in range(517)]
    c=[.129/t**2-.034045/t for t in x]
    f=[100*(1-(1-u*u)**1.5) for u in c]
    ax.fill_between(x,f,color=MINT)
    ax.plot(x,f,color=TEAL,lw=2)
    ax.set(xlim=(1,3.58),ylim=(0,1.5),xticks=[1,1.5,2,2.5,3,3.5],
           yticks=[0,.5,1,1.5],yticklabels=['0','0.5%','1%','1.5%'])
    ax.set_xlabel('Launch radius / opening radius',fontsize=9.1,labelpad=6)
    for i in [0,200]:
        ax.scatter(x[i],f[i],s=25,color=TEAL,clip_on=False)
        ax.text(x[i]+.08,f[i]+.07,f'{f[i]:.3f}%',fontsize=9,color=TEAL,weight='bold')
    section(.327,'The same ray can push more than once')
    put(.084,.293,'A mirror changes the normal momentum of a ray without absorbing heat. We use\n'
        'a quantity that decreases along each returning flight. It also drops as the ray\n'
        'reflects toward its next visit. Adding these drops bounds the total impulse, even\n'
        'when the number of visits is unknown.',10.1)
    put(.084,.183,'The curve assumes equal transmission in every direction. A directional receiver can\n'
        'concentrate its output near tangency and place much more power inside this cone.',9.7,GRAY)
    references(('Cone derivation','focusing.md'),('All visits','retention.md'),('Mirror pressure','optics.md'))
    save()


def third():
    page('THERMAL RESPONSE','How much returns as heat?')
    put(.084,.831,'Here we hold the shell’s expansion and temperature history fixed and follow rays\n'
        'through a planar interior. This numerical comparison isolates what happens at\n'
        'each encounter in the limit of weak emission.',10.4)
    section(.733,'Share of emitted comoving energy')
    for x,col,name in [(.084,RUST,'Immediate'),(.36,TEAL,'Delayed')]:
        box(x,.684,.02,.013,col)
        put(x+.032,.699,name,9.7,col,True)
    ax=axes([.37,.405,.51,.24])
    for i,values in enumerate([[14.8188,8.749563,10.344567],[6.77351,.8470645,1.332130]]):
        col=[RUST,TEAL][i]
        for j,n in enumerate(values):
            y=2-j+.158*(-1)**i
            ax.barh(y,n,.25,color=col)
            ax.text(n+.25,y,f'{n:.2f}%',va='center',fontsize=8.8,color=col,weight='bold')
    ax.grid(False)
    ax.set(xlim=(0,17.5),xticks=[],yticks=[2,1,0],
           yticklabels=['First arrival','Heat from first visit','Heat through visit 128'])
    rule(.383)
    section(.351,'Why the delayed bath keeps more energy')
    put(.084,.312,'The immediate receiver emits about 1.65% of the starting radiation energy in this\n'
        'calculation. Even after the returning heat is included, its estimated loss is 1.48%.\n'
        'The delayed receiver emits about 0.55% and loses about 0.54%.',10.1)
    put(.084,.208,'The estimate for omitted visits adds less than 0.0001 percentage points to either\n'
        'heat bar. It only estimates truncation of the visits. Pages 1 and 4 use separate\n'
        'bounds that let both temperature and gravity respond.',9.7,GRAY)
    references(('Thermal weights','opacity.md'),('Repeated visits','visits.md'),('Ray code','visits.py'))
    save()


def fourth():
    page('BOUNDS','Which responses pass the 99% test?')
    put(.084,.83,'To account for unknown paths through the changing spacetime, we bound\n'
        'the thermal emission across frequency, direction and time. The answer holds\n'
        'for every permitted reflection history, conditional on regular evolution.',10.5)
    section(.732,'Directional receiver')
    ends=[.084,.677,.915]
    cells(.688,['Hot response time','Nominal law','With 5% variation'],ends,True)
    for j,row in enumerate([['0 to 0.00075','Below 98.92%','Below 98.97%'],
                            ['0.00225 and above','Above 99.08%','Above 99.03%']]):
        rule(.658-.053*j)
        cells(.642-.053*j,row,ends,emphasis=True,size=10.1)
    put(.084,.536,'For short responses, enough energy misses the return deadline to force a loss.\n'
        'For long responses, even total emission is too small to cause a 1% loss. The 5%\n'
        'test varies local emission in each direction and frequency. Its tolerance is assumed.',9.7)
    section(.436,'Grey receiver with constant transmission')
    data=load('retention.csv')
    ends=[.084,.63,.915]
    cells(.393,['Transmission','Minimum retained','Maximum retained'],ends,True)
    for i,r in enumerate(row for row in data if row['epsilon'] in ['.000657','.000659','.000660','1']):
        rule(.366-.043*i)
        cells(.354-.043*i,[str(Decimal(r["epsilon"])),
              f"{Decimal(r['w_min']):.7%}",
              f"{Decimal(r['w_max']):.7%}"],ends,size=9.8)
    put(.084,.178,'The grey result is unresolved between 0.000657 and 0.000660. At full transmission\n'
        'the bulk term supplies more than 98.94% of the expansion constraint.',9.5,GRAY)
    references(('Directional bounds','channels.md'),('Grey bounds','retention.md'),('Full table','retention.csv'))
    save()


def fifth():
    page('INTERPRETATION','Can the same receiver absorb the pulse?')
    put(.084,.826,'The strongest limitation is the starting point. We give both receivers the same hot\n'
        'expanding shell. Replacing a receiver earlier could change how much of the original\n'
        'pulse is reflected and whether the shell becomes hot at all.',10.4)
    section(.724,'A test that could reject the delayed design')
    for i,(name,body) in enumerate([
        ('Keep a single boundary law','Evolve the incident pulse, stored energy and outgoing radiation with the same\ncausal response. Account for the energy needed to change any coupling.'),
        ('Check both stages','For each parameter choice, count accelerated e-folds and measure comoving\nradiation at the later cut. Test the joint targets of 60 e-folds and 99% retention.'),
        ('Resolve the closest returns','Compare the local scattering rule with a wave calculation when the gap\nbetween visits is shorter than the response time of the boundary.')]):
        y=.672-i*.114
        put(.084,y,f'0{i+1}',11.3,TEAL,True)
        put(.145,y,name,10.7,INK,True)
        put(.145,y-.032,body,9.8)
    rule(.337)
    section(.309,'What would still be missing?')
    put(.084,.269,'A full solution for the five-dimensional geometry, thermalization and observable\n'
        'perturbations would still be needed. Neither the bulk fraction nor the heat test\n'
        'can be used directly as a measurement of extra relativistic species.',10.1)
    put(.084,.179,'Earlier work by Langlois and Sorbo and by Iofa treats bouncing gravitons. Here the\n'
        'receiver selects scalar waves. These results give no observational evidence of a blast.',9.5,GRAY)
    references(('Earlier work','sources.md'),('Input checks','opening.py'),('Reproduction','README.md'))
    save()


if __name__=='__main__':
    with PdfPages(STUDY/'report.pdf',metadata={'Title':TITLE,'Author':'Ricardo Maldonado',
                                             'CreationDate':None}) as pdf:
        first()
        second()
        third()
        fourth()
        fifth()
