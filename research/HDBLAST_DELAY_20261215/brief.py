"""Generate brief.pdf with ReportLab 4.4.9 and Liberation fonts on Linux."""
import csv
from math import ceil, cos, pi, sin
import sys
from contextlib import contextmanager
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.pdfdoc import (PDFArray as Array, PDFDictionary as Dict,
                                      PDFName as Name, PDFString as String)
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Enable assertions to verify the plotted data.')
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_DELAY_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/delay/'
ARCHIVE = 'https://zenodo.org/records/25245465'
study = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
with (study/'delay.csv').open(encoding='utf-8', newline='') as f:
    rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
assert [r['x'] for r in rows] == [i/4 for i in range(253)]


def transfers(x, theta):
    """Independent check by tracking one donor through later contacts."""
    # A centered set of equally spaced frequencies gives this real overlap
    # g[j] between the initial contact and the one j steps later.
    t = pi*x/(64*63)
    g = [1.] + [sin(64*j*t)/(64*sin(j*t)) if t else 1. for j in range(1, 64)]
    # A subsequent contact removes (1-cos theta) of the amplitude parallel
    # to its direction. Collect all past removals before measuring the next.
    a = [0.]
    for j in range(1, 64):
        a.append(g[j]-(1-cos(theta))*sum(a[i]*g[j-i] for i in range(1, j)))
    # Each transfer starts with probability s. A later contact removes
    # probability s^2 |a[j]|^2. There are 64-j donor pairs at lag j.
    s = sin(theta)**2
    return 64*s - s*s*sum((64-j)*v*v for j, v in enumerate(a))


for row in rows:
    assert 1 <= row['cap'] <= row['hermite'] <= 64
    for angle, name in [(pi/2, 'full'), (pi/4, 'half')]:
        assert abs(transfers(row['x'], angle)-row[name]) < 1.e-9
        assert 0 <= row[name] <= row['cap']+1.e-9
assert rows[0]['full'] == 1 and rows[-1]['full'] == 64 and rows[-1]['half'] == 32
assert rows[40]['half'] > rows[40]['full'] and rows[128]['half'] < rows[128]['full']

# Centered rectangular pulses. Verify these separate results with finite.py.
finite = [('D', 15.98143120, .01842770887), ('D / 4', 3.49650107, .9688145611)]
title = 'How fast can a local source populate distinct pair states?'
S, B, T = 'LiberationSans-Regular', 'LiberationSans-Bold', 'LiberationSerif-Regular'
for font in (S, B, T):
    for folder in ('liberation2', 'liberation'):
        fontfile = Path('/usr/share/fonts/truetype')/folder/(font+'.ttf')
        if fontfile.is_file():
            pdfmetrics.registerFont(TTFont(font, str(fontfile)))
            break
    else:
        raise FileNotFoundError('Install fonts-liberation or fonts-liberation2.')
W, H = 612, 792
left, right = 44, W-44
ink, teal, rust = '#112D3D', '#006359', '#964019'
gray, rule = '#3D5461', '#C6D5D7'
ice, ivory = '#E7F4EF', '#FBF1E7'
paper = canvas.Canvas(str(HERE/'brief.pdf'), pagesize=(W, H), lang='en-US',
                      pageCompression=1, invariant=1, pdfVersion=(1, 7), initialFontName=S)
paper.setTitle('HDblast | '+title)
paper.setAuthor('Ricardo Maldonado')
paper.setCreator('HDblast research brief')
paper.setSubject('The mean pair count for one source direction across a finite band of energies')
paper.setDateFormatter(lambda *args: 'D:20261215150000Z')
paper.setViewerPreference('DisplayDocTitle', 'true')

# Tag text, figures and links in reading order.
doc = paper._doc
root = Dict(dict(Type=Name('StructTreeRoot'), K=Array([])))
doc.Catalog.StructTreeRoot = root
doc.Catalog.MarkInfo = Dict(dict(Marked='true'))
parents = {0: Array([]), 1: Array([])}
active = False


def element(role, parent, **kwargs):
    node = Dict(dict(Type=Name('StructElem'), S=Name(role), K=Array([]),
                     P=doc.Reference(parent), **kwargs))
    parent['K'].sequence.append(doc.Reference(node))
    return node


document = element('Document', root)


@contextmanager
def marked(role, alt=None):
    global active
    if active:
        yield None
        return
    active = True
    if role == 'Artifact':
        node = None
        paper.addLiteral('/Artifact BMC')
    else:
        node = element(role, section, Pg=doc.thisPageRef())
        if alt:
            node['Alt'] = String(alt)
        seq = parents[paper.getPageNumber()-1].sequence
        mcid = len(seq)
        seq.append(doc.Reference(node))
        node['K'].sequence.append(mcid)
        paper.addLiteral(f'/{role} <</MCID {mcid}>> BDC')
    try:
        yield node
    finally:
        paper.addLiteral('EMC')
        active = False


@marked('Artifact')
def rect(x, top, width, height, shade):
    paper.setFillColor(HexColor(shade))
    paper.rect(x, H-top-height, width, height, stroke=0, fill=1)


@marked('Artifact')
def line(x, y, x2, y2, color=rule, size=.65):
    paper.setStrokeColor(HexColor(color))
    paper.setLineWidth(size)
    paper.line(x, H-y, x2, H-y2)


def label(x, y, value, size=10.4, face=S, color=ink, align='left', role='P'):
    width = pdfmetrics.stringWidth(value.rstrip(), face, size)
    x -= width*{'left': 0, 'center': .5, 'right': 1}[align]
    assert left-.1 <= x and x+width <= right+.1 and 22 < y < H-18, (value, x, width)
    paper.setFont(face, size)
    paper.setFillColor(HexColor(color))
    with marked(role):
        paper.drawString(x, H-y, value)
    return width


def para(y, value, last, x=left, width=right-left, size=11, lead=15.5, color=gray):
    lines = simpleSplit(value, S, size, width)
    assert y+(len(lines)-1)*lead <= last+.1, (value, y+(len(lines)-1)*lead, last)
    with marked('P'):
        for i, part in enumerate(lines):
            label(x, y, part+(' ' if i+1 < len(lines) else ''), size, color=color)
            y += lead


def link(x, y, value, url, size=9.2):
    with marked('Link') as tag:
        w = label(x, y, value, size, B, teal)
        line(x, y+2.2, x+w, y+2.2, teal, .55)
    key = len(parents)
    paper.linkURL(url, (x, H-y-4, x+w, H-y+11), relative=0, thickness=0,
                  Contents=String(value), StructParent=key)
    tag['K'].sequence.append(Dict(dict(Type=Name('OBJR'), Obj=paper._annotationrefs[-1])))
    parents[key] = doc.Reference(tag)


def frame(page, topic, heading):
    global section
    section = element('Sect', document)
    key = 'page'+str(page)
    paper.bookmarkPage(key)
    paper.addOutlineEntry(heading, key)
    label(left, 34, 'HDblast', 13.2, B, teal, role='Artifact')
    label(112, 34, ' /   '+topic, 9, B, gray, role='Artifact')
    label(right, 34, 'Ricardo Maldonado   ·   15 December 2026', 9.3, color=gray, align='right')
    line(left, 47, right, 47)
    label(left, 88, heading, 22.8 if page == 1 else 26, T, role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Interactive study', SITE)
    link(155, 758, 'Full study on GitHub', STUDY+'README.md')
    link(284, 758, 'Zenodo 25245465', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


blue = '#315D9B'


def curve(points, color, size, dash=()):
    paper.setStrokeColor(HexColor(color))
    paper.setLineWidth(size)
    paper.setLineJoin(1)
    paper.setDash(list(dash))
    path = paper.beginPath()
    path.moveTo(points[0][0], H-points[0][1])
    for x, y in points[1:]:
        path.lineTo(x, H-y)
    paper.drawPath(path, fill=0, stroke=1)
    paper.setDash([])


def legend(x, y, name, color, dash=()):
    curve([(x, y-3), (x+26, y-3)], color, 2, dash)
    label(x+32, y, name, 9.6, B, color)


frame(1, 'PARTICLE PRODUCTION', title)
para(116, 'When all pair energies coincide, this source can put at most one pair in the band. '
     'With a spread of energies, the phases evolve at different rates. Waiting between '
     'contacts lets the next donor reach a different combination of pair states.',
     151, size=11.8, lead=16.5)
rect(left, 165, 524, 62, ice)
label(58, 202, 'x = WT / (2π)', 20, T, teal, role='Formula')
line(193, 177, 193, 215, '#A3CEC2')
para(184, 'W is the allowed spread in angular frequency and T is the elapsed '
     'time. Their product divided by 2π gives the largest number of relative '
     'phase cycles the band allows.', 214, 207, 347, 10.3, 14.3)
label(left, 256, 'Mean number of pairs after 64 contacts', 17.4, T, role='H2')
with marked('Figure', alt='The upper bound reaches 64 pairs before the end of the plot. '
            'At x equal to ten the half angle produces twice as many pairs as a full swap. '
            'At x equal to 63 a full swap yields 64 pairs, and the half angle yields 32.'):
    legend(44, 279, 'Upper bound for 64 modes', rust, (5, 3))
    legend(242, 279, 'Full swap  (π/2)', teal)
    legend(402, 279, 'Half angle  (π/4)', blue, (2, 2))
    x0, x1, y0, y1 = 70, 555, 457, 300

    def point(x, mean):
        return x0+(x1-x0)*x/63, y0-(y0-y1)*mean/64

    for tick in (0, 16, 32, 48, 64):
        y = point(0, tick)[1]
        line(x0, y, x1, y, rule, .7 if tick else 1.1)
        label(x0-8, y+3, str(tick), 9.1, S, gray, 'right')
    for tick in (0, 10, 20, 30, 40, 50, 63):
        x = point(tick, 0)[0]
        line(x, y0, x, y0+4, gray, .6)
        label(x, y0+16, str(tick), 9.1, S, gray, 'center')
    label((x0+x1)/2, 492, 'Available relative phase cycles, x', 9.8, B, gray, 'center')
    for name, color, dash in [('cap', rust, (5, 3)), ('half', blue, (2, 2)), ('full', teal, ())]:
        curve([point(row['x'], row[name]) for row in rows], color, 2.2 if not dash else 1.9, dash)
    for name, color in [('full', teal), ('half', blue)]:
        x, y = point(63, rows[-1][name])
        paper.setFillColor(HexColor(color))
        paper.circle(x, H-y, 2.9, stroke=0, fill=1)

para(516, 'A full swap exchanges the occupations of a fresh donor and the coupled pair state. '
     'The 64 modes have equal weights and frequencies spaced by W/64, spanning 63W/64. '
     'Contacts are instantaneous and evenly timed. Lines join samples every 0.25 in x.',
     548, size=10.6, lead=14.4)

with marked('Figure', alt='Mean pair counts and upper bounds at four values of x. '
            'The bounds are rounded upward to two decimals. '
            + ' '.join(f"At {r['x']:.0f}, full swap {r['full']:.2f}, half angle {r['half']:.2f}, "
                       f"upper bound {ceil(100*r['cap'])/100:.2f}."
                       for r in (rows[4], rows[40], rows[128], rows[-1]))):
    rect(left, 561, 524, 21, '#EDF2F3')
    fields = ((60, 'x', gray, 'left'), (223, 'Full swap', teal, 'right'),
              (368, 'Half angle', blue, 'right'), (551, 'Upper bound', rust, 'right'))
    for col, heading, color, align in fields:
        label(col, 575, heading, 9.8, B, color, align)
    for i, r in enumerate([rows[4], rows[40], rows[128], rows[-1]]):
        y = 596+17.5*i
        cells = [f"{r['x']:.0f}", f"{r['full']:.2f}", f"{r['half']:.2f}",
                 f"{ceil(100*r['cap'])/100:.2f}"]
        for val, (col, _, color, align) in zip(cells, fields):
            label(col, y, val, 10.2, B if i == 1 else S, color, align)
        line(left, y+5.2, right, y+5.2, rule, .5)

para(676, 'At x = 10, halving the swap angle nearly doubles the mean. A weaker pulse removes less '
     'of the amplitude already in the coupled state. At x = 63, successive contacts reach mutually '
     'orthogonal states. Each full swap adds one pair.', 713, size=11.2, lead=15.5, color=ink)
finish_page()

frame(2, 'TIMING AND EXCLUSION', 'Why waiting can increase the yield')
para(116, 'Each occupied fermion donor can produce a fermion and a boson. The exclusion '
     'principle limits each matched mode to one pair. Every donor couples to the same '
     'superposition of these initially empty modes.', 151, size=11.8, lead=16.5)

label(left, 183, 'How the bound works', 17.4, T, role='H2')
link(467, 182, 'Read the proof', STUDY+'bound.md')
para(207, 'With no time between contacts, the band can hold at most one pair from this source. '
     'For the mean to reach a positive integer m, the quantity 2√x must be at least the '
     'largest zero of the probabilists’ Hermite polynomial of degree m.', 242)
rect(left, 258, 524, 73, ice)
label(58, 282, 'Long runs', 11.7, B, teal, role='H2')
para(302, 'The mean is at most x plus a correction of order the cube root of x. Short pulses can '
     'approach one pair per relative phase cycle when the number of modes can grow.', 320,
     58, 493, 10.8, 14.8)
para(354, 'For m = 2, the polynomial is z² − 1. Its largest zero is 1, so reaching a mean of two '
     'requires x ≥ 0.25. The chart uses a tighter bound for short times and includes fractional means.',
     389, size=10.8, lead=15.2)

label(left, 409, 'What changes when a pulse takes time?', 17.4, T, role='H2')
link(467, 408, 'Finite pulses', STUDY+'finite.md')
para(431, 'Use 16 donors and 16 pair frequencies spaced by 0.0125 in model units. Each rectangular '
     'pulse has area π/2 and duration D/10, where D = 2π/0.2 ≈ 31.416. Change only the interval '
     'between pulse centers.', 464, size=10.8, lead=15)
with marked('Figure', alt='For sixteen donors, the mean is 15.981 pairs at spacing D '
            'and 3.497 at D divided by four.'):
    label(44, 486, 'Spacing', 9.5, B, gray)
    label(132, 486, 'Mean pairs out of 16', 9.5, B, gray)
    for i, (name, count, _) in enumerate(finite):
        y = 507+25*i
        label(left, y, name, 11, B)
        rect(132, y-10, 360, 11, '#E3EAEC')
        rect(132, y-10, 360*count/16, 11, teal)
        label(right, y, f'{count:.3f}', 11.2, B, teal, 'right')
para(556, 'Work is the change in total donor and pair energy. The band is symmetric about the '
     'donor frequency. Mean work is zero. Nonzero work occurs in '
     f'{finite[0][2]:.2%} of runs at spacing D and {finite[1][2]:.2%} at D/4.', 589,
     size=10.8, lead=15.2)
line(left, 598, right, 598)
label(left, 624, 'What this means for an expanding universe', 16.7, T, role='H2')
link(467, 623, 'Expansion model', STUDY+'expansion.md')
para(646, 'Translating the source gives all pairs with the same total momentum a common phase. '
     'In the moving donor example at fixed helicity, the scale factor grows by about 0.1%. '
     'The mean in the swept resonance band stays below 1.0000000001 pairs. Other bands can contribute.',
     676, size=10.7, lead=14.6)
rect(left, 688, 524, 34, ivory)
label(57, 709, 'This model assumes fresh donors and exact matching. Cosmological heating remains open.',
      10.5, B, rust)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
