"""Generate brief.pdf with ReportLab 4.4.9 and Liberation fonts on Linux."""
import csv
from math import pi, sin, sqrt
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
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SHARED_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/shared/'
ARCHIVE = 'https://zenodo.org/records/25243579'
study = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
with (study/'counts.csv').open(encoding='utf-8', newline='') as f:
    rows = [(int(r['step']), float(r['outputs']), float(r['thermal_mean_tv']))
            for r in csv.DictReader(f) if float(r['f']) == float(r['s']) == 1]
assert [j for j, _, _ in rows] == list(range(0, 1001, 25))
_, mean, marginal = rows[-1]
early = rows[20][1]
late = mean - early

# Rebuild the count histogram and verify its mean curve and full TV, including the tail.
rates = [sin(pi*sqrt(m)/64)**2 for m in range(1001)]
p = [1.0]+[0.0]*1000
for j in range(1, 1001):
    for m in range(j, 0, -1):
        flow = p[m-1]*rates[m]
        p[m] += flow
        p[m-1] -= flow
    if j % 25 == 0:
        assert abs(sum(k*mass for k, mass in enumerate(p))-rows[j//25][1]) < 1e-9
q = mean/(1+mean)
geom = [(1-q)*q**k for k in range(len(p))]
assert abs((sum(abs(x-y) for x, y in zip(p, geom))+q**len(p))/2-marginal) < 1e-10
assert abs(mean-9.94353812816) < 1e-9

# The exchangeable comparison and test scores are bounded independently in thermal.py.
ordered_score, null_score = .7085115901495, .225398662042
distance = ordered_score - null_score
title = 'Can a thermal-looking spectrum hide an ordered source?'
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
paper.setSubject('A geometric boson count law and a test of random fermion placement')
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
    link(284, 758, 'Zenodo 25243579', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')



def key(x, y, name, color):
    rect(x, y-7, 9, 7, color)
    label(x+14, y, name, 9.1, S, gray)


frame(1, 'PARTICLE COUNTS', title)
para(116, 'Yes. In this model, the number of bosons in one oscillator looks almost thermal. '
     'Keeping track of when the accompanying fermions leave reveals a strong preference for '
     'later steps.', 151, size=11.8, lead=16.5)
rect(left, 165, 524, 77, ice)
line(306, 178, 306, 229, '#A3CEC2')
for x, heading, number, caption in [
        (58, 'Oscillator count', f'{marginal:.5f}', 'Distance to a thermal count law'),
        (322, 'Early and total fermion counts', f'{distance:.5f}', 'Minimum distance to random order')]:
    label(x, 184, heading, 10, B, ink, role='H2')
    label(x, 211, number, 22.5, B, teal)
    label(x, 230, caption, 10.1, S, gray)
para(265, 'Both numbers are total variation distances. This distance is the largest difference '
     'in probability that two models assign to the same event. It runs from zero to one.', 298)
label(left, 320, 'Final boson count', 16.5, T, role='H2')
with marked('Figure', alt='The final boson histogram is close to a geometric distribution with '
            'mean 9.944. About 38 percent of runs finish with fewer than five bosons.'):
    key(44, 340, 'Model', teal)
    key(110, 340, 'Thermal at the same mean', rust)
    x0, x1, y0, y1 = 70, 290, 469, 356
    for pct in (0, 20, 40):
        y = y0-(y0-y1)*pct/40
        line(x0, y, x1, y)
        label(x0-5, y+3, f'{pct}%', 8.6, S, gray, 'right')
    for i in range(7):
        start = 5*i
        cx = x0+(i+.5)*(x1-x0)/7
        model = sum(p[start:start+5]) if i < 6 else sum(p[start:])
        thermal = q**start - q**(start+5) if i < 6 else q**start
        for off, v, color in [(-10, model, teal), (1, thermal, rust)]:
            ht = (y0-y1)*v/.4
            rect(cx+off, y0-ht, 9, ht, color)
        label(cx, y0+14, f'{start}–{start+4}' if i < 6 else '30+', 8.4, S, gray, 'center')
    label((x0+x1)/2, 501, 'Bosons in the oscillator', 9.2, B, gray, 'center')

label(319, 320, 'Mean cumulative transfers', 16.5, T, role='H2')
with marked('Figure', alt='The mean number of fermions transferred starts at zero, reaches '
            '2.32 after 500 steps and 9.94 after 1,000. Shuffling the outputs uniformly would '
            'give 4.97 by step 500.'):
    key(319, 340, 'Model', teal)
    key(385, 340, 'Same outputs, shuffled', rust)
    x0, x1 = 342, 556
    for tick in (0, 5, 10):
        y = y0-(y0-y1)*tick/10
        line(x0, y, x1, y)
        label(x0-6, y+3, str(tick), 8.8, S, gray, 'right')
    def point(step, count):
        return x0+(x1-x0)*step/1000, y0-(y0-y1)*count/10
    mid = (x0+x1)/2
    line(mid, y1, mid, y0)
    line(*point(0, 0), *point(1000, mean), rust, 1.7)
    for a, b in zip(rows, rows[1:]):
        line(*point(*a[:2]), *point(*b[:2]), teal, 2.2)
    for number, off, color, alignment in [(mean/2, -7, rust, 'right'), (early, 7, teal, 'left')]:
        x, y = point(500, number)
        rect(x-2.5, y-2.5, 5, 5, color)
        label(x+off, y-5 if off < 0 else y+13, f'{number:.2f}', 9.5, B, color, alignment)
    for tick in (0, 500, 1000):
        label(point(tick, 0)[0], 483, f'{tick:,}', 8.8, S, gray, 'center')
    label(mid, 501, 'Step', 9.2, B, gray, 'center')
line(left, 516, right, 516)
para(538, f'The mean final count is {mean:.3f}. A thermal oscillator follows a geometric distribution. '
     'The left chart groups counts for readability. The distance above uses every individual count '
     'and includes the geometric tail.', 572)
rect(left, 593, 524, 121, ivory)
label(59, 617, 'Why later transfers become more likely', 13.1, B, rust, role='H2')
para(640, 'One thousand occupied donors pass in sequence. Each conversion adds a boson and a '
     'fermion. The fermion moves to a fresh output, freeing the shared fermion mode for the '
     'next step. The bosons stay and increase the next conversion probability.', 682, 59, 492, 10.7, 15)
label(59, 696, f'Mean transfers     First 500 steps   {early:.2f}           Last 500 steps   {late:.2f}', 11.2, B, rust)
finish_page()

frame(2, 'TESTING THE ORDER', 'What can two counts tell us?')
para(117, 'Record i, the number of occupied outputs in the first 500 positions, and k, the total '
     'across all 1,000. Even if the total count varies freely from run to run, random placement '
     'cannot reproduce what the model predicts for these two counts.', 153, size=11.8, lead=16.5)
label(left, 190, 'Compare against every exchangeable output law', 17.4, T, role='H2')
para(212, 'Exchangeable means that permuting the output positions leaves their probabilities '
     'unchanged. Given k, every placement of the k occupied outputs is equally likely. '
     'The early count i then follows a hypergeometric distribution.', 247)
rect(left, 264, 524, 89, ice)
label(59, 289, 'A concrete example with 16 transfers', 13.1, B, teal, role='H2')
para(311, 'Under random placement the expected early count is eight. The chance of seeing six or '
     'fewer early transfers is 22.54%. Use this same probability to define a low early count '
     'for every other total, randomizing at the boundary when needed.', 343, 59, 492, 10.6, 14.5)
label(left, 385, 'Probability of a low early count', 16.7, T, role='H2')
with marked('Figure', alt='The randomized test scores 22.54 percent for random placement '
            'and 70.85 percent for the ordered model. The difference is 48.31 percentage points.'):
    for y, name, score, color in [(413, 'Random placement', null_score, rust),
                                   (443, 'Ordered model', ordered_score, teal)]:
        label(left, y, name, 10.5, B, gray)
        rect(161, y-10, 342, 12, '#E6EDEC')
        rect(161, y-10, 342*score, 12, color)
        label(right, y, f'{score:.2%}', 11.3, B, color, 'right')
para(470, 'The gap of 48.31 percentage points sets a lower bound on the distance to any exchangeable '
     'law. A distribution of totals attains the bound to eight decimal places. '
     'The minimum distance is about 0.48311293.', 505)
line(left, 519, right, 519)
label(left, 548, 'Would a quantum clock erase the difference?', 17.4, T, role='H2')
para(570, 'A prepared clock with carrier momentum 32 can drive all 2,000 operations. At the specified '
     'readout, each internal event probability differs from the ideal prediction by less than '
     '0.00000001.', 606)
para(627, 'The oscillator stays within 0.00610 of a geometric law at its own mean. The two-count '
     'distance from every exchangeable law remains above 0.48311.', 647)
rect(left, 662, 524, 52, ivory)
para(683, 'A count histogram for one oscillator cannot establish a thermal plasma. The model assumes '
     'exact resonance, a prepared clock and a fresh output mode at each step.', 702, 59, 492, 10.7, color=rust)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
