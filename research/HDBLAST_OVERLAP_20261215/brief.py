"""Build the two-page HDblast overview from limits.csv and shell.csv.

Use Python 3.12, ReportLab 4.4.9 and DejaVu Sans and Serif. Run
python3 -I -B brief.py [directory-containing-the-tables]
The PDF is written next to this script. Prior limits and the two-output
example come from the linked earlier study and unitarity.md.
"""
import argparse
import csv
from contextlib import contextmanager
from math import ceil, floor, pi
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfdoc import (PDFArray as Array, PDFDictionary as Dict,
                                      PDFName as Name, PDFString as String)
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
GIT = 'https://github.com/maldonado-research/HDblast/blob/main/research/'
STUDY = GIT+'HDBLAST_OVERLAP_20261215/'
PREVIOUS = GIT+'HDBLAST_MIXING_BOUND_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/overlap/'
ARCHIVE = 'https://zenodo.org/records/25231629'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('study', type=Path, nargs='?', default=HERE)
parser.add_argument('--fonts', type=Path, default=Path('/usr/share/fonts/truetype/dejavu'))
args = parser.parse_args()


def read(filename):
    with (args.study/filename).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


# The earlier study used the fully coherent prescription and different tests.
earlier = {1: 12, 2: 19, 3: 30, 4: 91, 5: 197, 6: 424,
           8: 3861, 10: 83203, 12: 1792561}
limits = {(int(r['spread'].split('-')[1]), r['cap']): int(r['excluded_through'])
          for r in read('limits.csv')}
caps = ('0', '0.1', '1', '4', '16')
assert len(limits) == 45 and all(limits[k, '1'] >= earlier[k] for k in earlier)
for k in earlier:
    series = [limits[k, cap] for cap in caps]
    assert series == sorted(series, reverse=True)
modes = ('coherent', 'capped', '0.01', '0.1', 'diagonal')
rows = read('shell.csv')
shell = {(r['bath'], r['overlap']): r for r in rows if float(r['eta']) == .0001
         and float(r['spread']) == .001 and float(r['scale']) == 100.}
assert len(rows) == 90 and len(shell) == 10
for r in shell.values():
    assert abs(float(r['occupation'])-float(r['response'])-float(r['inverse'])) < 1e-10
bound = 100*float(shell['warm', 'capped']['capped_bound'])
assert .0515 < bound < .0516

for name, fname in [('Sans', 'DejaVuSans'), ('Bold', 'DejaVuSans-Bold'),
                    ('Serif', 'DejaVuSerif')]:
    pdfmetrics.registerFont(TTFont(name, str(args.fonts/(fname+'.ttf'))))

W, H = 612, 792
left, right = 44, W-44
ink, teal, rust = '#112D3D', '#006359', '#964019'
gray, rule = '#3D5461', '#C6D5D7'
ice, ivory = '#E7F4EF', '#FBF1E7'
paper = canvas.Canvas(str(HERE/'brief.pdf'), pagesize=(W, H), lang='en-US',
                      pageCompression=1, invariant=1, pdfVersion=(1, 7), initialFontName='Sans')
paper.setTitle('HDblast | How much expansion must precede visible heating?')
paper.setAuthor('Ricardo Maldonado')
paper.setSubject('Limits on 99% visible energy with partially distinguishable decay products')
paper.setKeywords('HDblast, cosmology, decay channels, coherence, Pauli exclusion')
paper.setCreator('HDblast research · Ricardo Maldonado')
paper.setDateFormatter(lambda *args: 'D:20261215100000Z')
paper.setViewerPreference('DisplayDocTitle', 'true')

# ReportLab's low-level PDF objects let us give the text a logical reading
# order, associate table cells with rows, and describe the chart for speech.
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
def marked(role, parent=None, alt=None):
    global active
    if active:
        yield None
        return
    active = True
    node = None
    if role == 'Artifact':
        paper.addLiteral('/Artifact BMC')
    else:
        row_header = role == 'row_header'
        if row_header:
            role = 'TH'
        node = element(role, section if parent is None else parent, Pg=doc.thisPageRef())
        if alt:
            node['Alt'] = String(alt)
        if role == 'TH':
            node['A'] = Dict(dict(O=Name('Table'), Scope=Name('Row' if row_header else 'Column')))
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


def decoration(draw):
    def draw_artifact(*args, **kwargs):
        with marked('Artifact'):
            draw(*args, **kwargs)
    return draw_artifact


@decoration
def rect(x, top, width, height, shade):
    paper.setFillColor(HexColor(shade))
    paper.rect(x, H-top-height, width, height, stroke=0, fill=1)


@decoration
def line(x, y, x2, y2, color=rule, size=.65):
    paper.setStrokeColor(HexColor(color))
    paper.setLineWidth(size)
    paper.line(x, H-y, x2, H-y2)


def label(x, y, value, size=10.4, face='Sans', color=ink, align='left', limit=None, role='P', parent=None):
    width = pdfmetrics.stringWidth(value.rstrip(), face, size)
    x -= width*{'left': 0, 'center': .5, 'right': 1}[align]
    assert left-.1 <= x and x+width <= right+.1 and 22 < y < H-18, (value, x, width)
    assert limit is None or width <= limit, (value, width, limit)
    paper.setFont(face, size)
    paper.setFillColor(HexColor(color))
    with marked(role, parent):
        paper.drawString(x, H-y, value)
    return width


def para(y, value, last, x=left, width=right-left, size=10.7, lead=15., color=gray):
    lines = simpleSplit(value, 'Sans', size, width)
    assert y+(len(lines)-1)*lead <= last+.1, (value, y+(len(lines)-1)*lead, last)
    with marked('P'):
        for i, part in enumerate(lines):
            label(x, y, part+(' ' if i+1 < len(lines) else ''), size, color=color)
            y += lead


def link(x, y, value, url, size=9.2):
    with marked('Link') as tag:
        w = label(x, y, value, size, 'Bold', teal)
        line(x, y+2.2, x+w, y+2.2, teal, .55)
    key = len(parents)
    paper.linkURL(url, (x, H-y-4, x+w, H-y+11), relative=0, thickness=0,
                  Contents=String(value), StructParent=key)
    tag['K'].sequence.append(Dict(dict(Type=Name('OBJR'), Obj=paper._annotationrefs[-1])))
    parents[key] = doc.Reference(tag)


def frame(page, topic, title):
    global section
    section = element('Sect', document)
    key = 'page'+str(page)
    paper.bookmarkPage(key)
    paper.addOutlineEntry(title, key)
    label(left, 34, 'HDblast', 13.2, 'Bold', teal, role='Artifact')
    label(112, 34, ' /   '+topic, 9, 'Bold', gray, role='Artifact')
    label(right, 34, 'Ricardo Maldonado   ·   15 December 2026', 9.3, color=gray, align='right')
    line(left, 47, right, 47)
    label(left, 84, title, 23.5, 'Serif', role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Study website', SITE)
    link(149, 758, 'Full study on GitHub', STUDY+'README.md')
    link(293, 758, 'Zenodo 25231629', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, 'Bold', gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


def power(k):
    return '10⁻'+str(k).translate(str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹'))


frame(1, 'EXPANSION LIMITS', 'How soon could visible energy reach 99%?')
para(112, 'An oscillating field produces 160 heavy fermion species. Only three combinations decay directly at full coherence. If the products partly reveal the parent species, how soon can visible radiation hold 99% of the energy outside the hidden sector?',
     145, size=11.0, lead=15.8)

rect(left, 162, 524, 85, ice)
rect(left, 162, 3.4, 85, teal)
label(60, 185, 'All nine earlier lower limits hold at a resolution cap of one', 12.6, 'Bold', teal, role='H2')
para(207, f'At a fractional mass spread of 10⁻⁴ the scale factor must grow past {limits[4,"1"]:,}, up from the earlier bound of {earlier[4]:,}. At 10⁻⁸ it must grow past {limits[8,"1"]:,}, up from {earlier[8]:,}. These stronger inequalities leave the actual time of transfer undetermined.',
     236, 60, 492, 10.25, 14.3, ink)

label(left, 276, 'How to read the expansion limits', 13.2, 'Bold', role='H2')
para(297, 'Start with no gas or visible radiation. Production assumes no incoming particle–antiparticle coherence. Entries exclude the target from scale factor 1 through the value shown. Δ is the full mass spread relative to the reference mass. Earlier and B = 0 assume fully coherent decays.',
     328, size=10.25, lead=14.5)

# The emphasized column has a label and bold figures as well as shading.
rect(334, 340, 76, 215, ice)
columns = (0, 182, 255, 328, 401, 481, right-4)
table = element('Table', section)
row = element('TR', table)
label(left+5, 356, 'Spread Δ', 9.6, 'Bold', gray, role='TH', parent=row)
for j, name in enumerate(('Earlier',)+tuple('B = '+cap for cap in caps), 1):
    label(columns[j], 356, name, 9.6, 'Bold', teal if j == 4 else gray, 'right', 71, 'TH', row)
line(left, 364, right, 364, gray, .8)
for i, k in enumerate(earlier):
    row = element('TR', table)
    y = 379+i*21
    label(left+6, y, power(k), 10.6, 'Bold' if k in (4,8) else 'Sans', role='row_header', parent=row)
    values = [earlier[k]]+[limits[k, cap] for cap in caps]
    for j, num in enumerate(values, 1):
        label(columns[j], y, f'{num:,}', 10.2, 'Bold' if j == 4 else 'Sans',
              teal if j == 4 else ink, 'right', 70, 'TD', row)
    line(left, y+6.5, right, y+6.5)
label(left, 574, 'What sets the cap?', 12.4, 'Bold', role='H2')
para(593, 'At each momentum and epoch require 4G E|t| ≤ B. G sums lab decay rates in one group in units of the field mass m. E|t| is the mean absolute time offset in units of 1/m. For a uniform interval of duration T centered on zero this gives GT ≤ B.',
     623, size=10.15, lead=14.2)
label(left, 648, 'Why momentum matters', 12.4, 'Bold', role='H2')
para(667, 'Pauli exclusion lets only one fermion occupy each quantum state. To minimize the gas energy, fill the lowest momenta first. Those states have limited capacity, so some kinetic energy must remain. This raises the energy floor for the surviving gas.',
     697, size=10.15, lead=14.2)
link(left, 718, 'Expansion proof', STUDY+'expansion.md')
link(160, 718, 'All 45 limits', STUDY+'limits.csv')
link(254, 718, 'Earlier bounds', PREVIOUS+'README.md')
link(361, 718, 'Decay estimates', STUDY+'leakage.md')
link(479, 718, 'Pairing phases', STUDY+'pairs.md')
finish_page()


def hatch(x, y, w, h):
    """Hatching keeps the inverse contribution distinct in monochrome."""
    if w <= .01:
        return
    rect(x, y, w, h, rust)
    paper.saveState()
    path = paper.beginPath()
    path.rect(x, H-y-h, w, h)
    paper.clipPath(path, stroke=0)
    for i in range(-int(h)-1, int(w)+2, 4):
        line(x+i, y+h, x+i+h, y, '#FFF7EA', .85)
    paper.restoreState()


def percent(value):
    return f'{100*value:.3f}%' if value >= .00001 else '<0.001%'


frame(2, 'ONE MOMENTUM SHELL', 'How much of the population remains?')
para(112, 'This separate experiment follows one initially full set of states at a single comoving momentum. The scale factor grows from 1 to 100. We prescribe the expansion and bath temperature, so the calculation cannot predict the cosmic energy fraction on page 1.',
     145, size=11., lead=15.8)
label(left, 179, 'Occupancy at scale factor 100', 13.2, 'Bold', role='H2')
para(200, 'Use Δ = 10⁻³ and an isolated decay width of 10⁻⁴ times the parent mass. H is the expansion rate. The capped window uses the shorter of 0.01 / H and 0.1 / G. The vacuum column gives survival without inverse reactions.',
     230, size=10.3, lead=14.5)
names = ('Full coherence', 'Capped', 'HT = 0.01', 'HT = 0.1', 'Independent')
alt = ['Percent of states at scale factor 100. Each warm total is the sum of response and refill.']
for mode, name in zip(modes, names):
    data = shell['warm', mode]
    numbers = [percent(float(data[k])) for k in ('occupation', 'response', 'inverse')]
    vac = percent(float(shell['vacuum', mode]['occupation']))
    peak = (f"Peak G T about {float(data['peak_lower']):.1f}."
            if data['peak_lower'] else 'No averaging window.')
    alt.append(f'{name}. Warm {numbers[0]} including response {numbers[1]} and refill '
               f'{numbers[2]}. Vacuum {vac}. {peak}')

with marked('Figure', alt=' '.join(alt)):
    rect(left, 246, 19, 9, teal)
    label(70, 254, 'Response to filling the initial shell', 9.7, 'Bold', teal)
    hatch(301, 246, 19, 9)
    label(327, 254, 'Refill from inverse reactions', 9.7, 'Bold', rust)

    x0, length = 159, 163
    label(left, 281, 'Window', 9.4, 'Bold', gray)
    label(x0, 281, 'Warm bath', 9.4, 'Bold', gray)
    label(x0+length, 281, '100%', 8.9, 'Sans', gray, 'right')
    for x, name in [(399, 'Warm total'), (481, 'Vacuum'), (right, 'Peak GT')]:
        label(x, 281, name, 9.4, 'Bold', gray, 'right')
    line(left, 289, right, 289, gray)

    for i, (mode, name) in enumerate(zip(modes, names)):
        data = shell['warm', mode]
        y = 307+i*25
        initial, refill = (float(data[k]) for k in ('response', 'inverse'))
        total = float(data['occupation'])
        survival = float(shell['vacuum', mode]['occupation'])
        if data['peak_lower']:
            value = float(data['peak_lower'])
            high = float(data['peak_upper'])
            peak = ((f'{value:.1f}' if value else '0') if value <= 1 else
                    f'{floor(10*value)/10:.1f}–{ceil(10*high)/10:.1f}')
            if mode == 'capped':
                assert value <= .1
        else:
            peak = '—'
        label(left, y, name, 10., 'Bold' if i == 1 else 'Sans', ink, limit=111)
        rect(x0, y-9, length, 10.5, '#E5ECEF')
        rect(x0, y-9, length*initial, 10.5, teal)
        hatch(x0+length*initial, y-9, length*refill, 10.5)
        label(399, y, percent(total), 9.9, 'Bold', ink, 'right', 73)
        label(481, y, percent(survival), 9.9, 'Sans', ink, 'right', 78)
        label(right, y, peak, 9.9, 'Sans', rust if i in (2, 3) else ink, 'right', 76)
        line(left, y+7, right, y+7)
para(434, 'In the warm bath, subtracting the initially empty run from the full run gives the response. It measures dependence on the initial population. Peak GT refers to the warm history.',
     450, size=9.9, lead=14.)

rect(left, 466, 524, 87, ivory)
rect(left, 466, 3.4, 87, rust)
label(60, 488, 'Why the longer windows call for caution', 12.5, 'Bold', rust, role='H2')
para(509, 'With GT ≤ 0.1 the warm occupation stays within 0.0516 percentage points of the coherent result throughout this example. At GT above one, the group can decay appreciably during the averaging interval. The local rate approximation may then fail.',
     540, 60, 492, 10.2, 14.3, ink)

label(left, 583, 'What can a completed decay reveal?', 13.2, 'Bold', role='H2')
para(604, 'Even one instantaneous decay channel can emit two distinguishable waveforms over time. In an ideal example with equally likely parents, the best chance of identifying the parent after complete decay depends on what is measured.',
     636, size=10.15, lead=14.4)
for i, (key, value) in enumerate([('Time alone', .5), ('Frequency alone', .5+1/pi),
                                 ('Full coherent mode', 1.)]):
    x = left+174*i
    if i:
        line(x-5, 647, x-5, 675)
    label(x+79, 660, f'{value*100:.1f}%' if i == 1 else f'{value*100:.0f}%',
          15, 'Bold', teal, 'center')
    label(x+79, 675, key, 9.5, 'Sans', gray, 'center')
para(697, 'This AI-assisted model study gives no observational evidence for a higher-dimensional event.',
     698, size=9.65)
link(left, 718, 'Shell equations', STUDY+'shell.md')
link(173, 718, 'All 90 comparisons', STUDY+'shell.csv')
link(326, 718, 'Output states', STUDY+'unitarity.md')
link(452, 718, 'Matrix spectrum', STUDY+'spectrum.md')
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
