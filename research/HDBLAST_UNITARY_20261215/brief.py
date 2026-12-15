"""Generate brief.pdf with ReportLab 4.4.9."""
import csv
import sys
from contextlib import contextmanager
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfdoc import (PDFArray as Array, PDFDictionary as Dict,
                                      PDFName as Name, PDFString as String)
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_UNITARY_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/unitary/'
ARCHIVE = 'https://zenodo.org/records/25241420'
study = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
with (study/'release.csv').open(encoding='utf-8', newline='') as f:
    rows = [r for r in csv.DictReader(f) if r['cutoff'] == '2' and r['strength'] == '0.015']
assert [r['mode'] for r in rows] == ['constant', 'pulse']
title = 'Where does the extra pair energy come from?'
S, B, T = 'Helvetica', 'Helvetica-Bold', 'Times-Roman'
W, H = 612, 792
left, right = 44, W-44
ink, teal, rust = '#112D3D', '#006359', '#964019'
gray, rule = '#3D5461', '#C6D5D7'
ice, ivory = '#E7F4EF', '#FBF1E7'
paper = canvas.Canvas(str(HERE/'brief.pdf'), pagesize=(W, H), lang='en-US',
                      pageCompression=1, invariant=1, pdfVersion=(1, 7), initialFontName=S)
paper.setTitle('HDblast | '+title)
paper.setAuthor('Ricardo Maldonado')
paper.setDateFormatter(lambda *args: 'D:20261215140000Z')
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
    label(left, 88, heading, 27.5, T, role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Interactive study', SITE)
    link(155, 758, 'Full study on GitHub', STUDY+'README.md')
    link(284, 758, 'Zenodo 25241420', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')



frame(1, 'QUANTUM DECAY', title)
para(117, 'A single particle starts with energy 0.5. In the pulse calculation, the two daughter particles carry '
     'about 0.53018 together on average. The difference comes from the external control that turns '
     'their interaction on and off.', 154, size=11.8, lead=16.5)
rect(left, 173, 524, 76, ice)
label(59, 201, 'Change in free energy  +  interaction energy  =  external work', 15, B, teal, role='H2')
para(224, 'Here “free” means the sum of particle energies without the interaction term. All values '
     'use the same dimensionless units. The initial state has one bare parent and no pairs.', 241,
     59, 492, 10.5, 14)
label(left, 283, 'Two ways to run the same system', 18, T, role='H2')
para(306, 'Both calculations use cutoff 2, strength 0.015 and duration about 98.064. '
     'The pair can convert back to the parent. Each bar gives the mean energy term divided by '
     'the final pair probability P.', 342)
with marked('Figure', alt='Constant coupling, P 1.1264 percent, shift 0.043079 per pair '
            'canceled by the interaction. Pulse, P 0.4247 percent, shift 0.030178 per pair '
            'equal to the external work per pair.'):
    for x, kind, row in zip((44, 321), ('Constant coupling', 'Squared-sine pulse'), rows):
        label(x, 365, kind, 12.8, B)
        label(x+247, 365, f"P = {float(row['probability']):.4%}", 10.1, S, gray, 'right')
        for j, (key, name, col) in enumerate([('free', 'Free shift', teal),
                                             ('interaction', 'Interaction', rust),
                                             ('work', 'External work', ink)]):
            v = float(row[key])
            y = 391+37*j
            label(x, y, name, 10.3, S, gray)
            label(x+247, y, f'{v:+.6f}' if v else '0', 10.7, B, col, 'right')
            rect(x, y+6, 247, 9, '#E6EDEC')
            width = v*2470
            if width:
                rect(x+123.5+min(width, 0), y+6, abs(width), 9, col)
            line(x+123.5, y+4, x+123.5, y+17, ink, 1)
        for offset, val, align in [(0, '-0.05', 'left'), (123.5, '0', 'center'), (247, '+0.05', 'right')]:
            label(x+offset, 496, val, 9, S, gray, align)
line(left, 511, right, 511)
para(534, 'With constant coupling, the interaction energy cancels the free shift. The pair component '
     'is still coupled to the parent at readout. Releasing the pair may require extra '
     'work.', 566)
para(581, 'The pulse ends at zero coupling. The free shift now equals the work done over the entire '
     'pulse. Multiplying the per-pair work by P gives about 0.000128 per starting parent.', 614)
rect(left, 629, 524, 85, ivory)
label(59, 654, 'A continuum bound for the pulse', 13.1, B, rust, role='H2')
para(675, 'For every positive strength up to 0.015 at cutoff 2, mean work per conversion exceeds '
     '0.0300, or 6% of the parent energy. Interval arithmetic gives this bound without using the plotted values.', 707, 59, 492, 10.6)
finish_page()

frame(2, 'RELEASE AND YIELD', 'What if the switch does no net work?')
para(117, 'Start with one parent and an empty pair sector. Turn the coupling off at readout. '
     'With no other energy source and no positive net work, the mean energy of released pairs '
     'cannot exceed 0.5.', 154, size=11.8, lead=16.5)
label(left, 186, 'A short source with a continuous range of pair energies', 17.2, T, role='H2')
para(211, 'The minimum pair energy is about 0.49990. Only a narrow interval below 0.5 can offset pairs '
     'above it. A pulse of duration at most 98.064 has limited ability to concentrate its output '
     'in that small energy interval.', 246)
para(270, 'Assume separable coupling. Every pair energy has the same time profile, with a fixed '
     'weight for each energy. The bound assumes the model’s specified spectrum in an interval of width 0.02 '
     'above threshold.', 306)
rect(left, 321, 524, 94, ice)
with marked('Formula', alt='The pair probability divided by exposure is less than four times '
            'ten to the power minus forty-three.'):
    width = label(59, 352, 'Yield = pair probability / exposure  <  4 × 10', 16.2, B, teal)
    label(60+width, 344, '-43', 10.4, B, teal)
para(376, 'Exposure is the time integral of the squared coupling strength. This bound assumes positive '
     'exposure. The pulse on page one supplies positive work. The '
     'constant coupling stays on.', 408, 59, 492, 10.6)
label(left, 451, 'A different model adds a finite energy store', 18, T, role='H2')
para(476, 'Narrow the cutoff to 0.04. Add a two-level store that starts excited and drops to its '
     'lower level when the parent converts. An external control still times the squared-sine pulse. '
     'At strength 0.015, tuning the level spacing gives zero mean switch work.', 511)
line(left, 527, right, 527)
for x, key, number in [(44, 'Store energy per conversion', '0.01392154'),
                       (250, 'Pair probability', '0.00234710'),
                       (438, 'Normalized yield', '0.284')]:
    label(x, 548, key, 10.5, B, gray)
    label(x, 575, number, 20, B, ink)
line(left, 590, right, 590)
para(611, 'These are numerical estimates. The store supplies about 2.78% of the parent energy per '
     'conversion. A separate bound puts the yield above 0.21. Switch work fluctuates even when '
     'its mean is zero.', 646)
rect(left, 662, 524, 52, ivory)
para(683, 'These one-parent models give no plasma heating rate and no observational evidence for '
     'a higher-dimensional origin of the Big Bang.', 702, 59, 492, 10.7, color=rust)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
