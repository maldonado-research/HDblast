"""Generate the two-page brief with ReportLab 4.4.9 and DejaVu fonts."""
import argparse
import csv
from contextlib import contextmanager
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
STUDY = GIT+'HDBLAST_FEEDBACK_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/feedback/'
ARCHIVE = 'https://zenodo.org/records/25238973'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('study', type=Path, nargs='?', default=HERE)
parser.add_argument('--fonts', type=Path, default=Path('/usr/share/fonts/truetype/dejavu'))
args = parser.parse_args()


def read(filename):
    with (args.study/filename).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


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
paper.setTitle('HDblast | Can a soft burst make a thermal plasma?')
paper.setAuthor('Ricardo Maldonado')
paper.setSubject('Stimulated emission, finite response and early spectral bounds')
paper.setKeywords('HDblast, cosmology, kinetic theory, scattering, thermalization')
paper.setCreator('HDblast research · Ricardo Maldonado')
paper.setDateFormatter(lambda *args: 'D:20261215130000Z')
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
    link(293, 758, 'Zenodo 25238973', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, 'Bold', gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')



frame(1, 'STIMULATED EMISSION', 'Can a soft burst make a thermal plasma?')
para(116, 'When a heavy particle decays, it can leave a low-energy boson behind. A second decay '
     'can then be more likely to put another boson in that same state. How quickly can that '
     'feedback start in an expanding universe?', 153, size=11.2, lead=16)
rect(left, 172, 524, 93, ice)
label(59, 197, 'Even with rapid feedback, the particle count falls short.', 13.2, 'Bold', teal, role='H2')
para(220, 'In one model the number of particles reaching their first collision rises about 98-fold. '
     'They still carry just 0.23% of the supplied energy. At that energy, the ideal thermal gas '
     'needs more than twice their number.', 253, x=59, width=490)
label(left, 300, 'What if the newly formed bosons respond more slowly?', 14.1, 'Serif', role='H2')
para(323, 'The curves compare the count reaching first collisions with the count from classical '
     'emission. Both use the same bare supply and parent occupation of 0.01.', 343)
data = read('feedback.csv')
with marked('Figure', alt='The vertical axis uses a logarithmic scale. After 0.001 e-folds, the '
            'immediate law gives about 98 times the classical count. The limited occupation '
            'test stays close to the classical count throughout.'):
    import math
    x = lambda t: 88 + 364 * t / .001
    y = lambda ratio: 502 - math.log10(ratio) * 65
    for n in [1, 3, 10, 30, 100]:
        line(88, y(n), 452, y(n))
        label(79, y(n)+3, str(n)+'×', 9.2, 'Sans', gray, 'right')
    for t in [.00001, .00025, .0005, .00075, .001]:
        label(x(t), 519, f'{t:.5f}', 8.7, 'Sans', gray, 'center')
    for key, col, title, val in [('bare_count', teal, 'Immediate', '98.12×'),
                                  ('limited_bare_count', rust, 'Limited', '1.0016×')]:
        pts = [(x(float(r['n'])), y(float(r[key]))) for r in data]
        for i, (a, b) in enumerate(zip(pts, pts[1:])):
            if key == 'bare_count' or i % 3 != 2:
                line(*a, *b, col, 2.2)
        ly = pts[-1][-1]
        label(465, ly-5, title, 10, 'Bold', col)
        label(465, ly+10, val, 10, 'Sans', col)
    label(270, 537, 'Expansion in e-folds (log of the scale factor)', 9, 'Sans', gray, 'center')
para(562, 'The immediate law uses the current boson occupation in the emission rate. The limited '
     'test reduces its influence when little time has passed. It changes the processed count '
     'by about 0.16% at the end. The plotted values are numerical estimates.', 599)
rect(left, 622, 524, 91, ivory)
label(59, 646, 'The response law remains an open question', 11.4, 'Bold', rust, role='H2')
para(668, 'The limited test can disturb the balance of forward and inverse reactions. A second '
     'test weights both directions alike. Neither test determines the actual rate. The burst '
     'depends on assumptions about the very softest particles.', 703, x=59, width=490)
finish_page()

frame(2, 'PARTICLE COUNTS', 'How many particles share the energy?')
para(116, 'Every first collision transfers two particles to a separate population. Let them '
     'redistribute their energy freely, without creating more particles. Compare with an ideal '
     'massless gas at the same energy, with 28 bosonic and 90 fermionic states and zero chemical '
     'potentials.', 167, size=11, lead=16)
label(left, 198, 'Two ways to set the energy supply', 14.5, 'Serif', role='H2')
para(221, 'Hold the bare emission rate fixed and stimulation can raise the energy injected. '
     'Alternatively, adjust the rate to keep the net energy supply fixed. Both choices leave '
     'a shortage through the first 0.001 e-fold of expansion.', 256)
table = element('Table', section)
for i, values in enumerate([('Supply held fixed', 'Required count / available', 'Energy to redistribute'),
                            ('Bare rate', 'over 2.26×', 'over 33.2%'),
                            ('Net energy', 'over 2.01×', 'over 27.8%')]):
    tr = element('TR', table)
    top = 273+34*i
    rect(left, top, 524, 33, ink if i == 0 else ice)
    for j, (a, v) in enumerate(zip((54, 368, 555), values)):
        label(a, top+21, v, 9.5 if i == 0 else 10.7, 'Bold' if i == 0 or j else 'Sans',
              '#FFFFFF' if i == 0 else teal if j else ink, 'left' if j == 0 else 'right',
              role='TH' if i == 0 else 'row_header' if j == 0 else 'TD', parent=tr)
para(397, 'These analytic lower bounds apply for parent occupations from 0.01 to 1, including '
     'the two curves on page one. Redistribution measures how much energy must change momentum '
     'ranges to match the thermal spectrum. The energy stays in the population.', 430)
label(left, 471, 'Why early collisions matter', 14.5, 'Serif', role='H2')
para(494, 'The model limits how fast particles can reach a first collision. Put as many collisions '
     'as possible at the earliest times to calculate a lower bound on the energy they carry. '
     'That bound grows as the particle count raised to the power 4/3. This is also how the '
     'thermal energy grows with count, so the ratio can be bounded throughout the interval.', 544)
para(569, 'Two calculations on different momentum grids agreed within 0.05% in 60 comparisons '
     'of the immediate model. Both start with a prescribed parent population and use a classical '
     'collision law. Agreement tests how we solved the equations.', 603)
rect(left, 622, 524, 91, ivory)
label(59, 646, 'What could change the result?', 11.4, 'Bold', rust, role='H2')
para(668, 'New particle production in the processed population could reduce the shortage. A '
     'microscopic treatment of finite emission times could change the burst. This study gives '
     'no observational evidence for a higher-dimensional origin of the Big Bang.', 703, x=59, width=490)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
