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
STUDY = GIT+'HDBLAST_KINETICS_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/kinetics/'
ARCHIVE = 'https://zenodo.org/records/25236515'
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
paper.setTitle('HDblast | Can scattering make a thermal plasma?')
paper.setAuthor('Ricardo Maldonado')
paper.setSubject('Particle counts, first collisions and the approach to a thermal spectrum')
paper.setKeywords('HDblast, cosmology, kinetic theory, scattering, thermalization')
paper.setCreator('HDblast research · Ricardo Maldonado')
paper.setDateFormatter(lambda *args: 'D:20261215120000Z')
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
    link(293, 758, 'Zenodo 25236515', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, 'Bold', gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')



frame(1, 'VISIBLE RADIATION', 'Can scattering make a thermal plasma?')
para(117, 'A small number of very energetic particles can carry the same energy as a much larger '
     'population of cooler particles. This distinction matters when a previously empty sector '
     'first fills with radiation.', 153, size=11.3, lead=16)
rect(left, 173, 524, 95, ice)
label(59, 200, 'The thermal target needs over 9.12 times as many particles.', 13.4, 'Bold', teal, role='H2')
para(223, 'In one expanding model the particles that have collided carry enough energy to pass '
     'an earlier cooling test. Even the most favorable distribution of that energy among those '
     'particles cannot reproduce the thermal spectrum.', 255, x=59, width=489)
label(left, 304, 'How many particles share the same energy?', 14.4, 'Serif', role='H2')
para(326, 'Normalize the equilibrium count to 100. The bars show numerical estimates after '
     'the scale factor grows by about 1%.', 345)
with marked('Figure', alt='For every 100 particles required at thermal equilibrium, the processed '
            'population has about 10.5 particles at equal energy.'):
    for top, name, amount, color in [(364, 'After first collisions', 10.52, rust),
                                     (401, 'Thermal target', 100, teal)]:
        label(left, top+14, name, 10.1, 'Bold')
        rect(185, top, 306, 19, '#F0F3F3')
        rect(185, top, 3.06*amount, 19, color)
        label(right, top+14, f'{amount:.1f}', 11.1, 'Bold', color, 'right')
para(447, 'Here “processed” counts both particles in each first collision. The target is a massless '
     'gas with 28 bosonic and 90 fermionic states at zero chemical potentials. Equal energy fixes '
     'its temperature and therefore its particle count.', 482)
line(left, 502, right, 502)
label(left, 533, 'A second test asks where the energy sits', 14.4, 'Serif', role='H2')
para(556, 'A low count forces more energy into high momenta. Even if the processed spectrum '
     'overlaps the target first at the most energetic momenta, over 76% of its energy must '
     'change momentum ranges to match the target. This measures a gap between spectra.', 604)
rect(left, 624, 524, 90, ivory)
label(59, 648, 'What this tells us about HDblast', 11.3, 'Bold', rust, role='H2')
para(669, 'Scattering alone leaves this example short of chemical equilibrium. The calculation '
     'tests a proposed step in reheating. It gives no observational evidence for a '
     'higher-dimensional cause of the Big Bang.', 704, x=59, width=490)
finish_page()

frame(2, 'THE TEST', 'How fast must the population grow?')
para(117, 'Start with an empty visible sector. Fast parents emit pairs of massless particles. '
     'Expansion redshifts their momenta. Lower-energy particles tend to collide sooner under '
     'the chosen scattering law. After each pair collides, set it aside.', 159, size=11, lead=16)
label(left, 190, 'A controlled change to the model', 14.4, 'Serif', role='H2')
para(213, 'Keep the same energy and collision histories. Allow the processed particles to multiply. '
     'Earlier arrivals have more time to produce new particles, so integrating the full arrival '
     'history matters. Measure net production per particle in units of the Hubble rate H.', 249)
rect(left, 270, 524, 113, ice)
for i, (rate, text) in enumerate([('At most 650 H', 'Too few particles, even with early arrivals.'),
                                  ('About 671 H', 'A constant rate matches the target count.'),
                                  ('Exactly 700 H', 'More particles than the target requires.')]):
    y = 295+i*34
    label(59, y, rate, 11.2, 'Bold', teal)
    label(194, y, text, 10.9)
    if i < 2:
        line(59, y+11, 552, y+11)
para(406, 'The outer bounds follow from inequalities. The middle value is a numerical estimate. '
     'No microscopic reaction rate is inferred. Matching the count still leaves the distribution '
     'of momenta and species to explain.', 446)
label(left, 473, 'How the result was checked', 14.4, 'Serif', role='H2')
para(496, 'Two methods follow the same expanding source. One tracks particles on a momentum '
     'grid. The other integrates over their birth times. They agree within four parts per million '
     'on the energy and count. A third calculation brackets the continuous solution using '
     'outward rounding.', 547)
para(570, 'The example prescribes the source and expansion for 0.01 e-fold and uses a cross '
     'section of 16π divided by the squared center-of-mass energy. This deliberately strong '
     'choice illustrates a possibility. The earlier quantum mixing calculation is separate.', 605)
line(left, 622, right, 622)
label(left, 648, 'The next physical test', 12, 'Bold', teal, role='H2')
para(671, 'Derive splitting and reverse reactions with screening, quantum statistics and finite '
     'formation times. Let the new particles change subsequent collisions and compare the '
     'evolving spectrum directly with the thermal target.', 707)
finish_page()

nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
