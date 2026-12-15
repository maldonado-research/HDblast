"""Build a two-page, tagged HDblast brief from the study data."""
from contextlib import contextmanager
import json
import sys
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
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_BAND_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/band/'
ARCHIVE = 'https://doi.org/10.5281/zenodo.17088132'
source = (Path(sys.argv[1]) if len(sys.argv) == 2
          else HERE.parent.parent/'site/band/index.html')
if len(sys.argv) > 2:
    raise SystemExit('Usage: python3 -I -B brief.py [index.html or data.json]')
raw = source.read_text(encoding='utf-8')
if source.suffix.lower() != '.json':
    opening = '<script type="application/json" id="curves">'
    assert raw.count(opening) == 1
    raw, end, _rest = raw.split(opening, 1)[1].partition('</script>')
    assert end
data = json.loads(raw)
del raw

# Values in the site are fractions of the initial donor energy 4 + 2 delta.
# Each row has daughter energy, donor loss, environment gain, work supplied.
# Show controller recovery as minus work. Add no timing interpolation.
index = 585
assert index/50 == 11.7
for omega in ('3', '8'):
    for case in ('A', 'B'):
        for mode in ('off', 'on'):
            series = data[omega]['1.5'][case][mode]
            assert len(series) == 651 and max(map(abs, series[0])) < 1e-9
            for e, loss, gain, work in series:
                assert 0 <= e <= 4/7 and 0 <= loss <= 1 and gain >= -1e-10
                assert abs(loss-1.75*e) < 3e-10
                assert abs(e+gain-loss-work) < 3e-10


def budget(omega, case, mode, i=index):
    e, loss, gain, work = data[str(omega)]['1.5'][case][mode][i]
    return (100*(1-loss), 100*e, 100*gain, -100*work)


def change(omega, case, i=index):
    off = budget(omega, case, 'off', i)
    on = budget(omega, case, 'on', i)
    return tuple(b-a for a, b in zip(off, on))


def signed(v):
    return f'{v:+.2f}'.replace('-', '−')


# Tie all numerical statements to the source, including figure descriptions.
contrasts = [signed(change(omega, case)[1]) for case in 'AB' for omega in (3, 8)]
assert contrasts == ['+3.93', '−5.62', '+9.56', '+6.68']
assert [signed(a) for a in change(8, 'B')] == ['−11.69', '+6.68', '+0.09', '+4.92']
assert [signed(change(8, 'A', i)[1]) for i in (525, 625)] == ['+6.33', '+11.79']
for mode, expected in [('off', ['79.80', '11.54', '1.08', '7.58']),
                       ('on', ['68.11', '18.22', '1.17', '12.50'])]:
    assert [f'{x:.2f}' for x in budget(8, 'B', mode)] == expected
    for case in 'AB':
        assert budget(8, case, mode)[3] > 0 > budget(3, case, mode)[3]

title = 'When does scattering leave more energy?'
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
paper.setSubject('Reversible reactions with a spin coupled to a quantum environment')
paper.setDateFormatter(lambda *args: 'D:20261215195300Z')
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
    label(left, 88, heading, 25.2, T, role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Interactive study', SITE)
    link(155, 758, 'Full study on GitHub', STUDY+'README.md')
    link(284, 758, 'HDblast on Zenodo', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


def trace(points, color, dashed=False):
    paper.saveState()
    paper.setStrokeColor(HexColor(color))
    paper.setLineWidth(2.1)
    paper.setLineJoin(1)
    if dashed:
        paper.setDash([5, 3], 0)
    path = paper.beginPath()
    path.moveTo(points[0][0], H-points[0][1])
    for x, y in points[1:]:
        path.lineTo(x, H-y)
    paper.drawPath(path)
    paper.restoreState()


def dot(x, y, color):
    paper.setStrokeColor(HexColor('#FFFFFF'))
    paper.setFillColor(HexColor(color))
    paper.setLineWidth(.8)
    paper.circle(x, H-y, 3.5, stroke=1, fill=1)


frame(1, 'QUANTUM ENVIRONMENT', title)
para(116, 'A pulse lets two donors each convert into a boson and a fermion. Once both pairs exist, '
     'the two fermions can scatter into other species. All these steps can reverse. When the '
     'pulse ends, does scattering leave more energy in the new particles?',
     150, size=11.7, lead=16.2)

rect(left, 167, 524, 69, ice)
label(58, 189, 'The environment can reverse the effect', 13.7, B, teal, role='H2')
para(208, 'With spin setting A, scattering raises the share of energy in new particles for a lower '
     'band of environmental energies and cuts it for a higher band. With setting B, it raises both shares.',
     223, 58, 494, 10.8, 14.8, ink)

label(left, 269, 'Energy in new particles at a pulse length of 11.7', 17.4, T, role='H2')
para(291, 'The two donors start with 7 energy units in total. Percentages give the mean share in new particles. '
     'Each change is the share with scattering on minus the share with scattering off, before rounding.',
     307, size=10.9, lead=15)

energy_alt = ['Mean energy shares at pulse length 11.7, scattering off and on.']
for case in 'AB':
    for omega in (3, 8):
        name = 'lower' if omega == 3 else 'higher'
        first, second = (budget(omega, case, m)[1] for m in ('off', 'on'))
        shift = second-first
        direction = 'gain' if shift > 0 else 'loss'
        energy_alt.append(f'{case}, {name} band, {first:.2f} to {second:.2f} percent, '
                          f'a {direction} of {abs(shift):.2f} percentage points.')
with marked('Figure', alt=' '.join(energy_alt)):
    rect(left, 320, 524, 24, '#EFF4F4')
    for x, name, align in [(56, 'Spin', 'left'), (109, 'Band', 'left'), (221, 'Off', 'right'),
                           (285, 'On', 'right'), (429, 'Change in percentage points', 'center')]:
        label(x, 336, name, 10.1, B, gray, align)
    zero = 405
    for i, (case, omega) in enumerate([('A', 3), ('A', 8), ('B', 3), ('B', 8)]):
        y = 364+29*i
        delta = change(omega, case)[1]
        color = teal if delta > 0 else rust
        label(56, y, case, 11.2, B)
        label(109, y, 'Lower' if omega == 3 else 'Higher', 10.8)
        for x, mode in ((221, 'off'), (285, 'on')):
            label(x, y, f'{budget(omega, case, mode)[1]:.2f}%', 11, S, ink, 'right')
        endpoint = zero+11.9*delta
        rect(min(zero, endpoint), y-10, abs(endpoint-zero), 12, color)
        label(endpoint+(6 if delta > 0 else -6), y, signed(delta), 10.7, B, color,
              'left' if delta > 0 else 'right')
        line(left, y+9, right, y+9)
    line(zero, 344, zero, 460, gray, .8)

para(481, 'The conversions flip a shared spin about two axes. Only the angle between the axes changes from '
     'A to B. This changes how the two possible orders of conversion interfere, even though each conversion '
     'has the same strength. The spin stays coupled to its environment throughout.',
     512, size=10.9, lead=15.2)

label(left, 545, 'The pulse length matters', 17.4, T, role='H2')
with marked('Figure', alt='Sampled changes for setting A at pulse lengths 10.5 to 12.5. The lower band '
            'gives a gain at each sampled time. In the higher band, a gain of 6.33 points becomes a loss '
            'of 5.62 at 11.7 and a gain of 11.79 at 12.5.'):
    label(left, 566, 'A   /   Change in points', 9.8, B, gray)
    x0, x1, top, bottom = 75, 342, 581, 681

    def X(i):
        return x0+(x1-x0)*(i-525)/100

    def Y(y):
        return top+(bottom-top)*(12-y)/20

    for v in (-8, -4, 0, 4, 8, 12):
        line(x0, Y(v), x1, Y(v), gray if v == 0 else rule, .7 if v == 0 else .55)
        label(x0-7, Y(v)+3.2, (f'{v:+d}' if v else '0').replace('-', '−'), 9.2, S, gray, 'right')
    for step in (525, 550, 575, 600, 625):
        line(X(step), bottom, X(step), bottom+3, gray)
        label(X(step), bottom+15, f'{step/50:g}', 9.5, S, gray, 'center')
    label(X(index), top-8, '11.7', 9.5, B, gray, 'center')
    label((x0+x1)/2, bottom+33, 'Pulse length in model time units', 9.7, B, gray, 'center')
    line(X(index), top, X(index), bottom, gray, .75)
    for omega, name, y, color in ((3, 'Lower band', 566, '#305283'), (8, 'Higher band', 586, '#975300')):
        series = [change(omega, 'A', i)[1] for i in range(525, 626)]
        assert all(-8 < v < 12 for v in series)
        if omega == 3:
            assert min(series) > 0
        trace([(X(i), Y(v)) for i, v in enumerate(series, 525)], color, omega == 8)
        dot(X(index), Y(change(omega, 'A')[1]), color)
        trace([(371, y-3), (404, y-3)], color, omega == 8)
        label(412, y, name, 10.4, B, color)

para(610, 'In the higher band, scattering adds 6.33 points at 10.5 and 11.79 points at 12.5. At 11.7 '
     'it takes away 5.62 points.', 660, 371, 197, 10.7, 14.8)
para(675, 'The lines join separate pulses at 0.02 intervals. We chose these examples after a parameter scan.',
     712, 371, 197, 10.2, 14)
finish_page()

frame(2, 'ENERGY BALANCE', 'Who supplies the extra energy?')
para(116, 'In the higher band with setting B, scattering leaves more energy in the new particles '
     'after a square pulse of length 11.7. Does the controller that switches the reactions on and '
     'off pay for that increase? Here it receives energy in both runs.',
     150, size=11.7, lead=16.2)

label(left, 184, 'Where the initial 7 energy units go', 17.4, T, role='H2')
para(205, 'Each bar divides the initial donor energy into four shares. The controller’s share is the net '
     'energy it receives from switching, so a positive share here corresponds to negative work on the cell.',
     221, size=10.9, lead=15)
with marked('Figure', alt='With scattering off and on respectively, donors retain 79.80 and 68.11 '
            'percent. New particles carry 11.54 and 18.22 percent. The environment gains 1.08 and '
            '1.17 percent. The controller receives 7.58 and 12.50 percent of the initial donor energy.'):
    colors = ('#B8CDD6', teal, '#D89435', '#354E77')
    rows = ('Left in donors', 'New particles', 'Environment gain', 'Controller receives')
    for y, mode in ((237, 'off'), (266, 'on')):
        label(left, y+14, 'Scattering '+mode, 10.8, B)
        x = 137
        for v, shade in zip(budget(8, 'B', mode), colors):
            assert v > 0
            length = (right-137)*v/100
            rect(x, y, length, 19, shade)
            x += length
        assert abs(x-right) < 1e-6
    rect(left, 301, 524, 23, '#EFF4F4')
    for x, name in ((56, 'Destination'), (291, 'Off'), (385, 'On'), (554, 'Change in points')):
        label(x, 317, name, 10.1, B, gray, 'left' if x == 56 else 'right')
    for i, row in enumerate(rows):
        y = 342+i*23
        rect(56, y-8.5, 9, 9, colors[i])
        label(74, y, row, 10.8, B if i == 1 else S)
        for x, mode in ((291, 'off'), (385, 'on')):
            label(x, y, f'{budget(8, "B", mode)[i]:.2f}%', 10.9, S, ink, 'right')
        label(554, y, signed(change(8, 'B')[i]), 10.9, B, ink, 'right')
        line(left, y+7, right, y+7)
label(left, 434, 'Each number is rounded separately. Changes are in percentage points of the initial donor energy.',
      9.7, S, gray)

rect(left, 451, 524, 67, ice)
label(58, 473, 'The donors release an extra 11.69 percentage points', 13.7, B, teal, role='H2')
para(491, 'Of those points, the new particles receive 6.68, the environment takes 0.09 and the controller '
     'receives 4.92. With the lower band, the controller supplies energy in both runs instead.',
     507, 58, 494, 10.8, 14.8, ink)

label(left, 550, 'How to reproduce this comparison', 17.3, T, role='H2')
para(572, 'Start with two donors of energy 3.5 and empty modes for the new particles, each of energy 1. '
     'Use unit strength for each conversion and for scattering when enabled. Set the cosine of the angle '
     'between the two spin axes to 3/4 in A and 1/4 in B.',
     603, size=10.9, lead=15.1)
para(623, 'The spin and its environment start in an equal mixture of their two joint ground states and '
     'evolve without resets. Shifting the continuous energy band from 1–5 to 6–10 also changes those '
     'ground states. The plotted calculations approximate the infinite chain with 96 sites.',
     654, size=10.9, lead=15.1)

rect(left, 675, 524, 46, ivory)
para(693, 'This model of one cell omits preparation costs and cosmic expansion. The calculation cannot '
     'establish thermalization, plasma formation or a higher-dimensional origin of the Big Bang.',
     710, 58, 494, 10.6, 14.4, ink)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
