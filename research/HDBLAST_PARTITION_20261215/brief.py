"""Build the two-page energy partition brief from the published tables."""
from contextlib import contextmanager
from csv import DictReader
from math import cos, sin
from pathlib import Path
import sys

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
if len(sys.argv) > 2:
    raise SystemExit('Usage: python3 -I -B brief.py [directory with ledger.csv and beats.csv]')
DATA = Path(sys.argv[1]) if len(sys.argv) == 2 else HERE
STUDY = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_PARTITION_20261215'
SITE = 'https://maldonado-research.github.io/HDblast/partition/'
DOI = '10.5281/zenodo.25254481'
ARCHIVE = 'https://doi.org/'+DOI
CASES = ('A-off', 'A-on', 'B-off', 'B-on')
PACKETS = ('narrow', 'broad')
rows = {}
with (DATA/'ledger.csv').open(encoding='utf-8', newline='') as f:
    for d in DictReader(f):
        key = d.pop('setting'), d.pop('packet')
        assert key not in rows
        r = rows[key] = {k: float(v) for k, v in d.items()}
        r['N'] = r['N_free'] + r['N_loc']
        r['D'] = r['N']/8
        r['T'] = r['T_free'] + r['T_loc']
        r['H'] = r['h']/r['P']
        assert abs(r['R'] + r['F'] + r['P'] - 1) < 1e-9
        assert abs(r['T'] + r['h'] + r['V'] - r['D'] - 5) < 1e-9
        assert 5 < r['T'] and r['T_loc'] > 0 > r['V']
        assert 0 < r['N'] < 2 and 0 < r['P'] < .002
        assert 6.35 < r['H'] < 6.65
assert set(rows) == {(c, p) for c in CASES for p in (*PACKETS, 'stationary')}

beats = {case: [] for case in CASES}
with (DATA/'beats.csv').open(encoding='utf-8', newline='') as f:
    for d in DictReader(f):
        gap = float(d['gap'])
        amp = {a: complex(float(d[a+'_re']), float(d[a+'_im'])) for a in ('T', 'N', 'V')}
        assert .002 < gap < .04
        assert abs(amp['T'] + amp['V'] - amp['N']/8) < 1e-12
        beats[d['setting']].append((gap, amp))


def oscillation(case, observable, t):
    return sum(z[observable].real*cos(gap*t) + z[observable].imag*sin(gap*t)
               for gap, z in beats[case])


def bound(case, observable):
    return sum(abs(z[observable]) for gap, z in beats[case])


def fmt(n, places=3, sign=''):
    return f'{n:{sign}.{places}f}'.replace('-', '−')


title = 'Where does the chain get its energy?'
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
paper.setSubject('Energy balance for a source that can remain near a slab while a wave leaves on an internal chain')
paper.setDateFormatter(lambda *args: 'D:20261215210000Z')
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
def marked(role, alt=None, parent=None):
    global active
    if active:
        yield None
        return
    active = True
    if role == 'Artifact':
        node = None
        paper.addLiteral('/Artifact BMC')
    else:
        node = element(role, section if parent is None else parent, Pg=doc.thisPageRef())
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
    link(155, 758, 'Study and data', STUDY)
    link(258, 758, DOI, ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


def trace(points, color):
    paper.saveState()
    paper.setStrokeColor(HexColor(color))
    paper.setLineWidth(2.1)
    paper.setLineJoin(1)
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


def table(top, heads, values, positions, highlights, separators):
    """Make a semantic table, with scopes on row and column headers."""
    ht, stride = 36, 23
    rect(left, top, right-left, ht, '#EDF3F5')
    for x in separators:
        line(x, top, x, top+ht+stride*len(values), rule)
    parent = element('Table', section)
    for i, row in enumerate([heads, *values]):
        tr = element('TR', parent)
        assert len(row) == len(positions)
        previous = left
        for j, (x, val) in enumerate(zip(positions, row)):
            header = i == 0 or j == 0
            with marked('TH' if header else 'TD', parent=tr) as cell:
                if header:
                    cell['A'] = Dict(dict(O=Name('Table'), Scope=Name('Row' if i else 'Column')))
                lines = val.split('|')
                if i == 0:
                    baseline = top + (15 if len(lines) == 2 else 22)
                    color, size, face = gray, 10.0, B
                else:
                    baseline = top + ht + stride*i - 7.5
                    color = highlights.get(j, ink)
                    size, face = 10.9, B if j == 0 or j in highlights else S
                for k, txt in enumerate(lines):
                    w = label(x, baseline+13*k, txt+(' ' if k+1 < len(lines) else ''),
                              size, face, color, 'right' if j else 'left')
                    if j:
                        assert x-w >= previous+7, (val, x-w, previous)
                previous = x if j else x+w
        if i:
            y = top + ht + stride*i
            line(left, y, right, y)


# The incident energy conditional on the guided outcome can differ from 5.
# Recover its first moment by subtracting both free rays from the input.
a = rows['A-off', 'narrow']
prob = a['P']
enter = (5 - a['T_free'] + a['N_free']/8)/prob
parts = (enter, -a['V']/prob, a['N_loc']/(8*prob), -a['T_loc']/prob, a['H'])
assert abs(sum(parts[:4])-parts[4]) < 1e-6
assert [fmt(v) for v in parts] == ['5.000', '1.846', '0.135', '−0.468', '6.513']
assert fmt(100*prob, 4) == '0.1979' and fmt(a['h'], 5) == '0.01289'

frame(1, 'ENERGY PARTITION', title)
para(115, 'A source with mean kinetic energy 5 approaches a slab from the left. The internal chain starts '
     'in its ground state. The source can reflect, pass through or stay near the slab. In that last '
     'outcome a wave carries about 6.4 to 6.6 energy units down the chain on average.',
     150, size=11.7, lead=16.3)

rect(left, 167, right-left, 190, '#F0F6F6')
label(58, 192, 'When the source stays near the slab', 17.5, T, role='H2')
label(554, 191, 'A-off    /    NARROW PACKET', 9.1, B, teal, 'right')
with marked('Figure', alt='Conditional mean energy in A-off. The incoming 5.000 units plus 1.846 '
            'from the fall in interaction energy and 0.135 from donor conversion give 6.981 units. '
            'The localized source retains 0.468 as kinetic energy. The chain carries 6.513.'):
    titles = ('Incoming kinetic energy', 'Fall in interaction energy', 'Donor surplus',
              'Kinetic energy retained', 'Energy in the chain')
    colors = ('#355675', teal, teal, rust, ink)
    cumulative = 0
    for i, (name, v, color) in enumerate(zip(titles, parts, colors)):
        if i == 4:
            cumulative = 0
        y = 217+24*i
        x = 205 + 41*cumulative
        next_x = x+41*v
        label(58, y+4, name, 10.9, B if i == 4 else S)
        label(554, y+4, fmt(v, 3, '+' if 0 < i < 4 else ''), 11.5, B, color, 'right')
        rect(min(x, next_x), y-6, abs(next_x-x), 12, color)
        if i < 4:
            line(next_x, y+6, next_x, y+18, gray, .8)
        cumulative += v
    line(205, 211, 205, 319, gray, .6)
label(58, 343, 'The interaction energy is −1.846. The localized source still has positive kinetic energy of 0.468.',
      10.8, S, gray)

assert abs(6.125-5.02-2/8-.855) < 1e-12
para(377, 'This outcome has probability 0.1979%, so the chain carries 0.01289 units per incident packet. '
     'At either packet width the source supplies at most 5.02 and donors add at most 0.25. A wave needs at '
     'least 6.125. Suddenly removing the interaction would cost at least 0.855 on average in that outcome.',
     408, size=10.9, lead=15.2, color=ink)

label(left, 440, 'Energy per incident packet across all outcomes', 18, T, role='H2')
para(462, 'Each of two donors carries 2.125 units. Each can turn into a boson and a fermion carrying 2 units together. '
     'If N is the mean number of donors converted, the surplus is N/8. Free motion counts reflected '
     'and transmitted kinetic energy. Local motion is the kinetic energy of the bound source.',
     493, size=11, lead=15)
rect(left, 506, right-left, 30, ice)
label(306, 526, '5 + N/8   =   Free motion  +  Local motion  +  Chain energy  +  Interaction energy',
      11.9, B, teal, 'center')
heads = ['Setting', 'Donor|surplus', 'Free|motion', 'Local|motion', 'Chain|energy',
         'Interaction|energy', 'Net kinetic|gain']
values = []
for c in CASES:
    r = rows[c, 'narrow']
    values.append([c, *[fmt(r[k], 6) for k in ('D', 'T_free', 'T_loc', 'h', 'V')],
                   fmt(r['T']-5, 5, '+')])
table(541, heads, values, (54, 169, 245, 319, 393, 476, 557), {4: teal}, [486])
para(686, 'These narrow-packet means are rounded separately. In all four cases the source gains kinetic '
     'energy overall. The two conversion paths flip a spin about axes with relative cosine 3/4 in A and '
     '1/4 in B. Off and on indicate whether the two daughter fermions can scatter.',
     717, size=10.9, lead=15.1)
finish_page()
frame(2, 'PACKET WIDTH', 'Which energies keep oscillating?')
para(114, 'Take source mass 10 and slab length 9.7. Each packet has flat phase and uniform probability '
     'density in energy E. Only the wider packet crosses these two thresholds for guided waves.',
     131, size=11.5, lead=16.1)


def X(e):
    return 70 + 472*(e - 4.98)/.04


with marked('Figure', alt='The narrow interval from 4.999 to 5.001 is above the B-off opening '
            'at 4.9939403 and below the B-on opening at 5.013046. The wider interval from 4.98 to '
            '5.02 spans both openings.'):
    label(70, 157, 'Wider packet', 10.2, B, gray)
    rect(X(4.98), 167, 472, 14, '#BDD5DB')
    rect(X(4.999), 167, X(5.001)-X(4.999), 14, teal)
    label(306, 157, 'Narrow packet', 10.2, B, teal, 'center')
    line(X(5), 160, X(5), 167, teal, 1.1)
    for e in (4.98, 5.02):
        line(X(e), 166, X(e), 185, gray, .8)
        label(X(e), 198, fmt(e, 2), 10, B, gray, 'center')
    for e, name in ((4.9939403, 'B-off   4.9939403'), (5.013046, 'B-on   5.013046')):
        line(X(e), 164, X(e), 185, rust, 1.5)
        dot(X(e), 174, rust)
        label(X(e), 198, name, 10.2, B, rust, 'center')

para(224, 'For a localized mode of energy β, the chain carries E − β. The threshold is '
     'E = β + 6.125. The narrow packet spans 4.999 to 5.001, between the two openings.',
     241, size=11, lead=15)
for p in PACKETS:
    for family in ('A', 'B'):
        off, on = (rows[family+'-'+toggle, p] for toggle in ('off', 'on'))
        assert off['P'] > on['P'] and off['h'] > on['h'] and off['H'] < on['H']
label(left, 270, 'Scattering raises the mean chain energy per guided outcome', 17.5, T, role='H2')
heads = ['Setting', 'Narrow|P', 'Wider|P', 'Narrow|h', 'Wider|h', 'Narrow|h / P', 'Wider|h / P']
values = []
for c in CASES:
    values.append([c] + [fmt(rows[c, p][k]*scale, places)+unit
                         for k, scale, places, unit in (('P', 100, 5, '%'), ('h', 1, 6, ''), ('H', 1, 4, ''))
                         for p in PACKETS])
table(283, heads, values, (54, 184, 262, 341, 413, 488, 556), {5: teal, 6: teal}, [274, 426])
para(428, 'A guided wave leaves the source near the slab. Scattering reduces its probability P and '
     'the chain energy h per incident packet. The energy per guided outcome is h / P.',
     444, size=10.9, lead=14.5)
para(461, 'The model gives P = 0 with zero or one donor and P > 0 with two. Filling each slot independently '
     'with probability p multiplies the tabulated values of P and h by p².',
     476, size=10.9, lead=14.5, color=teal)

label(left, 500, 'Oscillations can persist in the wider packet', 17.5, T, role='H2')
para(520, 'P and h settle to constants. Only the wider packet lets modes of the same mirror symmetry '
     'overlap in chain energy. Their interference can sustain oscillations about late-time means in local '
     'kinetic energy, interaction energy and donor surplus. The oscillations cancel in the energy balance.',
     549, size=10.8, lead=14.2)

broad = rows['B-on', 'broad']
limit = bound('B-on', 'T')*1e6
assert fmt(limit) == '0.800' and fmt(broad['T_loc']*1e6, 1) == '185.6'
assert len(beats['B-on']) == 6
with marked('Figure', alt='B-on, wider packet. The outgoing local kinetic term oscillates about 185.6 '
            'millionths of an energy unit per incident packet. The sum of the six beat amplitudes is '
            'about 0.800 millionths. Peaks vary in height over model times 1,000 through 2,600.'):
    label(left, 567, 'B-on, wider   /   Local kinetic energy minus mean, in millionths', 9.9, B, gray)

    def time_x(t):
        return 76 + (t - 1000)*244/1600

    def value_y(v):
        return 612 - 39*v

    for delta in (-limit, 0, limit):
        y = value_y(delta)
        line(76, y, 320, y, gray if delta == 0 else '#A36540', .65)
        label(70, y+3, fmt(delta, 1, '+') if delta else '0', 9.6, S, gray, 'right')
    points = []
    for t in range(1000, 2601, 2):
        v = oscillation('B-on', 'T', t)*1e6
        assert abs(v) <= limit
        points.append((time_x(t), value_y(v)))
    trace(points, teal)
    for t in range(1000, 2601, 400):
        label(time_x(t), 657, str(t), 9.5, S, gray, 'center')
    label(198, 672, 'Model time', 9.6, B, gray, 'center')

para(581, 'The mean is 185.6 millionths of a unit per incident packet. Adding the six beat amplitudes '
     'gives an envelope of about ±0.800 millionths. The curve shows the outgoing waves alone. '
     'How long transients last is unknown.',
     671, 347, 221, 10.5, 14.3)
rect(left, 684, right-left, 40, ivory)
para(700, 'These one-cell numerical results have no certified error bars. The model does not establish '
     'thermalization, cosmic expansion or a higher-dimensional origin of the universe.',
     716, 58, 496, 10.5, 14.2, ink)
finish_page()

nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
