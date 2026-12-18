"""Build the three-page mobile-pair brief from the published tables."""
from contextlib import contextmanager
from csv import DictReader
from math import isclose, isfinite, log10, sqrt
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
    raise SystemExit('Usage: python3 -I -B brief.py [directory with the eight packet CSV files]')
DATA = Path(sys.argv[1]) if len(sys.argv) == 2 else HERE
STUDY = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_PAIRS_20261218'
SITE = 'https://maldonado-research.github.io/HDblast/pairs/'
DOI = '10.5281/zenodo.25394712'


def by_gap(filename):
    rows = {}
    with (DATA/filename).open(encoding='utf-8', newline='') as f:
        for row in DictReader(f):
            gap = float(row.pop('gap'))
            assert gap not in rows
            rows[gap] = {k: float(v) for k, v in row.items()}
    return rows


gaps = (0, .25, 1, 5)
outcomes = ('0', 'A', 'B', 'AB')
directions = 'RT'


def packet(filename):
    data = by_gap(filename)
    assert set(data) == set(gaps)
    for row in data.values():
        assert set(row) == {d + x for d in directions for x in outcomes}
        assert all(isfinite(v) and 0 <= v <= 1 for v in row.values())
        assert isclose(sum(row.values()), 1, rel_tol=1e-9)
    return data


def measures(row, selection=directions):
    """Use a common direction sample for both marginals and the joint event."""
    neither, a, b, both = (sum(row[d + x] for d in selection) for x in outcomes)
    size = neither + a + b + both
    product = (a + both) * (b + both) / size ** 2
    joint = both / size
    return dict(size=size, any=(a + b + both) / size,
                joint=joint, product=product, ratio=joint / product)


def energies(filename, probabilities):
    data = by_gap(filename)
    assert set(data) == set(gaps)
    for d, row in data.items():
        assert set(row) == {'kinetic_A', 'kinetic_B', 'released', 'source_gain'}
        assert all(isfinite(v) for v in row.values())
        assert min(row['kinetic_A'], row['kinetic_B']) > 0 > row['source_gain']
        expected_pairs = probabilities[d]['any'] + probabilities[d]['joint']
        assert abs(.125 * expected_pairs - row['released']) < 1e-11
        assert abs(row['released'] - row['source_gain'] -
                   row['kinetic_A'] - row['kinetic_B']) < 1e-11
    return data


def per_million(probability):
    return f'{1e6 * probability:,.0f}'


def gap_label(d):
    return 'Contact' if d == 0 else f'{d:g}'


names = ('both', 'cubic_width', 'line_wide', 'cubic_bond')
tables = [packet(name + '_packet2.csv') for name in names]
cases = [{d: measures(rows[d]) for d in gaps} for rows in tables]
linear = cases[0]
reflected, transmitted = [measures(tables[0][0], s) for s in directions]
energy = [energies(name + '_packet_energy2.csv', data) for name, data in zip(names, cases)]
headers = ['Gap', '1D narrow', '3D narrow', '1D wide', '3D wide']
title = 'Can one source set two pairs in motion?'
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
blue, ice, white = '#385577', '#F0F6F6', '#FFFFFF'
paper = canvas.Canvas(str(HERE/'brief.pdf'), pagesize=(W, H), lang='en-US',
                      pageCompression=1, invariant=1, pdfVersion=(1, 7), initialFontName=S)
paper.setTitle('HDblast | '+title)
paper.setAuthor('Ricardo Maldonado')
paper.setCreator('HDblast research brief')
paper.setSubject('Scattering from two prepared donors with relative motion on a half-line or a cubic lattice')
paper.setDateFormatter(lambda *args: 'D:20261218120000Z')
paper.setViewerPreference('DisplayDocTitle', 'true')

# Tag text, figures and links in reading order.
doc = paper._doc
root = Dict(dict(Type=Name('StructTreeRoot'), K=Array([])))
doc.Catalog.StructTreeRoot = root
doc.Catalog.MarkInfo = Dict(dict(Marked='true'))
parents = {i: Array([]) for i in range(3)}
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
    label(right, 34, 'Ricardo Maldonado   ·   18 December 2026', 9.3, color=gray, align='right')
    line(left, 47, right, 47)
    label(left, 88, heading, 28, T, role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Interactive study', SITE)
    link(155, 758, 'Study and data', STUDY)
    link(258, 758, DOI, 'https://doi.org/'+DOI)
    label(right, 758, f'RESEARCH BRIEF     {page} / 3', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


def symbol(x, y, shade, square=False, radius=3.65):
    paper.setStrokeColor(HexColor('#FFFFFF'))
    paper.setFillColor(HexColor(shade))
    paper.setLineWidth(.65)
    if square:
        paper.rect(x-.87*radius, H-y-.87*radius, 1.74*radius, 1.74*radius, stroke=1, fill=1)
    else:
        paper.circle(x, H-y, radius, stroke=1, fill=1)


def arrow(x, y, length, shade):
    line(x, y, x+length, y, shade, 1.4)
    line(x+length-6, y-3, x+length, y, shade, 1.4)
    line(x+length-6, y+3, x+length, y, shade, 1.4)


def table(top, height, stride, heads, rows, xpos, colors, plot=None):
    """Numeric cells carry all the chart values for tagged reading order."""
    rect(left, top, right-left, height, '#EDF3F5')
    parent = element('Table', section)
    for i, row in enumerate([heads, *rows]):
        tr = element('TR', parent)
        assert len(row) == len(xpos)
        y = top+height/2 if not i else top+height+(i-.5)*stride
        previous = left
        for j, (x, text) in enumerate(zip(xpos, row)):
            header = not i or not j
            with marked('TH' if header else 'TD', parent=tr) as cell:
                if header:
                    cell['A'] = Dict(dict(O=Name('Table'), Scope=Name('Row' if i else 'Column')))
                face = B if header or j in colors else S
                size = 10 if not i else 10.8
                color = colors.get(j, ink if i else gray)
                w = label(x, y+3.6, text, size, face, color, 'right' if j else 'left')
                if j:
                    assert x-w >= previous+8, (text, x-w, previous)
                previous = x if j else x+w
        with marked('Artifact'):
            if i:
                line(left, y+stride/2, right, y+stride/2)
            if plot:
                plot(i, y)


assert all(round(100 * row['any'], 1) == 6.1 for row in linear.values())
assert all(linear[d]['ratio'] > 1 for d in gaps)
assert reflected['ratio'] < 1 < transmitted['ratio']
frame(1, 'TWO MOBILE PAIRS', title)
para(115, 'Yes. In a one-dimensional model, at least one pair separates in about 6.1% of cases. '
     'When the two regions touch, the calculation gives about '
     + per_million(linear[0]['joint']) + ' outcomes with both pairs separating per million incoming particles.',
     149, size=11.7, lead=16.3, color=ink)

rect(left, 165, right-left, 127, ice)
with marked('Figure', alt='The incoming source travels from the left toward region A, then B. '
            'The distance between their nearest edges is the gap. Each region has its own '
            'pair separation coordinate and a separate internal chain of environment states.'):
    label(62, 186, 'Incoming source', 10, B, gray)
    arrow(149, 182, 150, ink)
    for x, name in ((107, 'A'), (254, 'B')):
        rect(x-45, 196, 90, 26, ink)
        label(x, 213, 'Region '+name, 11, B, white, 'center')
        for dx, item, shade in ((-24, 'Pair ', teal), (24, 'Chain ', rust)):
            line(x+dx, 222, x+dx, 260, shade, 1.15)
            for y in (230, 240, 250):
                symbol(x+dx, y, shade, dx > 0, 3.45)
            label(x+dx, 276, item+name, 9.6, B, shade, 'center')
    for x in (157, 204):
        line(x, 210, x, 218, gray, .8)
    line(157, 214, 204, 214, gray, .8)
    label(180.5, 207, 'Gap', 9.6, B, gray, 'center')
line(317, 179, 317, 278)
label(333, 188, 'Two regions share a source', 16.4, T, role='H2')
para(209, 'Each region holds a prepared donor that can turn into two particles. The source can return and undo '
     'a conversion. Each pair has its own separation coordinate. A separate chain of states represents '
     'the local environment.', 281, 333, 218, 10.6, 14)

para(313, 'At hopping strength J = 0.08, neither chain can carry a wave arbitrarily far. The two particles '
     'in each pair can still move apart. A scattering argument gives a positive probability for both '
     'pairs to separate in the same outcome. We estimate its size numerically.', 345, size=11, lead=15.4)

label(left, 377, 'Two-pair outcomes per million incoming particles', 18.6, T, role='H2')


def benchmark(i, y):
    def x_at(v):
        return 123 + (v-900) * .32

    for tick in (900, 1100, 1300, 1500):
        x = x_at(tick)
        if i:
            line(x, y-12, x, y+12, rule, .55)
        else:
            label(x, y+3.6, f'{tick:,}', 9.2, S, gray, 'center')
    if i:
        row = linear[gaps[i-1]]
        a = x_at(1e6 * row['joint'])
        b = x_at(1e6 * row['product'])
        assert 123 < b < a < 315
        line(b, y, a, y, '#839DA3', 1.3)
        symbol(a, y, teal, radius=4)
        symbol(b, y, rust, square=True, radius=4)
    else:
        symbol(351, y, teal)
        symbol(420, y, rust, square=True)


table(390, 27, 24, ['Gap', 'Joint', 'Product', 'Ratio'],
      [[gap_label(d), per_million(linear[d]['joint']), per_million(linear[d]['product']),
        f"{linear[d]['ratio']:.3f}"] for d in gaps],
      (53, 386, 467, 558), {1: teal, 2: rust}, benchmark)
ratios = [row['ratio'] for row in linear.values()]
para(534, 'If the donors converted independently, the joint probability would equal the product of their '
     'individual conversion probabilities. Combining reflected and transmitted sources, we find '
     f'{min(ratios)-1:.0%} to {max(ratios)-1:.0%} more joint outcomes than this benchmark. We divide the '
     'joint probability by the product before rounding.',
     566, size=10.9, lead=15.1)

rect(left, 582, right-left, 80, ice)
label(58, 603, 'Reflected sources show a deficit at contact', 16.4, T, role='H2')
para(623, f"At contact, {reflected['size']:.2%} of sources reflect. Within this group, "
     f"{reflected['joint']:.2%} leave two pairs, compared with {reflected['product']:.2%} from "
     f"the product of the group’s conversion probabilities. For transmitted sources, the joint "
     f"probability exceeds their own benchmark by {transmitted['ratio']-1:.0%}. Both donors interact with the same source.",
     652, 58, 496, 10.6, 14.2, ink)

para(684, 'The incident wave packet has energy uniformly distributed from 4.999 to 5.001. The source has '
     'mass 10. Each region has length 9.7 and conversion strength 1. Both environment chains start in their '
     'ground states. All quantities use model units. Contact means a gap of zero.',
     715, size=10.6, lead=14.6)
finish_page()


def cube(x, y):
    """Three by three by three sites, with the six nearest neighbors highlighted."""
    axes = ((23, 0), (-13, 11), (0, -26))
    levels = (-1, 0, 1)
    points = {}
    for i in levels:
        for j in levels:
            for k in levels:
                site = i, j, k
                points[site] = (x+23*i-13*j, y+11*j-26*k)
    for site, (a, b) in points.items():
        for q, (dx, dy) in enumerate(axes):
            if site[q] < 1:
                line(a, b, a+dx, b+dy, '#B7CED0', .8)
    for dx, dy in axes:
        line(x-dx, y-dy, x+dx, y+dy, teal, 1.4)
    for site, (a, b) in points.items():
        near = sum(map(abs, site)) == 1
        symbol(a, b, teal if near else '#8BA9B0', radius=3.8 if near else 2)
    symbol(x, y, rust, square=True, radius=5)


def geometry(i, y):
    def x_at(p):
        return 123 + 52*log10(1000*p)

    for tick in (.001, .01, .1):
        x = x_at(tick)
        if i:
            line(x, y-12, x, y+12, rule, .55)
        else:
            label(x, y+3.6, f'{100*tick:g}%', 9.3, S, gray, 'center')
    if i:
        d = gaps[i-1]
        a, b, c, e = [x_at(series[d]['joint']) for series in cases]
        assert 107 < b < a < e < c < 260
        assert a-b > 10 and c-e > 8
        line(b, y, a, y, '#839DA3', 1.1)
        line(e, y, c, y, '#839DA3', 1.1)
    else:
        a, b, c, e = 271, 351, 437, 511
    for x in (a, c):
        symbol(x, y, teal, radius=3.75)
    for x in (b, e):
        symbol(x, y, rust, square=True, radius=3.75)


p, s = cases[0][0]['joint'], cases[3][0]['joint']
frame(2, 'RELATIVE MOTION', 'What changes in three dimensions?')
para(115, 'For the same range of kinetic energies, two pairs separate less often in 3D than in 1D at all '
     'four gaps. The comparison reverses when we hold the hopping strength fixed. Only the pairs’ '
     'relative motion changes dimension. The source still moves along a line.', 149,
     size=11.7, lead=16.3, color=ink)

rect(left, 164, right-left, 120, ice)
line(306, 177, 306, 271)
with marked('Figure', alt='In one dimension the pair starts at the first site of a half-line. '
            'Its kinetic energies span a width of four times the hopping strength J.'):
    arrow(65, 224, 86, teal)
    for k in range(5):
        symbol(65+k*17, 224, teal if k else rust, square=not k, radius=3.8 if k else 5)
    label(163, 188, '1D half-line', 16.5, T)
    para(209, 'A single distance tracks separation. The pair starts at the first site.', 251,
         163, 127, 10.5, 13.7)
    label(163, 267, 'Bandwidth  =  4J', 10.5, B, teal)
with marked('Figure', alt='In three dimensions the pair starts at the origin of a cubic lattice '
            'with six nearest neighbors. The kinetic energies span a width of twelve times J.'):
    cube(362, 224)
    label(416, 188, '3D cubic lattice', 16.5, T)
    para(209, 'A vector tracks separation. The pair starts at the origin with six nearest neighbors.',
         251, 416, 139, 10.5, 13.7)
    label(416, 267, 'Bandwidth  =  12J', 10.5, B, teal)

para(306, 'The hopping strength J sets the coupling between neighboring sites. One free pair’s kinetic '
     'energy ranges from 0 to 0.32 in the narrow band (J = 0.08 in 1D and 0.08 / 3 in 3D). In the '
     'wide band, the range is 0 to 0.96 (J = 0.24 in 1D and 0.08 in 3D).',
     337, size=11, lead=15.3)

label(left, 369, 'Probability that both pairs separate', 18.6, T, role='H2')
table(382, 27, 24, headers,
      [[gap_label(d), *(f"{data[d]['joint']:.{decimals}%}" for data, decimals in zip(cases, (4, 4, 2, 2)))]
       for d in gaps], (53, 329, 409, 484, 558), {1: teal, 2: rust, 3: teal, 4: rust}, geometry)
para(526, 'Each step between ticks multiplies the probability by ten. At contact with J = 0.08, '
     f'the estimates are {p:.4%} in 1D and {s:.2%} in 3D. The kinetic bandwidth triples in this comparison.',
     544, size=10.8, lead=15.1)

label(left, 574, 'How the creation site weights kinetic energies', 18.6, T, role='H2')
para(597, 'In the narrow band, a pair localized at its creation site has mean kinetic energy 0.16 in both '
     'models. The half-line endpoint has one neighbor and the cubic origin has six. The corresponding '
     f'standard deviations are 0.080 in 1D and {sqrt(6)*.08/3:.3f} in 3D. The interaction with the source '
     'further changes the energy distribution of the outgoing pairs.', 644, size=11, lead=15.2)
for i, rows in enumerate(tables):
    for d in gaps:
        ratio = measures(rows[d], 'R')['ratio']
        assert ratio < 1 if i < 2 else ratio > 1
rect(left, 660, right-left, 63, ice)
label(58, 680, 'Reflected outcomes also depend on the bandwidth', 16.4, T, role='H2')
para(699, 'Among reflected sources at all four gaps, the two-pair probability falls below the product of '
     'the group’s conversion probabilities in both narrow bands. It exceeds that product in both wide bands.',
     714, 58, 496, 10.6, 14.2, ink)
finish_page()


def energy_bar(y, caption, name1, value1, name2, value2, shade1, shade2):
    label(59, y+17, caption, 10.4, B, gray)
    x0, x1 = 162, 552
    mid = x0 + (x1-x0)*value1/(value1+value2)
    for a, b, name, value, color in ((x0, mid, name1, value1, shade1), (mid, x1, name2, value2, shade2)):
        rect(a, y, b-a, 26, color)
        w = label((a+b)/2, y+17, f'{name}   {value:.3f}', 10.6, B, white, 'center')
        assert w < b-a-10
    line(mid, y, mid, y+26, white, 1.4)


frame(3, 'ENERGY BALANCE', 'Who supplies the pairs’ kinetic energy?')
para(115, 'Each donor releases 0.125 units when it converts. In all sixteen calculations, the pairs take '
     'more kinetic energy on average than the donors release. The incoming particle supplies the '
     'difference and loses kinetic energy in the process.', 149, size=11.7, lead=16.3, color=ink)

example = energy[3][0]
donor, source = example['released'], -example['source_gain']
a, b = example['kinetic_A'], example['kinetic_B']
rect(left, 165, right-left, 124, ice)
label(59, 189, 'Cubic lattice at contact, J = 0.08', 16.6, T, role='H2')
with marked('Figure', alt=f'Per incoming particle, the donors supply {donor:.3f} units and the source '
            f'supplies {source:.3f}. Pair A takes {a:.3f} units and pair B takes {b:.3f}.'):
    energy_bar(204, 'Supplied by', 'Donors', donor, 'Source', source, rust, blue)
    energy_bar(244, 'Received by', 'Pair A', a, 'Pair B', b, teal, ink)
para(311, f'Each bar totals {a+b:.3f} units per incoming particle. The source contributes '
     f'{source/(a+b):.0%} of this energy. The averages include outcomes with no conversion, one pair '
     'or both pairs. The incoming particle has a mean kinetic energy of 5.', 342,
     size=11, lead=15.3)

label(left, 374, 'Change in the source’s mean kinetic energy', 18.6, T, role='H2')
table(387, 27, 23, headers,
      [[gap_label(d), *(f"−{-series[d]['source_gain']:.6f}" for series in energy)] for d in gaps],
      (53, 205, 323, 440, 558), {1: teal, 2: rust, 3: teal, 4: rust})
para(527, 'Each entry is the outgoing mean minus the incoming mean, in model units. A negative average '
     'allows individual outcomes in which the source gains energy.', 543, size=10.8, lead=15.1)

label(left, 575, 'Checks and limits', 18.6, T, role='H2')
para(598, 'We match waves at the edges of each region and sum the outgoing currents for each outcome. '
     'Finer grids and a second calculation check the estimates. Agreement between methods does not '
     'certify the error in approximating a continuous range of energies.', 629, size=10.9, lead=15.1)
para(652, 'In this nonrelativistic model, each pair has its own lattice. Pairs cannot collide or exchange '
     'particles. The correlations alone cannot establish entanglement. These calculations provide no '
     'evidence for thermalization, plasma formation or an astronomical event.', 683,
     size=10.9, lead=15.1)
label(left, 717, 'AI assisted with the analysis and writing. The study has had no independent external review.',
      9.5, S, gray)
finish_page()

nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
