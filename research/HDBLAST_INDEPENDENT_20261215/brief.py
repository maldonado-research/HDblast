"""Build the two-page independent-chain brief from the published tables."""
from contextlib import contextmanager
from csv import DictReader
from math import isclose, log10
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
    raise SystemExit('Usage: python3 -I -B brief.py [directory with gaps.csv and levels.csv]')
DATA = Path(sys.argv[1]) if len(sys.argv) == 2 else HERE
STUDY = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_INDEPENDENT_20261215'
SITE = 'https://maldonado-research.github.io/HDblast/independent/'
DOI = '10.5281/zenodo.25256720'
ARCHIVE = 'https://doi.org/'+DOI


def by_gap(filename):
    rows = {}
    with (DATA/filename).open(encoding='utf-8', newline='') as f:
        for row in DictReader(f):
            gap = float(row.pop('gap'))
            assert gap not in rows
            rows[gap] = {k: (float(v) if v else None) for k, v in row.items()}
    return rows


values = by_gap('gaps.csv')
levels = by_gap('levels.csv')
gaps = (0, .01, .02, .05, .15, .25, .5, 1, 2, 5, 10, 20)
assert set(values) == set(levels) == set(gaps)
lo, hi = 4.999, 5.001
for d in gaps:
    row = values[d]
    assert 0 < row['P_A'] < 1 and 0 < row['P_B'] < 1
    assert isclose(row['P_A']+row['P_B'], row['P_total'], rel_tol=1e-12)
    assert 0 < row['P_total'] < 1
    if d in (.01, .02):
        assert row['P_shared'] is None
    else:
        assert 0 < row['P_shared'] < 1
    e = [levels[d][f'e{i}'] for i in range(1, 7)]
    assert all(a < b for a, b in zip(e, e[1:]))
    assert e[4] < lo < e[5]
    assert (e[5] < hi) == (d in (0, .01, .02))


def gap_label(d):
    return 'Contact' if d == 0 else f'{d:g}'


def ppb(d, key):
    return values[d][key]*1e9


def ratio(d):
    return values[d]['P_total']/values[d]['P_shared']


def share(d):
    return values[d]['P_B']/values[d]['P_total']


def show_ppb(v):
    return f'{v:,.2f}'


title = 'Can one source link two independent chains?'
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
paper.setSubject('How the distance between two regions changes energy transfer through independent quantum environments')
paper.setDateFormatter(lambda *args: 'D:20261215220000Z')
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


def symbol(x, y, shade, square=False):
    paper.setStrokeColor(HexColor('#FFFFFF'))
    paper.setFillColor(HexColor(shade))
    paper.setLineWidth(.65)
    if square:
        paper.rect(x-3.1, H-y-3.1, 6.2, 6.2, stroke=1, fill=1)
    else:
        paper.circle(x, H-y, 3.65, stroke=1, fill=1)


def arrow(x, y, length, shade):
    line(x, y, x+length, y, shade, 1.4)
    line(x+length-6, y-3, x+length, y, shade, 1.4)
    line(x+length-6, y+3, x+length, y, shade, 1.4)


def table(top, height, stride, heads, rows, xpos, colors, plot):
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
            plot(i, y)


assert round(ratio(0), 2) == 5.97 and round(100*ratio(.25)) == 35
for d in (5, 10, 20):
    assert show_ppb(ppb(d, 'P_total')) == show_ppb(ppb(d, 'P_shared'))
    assert abs(ratio(d)-1) < 1e-5
frame(1, 'TWO QUANTUM ENVIRONMENTS', title)
para(115, 'Yes. A moving particle can carry energy between regions that each have their own internal '
     'chain. When the regions touch, the chance of a guided wave is 5.97 times as high as with one '
     'shared chain. At a gap of 0.25, it drops to 35% of the shared-chain value.',
     149, size=11.7, lead=16.3, color=ink)

rect(left, 165, right-left, 129, '#F0F6F6')
with marked('Figure', alt='The source moves from left to right through region A, a gap and region B. '
            'Each region couples to a separate chain of internal states. The gap is measured between '
            'the nearest faces of the regions.'):
    label(65, 188, 'Moving source', 10, B, gray)
    arrow(144, 184, 164, ink)
    for x, name in ((110, 'A'), (263, 'B')):
        rect(x-46, 201, 92, 26, ink)
        label(x, 218, 'Region '+name, 11.1, B, '#FFFFFF', 'center')
        line(x, 227, x, 263, teal, 1.2)
        for y in (233, 243, 253):
            symbol(x, y, teal)
        label(x, 278, 'Chain '+name, 10.5, B, teal, 'center')
    for x in (161, 212):
        line(x, 215, x, 223, gray, .8)
    line(161, 219, 212, 219, gray, .8)
    label(186.5, 212, 'Gap', 10, B, gray, 'center')
line(326, 179, 326, 280)
label(342, 188, 'One possible path', 16.8, T, role='H2')
para(208, 'Each region holds a donor that can turn into a pair of particles and form again. Conversion '
     'in A can give the source an extra 0.125 units of kinetic energy. It can carry that surplus to B '
     'and excite chain B.', 281, 342, 211, 10.7, 14.1)

para(316, 'A guided outcome leaves the source bound near the regions while an excitation travels '
     'down a chain. The available energy here allows only one such wave to escape. In most outcomes '
     'the source passes through or reflects, and neither chain carries a wave away.',
     348, size=11.1, lead=15.2)

label(left, 379, 'Guided outcomes per billion incident packets', 18, T, role='H2')
matched = [d for d in gaps if values[d]['P_shared'] is not None]
assert len(matched) == 10


def comparison(i, y):
    def x_at(v):
        return 120 + 62*log10(v/10)

    for k in (10, 100, 1000, 10000):
        x = x_at(k)
        if i:
            line(x, y-10.2, x, y+10.2, rule, .55)
        else:
            label(x, y+3.6, f'{k:,}', 9.2, S, gray, 'center')
    if i:
        d = matched[i-1]
        a = x_at(ppb(d, 'P_total'))
        b = x_at(ppb(d, 'P_shared'))
        assert 106 < min(a, b) <= max(a, b) < 324
        line(a, y-2.5, b, y+2.5, '#778C98', 1)
        symbol(b, y+2.5, rust, square=True)
        symbol(a, y-2.5, teal)
    else:
        symbol(337, y, teal)
        symbol(426, y, rust, square=True)


table(392, 27, 20.4, ['Gap', 'Two chains', 'One chain', 'Ratio'],
      [[gap_label(d), show_ppb(ppb(d, 'P_total')), show_ppb(ppb(d, 'P_shared')),
        f'{ratio(d):.3f}'] for d in matched],
      (53, 402, 487, 558), {1: teal, 2: rust}, comparison)

para(643, 'The ratio divides the two-chain result by the shared-chain result. Each step on the horizontal '
     'scale multiplies the probability by ten. At gaps 5, 10 and 20 the estimates agree to the digits shown.',
     659, size=10.6, lead=14.5)
para(684, 'The calculation uses full coupling, source mass 10 and two regions of length 9.7 in model units. '
     'At contact the gap is zero. Both donors start unconverted and the chains start in their ground states. '
     'Incoming energy is uniformly distributed from 4.999 to 5.001.',
     715, size=10.6, lead=14.5)
finish_page()

assert round(100*share(0), 1) == 50.1 and round(100*share(1), 1) == 89.3
assert round(ppb(0, 'P_B')) == 6301 and show_ppb(ppb(1, 'P_B')) == '11.74'
frame(2, 'CHANNEL PROBABILITIES', 'Which chain carries the wave?')
para(115, 'Chain B carries 50.1% of guided waves at contact and 89.3% at a gap of 1. The source '
     'encounters A first and can return to it after reaching B.',
     132, size=11.7, lead=16.3, color=ink)

blue = '#385577'
shown = (0, .25, .50, 1, 5, 10, 20)


def fractions(i, y):
    x0, width = 110, 246
    mid = x0+width/2
    if i:
        p = share(shown[i-1])
        u = width*(1-p)
        rect(x0, y-5, u, 10, blue)
        rect(x0+u, y-5, width-u, 10, teal)
        line(x0+u, y-5, x0+u, y+5, '#FFFFFF', 1.25)
        line(mid, y-7, mid, y+7, gray, .55)
    else:
        label(x0, y+3.6, 'A', 10, B, blue)
        label(mid, y+3.6, 'Equal shares', 9.6, S, gray, 'center')
        label(x0+width, y+3.6, 'B', 10, B, teal, 'right')


table(149, 26, 20, ['Gap', 'Share of A', 'Share of B'],
      [[gap_label(d), f'{100*(1-share(d)):.2f}%', f'{100*share(d):.2f}%'] for d in shown],
      (53, 457, 558), {1: blue, 2: teal}, fractions)
para(336, 'Each bar divides the guided outcomes between the chains. A bigger share can go with a smaller '
     'absolute probability. Chain B falls from about 6,301 per billion at contact to 11.74 per billion at gap 1.',
     352, size=10.8, lead=14.7)

label(left, 383, 'A sixth mode opens inside the packet', 18, T, role='H2')
para(404, 'When a wave escapes, the system left behind can occupy several bound states, or modes. Five '
     'modes are available per chain throughout this packet. A sixth opens above an energy threshold '
     'that shifts as the two regions move apart.', 434, size=10.9, lead=14.7)
openings = (0, .01, .02)
with marked('Figure', alt='Incoming energy spans 4.999 to 5.001. The sixth mode opens at energy '
            +', '.join(f"{levels[d]['e6']:.7f} at gap {d:g}" for d in openings)
            +'. At the other tested gaps the threshold lies above the packet.'):
    x0, x1 = 124, 418
    label(53, 458, 'Gap', 9.8, B, gray)
    label(558, 458, 'Threshold energy', 9.8, B, gray, 'right')
    for x, e in ((x0, lo), ((x0+x1)/2, 5), (x1, hi)):
        label(x, 458, f'{e:.3f}', 9.6, B, gray, 'center')
        line(x, 464, x, 524)
    for i, d in enumerate(openings):
        edge = levels[d]['e6']
        y = 474 + i*20
        split = x0+(x1-x0)*(edge-lo)/(hi-lo)
        label(53, y+3.5, gap_label(d), 10.4, B)
        rect(x0, y-4.7, split-x0, 9.4, '#CFDDE1')
        rect(split, y-4.7, x1-split, 9.4, teal)
        line(split, y-7, split, y+7, ink, 1)
        label(558, y+3.5, f'{edge:.7f}', 10.9, B, ink, 'right')
para(541, 'Teal marks energies above the threshold. At the tested gaps of 0.05 and larger, only five '
     'modes are open per chain. The calculation splits the energy integral at each opening.',
     557, size=10.7, lead=14.6)

rect(left, 575, right-left, 80, '#F0F6F6')
label(58, 596, 'A separate test with a smaller energy surplus', 15.7, T, role='H2')
para(615, 'Reduce the surplus to 0.08582–0.08586 units and restrict the incoming energy to 4.99995–5.00005. '
     'For any such packet, each chain has a positive probability of carrying the wave at gaps up to 0.005. '
     'At gaps of 1 or more, both probabilities are zero. The tables use the original surplus of 0.125.',
     645, 58, 496, 10.6, 14.1, ink)

para(676, 'These are numerical estimates and mathematical results for a nonrelativistic model. Independent '
     'checks do not provide certified error bars for the probabilities. The internal chains represent quantum '
     'environments. The model establishes neither thermalization nor a higher-dimensional cosmic origin.',
     707, size=10.6, lead=14.5)
label(left, 722, 'AI assisted with the analysis and writing. This study awaits independent peer review.', 9.5, S, gray)
finish_page()

nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
