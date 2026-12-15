"""Generate brief.pdf with ReportLab 4.4.9 and Liberation fonts on Linux."""
from fractions import Fraction as F
from math import comb, factorial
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
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_WINDOW_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/window/'
ARCHIVE = 'https://zenodo.org/records/25247511'


def quartic(m):
    """Return the B and F coefficients as fractions. None takes the limit."""
    u = F(0) if m is None else F(1, m*m)
    # Mean absolute difference of two narrow-grid draws, divided by m.
    diff = F(7, 60) - F(4, 3)*u - F(128, 15)*u**2
    narrow = (8+64*u)/3
    if m is not None:
        assert m > 0 and m % 4 == 0
        r = m//4
        weights = [F(r-abs(i), r*r) for i in range(1-r, r)]
        assert sum(weights) == 1 and m*sum(p*p for p in weights) == narrow
        assert sum(a*b*abs(i-j) for i, a in enumerate(weights)
                   for j, b in enumerate(weights))/m == diff
    # The three coordinates are independent. Swapping daughters swaps the
    # two overlap sums, while the donor depletion term stays the same.
    difference = narrow**3 - (1-diff)**3
    return (difference/4-1)/3, (-difference/4-1)/3


rows = [(m, *quartic(m)) for m in (4, 8, 16, 32, 64, None)]
assert rows[0][1:] == (F(59, 12), F(-67, 12))
assert rows[-1][1:] == (F(3083123, 2592000), F(-4811123, 2592000))
assert all(b > 0 > f and b+f == F(-2, 3) for _, b, f in rows)

# For 0 <= u = 1/m² <= 1/16 the derivative of the first cube in
# difference is at least 64*(8/3)². The base of the other cube is at
# most 1 and has derivative at most 4/3+16/15. Thus the endpoints
# at m = 4 and the limiting coefficients bound the whole family.
assert 64*F(8, 3)**2 > 3*(F(4, 3)+F(16, 15))
# Check the two remainder estimates in window.md for the resonant model.
# The coefficient of z^(2s) in cos(z) sec(z) is zero for s >= 1.
# This gives an integer recurrence for the absolute secant numbers.
t = F(1, 50)
secant = [1]
permutations = 1
subtotal = F(0)
for s in range(1, 121):
    secant.append(sum((-1)**(j+1)*comb(2*s, 2*j)*secant[s-j]
                      for j in range(1, s+1)))
    if s > 1:
        permutations *= 15+s
    coefficient = F(2**(2*s-1)*secant[s]*permutations, factorial(2*s))
    if s >= 3:
        subtotal += coefficient*t**(2*s-4)
ratio = F(3, 4)
assert 4000*F(4, 9)*F(105, 100)*t*t < ratio
tail = 900*t**(-4)*ratio**121/(1-ratio)
remainder = F(34, 100)
assert subtotal < F(336, 1000) and tail < F(18, 10**6)
assert subtotal+tail < remainder
assert remainder < min(rows[-1][1], -rows[-1][2])


def count(c):
    return 10**6*(t*t+c*t**4)


def interval(cmin, cmax):
    lo, hi = count(cmin-remainder), count(cmax+remainder)
    return F(lo*1000//1, 1000), F(-(-hi*1000//1), 1000)


boson = interval(rows[-1][1], rows[0][1])
fermion = interval(rows[0][2], rows[-1][2])
assert fermion[1] < count(0) == 400 < boson[0]
assert boson[0]-fermion[1] > F(376, 1000)
assert max(abs(v-400) for v in boson+fermion) < F(1)

title = 'How long does particle sharing affect production?'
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
paper.setSubject('Early changes in pair production at fixed donor density across finite volumes')
paper.setDateFormatter(lambda *args: 'D:20261215165000Z')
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
    label(left, 88, heading, 25.6 if page == 1 else 26, T, role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Interactive study', SITE)
    link(155, 758, 'Full study on GitHub', STUDY+'README.md')
    link(284, 758, 'Zenodo 25247511', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


def signed(v):
    return f'{float(v):+.3f}'.replace('-', '−')


frame(1, 'QUANTUM STATISTICS', title)
para(116, 'An isolated donor produces a boson and a fermion with probability sin² t in either '
     'resonant model. With many donors, the mean yield rises above t² when the bosons share '
     'a narrow range of states. It falls below t² when the fermions do.', 151, size=11.8, lead=16.5)

rect(left, 165, 524, 66, ice)
label(58, 186, 'Common interval', 10.1, B, teal, role='H2')
label(58, 214, '0 < |t| ≤ 0.02', 21.4, B, teal)
line(242, 177, 242, 219, '#A3CEC2')
para(184, 'Both signs hold at least this long in model time, in every '
     'allowed box and in the limit of growing volume at fixed density. '
     'They also hold for a model with massive particles.',
     216, 255, 299, 10.6, 14.7)

label(left, 261, 'How the first correction changes with box size', 17.3, T, role='H2')
para(283, 'The yield Y is the expected pair count divided by the expected initial donor count. '
     'Both models start with the same term, t². The bars show the coefficient C of the next term, C t⁴.', 300,
     size=10.8, lead=15.4)
details = ' '.join(f"At {m if m else 'the limit'}, fermion {float(f):.3f}, boson {float(b):.3f}."
                   for m, b, f in rows)
with marked('Figure', alt='The coefficient of time to the fourth power is negative when '
            'the fermion range is narrow and positive when the boson range is narrow. '+details):
    origin, scale = 332, 34
    label(46, 330, 'Side m', 9.8, B, gray)
    label(306, 330, 'Narrow fermion range', 10.3, B, rust, 'right')
    label(358, 330, 'Narrow boson range', 10.3, B, teal)
    rect(left, 473, 524, 25, '#EEF3F4')
    for v in (-6, -3, 0, 3, 6):
        x = origin + v*scale
        line(x, 340, x, 498, gray if v == 0 else rule, .9 if v == 0 else .55)
        label(x, 514, str(v).replace('-', '−'), 9, S, gray, 'center')
    for j, (m, b, f) in enumerate(rows):
        y = 357 + j*26
        label(46, y+3.5, str(m or 'Limit'), 10, B if not m else S, ink)
        rect(origin+float(f)*scale, y-6, -float(f)*scale, 12, rust)
        rect(origin, y-6, float(b)*scale, 12, teal)
        for v in (f, b):
            edge = origin + float(v)*scale
            rect(edge-42 if v < 0 else edge+2, y-7, 40, 14, '#FFFFFF' if m else '#EEF3F4')
        label(origin+float(f)*scale-6, y+3.5, signed(f), 9.7, B, rust, 'right')
        label(origin+float(b)*scale+6, y+3.5, signed(b), 9.7, B, teal)
    label(origin, 532, 'Coefficient C', 9.5, B, gray, 'center')

para(558, 'The side length m is any positive multiple of four. Each of the m³ donor modes in the '
     'initial band has an independent 25% chance of being occupied. In this comparison '
     'the energies are independent of momentum and each conversion is resonant.', 592,
     size=10.8, lead=15.2)

rect(left, 602, 524, 119, ivory)
label(58, 625, 'Two later crossings in the smallest box', 12.9, B, rust, role='H2')
link(455, 624, 'Crossing check', STUDY+'ladder.md')
para(646, 'At m = 4, the 64 donor modes hold 16 particles on average. The narrower range contains '
     'only the zero momentum state. A boson there stimulates further emission. A fermion there '
     'blocks another from entering the same state.', 677, 58, 494, 10.7, 14.7)
para(695, 'In this box the yield with a narrow boson range first drops below t² near t = 0.8291704006. '
     'It falls below the isolated donor prediction sin² t later, near t = 0.8853452629.', 712, 58, 494, 10.7, 14.7, ink)
finish_page()

frame(2, 'TIME AND VOLUME', 'Why the same interval works in every box')
para(116, 'A correction of order t⁴ gives the first change in yield. It leaves open how soon '
     'higher powers could reverse the sign as the box grows. The key step is to bound their '
     'combined effect independently of the volume.', 151, size=11.8, lead=16.5)

rect(left, 165, 524, 71, ice)
label(58, 206, 'Y(t) = t² + C t⁴ + R(t)', 18.4, T, teal, role='Formula')
line(248, 177, 248, 224, '#A3CEC2')
para(186, 'For the resonant model, |R(t)| ≤ 0.34 t⁴ through '
     '|t| = 0.02. The magnitude of C exceeds 1.18, so the '
     'remainder cannot reverse the sign of the correction.', 218,
     262, 292, 10.4, 14.8)

label(left, 266, 'How large is the difference at t = 0.02?', 17.2, T, role='H2')
link(465, 265, 'Read the proof', STUDY+'window.md')
para(288, 'The prediction t² gives 400 pairs per million expected initial donors. The ranges '
     'below allow for every box size and the full error bound, with endpoints rounded outward.',
     321, size=10.8, lead=15.1)

def limits(values):
    return ' to '.join(f'{float(v):.3f}' for v in values)


with marked('Figure', alt='Pairs per million expected initial donors at time 0.02 in the resonant '
            'model. The narrow fermion range gives '+limits(fermion)+'. The narrow boson '
            'range gives '+limits(boson)+'.'):
    x0, x1 = 64, 548

    def px(v):
        return x0+float(v-399)*(x1-x0)/2

    for v in (399, 399.5, 400, 400.5, 401):
        x = px(v)
        line(x, 349 if v in (399.5, 400.5) else 327, x, 391,
             gray if v == 400 else rule, .95 if v == 400 else .6)
        label(x, 404, str(v), 9.3, B if v == 400 else S, gray, 'center')
    for name, color, pair in [('Narrow fermion range', rust, fermion), ('Narrow boson range', teal, boson)]:
        x, z = map(px, pair)
        mid = (x+z)/2
        label(mid, 343, name, 10.9, B, color, 'center')
        rect(x, 354, z-x, 10.5, color)
        for end in (x, z):
            line(end, 351, end, 368, color, 1.6)
        rect(mid-56, 372, 112, 13, '#FFFFFF')
        label(mid, 383, limits(pair), 10.5, B, color, 'center')
    line(x0, 391, x1, 391, gray)
    label(306, 423, 'Mean pairs per million expected initial donors', 9.7, B, gray, 'center')

para(449, 'The gap exceeds 0.376 pairs per million expected donors. Both means remain within '
     'one pair of 400. These ranges describe expected yields across box sizes. Counts in '
     'individual runs can fall outside them.', 482,
     size=10.9, lead=15.1)
line(left, 497, right, 497)

label(left, 525, 'How the proof controls the error', 17.1, T, role='H2')
link(436, 524, 'Arithmetic check', STUDY+'certify.py')
para(548, 'The daughter states start empty. Momentum conservation restricts the sums through '
     '240 interaction steps in the expansion. A separate count of how boson creation and '
     'annihilation operators pair up bounds all higher orders at once.', 581,
     size=10.8, lead=15.3)

label(left, 613, 'What if particle energies depend on momentum?', 16.7, T, role='H2')
link(465, 612, 'Energy model', STUDY+'dispersion.md')
para(636, 'With relativistic free energies, daughter masses of 150 and a donor mass of 300.125 '
     'in model units, both signs survive up to |t| = 0.02. This example uses its own error '
     'estimate. Both models include reverse conversion and omit independent scattering.',
     668, size=10.7, lead=14.6)
rect(left, 682, 524, 40, ivory)
label(57, 706, 'Further reading', 10, B, rust)
link(156, 706, 'Sixth derivative', STUDY+'words.py')
link(256, 706, 'One-dimensional check', STUDY+'fock.py')
link(401, 706, 'An expanding example', STUDY+'expansion.md')
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
