"""Generate brief.pdf with ReportLab 4.4.9 and Liberation fonts on Linux."""
from fractions import Fraction as F
from math import cos, hypot, pi, sin, sqrt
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
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_TRANSFER_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/transfer/'
ARCHIVE = 'https://doi.org/10.5281/zenodo.17088132'


def frequencies(strength):
    """Eigenvalues of the squared interaction and initial-state weights."""
    L = strength**2
    D = hypot(L, 4)
    high = (4 + L + D)/2
    low = 2*L/high  # Product of the squared frequencies equals 2L.
    return ((sqrt(high), (1-L/D)/2), (sqrt(low), (1+L/D)/2))


def share(x, strength):
    """Expected fraction of the initial energy in daughters after switch-off."""
    modes = frequencies(strength)
    a = sum(p*cos(w*x) for w, p in modes)
    b = sum(p*w*sin(w*x) for w, p in modes)/2
    return 1-a*a-b*b


def average(strength):
    """Infinite-window uniform exposure average, with the zero mode separate."""
    if strength == 0:
        return F(1, 2)
    L = strength**2
    return F(1, 2)+(4-L)*(L+2)/(4*(L**2+16))


def sinc(u):
    return sin(u)/u if u else 1


def finite_average(strength, X):
    """Integrate the two cosine and sine sums, including the cross terms."""
    modes = frequencies(strength)
    (hi, p), (lo, q) = modes
    diagonal = sum(a*a*((4+w*w)+(4-w*w)*sinc(2*w*X))/8 for w, a in modes)
    mixed = p*q*((1+hi*lo/4)*sinc((hi-lo)*X)+(1-hi*lo/4)*sinc((hi+lo)*X))
    return 1-diagonal-mixed


def generator(v, strength):
    # Remove phases (-i)^j from the four amplitudes and divide the
    # one-conversion amplitude by sqrt(2). All matrix entries are real.
    a, b, c, d = v
    return (-2*b, a-c, 2*b-strength*d, strength*c)


def taylor(v, strength, order):
    yield v
    for j in range(1, order+1):
        v = tuple(z/j for z in generator(v, strength))
        yield v


def power_series(strength):
    # Rational series of the fraction b²+c²+d² through degree six.
    terms = tuple(taylor((F(1), F(0), F(0), F(0)), strength, 6))
    return tuple(sum(terms[j][k]*terms[n-j][k] for j in range(n+1)
                     for k in (1, 2, 3)) for n in range(7))


for strength in (0, 1, 2, 3):
    assert power_series(strength) == (0, 0, 1, 0, F(-1, 3), 0, F(2-strength**2, 45))

# Check both traces on the entire plotting grid by propagating the state
# with the original four-state generator, independently of the mode formula.
intervals = 720
step = 2*pi/intervals
grid = [j*step for j in range(intervals+1)]
traces = {}
for strength in (0, 1):
    v = (1., 0., 0., 0.)
    points = []
    for j, x in enumerate(grid):
        a, b, c, d = v
        f = share(x, strength)
        assert abs(a*a + 2*b*b + c*c + d*d - 1) < 1e-12
        assert abs(f - (b*b + c*c + d*d)) < 1e-12
        if strength == 0:
            assert abs(f-sin(x)**2) < 1e-12
        points.append(f)
        if j < intervals:
            v = tuple(sum(z*step**k for k, z in enumerate(column))
                      for column in zip(*taylor(v, strength, 14)))
    traces[strength] = points

# Check the rational average against the separate cosine and sine means.
# For every positive strength both frequencies are nonzero and distinct.
mean_curve = [(0, F(5, 8))]
for j in range(1, 501):
    strength = F(j, 100)
    averaged = 1-sum(p*p*(4+w*w)/8 for w, p in frequencies(float(strength)))
    assert abs(averaged-average(strength)) < 1e-14
    mean_curve.append((strength, average(strength)))
assert [average(F(s)) for s in (0, 1, 2)] == [F(1, 2), F(43, 68), F(1, 2)]
# The sign of the derivative in L is the sign of 16-24L-L².
peak = sqrt(4*sqrt(10)-12)
assert abs(16-24*peak**2-peak**4) < 1e-12
assert max(y for _, y in mean_curve) <= average(peak)
assert round(100*average(peak), 3) == 63.514
assert round(100*float(average(F(1))), 3) == 63.235
assert round(100*traces[1][360], 2) == 87.79
assert round(100*traces[1][540], 2) == 8.83
assert round(100*finite_average(1, 20*pi), 2) == 63.38
assert abs(finite_average(0, 20*pi)-.5) < 1e-14
# In the matched limit, u=sqrt(2)*strength*X stays fixed. Only the
# double-angle term of the slow cosine adds to the limiting mean 5/8.
for u in (0, pi/2, pi, 3*pi/2, 2*pi):
    for X in (1e3, 1e5, 1e7):
        assert abs(finite_average(u/(sqrt(2)*X), X) - (5-sinc(u))/8) < 1/X
assert abs((5-sinc(3*pi/2))/8 - (5/8 + 1/(12*pi))) < 1e-15
assert round(100*(5/8+1/(12*pi)), 3) == 65.153
assert 5/8+1/(12*pi) > average(peak)


title = 'Can scattering leave more energy in the new particles?'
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
paper.setSubject('Reversible scattering, energy transfer and the choice of switch-off exposure')
paper.setDateFormatter(lambda *args: 'D:20261215174300Z')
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
    label(left, 88, heading, 23.5 if page == 1 else 25.2, T, role='H1')


def finish_page():
    page = paper.getPageNumber()
    line(left, 737, right, 737)
    link(left, 758, 'Interactive study', SITE)
    link(155, 758, 'Full study on GitHub', STUDY+'README.md')
    link(284, 758, 'Zenodo archive', ARCHIVE)
    label(right, 758, f'RESEARCH BRIEF     {page} / 2', 8.7, B, gray, 'right', role='Artifact')
    paper.showPage()
    obj = doc.Pages.pages[-1]
    obj.__NoDefault__ = obj.__NoDefault__+['StructParents', 'Tabs']
    obj.StructParents = page-1
    obj.Tabs = Name('S')


def trace(points, color, width=2, dashed=False):
    paper.saveState()
    paper.setStrokeColor(HexColor(color))
    paper.setLineWidth(width)
    paper.setLineJoin(1)
    if dashed:
        paper.setDash([4, 3], 0)
    path = paper.beginPath()
    path.moveTo(points[0][0], H-points[0][1])
    for x, y in points[1:]:
        path.lineTo(x, H-y)
    paper.drawPath(path)
    paper.restoreState()


def dot(x, y, color, hollow=False, r=3.6):
    paper.setStrokeColor(HexColor(color if hollow else '#FFFFFF'))
    paper.setFillColor(HexColor('#FFFFFF' if hollow else color))
    paper.setLineWidth(1.6 if hollow else .8)
    paper.circle(x, H-y, r, stroke=1, fill=1)


frame(1, 'ENERGY TRANSFER', title)
para(116, 'Yes, for some pulse lengths. Two donors of energy E convert with equal strength, '
     'each into a boson and a fermion. The two fermions can scatter into other states. Both '
     'processes are reversible, so timing affects how much energy returns to the donors.',
     151, size=11.7, lead=16.2)

rect(left, 165, 524, 67, ice)
label(58, 185, 'Mean energy share', 10.1, B, teal, role='H2')
label(58, 214, '63.235%', 22.5, B, teal)
line(188, 177, 188, 220, '#A3CEC2')
para(184, 'When scattering and conversion are equally strong, the new particles '
     'retain 43/68 of the energy on average, up from 50% without scattering. '
     'This average gives equal weight to exposures over a growing interval.',
     216, 202, 352, 10.5, 14.7)

label(left, 261, 'The switch-off point can reverse the comparison', 17.4, T, role='H2')
para(283, 'Exposure x is the accumulated conversion strength up to switch-off. The relative strength '
     'of scattering is ℓ. Both interactions stop together, fixing the share of energy in the new particles.',
     315, size=10.8, lead=15.2)
with marked('Figure', alt='Expected share of energy in the new particles from exposure zero to two pi. '
            'Without scattering the share is sine squared x. With equal strengths it can be higher '
            'or lower. At pi the share is 87.79 percent instead of zero. At three pi over two the '
            'share is 8.83 percent instead of 100 percent.'):
    x0, x1, top, bottom = 82, 554, 356, 507
    X = lambda x: x0+(x1-x0)*x/(2*pi)
    Y = lambda f: bottom-(bottom-top)*f
    label(left, 330, 'Expected energy share', 10.3, B, gray)
    trace([(242, 326.5), (267, 326.5)], teal, 2.1)
    label(274, 330, 'Equal strengths  (ℓ = 1)', 9.7, B, teal)
    trace([(406, 326.5), (430, 326.5)], rust, 1.65, True)
    label(436, 330, 'No scattering  (ℓ = 0)', 9.7, B, rust)
    for v in (0, 25, 50, 75, 100):
        y = Y(v/100)
        line(x0, y, x1, y, gray if v == 0 else rule)
        label(x0-9, y+3.2, f'{v}%', 9.4, S, gray, 'right')
    for j, name in enumerate(('0', 'π/2', 'π', '3π/2', '2π')):
        x = X(j*pi/2)
        line(x, top, x, bottom, rule)
        label(x, bottom+17, name, 10.4, B if j in (2, 3) else S, gray, 'center')
    label((x0+x1)/2, bottom+36, 'Exposure x at switch-off', 9.8, B, gray, 'center')
    trace([(X(x), Y(f)) for x, f in zip(grid, traces[1])], teal, 2.25)
    trace([(X(x), Y(f)) for x, f in zip(grid, traces[0])], rust, 1.6, True)
    for j in (360, 540):
        x = X(grid[j])
        dot(x, Y(traces[0][j]), rust)
        dot(x, Y(traces[1][j]), teal)
        if j == 360:
            label(x+8, Y(traces[1][j])+2, '87.79%', 10, B, teal)
        else:
            label(x+9, Y(traces[1][j])+3, '8.83%', 10, B, teal)

para(571, 'At x = π, scattering leaves 87.79% of the energy in the new particles instead of 0%. '
     'At x = 3π/2, it leaves only 8.83% instead of 100%. Averaging over completed pulses with '
     'exposures uniformly distributed from 0 to 20π gives 63.38% instead of 50%.', 603,
     size=10.9, lead=15.4)

rect(left, 620, 524, 101, ivory)
label(58, 643, 'Where does the energy come from?', 12.9, B, rust, role='H2')
para(665, 'The donors supply all of it. Each pair matches its donor’s energy. The fermions keep '
     'their combined energy when they scatter. A single smooth pulse controls both processes '
     'and does exactly zero net work. If N of the two donors have converted on average, the '
     'new particles carry a mean energy of E times N, a fraction N/2 of the initial total.',
     710, 58, 494, 10.7, 14.4)
finish_page()

frame(2, 'SCATTERING STRENGTH', 'What changes as the exposure range grows?')
para(116, 'Hold ℓ fixed. Choose the switch-off exposure uniformly between 0 and X. As X '
     'grows without bound, the mean energy share approaches a limit. It exceeds 50% '
     'for 0 < ℓ < 2, returns to 50% at ℓ = 2 and falls below 50% for stronger scattering.',
     151, size=11.7, lead=16.2)

rect(left, 165, 524, 67, ice)
label(58, 186, 'Limiting mean for fixed ℓ > 0', 10.1, B, teal, role='H2')
label(58, 213, '1/2 + (4 − L)(L + 2) / [4(L² + 16)]', 16.7, T, teal, role='Formula')
line(305, 177, 305, 220, '#A3CEC2')
para(185, 'Here L = ℓ². The peak is 63.514% at ℓ ≈ 0.806. '
     'The mean then falls, approaching 25% for very strong scattering.',
     216, 319, 235, 10.6, 14.7)

label(left, 261, 'How the average depends on scattering', 17.3, T, role='H2')
link(458, 260, 'Exact solution', STUDY+'resonant.md')
with marked('Figure', alt='The mean at exactly zero scattering is 50 percent. The curve for '
            'positive scattering starts at an open point at 62.5 percent, peaks at 63.514 percent, '
            'crosses 50 percent at two and approaches 25 percent at very high strength.'):
    x0, x1, top, bottom = 82, 554, 286, 409
    X = lambda s: x0+float(s)*(x1-x0)/5
    Y = lambda f: bottom-(float(f)-.2)*(bottom-top)/.5
    for v in (20, 30, 40, 50, 60, 70):
        y = Y(v/100)
        line(x0, y, x1, y, rule)
        label(x0-9, y+3.2, f'{v}%', 9.2, B if v == 50 else S, gray, 'right')
    for s in range(6):
        x = X(s)
        line(x, top, x, bottom)
        label(x, bottom+16, str(s), 9.7, B if s in (0, 2) else S, gray, 'center')
    label((x0+x1)/2, bottom+35, 'Scattering strength relative to conversion, ℓ', 9.8, B, gray, 'center')
    trace([(x0, Y(.5)), (x1, Y(.5))], rust, 1.35, True)
    trace([(X(s), Y(f)) for s, f in mean_curve], teal, 2.15)
    dot(X(0), Y(.625), teal, True)
    dot(X(0), Y(.5), rust)
    dot(X(peak), Y(average(peak)), teal)
    dot(X(2), Y(.5), teal)
    label(X(.085), Y(.625)+15, '62.5% limit', 9.5, B, teal)
    label(X(.085), Y(.5)+15, '50% at zero', 9.5, B, rust)
    label(X(2)+8, Y(.5)-9, '50% at ℓ = 2', 9.5, B, teal)
    label(X(5)-7, Y(.5)-9, 'No scattering', 9.5, B, rust, 'right')

label(left, 471, 'Why does the curve jump at zero?', 17.2, T, role='H2')
para(491, 'At ℓ = 0 the share is sin² x, with a limiting mean of 50%. Weak scattering adds a slow oscillation '
     'whose period grows as 1/ℓ. Its effect vanishes over any fixed range as ℓ approaches zero. Let X '
     'grow without bound first, then take ℓ toward zero, and the mean tends to 62.5%. This jump '
     'requires equal conversion strengths.', 536, size=10.8, lead=14.6)
para(540, 'If ℓ shrinks as X grows with u = √2 ℓX fixed and positive, the mean tends to 5/8 − sin(u)/(8u). '
     'At u = 3π/2 this gives 65.153%, above every limit for fixed ℓ when donor couplings are equal. It requires '
     'coherent evolution over increasingly long pulses.',
     577, size=10.8, lead=14.8, color=ink)

label(left, 598, 'How two donors lead to four states', 17.1, T, role='H2')
link(432, 597, 'Momentum model', STUDY+'shell.md')
para(619, 'Initially there are no new particles. The two ways to convert one donor combine into '
     'one symmetric state. Converting the other donor gives a third state. Scattering both '
     'fermions gives a fourth. In units of the conversion strength, successive couplings are '
     '√2, √2 and ℓ. At small x the first change in energy share due to scattering is −ℓ²x⁶/45.',
     665, size=10.8, lead=14.8)

rect(left, 680, 524, 42, ivory)
para(697, 'The model describes reversible energy transfer. It gives no evidence of thermalization, '
     'a temperature rise or a higher-dimensional origin of the Big Bang.', 712,
     58, 494, 10.5, 14.1, ink)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
