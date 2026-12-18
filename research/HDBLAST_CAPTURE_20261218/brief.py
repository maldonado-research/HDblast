"""Build the three-page collision brief from capture.csv, width.csv and variation.csv."""
from contextlib import contextmanager
from csv import DictReader
from decimal import Decimal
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
    raise SystemExit('Usage: python3 -I -B brief.py [directory with the input CSV files]')
DATA = Path(sys.argv[1]) if len(sys.argv) == 2 else HERE
STUDY = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_CAPTURE_20261218'
SITE = 'https://maldonado-research.github.io/HDblast/capture/'


def read_capture():
    cases = {(beam,h):{} for beam in ('packet', 'center') for h in (0, .00125)}
    with (DATA/'capture.csv').open(encoding='utf-8',newline='') as handle:
        for row in DictReader(handle):
            case = cases[row['beam'], float(row['h'])]
            q = row['quantity']
            a,b = Decimal(row['lower']), Decimal(row['upper'])
            assert q not in case and a.is_finite() and b.is_finite() and a <= b
            assert b-a < Decimal('1e-10')
            if q in ('bound','free','donor','excited'):
                assert f'{a:.4%}' == f'{b:.4%}'
            if q in ('loss','bound_energy','free_energy'):
                assert f'{a:.6f}' == f'{b:.6f}'
            case[q] = float((a+b)/2)
    for case in cases.values():
        assert all(0 <= case[q] <= 1 for q in ('R','T','excited','bound','free','donor'))
        assert isclose(case['R']+case['T']+case['excited'], 1., abs_tol=1e-8)
        assert isclose(case['bound']+case['free'], case['excited'], abs_tol=1e-8)
        assert isclose(case['bound_energy']+case['free_energy'], case['loss'], abs_tol=1e-8)
        assert 0 < case['donor'] < case['bound'] < case['excited'] <= .5
        case['localized'] = case['bound']-case['donor']
        case['outgoing'] = 2.25-case['loss']
    return cases


capture = read_capture()
shifts = (0., .00125)
matched, shifted = packet = [capture['packet',h] for h in shifts]
center = [capture['center',h] for h in shifts]
targets = ('Matched', 'Shifted by ±1%')
with (DATA/'width.csv').open(encoding='utf-8',newline='') as handle:
    widths = {float(row['split']):{q:float(v) for q,v in row.items()} for row in DictReader(handle)}
with (DATA/'variation.csv').open(encoding='utf-8',newline='') as handle:
    spread = {float(row['h']):float(row['bound']) for row in DictReader(handle) if float(row['r'])==.01}
assert set(spread)==set(shifts) and 0 < spread[.00125] < spread[0] < .5
peak = widths[shifts[1]]
assert all(.998 < row['width_ratio'] < 1 for row in widths.values())
title = 'Where does the energy go after a collision?'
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
paper.setSubject('Energy transfer, permanent storage and freely separating pairs after scattering at a fixed target')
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
    assert all(ord(c) in pdfmetrics.getFont(face).face.charWidths for c in value), value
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


def marker(x, y, name, color):
    rect(x, y-7, 10, 10, color)
    label(x+16, y+1.4, name, 10.1, B, color)


def stacked(y, fields, shades, maximum, ticks, show, alt):
    """Use the original scale, including for segments smaller than a screen pixel."""
    rect(left, y, right-left, 133, ice)
    x0, x1 = 159, 539

    def at(v):
        return x0 + (x1-x0)*v/maximum

    with marked('Figure', alt=alt):
        for x, name, shade in zip((61,224,397) if len(shades) == 3 else (166,337),
                                  fields.values(), shades):
            marker(x, y+22, name, shade)
        for v in ticks:
            x = at(v)
            label(x, y+121, show(v), 9.8, S, gray, 'center')
            line(x, y+34, x, y+107, '#AEC5C7', .7)
        for i,(name, row) in enumerate(zip(targets, packet)):
            y0 = y+42+35*i
            label(58, y0+14.5, name, 10.6, B, ink)
            total = 0
            for key, shade in zip(fields, shades):
                x = at(total)
                total += row[key]
                rect(x, y0, at(total)-x, 21, shade)
            assert total <= maximum + 1e-9


assert all(round(100*row['excited'],2) == 47.71 for row in packet)
frame(1, 'QUANTUM SCATTERING', title)
para(115, 'At a precisely tuned coupling, a passing particle excites the target in about 47.71% of '
     'collisions. Raising one donor energy by 1% and lowering the other by 1% barely changes that rate, yet '
     f'cuts the probability of lasting storage from {matched["bound"]:.2%} to {shifted["bound"]:.4%}.',
     149, size=11.7, lead=16.3, color=ink)

label(left, 179, 'One particle meets an empty target', 18.6, T, role='H2')
para(202, 'The fixed target has two internal sites called donors. A particle moving along a line can excite '
     'them with equal and opposite amplitudes. Either donor can convert into a pair. One shared cubic '
     'lattice tracks the pair’s relative position in three dimensions.',
     234, size=11, lead=15.3)
para(257, 'The source particle can reflect or pass through. Either way, it can leave the target empty, '
     'deposit energy in a bound state or produce a freely separating pair. In the bound state the '
     'excitation occupies both the donors and a localized part of the pair field.',
     289, size=11, lead=15.3)

label(left, 320, 'Two ways to leave the target excited', 18.6, T, role='H2')
stacked(334, {'bound':'Lasting storage', 'free':'Freely separating pair'}, (teal, rust), .5,
        [i/10 for i in range(6)], lambda x:f'{x:.0%}',
        f'Probabilities per incoming particle. At matching, storage is {matched["bound"]:.4%} and '
        f'free separation is {matched["free"]:.4%}. After opposite one-percent shifts, storage is '
        f'{shifted["bound"]:.4%} and free separation is {shifted["free"]:.4%}.')
table(479, 26, 24, ['Donor energies', 'Any excitation', 'Stored', 'Free pair', 'On donors'],
      [[name, f"{row['excited']:.4%}", f"{row['bound']:.4%}", f"{row['free']:.4%}",
        f"{row['donor']:.4%}"] for name,row in zip(targets,packet)],
      (53, 247, 347, 450, 558), {2:teal,3:rust})
para(574, 'Each percentage refers to all incoming particles. The incident energy is uniform from 2.24 to '
     '2.26 in model units. We count both outgoing directions. Total excitation agrees to the digits '
     'shown. The shifted storage segment is too small to see at this scale.',
     605, size=10.8, lead=15)

rect(left, 624, right-left, 95, ice)
label(58, 646, 'What a donor measurement misses', 16.6, T, role='H2')
para(668, 'The last column counts the part of storage visible on the donors at late times. With matching '
     f'energies, the donors account for {matched["donor"]:.2%} of incidents and the localized pair '
     f'component for another {matched["localized"]:.2%}. The source particle escapes in both cases. '
     'Storage refers to localization in the pair’s relative coordinate.',
     709, 58, 496, 10.6, 14.2, ink)
finish_page()

frame(2, 'ENERGY BALANCE', 'Nearly the same loss, two different outcomes')
para(115, f'The incoming particle starts with a mean kinetic energy of 2.25 and gives up about '
     f'{matched["loss"]:.4f} units in either case. With matched donors, the bound state stores '
     f'{matched["bound_energy"]:.4f} units per incident particle. With shifted donors, a freely '
     'separating pair carries away almost all the transferred energy.', 149,
     size=11.7, lead=16.3, color=ink)

label(left, 180, 'Mean energy per incoming particle', 18.6, T, role='H2')
stacked(194, {'outgoing':'Outgoing particle', 'bound_energy':'Stored in target', 'free_energy':'Free pair'},
        (blue, teal, rust), 2.25, (0,.45,.9,1.35,1.8,2.25), lambda x:f'{x:.2f}',
        f'Each bar totals 2.25. At matching the stored energy is {matched["bound_energy"]:.6f} and '
        f'the free pair carries {matched["free_energy"]:.6f}. After shifting, the stored energy is '
        f'{shifted["bound_energy"]:.6f} and the free pair carries {shifted["free_energy"]:.6f}.')
table(339, 26, 24, ['Donor energies', 'Outgoing', 'Energy lost', 'Stored', 'Free pair'],
      [[name, *(f'{row[q]:.6f}' for q in ('outgoing','loss','bound_energy','free_energy'))]
       for name,row in zip(targets, packet)], (53, 234, 341, 451, 558), {1:blue,3:teal,4:rust})
para(435, 'The last two columns include the one-unit energy offset for excitation and sum to the loss '
     'before rounding. For a beam at the single energy 2.25, the stored energies per incident particle '
     f'are {center[0]["bound_energy"]:.6f} for matched donors and {center[1]["bound_energy"]:.6f} for shifted donors.',
     466, size=10.9, lead=15.2)

label(left, 499, 'How the collision works', 18.6, T, role='H2')
para(522, 'The particle arrives from the left with kinetic operator −∂²/∂x². At x = 0, a reversible '
     'coupling of strength 2 connects the vacuum to the donor state (D₁ − D₂) / √2. The spatially odd '
     'part of the wave carries half the probability and vanishes at the contact, limiting excitation to 50%.',
     553, size=10.9, lead=15.1)
para(575, 'Before the common offset the donor energies are 0.125 ± h, with h = 0 for matching and '
     'h = 0.00125 for the shifted case. The donors couple to neighboring lattice sites with squared '
     'strength g² = 0.06. The hopping strength is J = 0.08.',
     606, size=10.9, lead=15.1)
rect(left, 625, right-left, 94, ice)
label(58, 647, 'The large contrast depends on precise tuning', 16.6, T, role='H2')
para(669, 'The main calculation sets g² / (6J) exactly to 0.125. In a separate test, this ratio varies uniformly '
     'by ±1% across trials and stays fixed during each collision. The estimated storage probabilities '
     f'then average {spread[0]:.2%} for matched donors and {spread[.00125]:.2%} for shifted donors.',
     710, 58, 496, 10.6, 14.2, ink)
finish_page()

frame(3, 'TIME AND RESOLUTION', 'Why a narrow peak can resemble storage')
para(115, 'With matched donors, the opposite conversion amplitudes cancel at zero pair momentum. At '
     'the chosen coupling, a bound state sits at the bottom of the pair band. Splitting the donor '
     'energies replaces that state with a narrow peak of states that eventually disperse.',
     149, size=11.7, lead=16.3, color=ink)

label(left, 180, 'A smaller energy split gives a narrower peak', 18.6, T, role='H2')
hs = sorted(widths)
assert len(hs) == 5 and all(isclose(y,2*x) for x,y in zip(hs,hs[1:]))
gamma = peak['halfwidth']/(peak['width_ratio']*shifts[1]**3)
assert round(gamma,4) == 46.9041
rect(left,195,right-left,159,ice)


def peak_x(h):
    return 96 + 195*log10(h/hs[0])/log10(16)


def peak_y(width):
    return 316 - 22*(10+log10(width))


with marked('Figure', alt='Both axes use logarithmic scales. The half-splitting h is shown in '
            'millionths. Energy half-widths are ' +
            ', '.join(f'{widths[h]["halfwidth"]:.5g} at h = {h:g}' for h in hs) +
            '. The comparison line is proportional to h cubed.'):
    label(58,215,'Half-width in energy units',10.3,B,gray)
    for i in range(5):
        y = peak_y(10**(i-10))
        label(75,y+3.2,'10',9.6,S,gray,'right')
        label(75.5,y-.7,f'−{10-i}',7.9,S,gray)
        line(96,y,291,y,'#A9BEC4',.65)
    for h in hs:
        x = peak_x(h)
        line(x,228,x,316,'#A9BEC4',.65)
        label(x,330,f'{h*1e6:g}',9.1,S,gray,'center')
    label(193.5,346,'Half-split h in millionths',9.6,B,gray,'center')
    line(96,peak_y(gamma*hs[0]**3),291,peak_y(gamma*hs[-1]**3),rust,1.5)
    for h in hs:
        symbol(peak_x(h),peak_y(widths[h]['halfwidth']),teal,radius=4)
line(323,208,323,341)
label(337,217,'A cubic dependence',16.4,T,role='H2')
para(239, 'Each step to the right doubles h. Each step up multiplies the width by ten. The dots give '
     'calculated half-widths. The line shows the small-split prediction.', 298,
     337, 215, 10.5, 13.8)
label(337,317,'Half-width ≈ 46.9041 h³',12.2,B,rust)
label(337,337,'Halving h cuts the width about eightfold.',10.3,S,gray)
para(377, 'At h = 0.00125 the resonance lies about '
     f'{1e6*peak["E0"]:.3f} millionths of an energy unit above the band edge. Its '
     f'half-width is about {1e6*peak["halfwidth"]:.4f} millionths. A separate bound state below the '
     'band accounts for the small amount of permanent storage in this case.', 408, size=10.8, lead=15.2)

label(left,440,'How long does a donor signal last?',18.6,T,role='H2')
para(462,'Use the same uniform incident packet with all energies in phase at the contact at time zero. '
     'For fixed T > 0, observe the donors at time t = T / h³. As h approaches zero from above, '
     'their total probability per incident particle approaches the following limit.',493,size=10.8,lead=15)
label(306,521,f'{matched["donor"]:.6f} × exp(−{2*gamma:.4f} T)',16.3,B,teal,'center')
para(545,'Taking the long-time limit first and then letting h approach zero gives zero. Matching first '
     f'and then waiting gives {matched["donor"]:.4%}. The scaling limit carries no error guarantee at a fixed split.',
     563,size=10.7,lead=14.7)
sigma = .01
assert shifts[1]**2*(.845+.139/sigma+.0415/sigma**2) < .000672
rect(left,579,right-left,79,ice)
label(58,600,'What a momentum detector can miss',16.6,T,role='H2')
para(619,'Measure the outgoing particle’s signed momentum with additive Gaussian noise of standard '
     'deviation 0.01. Between our two targets, the probability of any set of readings changes by less '
     'than 0.0672 percentage points. This bound can weaken with finer resolution.',649,
     58,496,10.6,14.2,ink)
para(680,'The fixed target can absorb momentum, so the model conserves energy but lacks total momentum '
     'conservation. This calculation establishes no thermalization, plasma formation or astronomical event.',
     697,size=10.6,lead=14.6)
label(left,719,'AI assisted with the analysis and writing. This study has had no independent external review.',
      9.5,S,gray)
finish_page()

nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
