"""Rebuild the two-page brief from the neighboring study's B grid."""
from contextlib import contextmanager
from math import exp, factorial
from pathlib import Path
from runpy import run_path
import os

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
from scipy.sparse import csr_matrix, diags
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
STUDY = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_MEMORY_20261215/'
SITE = 'https://maldonado-research.github.io/HDblast/memory/'
ARCHIVE = 'https://doi.org/10.5281/zenodo.17088132'
source = run_path(str(HERE.parent/'HDBLAST_TRANSFER_20261215/grid.py'))
states, convert, scatter = source['graph']('B')
energy, counts, delta = source['measurements']('B', 1.)
# Expected pair count, energy in daughters, donor loss, reservoir draw.
obs = np.column_stack((counts[1], energy[1:].sum(0), energy[0, 0]-energy[0], delta))
assert obs.shape == (331, 4) and abs(obs[0]).max() < 1e-13
assert abs(obs[:, 1]-obs[:, 2]-obs[:, 3]).max() < 1e-13
assert delta.max() < 20

# Poisson uniformization. The auxiliary step has rate two, strictly
# larger than any exit rate. The first omitted term times a geometric
# bound controls the weight left out on the entire interval [0,5].
K = 64
times = np.arange(321)/64
chosen = 31*8
assert times[chosen] == 31/8 and times[-1] == 5
mu = 2*times
weights = np.empty((len(mu), K+1))
weights[:, 0] = np.exp(-mu)
for j in range(1, K+1):
    weights[:, j] = weights[:, j-1]*mu/j
tail = exp(-10)*10**(K+1)/factorial(K+1)/(1-10/(K+2))
assert tail < 1e-28 and np.max(abs(weights.sum(1)-1)) < 1e-14


def jump_law(h, sizes, threshold):
    """Return a column stochastic matrix and the initial exit rate.

    A positive threshold keeps the label fixed. At zero threshold
    average over the newly sampled matching at each attempt.
    """
    i, j, amp = h.row, h.col, h.data
    rate = 2*amp**2/(1+4*amp**2)
    if threshold:
        rate *= (sizes[i] >= threshold) & (sizes[j] >= threshold)
    else:
        rate *= np.minimum(1., sizes[j]/sizes[i])
    out = np.bincount(i, weights=rate, minlength=len(sizes))
    P = csr_matrix((rate/2, (j, i)), shape=h.shape) + diags(1-out/2)
    assert P.data.min() >= 0 and np.max(abs(P.sum(axis=0)-1)) < 1e-14
    return P, out[0]


def moments(P):
    prob = np.zeros(len(states))
    prob[0] = 1
    series = np.empty((K+1, obs.shape[1]))
    for j in range(K+1):
        series[j] = prob @ obs
        prob = P @ prob
    assert abs(prob.sum()-1) < 1e-13 and prob.min() >= 0
    return series


def dynamics(h, sizes):
    """Group aligned labels with identical sets of available states."""
    n = sizes[0]
    P, fresh_exit = jump_law(h, sizes, 0)
    fresh = moments(P)
    aligned = np.zeros_like(fresh)
    survival = np.zeros_like(times)
    first_step = np.zeros(len(states))
    lower = 0
    for upper in np.unique(sizes[sizes <= n]):
        R, aligned_exit = jump_law(h, sizes, upper)
        mass = (upper-lower)/n
        aligned += mass*moments(R)
        survival += mass*np.exp(-aligned_exit*times)
        first_step += mass*R.getcol(0).toarray().ravel()
        lower = upper
    assert lower == n
    assert np.max(abs(first_step-P.getcol(0).toarray().ravel())) < 1e-14
    d = sizes[convert[0].indices].min()
    p = d/n
    assert abs(fresh_exit-(5*p/3+7*(1-p)/6)) < 1e-14
    assert np.max(abs(survival-p*np.exp(-5*times/3)-(1-p)*np.exp(-7*times/6))) < 1e-14
    return np.array([weights @ series for series in (aligned, fresh)])


results = {}
for n, d in ((16, 14), (64, 58), (400, 361)):
    sizes = np.rint(n*((20-delta)/20)**2).astype(int)
    assert sizes[0] == n and sizes.min() > 0 and sizes[convert[0].indices].min() == d
    on = dynamics((convert+scatter).tocoo(), sizes)
    off = dynamics(convert.tocoo(), sizes)
    change = on-off
    assert abs(change[:, :, 1]-change[:, :, 2]-change[:, :, 3]).max() < 1e-12
    assert (change[:, 64, 1] < 0).all() and (change[:, -1, 1] > 0).all()
    assert (change[:, chosen, 0] > 0).all()
    assert change[0, chosen, 1] > 0 > change[1, chosen, 1]
    results[n] = change

# Instantaneous first exit rates, conditional on no jump up to time t.
p = 361/400
fast = p*np.exp(-5*times/3)
slow = (1-p)*np.exp(-7*times/6)
aligned_rate = (5*fast/3+7*slow/6)/(fast+slow)
fresh_rate = 5*p/3+7*(1-p)/6
assert abs(aligned_rate[0]-fresh_rate) < 1e-14
assert np.all(np.diff(aligned_rate) < 0)
assert round(100*slow[-1]/(fast[-1]+slow[-1]), 2) == 56.82
assert round(100*(fast[-1]+slow[-1]), 3) == .050
assert round(fresh_rate, 3) == 1.618 and round(aligned_rate[-1], 3) == 1.383
assert tuple(np.round(results[400][:, chosen, 1], 5)) == (.01162, -.01344)


title = 'Can a reservoir’s memory reverse energy transfer?'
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
paper.setSubject('Energy accounting and hidden reservoir labels on a finite momentum grid')
paper.setDateFormatter(lambda *args: 'D:20261215184700Z')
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
    label(left, 88, heading, 25.1 if page == 1 else 25.2, T, role='H1')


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


def signed(v, digits=5):
    return f'{float(v):+.{digits}f}'.replace('-', '−')


def key(y, title):
    label(left, y, title, 10, B, gray)
    trace([(329, y-3), (352, y-3)], teal, 2.1)
    label(359, y, 'Aligned', 9.9, B, teal)
    trace([(439, y-3), (462, y-3)], rust, 1.8, True)
    label(469, y, 'Fresh', 9.9, B, rust)


frame(1, 'ENERGY TRANSFER', title)
para(116, 'It can reverse the effect of scattering. Each of two donors can convert into a boson and '
     'a fermion. The two fermions can scatter into other species. Both reactions are reversible. '
     'A reservoir starts with 20 energy units and supplies or absorbs the difference.',
     150, size=11.7, lead=16.2)

rect(left, 165, 524, 66, ice)
label(58, 185, 'Opposite effects throughout', 10.2, B, teal, role='H2')
label(58, 213, '3.75 ≤ t ≤ 4', 20.1, B, teal)
line(227, 177, 227, 219, '#A3CEC2')
para(184, 'Scattering raises the mean energy in the new particles with '
     'aligned reservoir labels and lowers it with fresh pairings. This '
     'holds for every initial label count n ≥ 16 in this model.',
     216, 241, 313, 10.5, 14.7)

label(left, 261, 'Each curve crosses zero exactly once after t = 0', 17.5, T, role='H2')
link(483, 260, 'Read the proof', STUDY+'crossing.md')
para(283, 'ΔE is the mean energy in the new particles with scattering on minus the mean with scattering off. '
     'The aligned curve turns positive between 1 and 3.75. The fresh curve does so between 4 and 5.',
     299, size=10.8, lead=15.1)

with marked('Figure', alt='Change in expected daughter energy with 400 initial labels from time zero '
            'to five. Both results are negative at one. At time 3.875 the aligned result is plus '
            '0.01162 and the fresh result is minus 0.01344. At five both are positive.'):
    key(326, 'Energy change ΔE in model units, n = 400')
    x0, x1, top, bottom = 87, 552, 344, 494
    X = lambda t: x0+(x1-x0)*t/5
    Y = lambda y: (top+bottom)/2-y*(bottom-top)/.16
    rect(X(3.75), top, X(4)-X(3.75), bottom-top, '#D7EEE7')
    for v in (-.08, -.04, 0, .04, .08):
        y = Y(v)
        line(x0, y, x1, y, gray if v == 0 else rule, 1 if v == 0 else .65)
        label(x0-8, y+3.2, signed(v, 2) if v else '0', 9.4, B if v == 0 else S, gray, 'right')
    for j in range(6):
        x = X(j)
        line(x, top, x, bottom, rule)
        label(x, bottom+16, str(j), 9.5, S, gray, 'center')
    focus = X(times[chosen])
    line(focus, top, focus, bottom, gray, .85)
    label(focus-17, 356, 't = 3.875', 9.5, B, gray, 'right')
    for i, color in enumerate((teal, rust)):
        values = results[400][i, :, 1]
        trace([(X(t), Y(v)) for t, v in zip(times, values)], color, 2.1, bool(i))
        dot(focus, Y(values[chosen]), color, r=3.8)
    label((x0+x1)/2, bottom+33, 'Time t in model units', 9.8, B, gray, 'center')

label(left, 558, 'More pairs, even when they carry less energy', 17.2, T, role='H2')
para(578, 'For every n ≥ 16 and t > 0, scattering raises the expected pair count under both rules. The '
     'table shows changes in pair count ΔN and energy ΔE at t = 3.875, halfway across the shaded interval.',
     594, size=10.7, lead=14.8)
table_data = []
for n, change in results.items():
    a, f = change[:, chosen, :]
    table_data.append(f'For {n} labels the aligned and fresh counts change by {a[0]:.5f} and '
                      f'{f[0]:.5f}. Energy changes by {a[1]:.5f} and {f[1]:.5f}.')
with marked('Figure', alt=' '.join(table_data)):
    rect(left, 606, 524, 26, '#EFF4F4')
    xs = (59, 203, 313, 428, 543)
    shades = (ink, teal, rust, teal, rust)
    for j, name in enumerate(('Labels n', 'Aligned ΔN', 'Fresh ΔN', 'Aligned ΔE', 'Fresh ΔE')):
        label(xs[j], 623, name, 10.4, B, shades[j], 'right' if j else 'left')
    for i, (n, change) in enumerate(results.items()):
        y = 650+i*27
        vals = [str(n)] + [signed(change[k, chosen, j]) for j in (0, 1) for k in (0, 1)]
        for j, value in enumerate(vals):
            label(xs[j], y, value, 10.9, B if j > 2 else S, shades[j] if j > 2 else ink,
                  'right' if j else 'left')
        line(left, y+9, right, y+9)
finish_page()

frame(2, 'RESERVOIR MEMORY', 'What can we learn from waiting for the first jump?')
para(116, 'A jump changes the particle configuration. In this model of 331 configurations, aligned '
     'jumps keep a hidden reservoir label. Fresh pairings draw a new match on each attempt. '
     'A uniformly chosen starting label gives both rules the same initial jump rates.',
     150, size=11.6, lead=16.1)

rect(left, 165, 524, 68, ice)
label(58, 185, 'Aligned labels at the start', 10.1, B, teal, role='H2')
label(58, 214, '361 fast, 39 slow', 17.1, B, teal)
line(227, 177, 227, 221, '#A3CEC2')
para(184, 'Out of 400 labels, 361 allow all six first jumps. Their total '
     'rate is 5/3. The other 39 allow only four jumps, with total rate '
     '7/6. A long wait makes a slow label more likely.',
     216, 241, 313, 10.6, 14.8)

label(left, 263, 'The rate changes among runs still waiting', 17.3, T, role='H2')
link(465, 262, 'Calculation', STUDY+'brief.py')
with marked('Figure', alt='The instantaneous rate of the first jump among runs still waiting '
            'starts at 1.618 per time unit for both rules. It stays constant with fresh pairings '
            'and drops to 1.383 for aligned labels by time five.'):
    key(288, 'First jump rate per time unit, n = 400')
    x0, x1, top, bottom = 81, 550, 306, 431
    X = lambda t: x0+(x1-x0)*t/5
    Y = lambda h: bottom-(h-1.35)*(bottom-top)/.30
    for v in (1.35, 1.45, 1.55, 1.65):
        y = Y(v)
        line(x0, y, x1, y, rule)
        label(x0-8, y+3.2, f'{v:.2f}', 9.3, S, gray, 'right')
    for j in range(6):
        x = X(j)
        line(x, top, x, bottom, rule)
        label(x, bottom+15, str(j), 9.5, S, gray, 'center')
    trace([(X(t), Y(v)) for t, v in zip(times, aligned_rate)], teal, 2.1)
    trace([(x0, Y(fresh_rate)), (x1, Y(fresh_rate))], rust, 1.9, True)
    for h, color, offset in [(fresh_rate, rust, 15), (aligned_rate[-1], teal, -14)]:
        dot(x1, Y(h), color)
        label(x1-8, Y(h)+offset, f'{h:.3f}', 10.2, B, color, 'right')
    label((x0+x1)/2, bottom+32, 'Time t without a jump', 9.7, B, gray, 'center')

para(487, 'Only 0.050% of aligned runs are still waiting at t = 5. Among them the slow labels now '
     'account for 56.82%, up from 9.75% initially. With fresh pairings, a long wait tells us nothing '
     'about which labels will match next.', 518, size=10.7, lead=14.8)

label(left, 548, 'Where the energy goes at t = 3.875', 17.3, T, role='H2')
para(570, 'For n = 400 the donors release more energy and the reservoir supplies less when scattering '
     'is on. The change in energy reaching the new particles is the sum ΔE = ΔL + ΔW.',
     586, size=10.8, lead=14.8)
with marked('Figure', alt='At time 3.875 with 400 initial labels, the aligned change in energy is '
            '0.151757 minus 0.140138 giving 0.011619. With fresh pairings it is 0.162820 minus '
            '0.176265 giving negative 0.013445.'):
    rect(left, 595, 524, 23, '#EFF4F4')
    xs = (58, 242, 405, 547)
    for j, h in enumerate(('Pairing rule', 'Donor loss ΔL', 'Reservoir draw ΔW', 'New particles ΔE')):
        label(xs[j], 611, h, 10.3, B, gray, 'right' if j else 'left')
    for i, (name, color) in enumerate((('Aligned', teal), ('Fresh', rust))):
        y = 635+23*i
        label(xs[0], y, name, 10.6, B, color)
        for j, k in enumerate((2, 3, 1), 1):
            label(xs[j], y, signed(results[400][i, chosen, k], 6), 11, B if j == 3 else S,
                  color if j == 3 else ink, 'right')
        line(left, y+7, right, y+7)
rect(left, 679, 524, 43, ivory)
para(696, 'With fresh pairings, the reduction in reservoir draw exceeds the extra donor loss. This '
     'finite model provides no evidence for a higher-dimensional origin of the Big Bang.',
     712, 58, 494, 10.5, 14.1, ink)
finish_page()
nums = [value for pair in sorted(parents.items()) for value in pair]
root['ParentTree'] = doc.Reference(Dict(dict(Nums=Array(nums))))
root['ParentTreeNextKey'] = len(parents)
paper.save()
