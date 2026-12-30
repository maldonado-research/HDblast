"""Rebuild the illustrated report with Python 3.12 and Matplotlib 3.10.8.

Keep HDBLAST_BACKSCATTER_20261230 alongside this study for the earlier
four-parameter comparison and charge quadratures.
"""
import csv
from math import ceil, floor, log2
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
PRIOR = ROOT.parent / 'HDBLAST_BACKSCATTER_20261230'
SITE = 'https://maldonado-research.github.io/HDblast/arrival/#crosscones'
REPO = 'https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_CROSSING_20261230/'
TITLE = 'How reflected light can reverse the recoil of its source'
INK, GRAY, TEAL, RUST = '#103348', '#47616E', '#00655C', '#AA3D13'
RULE, MINT, PEACH = '#C8DAD9', '#E7F4F1', '#FCEDE5'
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'text.color': INK,
                     'axes.labelcolor': INK, 'xtick.color': GRAY, 'ytick.color': GRAY})


def rows(file):
    with (ROOT / file).open() as handle:
        return list(csv.DictReader(handle))


def column(data, key):
    return [float(d[key]) for d in data]


def signed(x):
    return f'{float(x):+.6f}'.replace('-', '−')


def exp_text(x, places=2):
    mantissa, power = f'{float(x):.{places}e}'.split('e')
    return mantissa + ' × 10' + str(int(power)).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))


def put(x, y, s, size=9.9, c=INK, bold=False, **kw):
    fig.text(x, y, s, va='top', color=c, weight='bold' if bold else 'normal',
             linespacing=1.42, fontsize=size, **kw)


def line(y):
    fig.add_artist(Line2D([.085, .915], [y, y], lw=.9, color=RULE, transform=fig.transFigure))


def box(x, y, width, height, color):
    fig.add_artist(Rectangle((x, y), width, height, transform=fig.transFigure,
                             color=color, lw=0))


def section(y, label):
    put(.085, y, label, 12, TEAL, True)


def note(y, label):
    put(.085, y, label, 9.15, GRAY)


def takeaway(label):
    put(.085, .126, label, 9.05, RUST, True)


def band(y, label):
    box(.085, y-.035, .83, .055, MINT)
    put(.5, y+.001, label, 10, TEAL, True, ha='center')


def row(y, label, cells, ends=(.485, .695, .903), bold=False, color=INK, size=9.55):
    put(.094, y, label, size, color, bold)
    for x, entry in zip(ends, cells, strict=True):
        put(x, y, entry, size, color, bold, ha='right')


def page(label, title, summary, path):
    global fig
    num = pdf.get_pagecount()+1
    fig = plt.figure(figsize=(8.27, 10.8))
    put(.085, .947, 'HDBLAST    /    '+label, 9.5, TEAL, True)
    put(.915, .947, f'30 DECEMBER 2026     /     {num} OF {len(PAGES)}', 9.5, GRAY, True, ha='right')
    line(.913)
    put(.082, .89, title, 18.2, INK, True)
    put(.085, .807 if num == 1 else .836, summary, 10)
    line(.067)
    put(.085, .051, 'Ricardo Maldonado    /    AI-assisted theoretical and numerical study', 8.3, GRAY)
    put(.774, .051, 'Study files', 8.3, TEAL, True, ha='right', url=REPO+path)
    put(.915, .051, 'Interactive', 8.3, TEAL, True, ha='right', url=SITE)


def axes(bounds):
    ax = fig.add_axes(bounds)
    ax.spines[:].set_visible(False)
    ax.grid(axis='y', color=RULE, lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6, labelsize=9)
    ax.tick_params(which='minor', length=0)
    return ax


def save():
    fig.canvas.draw()
    for txt in fig.texts:
        bbox = txt.get_window_extent().transformed(fig.transFigure.inverted())
        assert .078 <= bbox.x0 and bbox.x1 <= .922, (txt.get_text(), bbox.x0, bbox.x1)
    pdf.savefig(fig)
    plt.close(fig)


runs, paths = rows('runs.csv') + rows('extra.csv'), rows('paths.csv')
wave = {d['run']: d for d in rows('waves.csv')}


def series(case):
    return sorted([r for r in runs if r['case'] == case], key=lambda r: int(r['steps']))


def last(case):
    return series(case)[-1]


def steps(r):
    return f"{int(r['steps']):,}"


def recoil():
    a, b = last('A'), last('B')
    assert steps(a) == steps(b)
    assert float(a['y']) < 0 < float(b['y'])
    gap = 100*(1-float(b['energy'])/float(a['energy']))
    assert 0 < gap < .1
    page('TWO RETURN DIRECTIONS', TITLE.replace(' the recoil', '\nthe recoil'),
         'An inner shell sends light to an expanding outer shell in five dimensions. The outer\n'
         'shell reflects half the energy. Two ways of distributing that light over angles give the\n'
         'same local stress per unit incident intensity. The inner shell ends up moving inward in\n'
         'one simulation and outward in the other.', 'README.md')
    section(.701, 'The emitter changes direction late in the pulse')
    note(.668, 'Positive velocity means outward motion. Each curve samples a 4,128-step run every 0.002.')
    ax = axes([.184, .441, .665, .184])
    ax.axhline(0, color=GRAY, lw=1)
    for case, color, style in [('A', RUST, '-'), ('B', TEAL, '--')]:
        data = [r for r in paths if r['case'] == case]
        times, ys = column(data, 'u'), column(data, 'y')
        assert len(times) == 259 and times[-1] == .516
        assert abs(ys[-1]-float(last(case)['y'])) < 1e-6
        ax.plot(times, ys, style, lw=2, color=color)
        ax.plot(times[-1], ys[-1], 'o', color=color, ms=5, clip_on=False)
        ax.text(.521, ys[-1], case, color=color, fontsize=10, weight='bold', va='center')
    ax.set(xlim=(.36, .516), ylim=(-.026, .021), xticks=[.36, .40, .44, .48, .516],
           yticks=[-.02, -.01, 0, .01, .02])
    ax.set_ylabel('Emitter velocity', labelpad=8, size=9.4)
    ax.set_xlabel('Emitter proper time in AdS units', labelpad=7, size=9.4)
    section(.358, 'At emitter age 0.516')
    note(.325, f'{steps(a)} steps per run    /    The net deposit counts both receiver faces per unit solid angle.')
    row(.284, 'Mixture', ['First return age', 'Net deposit', 'Final velocity'], bold=True, color=GRAY)
    line(.256)
    for y, r, desc, c in [(.239, a, 'A    Inward', RUST), (.201, b, 'B    Outward', TEAL)]:
        row(y, desc, [f"{float(r['first1']):.6f}", f"{float(r['energy']):.7f}", signed(r['y'])],
            bold=True, color=c)
    line(.17)
    takeaway(f'The deposit falls by {gap:.3f}% from A to B. The later front in B changes when the\n'
             'emitter feels the returning light. Both shells and the light contribute to gravity.')
    save()


def moments():
    page('THE REFLECTION RULE', 'Which directions carry the energy?',
         'In the receiver frame, each cone contains light with the same inward normal speed μ.\n'
         'A value of 1 means straight inward. Smaller values put more motion along the surface.\n'
         'Each share is a fraction of the reflected energy. All particles travel at light speed.',
         'evolution.md')
    section(.75, 'Two cones leave together')
    row(.708, 'Mixture', ['Slower μ', 'Its share', 'Faster μ', 'Its share'],
        ends=(.376, .547, .732, .903), bold=True, color=GRAY)
    line(.68)
    for y, case, lo, frac, hi, rest, color in [
            (.662, 'A', .50, '1 / 4', 1., '3 / 4', RUST),
            (.624, 'B', .20, '1 / 28', .9, '27 / 28', TEAL)]:
        data = last(case)
        assert abs(float(data['mu0'])-lo) < 1e-12 and abs(float(data['mu1'])-hi) < 1e-12
        row(y, case, [f'{lo:.2f}', frac, f'{hi:.2f}', rest], (.376, .547, .732, .903), True, color)
    line(.592)
    put(.085, .574,
        'Normal pressure depends on the mean inward speed. Density depends on the mean\n'
        'reciprocal speed because a shallow ray takes longer to cross a thin layer. Both mixtures\n'
        'give 7/8 and 5/4 respectively. With radial incidence and half the light reflected, the\n'
        'following ratios to incident intensity agree even if the intensity histories differ.')
    box(.085, .425, .83, .058, MINT)
    row(.463, 'Density    13/8', ['Net flux    1/2', 'Normal pressure    23/16', 'Each tangent    1/16'],
        (.442, .699, .902), True, TEAL, 8.85)
    section(.393, 'Six mixtures with the same two averages')
    note(.36, 'Only the faster front reaches the emitter by age 0.516. The power at the front itself is zero.')
    ends = (.299, .445, .611, .775, .903)
    row(.321, 'Faster μ', ['Slower μ', 'Slow share', 'First return', 'Final velocity', 'Steps'],
        ends, True, GRAY, 9.25)
    line(.294)
    for i, case in enumerate(('B', 'T92', 'T94', 'T96', 'T98', 'A')):
        d = last(case)
        p, lo, hi = (float(d[k]) for k in ('share', 'mu0', 'mu1'))
        assert abs(p*lo+(1-p)*hi-7/8) < 1e-12
        assert abs(p/lo+(1-p)/hi-5/4) < 1e-12
        assert float(d['first0']) == -1 and float(d['first1']) > 0
        color = {'B': TEAL, 'A': RUST}.get(case, INK)
        row(.281-i*.0239, f'{hi:.2f}' + (f'    {case}' if len(case) == 1 else ''),
            [f'{lo:.4f}', f'{100*p:.2f}%', f"{float(d['first1']):.6f}", signed(d['y']), steps(d)],
            ends, len(case) == 1, color, 9.25)
    assert float(last('lower')['y']) > 0 > float(last('upper')['y'])
    takeaway('Two additional runs at 8,256 steps give opposite signs at faster speeds 0.9379\n'
             'and 0.9380. These samples cannot establish a unique reversal point.')
    save()


def clock():
    page('CLOCKS', 'The receiver clock gives an earlier clue',
         'Pair each outgoing light signal with its arrival at the receiver. The ratio C of receiver\n'
         'time to emitter time measures how far apart successive arrivals are. Before any light\n'
         'gets back to the emitter, the two mixtures already give different clock rates.', 'clock.md')
    section(.75, 'The clock rate in A pulls ahead of B')
    note(.718, 'Full gravity calculation    /    4,128 steps    /    fractional increase relative to B')
    a, b = ([r for r in paths if r['case'] == c and float(r['u']) <= .22] for c in 'AB')
    u = column(a, 'u')
    assert u == column(b, 'u') and u[-1] < float(last('A')['first1'])
    gain = [1e6*(x/y-1) for x, y in zip(column(a, 'C'), column(b, 'C'), strict=True)]
    assert round(gain[u.index(.2)], 2) == 14.86
    ax = axes([.16, .488, .734, .194])
    ax.fill_between(u, gain, 0, color=MINT)
    ax.plot(u, gain, color=TEAL, lw=2)
    ax.plot(.20, gain[u.index(.2)], 'o', color=TEAL, ms=5.5)
    ax.annotate('14.86 parts per million', xy=(.20, gain[u.index(.2)]), xytext=(.095, 18),
                arrowprops=dict(arrowstyle='-', color=TEAL, lw=.9), color=TEAL,
                size=9.3, weight='bold')
    ax.set(xlim=(0, .22), ylim=(0, 23), xticks=[0, .04, .08, .12, .16, .20],
           yticks=[0, 5, 10, 15, 20])
    ax.set_ylabel('Parts per million', labelpad=8, size=9.4)
    ax.set_xlabel('Emitter proper time in AdS units', labelpad=7, size=9.4)
    section(.406, 'Why matching two averages leaves room for a difference')
    put(.085, .37,
        'The rays spread through the gap differently. This changes the gravitational field that\n'
        'sets the clock rate. Near a smooth launch, the first difference depends on the reflected\n'
        'average of (1 − μ)² / (1 + μ). This average is larger in A by exactly 1/57.')
    put(.085, .284,
        'In a separate calculation we let a weak pulse grow linearly or quadratically from zero.\n'
        'The table compares the first-order clock response with its leading prediction at two\n'
        'early times U on a vacuum background. The ratios approach one as U decreases.', 9.7)
    data = rows('clock.csv')
    row(.205, 'Power at launch', ['Predicted rise', 'Ratio at 0.001', 'Ratio at 0.0001'],
        bold=True, color=GRAY)
    line(.178)
    for y, n, label, law in [(.165, '1', 'Linear', 'U⁴'), (.14, '2', 'Quadratic', 'U⁵')]:
        check = [d for d in data if d['N'] == n and float(d['U']) >= .0001]
        assert column(check, 'U') == [.001, .0001]
        row(y, label, [law, *(f"{float(d['ratio']):.6f}" for d in check)])
    put(.085, .099, 'The weak-pulse check tests the earliest growth. It gives no error bound at later ages.', 9.1, RUST, True)
    save()


def gravity():
    full, cut = series('full'), series('omitted')
    assert [steps(d) for d in full] == [steps(d) for d in cut] == ['1,032', '2,064', '4,128', '8,256']
    assert all(float(d['share']) == float(d['f']) == float(d['mu0']) == .5 and
               float(d['mu1']) == 1 for d in full+cut)
    page('GRAVITY', 'What detects a missing interaction?',
         'Where two cones overlap, each changes the other’s momentum through gravity. These\n'
         'changes cancel in the sum over radial momentum. To test the solver, we deliberately\n'
         'removed this interaction from the momentum equation while keeping both radial\n'
         'gravity constraints. The mass balance at the receiver reveals the omission.', 'evolution.md')
    section(.727, 'Refining the grid separates the two calculations')
    note(.695, 'Half the incident energy returns, divided equally between μ = 0.5 and μ = 1.')
    ax = axes([.185, .476, .68, .171])
    ax.set_yscale('log')
    for data, color, marker, label in [(cut, RUST, 's', 'Interaction removed'),
                                        (full, TEAL, 'o', 'Full equations')]:
        ys = [abs(q) for q in column(data, 'mass')]
        ax.plot(range(4), ys, marker=marker, ms=5.5, lw=1.8, color=color)
        ax.text(1.45, ys[1]*(.24 if data is cut else 1.6), label, color=color,
                ha='center', fontsize=9.2, weight='bold')
    ax.set(xlim=(-.1, 3.1), ylim=(6e-9, 3e-4), yticks=[1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
    ax.set_xticks(range(4), [steps(d) for d in full])
    ax.set_ylabel('Absolute final mass error', labelpad=7, size=9.4)
    ax.set_xlabel('Time steps', labelpad=7, size=9.4)
    section(.396, 'Three checks on the 8,256-step runs')
    note(.363, 'The last row tests the relation between the departure clock rate and neighboring ray paths.')
    ends = (.663, .9)
    row(.322, 'Error', ['Full equations', 'Interaction removed'], ends, True, GRAY)
    line(.294)
    for y, key, label in [(.28, 'momentum', 'Maximum radial momentum error'),
                          (.247, 'mass', 'Absolute final mass error'),
                          (.214, 'action', 'Maximum relative clock error')]:
        row(y, label, [exp_text(abs(float(d[-1][key]))) for d in (full, cut)], ends)
    line(.186)
    predicted, found = (float(cut[-1][key]) for key in ('badMass', 'mass'))
    assert 0 < predicted-found < 1e-8
    put(.085, .16,
        'The mass error compares the mass parameter from the radial constraints with the\n'
        'value from the receiver’s balance law. The spread of directions predicts a positive\n'
        f'excess of {predicted:.9f} when the interaction is removed. We find {found:.9f}.',
        9.65, RUST, True)
    save()


def sources():
    page('SOURCE HISTORIES', 'How much depends on the launch?',
         'The main comparison replays the power, pressure ratio and charge rate from a scalar\n'
         'wave simulation with the direct drive off. We tested three drive settings at three grid\n'
         'resolutions. Each source history supplies the same input to both particle mixtures.',
         'runs.csv')
    section(.748, 'The gap persists when both emitters move outward')
    note(.714, 'Final radial velocity    /    source data from 1,280 cells    /    4,128 particle steps')
    ax = axes([.237, .486, .638, .192])
    ax.grid(visible=False)
    ax.axvline(0, color=GRAY, lw=.9)
    ax.set(xlim=(-.00555, .01045), ylim=(-.45, 2.55), xticks=[-.004, 0, .004, .008])
    ax.set_yticks([2, 1, 0], ['Drive off', 'Centered', 'Offset'])
    ax.set_xlabel('Emitter velocity at age 0.516', labelpad=7, size=9.4)
    gaps = []
    for i, name in enumerate(['disabled', 'centered', 'offset']):
        for source in ('pilot', 'mesh', 'fine'):
            suffix = '' if (source, name) == ('fine', 'disabled') else '_'+source+'_'+name
            pair = [next(d for d in series(tag+suffix) if d['steps']=='4128') for tag in 'AB']
            a, b = column(pair, 'y')
            assert (a > 0) == (i == 2) and b > 0
            gaps.append(b-a)
        y = 2-i
        ax.plot([a, b], [y, y], lw=2.5, color=RULE)
        for v, tag, color, marker in [(a, 'A', RUST, 'o'), (b, 'B', TEAL, 's')]:
            ax.plot(v, y, marker, color=color, ms=6)
            ax.text(v, y+.17, tag+'  '+signed(v), size=8.7, ha='center', weight='bold', color=color)
    section(.41, 'What changes the push on the emitter?')
    put(.085, .374,
        'The emitter redirects every arriving particle radially outward. Inward arrival and\n'
        'outward re-emission both contribute to the inward impulse. In A, more energy comes\n'
        'back by the deadline, and every returning particle that arrives does so head-on.')
    row(.282, 'Drive off', ['Energy back', 'Arrival impulse', 'Total impulse¹'], bold=True, color=GRAY)
    line(.254)
    for y, tag, color in [(.241, 'A', RUST), (.211, 'B', TEAL)]:
        d = next(r for r in series(tag) if r['steps'] == '4128')
        e, j = float(d['hit']), float(d['hitNormal'])
        assert abs(e+j-float(d['impulse'])+float(d['fresh'])) < 1e-11
        row(y, tag, [f'{x:.7f}' for x in (e, j, e+j)], bold=True, color=color)
    note(.169, '¹ Total extra impulse per unit solid angle, including re-emission in units with light speed one.')
    takeaway('Across all nine sources at 4,128 steps, the final velocity in B exceeds that in A\n'
             f'by {min(gaps):.6f} to {max(gaps):.6f}. The sign reversal depends on the source history.')
    save()


def transfer():
    previous = rows(PRIOR/'four.csv')[-1]
    scalar, pair = wave['fine_disabled'], last('transfer')
    assert steps(previous) == steps(pair) == '8,256'
    assert all(float(previous[k]) == float(pair[j]) for k, j in
               [('f', 'f'), ('mu', 'mu0'), ('end', 'mu1'), ('w', 'wallW')])
    pair = dict(pair, stored=float(pair['rho'])*float(pair['R'])**3)
    assert abs(pair['stored']+float(pair['wallWork'])-float(pair['energy'])) < 1e-8
    page('REPLAYING A FIT', 'A fitted recoil changes sign',
         'An earlier particle model used one angle at a time and matched four simulated wave\n'
         'readings to within 0.0000004 each. What happens if we preserve the mean inward\n'
         'speed at every departure by splitting the light between two fixed angles?',
         'run.py')
    section(.75, 'Same mean speed at each departure')
    put(.085, .715,
        f"The receiver reflects {100*float(pair['f']):.4f}% of incoming energy. Above tension, pressure equals\n"
        f"{float(pair['wallW']):.5f} times energy density. The old rule increased μ from {float(pair['mu0']):.5f} to {float(pair['mu1']):.5f} between\n"
        'emitter ages 0.050 and 0.095. The new rule shifts power linearly from the slower\n'
        'cone to the faster one over that interval. We kept all fitted parameters fixed.')
    section(.606, 'Four readings at emitter age 0.516')
    note(.573, 'Direct drive off    /    1,280 cells for the scalar wave    /    8,256 steps for each particle run')
    row(.533, 'Reading', ['Wave', 'One angle', 'Two angles'], bold=True, color=GRAY)
    line(.505)
    box(.085, .43, .83, .035, PEACH)
    for y, key, label in [(.492, 'R', 'Receiver radius'), (.456, 'y', 'Emitter velocity'),
                          (.42, 'energy', 'Energy deposited'), (.384, 'stored', 'Energy retained')]:
        items = [float(d[key]) for d in (scalar, previous, pair)]
        assert abs(items[0]-items[1]) < 4e-7
        row(y, label, [signed(v) if key == 'y' else f'{v:.7f}' for v in items],
            bold=key == 'y', color=RUST if key == 'y' else INK)
    line(.355)
    assert float(pair['v0']) < .05 < float(pair['v1']) < .095
    put(.085, .333,
        f"The last slow rays to arrive left at age {float(pair['v0']):.5f}, before the change began. The last fast\n"
        f"rays to arrive left at {float(pair['v1']):.5f}, inside the transition. These extra arrivals increase the\n"
        'inward impulse. The two rules also give different radiation densities at reflection.')
    section(.245, 'The same two angles with three source histories')
    row(.208, 'Emitter velocity', ['Drive off', 'Centered', 'Offset'], bold=True, color=GRAY)
    line(.181)
    labels = ['disabled', 'centered', 'offset']
    scalar_y = [float(wave['fine_'+d]['y']) for d in labels]
    pair_y = [float(last(d)['y']) for d in ('transfer', 'centered', 'offset')]
    assert min(scalar_y) > 0 > max(pair_y)
    row(.169, 'Scalar wave', [signed(v) for v in scalar_y])
    row(.141, 'Two angles', [signed(v) for v in pair_y])
    put(.085, .099, 'This tests one substitution. Other two-angle choices could give a closer fit.', 9.1, RUST, True)
    save()


def opening():
    page('THE FIRST SIGNAL', 'What does the first rise reveal?',
         'Three distributions share a mean inward speed of 0.80 and a fastest speed of 0.85.\n'
         'On the same background their first possible return occurs at age 0.30299. The energy\n'
         'that reaches the emitter just afterward grows at three different rates.', 'opening.md')
    data = rows('opening.csv')
    section(.749, 'More energy near the fastest speed gives a stronger start')
    note(.715, 'Test particles on the absorbing background    /    energy per unit reflected fraction')
    ax = axes([.189, .495, .538, .177])
    ax.set_yscale('log')
    ax.set_xscale('log', base=2)
    laws = [('atom', 'Two speeds', RUST, 'o'), ('cusp', 'Square root', INK, 'D'),
            ('uniform', 'Uniform', TEAL, 's')]
    estimates = []
    for law, label, color, marker in laws:
        s = sorted((d for d in data if d['law'] == law), key=lambda d: float(d['delta']))
        times, energies = column(s, 'delta'), column(s, 'received')
        assert times == [.000025, .00005, .0001, .0002]
        assert all(abs(float(d['T'])-.30299) < 1e-7 and float(d['mu_max']) == .85 for d in s)
        ax.plot(times, energies, marker=marker, ms=5, lw=1.8, color=color)
        ax.text(.000225, energies[-1], label, va='center', size=9.05, color=color, weight='bold')
        measured = log2(energies[1]/energies[0])
        predicted = 2+float(s[0]['alpha'])
        assert abs(measured-predicted) < .0001
        estimates.append([label, color, predicted, measured, energies[0]])
    ax.set(xlim=(.000023, .000215), ylim=(7e-18, 1e-11),
           yticks=[1e-17, 1e-16, 1e-15, 1e-14, 1e-13, 1e-12, 1e-11])
    ax.set_xticks(times, ['0.000025', '0.00005', '0.0001', '0.0002'])
    ax.set_ylabel('Cumulative energy', labelpad=7, size=9.4)
    ax.set_xlabel('Emitter time since first return', labelpad=7, size=9.4)
    section(.417, 'The exponent measures how sharply energy concentrates')
    put(.085, .381,
        'The launch power initially grows linearly. Putting half the reflected energy at each of\n'
        '0.75 and 0.85 gives a quadratic rise. Distributing energy over 0.75 to 0.85 adds one\n'
        'power if the distribution is uniform. If the fraction within a given distance of 0.85\n'
        'grows as the square root of that distance, the exponent rises by half a power.')
    note(.276, 'We estimated each exponent from the first doubling of elapsed time in the graph.')
    row(.243, 'Distribution', ['Prediction', 'Estimate', 'Energy at 0.000025'], bold=True, color=GRAY,
        ends=(.434, .612, .903))
    line(.217)
    for y, (name, color, predicted, measured, value) in zip((.205, .178, .151), estimates, strict=True):
        row(y, name, [f'{predicted:.1f}', f'{measured:.5f}', exp_text(value, 3)],
            (.434, .612, .903), False, color)
    put(.085, .105, 'The inference needs a known launch and an isolated, regular first arrival.', 9.1, RUST, True)
    save()


def recapture():
    page('REPEATED ENCOUNTERS', 'Can another visit supply the energy?',
         'A particle may reach the expanding receiver again before it ever hits the emitter. A\n'
         'separate energy bound covers such visits. It uses the expansion of the shell and the\n'
         'sign of the gravitational effect of crossing streams on a ray’s radial motion.', 'recapture.md')
    section(.749, 'Every return to the receiver costs energy')
    put(.085, .712,
        'Suppose the gap remains regular and untrapped with mass parameter at least 2. The\n'
        'receiver starts at radius 2 with density at least 9/8 throughout. Its fractional growth\n'
        'rate stays between 0.47 and 0.72 and falls by at most one per unit of receiver time.\n'
        'Over a total duration up to 1.88, let d be the receiver time between consecutive hits.')
    band(.596, 'Energy at the next hit  ≤  energy on departure × exp(−0.20 d)')
    section(.532, 'A limit from the charge carried by the particles')
    put(.085, .494,
        'Suppose the receiver divides each packet’s energy and internal charge in the same\n'
        'proportions. Each fresh group has a common charge per unit energy. The receiver can\n'
        'vary its absorption but releases no stored energy. For a transparent radial launch into\n'
        'an initially empty gap, measured charge limits how much fresh energy it can absorb.')
    put(.085, .393,
        'The emitter immediately sends returning energy back out radially. Its impulse limits\n'
        'that contribution. Combining both limits with the two clocks gives the following upper\n'
        'bounds on the percentage of the simulated wave deposit that particles could supply.')
    charge = {d['run']: float(d['ratio']) for d in rows(PRIOR/'charge.csv')}
    summary = rows('recapture.csv')
    assert set(charge) == {d['run'] for d in summary} == set(wave) and len(charge) == 9
    assert min(column(summary, 'min_k')) > .47 and max(column(summary, 'max_k')) < .72
    assert max(column(summary, 'max_decline')) < 1 and min(column(summary, 'min_source_mass')) > 2
    row(.304, 'Wave grid', ['Drive off', 'Centered', 'Offset'], bold=True, color=GRAY)
    line(.275)
    for y, mesh, label in [(.26, 'pilot', '320 cells'), (.229, 'mesh', '640 cells'),
                           (.198, 'fine', '1,280 cells')]:
        values = [charge[mesh+'_'+c] for c in ('disabled', 'centered', 'offset')]
        row(y, label, [f'{100*q:.2f}%' for q in values])
    line(.167)
    lo = floor(10000*(1-max(charge.values())))/100
    hi = ceil(10000*(1-min(charge.values())))/100
    put(.085, .147,
        f'The shortfall lies between {lo:.2f}% and {hi:.2f}%, rounded outward. Samples cannot\n'
        'certify conditions between readings. The results are conditional on the assumed\n'
        'laws in five dimensions. We used simulations throughout and no sky observations.',
        9.15, RUST, True)
    save()


def three():
    c,d=last('C'),last('D')
    page('THREE RETURN DIRECTIONS', 'When the first return also agrees',
         'Two further mixtures, C and D, have the same local stress per unit intensity and the\n'
         'same leading angular correction to the clock. Both send some light straight back.\n'
         'Their first returns begin together. The emitter still ends up moving in opposite directions.',
         'inverse.md')
    section(.755,'Which particles arrive by age 0.516?')
    note(.72,'Each row uses 8,256 time steps. Percentages refer to the reflected half of the incident energy.')
    row(.681,'Quantity',['C','D'],ends=(.673,.902),bold=True,color=GRAY)
    line(.655)
    values = [('Radial share','share2',lambda x:f'{100*x:.3f}%'),
              ('Radial front age','first2',lambda x:f'{x:.6f}'),
              ('Middle direction, inward speed','mu1',lambda x:f'{x:.6f}'),
              ('Middle front age','first1',lambda x:f'{x:.6f}'),
              ('Absorbed energy','energy',lambda x:f'{x:.8f}'),
              ('Final velocity','y',signed)]
    box(.085,.449,.83,.033,MINT)
    for i,(label,k,fmt) in enumerate(values):
        row(.642-.034*i,label,[fmt(float(r[k])) for r in [c,d]],ends=(.673,.902),bold=k=='y')
    put(.085,.43,'The slowest group stays in flight in both cases. In C the middle group has only just\n'
        'begun to return. More light takes the radial route in C, increasing its early inward push.')
    section(.355,'Measure the energy behind the front')
    sample={r['case']:float(r['hit']) for r in paths if r['case'] in ('C','D') and float(r['u'])==.3}
    pred=float(c['share2'])/float(d['share2'])
    obs=sample['C']/sample['D']
    put(.085,.316,f'At the start of the return, the ratio of energies reaching the emitter should approach\n'
        f'the radial share ratio, C divided by D. That gives {pred:.6f}. At age 0.300 the 4,128-step\n'
        f'traces give {obs:.6f}. At that age only the radial group has arrived.')
    section(.23,'What can be recovered?')
    put(.085,.194,'The clock coefficient and local stresses fix four moments of a reweighted distribution.\n'
        'Measuring the fraction in the radial group lets us subtract its contribution. If at most\n'
        'two other directions are present, those remaining moments fix their speeds and shares.')
    put(.085,.111,'This inference assumes exact data and the regular onset conditions in the study.',9.25,RUST,True)
    save()


PAGES = (recoil, moments, sources, clock, three, gravity, transfer, opening, recapture)


if __name__ == '__main__':
    with PdfPages(ROOT/'report.pdf', metadata={'Title': TITLE, 'Author': 'Ricardo Maldonado',
                                               'CreationDate': None}) as pdf:
        for draw in PAGES:
            draw()
