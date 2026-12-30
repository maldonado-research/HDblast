"""Recreate the illustrated note with Python 3.12 and Matplotlib 3.10.8."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

root=Path(__file__).resolve().parent
ink,gray,green,rust,rule,mint='#103348','#47616E','#00655C','#AA3D13','#C8DAD9','#E7F4F1'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray})
site='https://maldonado-research.github.io/HDblast/arrival/#backscatter'
repo='https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_BACKSCATTER_20261230/'

def read(name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))

def put(x,y,s,size=10.4,c=ink,bold=False,**kw):
    fig.text(x,y,s,va='top',color=c,weight='bold' if bold else 'normal',
             linespacing=1.4,fontsize=size,**kw)

def line(y):
    fig.add_artist(Line2D([.085,.915],[y,y],lw=.9,color=rule,transform=fig.transFigure))

def page(num,label,title,summary,path):
    global fig
    fig=plt.figure(figsize=(8.27,10.8))
    put(.085,.947,'HDBLAST    /    '+label,9.5,green,True)
    put(.915,.947,'30 DECEMBER 2026     /     '+str(num)+' OF 5',9.5,gray,True,ha='right')
    line(.913)
    put(.082,.89,title,18.6,ink,True)
    put(.085,.800 if num == 1 else .836,summary,10)
    line(.067)
    put(.085,.051,'Ricardo Maldonado    /    AI-assisted theoretical and numerical study',8.3,gray)
    put(.774,.051,'Study files',8.3,green,True,ha='right',url=repo+path)
    put(.915,.051,'Interactive',8.3,green,True,ha='right',url=site)

def axes():
    ax=fig.add_axes([.174,.474,.719,.204])
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',color=rule,lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=6,labelsize=9)
    return ax

def band(y,label):
    fig.add_artist(Rectangle((.085,y-.046),.83,.064,transform=fig.transFigure,color=mint))
    put(.50,y,label,10,green,True,ha='center')

def save():
    pdf.savefig(fig)
    plt.close(fig)

def col(rows, key):
    return [float(r[key]) for r in rows]


def short(text):
    put(.085,.117,text,9.2,rust,True)


def rows(name):
    return [{k: v if k == 'run' else float(v) for k, v in row.items()}
            for row in read(name)]


def block(x, y, width, height, color):
    fig.add_artist(Rectangle((x, y), width, height, transform=fig.transFigure, color=color, lw=0))


def values(y, label, entries, bold=False, c=ink):
    put(.091, y, label, 9.6, c, bold)
    for x, entry in zip((.495, .710, .905), entries, strict=True):
        put(x, y, entry, 9.6, c, bold, ha='right')


runs = rows('runs.csv')
paths = rows('paths.csv')
wave = next(d for d in rows('waves.csv') if d['run'] == 'fine_disabled')
fits = [d for d in runs if .88 < d['f'] < .90]
assert [d['steps'] for d in fits] == [2064, 4128, 8256]
assert len({(d['f'], d['mu'], d['end']) for d in fits}) == 1
fit = fits[-1]
keys = ['R', 'y', 'energy']
assert max(abs(fits[0][k]-wave[k]) for k in keys) < 1e-10
assert max(abs(fit[k]-wave[k]) for k in keys) < 4e-7
stored = fit['rho']*fit['R']**3
floor = 2*wave['energy']/wave['R']
assert abs(stored+fit['wallWork']-fit['energy']) < 1e-9
assert abs(wave['stored']+wave['wallWork']-wave['energy']) < 1e-10
assert wave['stored'] < floor < stored and round(stored/wave['stored'], 2) == 1.95
endpoints = {d['mu']: d for d in runs if d['steps'] == 8256 and d['f'] == .5}
title = 'Can three matching measurements hide a different pulse?'
with PdfPages(root/'report.pdf', metadata={'Title': title, 'Author': 'Ricardo Maldonado'}) as pdf:
    page(1, 'THE FIT', title.replace(' hide ', '\nhide '),
         'Yes. We sent a scalar wave and a stream of massless particles across the same initial\n'
         'gap in five dimensions. In each simulation, gravity responds to the moving matter.\n'
         'Three final readings nearly agree. The particle receiver ends up storing almost twice\n'
         'as much energy as the wave receiver.', 'run.py')
    put(.085, .699, 'Three fitting targets at emitter age 0.516', 12, green, True)
    put(.085, .665, 'Wave with direct drive off    /    1,280 radial cells for the wave    /    8,256 steps for particles', 9.2, gray)
    values(.618, 'Reading', ['Scalar wave', 'Particles', 'Absolute gap'], True, gray)
    line(.588)
    for y, label, key in zip((.571, .529, .487), ('Receiver radius', 'Emitter velocity', 'Net deposit'), keys):
        gap = abs(fit[key]-wave[key])
        values(y, label, [f'{wave[key]:.9f}', f'{fit[key]:.9f}', f'{gap:.2e}'])
    line(.452)
    put(.085, .431, 'One reading kept out of the fit', 12, green, True)
    block(.085, .349, .83, .054, mint)
    values(.383, 'Energy remaining', [f"{wave['stored']:.7f}", f'{stored:.7f}',
                                      f"{stored-wave['stored']:.7f}"], True, green)
    put(.085, .315, 'What we adjusted', 12, green, True)
    put(.085, .282,
        f"The receiver sends back {100*fit['f']:.4f}% of incoming particle energy. The inward cosine varies\n"
        f"linearly from {fit['mu']:.5f} to {fit['end']:.5f} between emitter ages 0.06 and 0.14.\n"
        'We fitted those three parameters on 2,064 steps and kept them fixed on finer runs.', 9.8)
    put(.085, .200,
        'The source replays the wave’s net power, pressure ratio and charge schedule. The wave\n'
        'excites a surface field. The particle receiver stores radiation. Both energies count the two\n'
        'faces per unit solid angle. All values use model units.', 9.8)
    short('The extra digits quantify numerical agreement. They carry no observational precision.')
    save()

    page(2, 'RECOIL', 'How the return angle changes the recoil',
         'Now keep the particle receiver’s reflected fraction fixed at 50%. Change only the angle\n'
         'of the returning rays in its local frame. A cosine of 1 means straight inward. Smaller\n'
         'cosines send more motion sideways. Every ray travels at light speed.', 'front.md')
    put(.085, .750, 'The emitter can end up moving inward or outward', 12, green, True)
    put(.085, .718, 'Late motion sampled every 0.002 on the 4,128-step runs    /    positive velocity is outward', 9.2, gray)
    ax = axes()
    ax.axhline(0, color=gray, lw=.85)
    for mu, color, style in [(1., rust, '-'), (.9, ink, '--'), (.8, green, '-.')]:
        series = [d for d in paths if d['f'] == .5 and d['mu'] == d['end'] == mu]
        assert len(series) == 259 and series[-1]['u'] == .516
        assert abs(series[-1]['y']-endpoints[mu]['y']) < 1e-6
        ax.plot([d['u'] for d in series], [d['y'] for d in series], style, lw=1.85,
                color=color, label=f'cosine {mu:.1f}')
        ax.plot(series[-1]['u'], series[-1]['y'], 'o', color=color, ms=5)
    ax.set(xlim=(.30, .522), ylim=(-.031, .031), xticks=[.30,.34,.38,.42,.46,.50])
    ax.set_ylabel('Emitter velocity', labelpad=7, size=9.5)
    ax.set_xlabel('Emitter proper time in AdS units', labelpad=7, size=9.5)
    ax.legend(loc='upper left', frameon=False, fontsize=8.5, ncol=2)
    assert endpoints[1]['y'] < 0 < endpoints[.9]['y'] < endpoints[.8]['y']
    put(.085, .399, 'A later return brings a different impulse', 12, green, True)
    put(.085, .367, 'At fixed net emitted power, returning particles increase the normal pressure at the\n'
        'emitter. Arrival time, incoming energy and normal speed all matter. The table uses the\n'
        '8,256-step runs at the same final age as the fit on page 1.', 9.8)
    mus = [1, .9, .8]
    values(.276, 'Return cosine', [f'{m:.1f}' for m in mus], True, gray)
    line(.246)
    values(.229, 'First arrival age', [f"{endpoints[m]['first']:.6f}" for m in mus])
    values(.187, 'Final velocity', [f"{endpoints[m]['y']:+.6f}".replace('-', '−') for m in mus], True, green)
    short('The sign changes in these simulations. It cannot identify the source on its own.')
    save()

    page(3, 'ENERGY BALANCE', 'Where did the deposited energy go?',
         'A growing receiver spends energy doing work as it expands. The net energy that\n'
         'crosses its two faces splits into stored energy and expansion work. This split was\n'
         'free to differ in the two runs fitted on page 1.', 'storage.md')
    put(.085, .750, 'The particle receiver stores 1.95 times as much', 12, green, True)
    put(.085, .718, 'Two faces per unit solid angle    /    both net deposits round to 0.03265', 9.3, gray)
    x0, scale = .252, .65/wave['energy']
    for y, label, kept, spent in [(.612, 'Scalar wave', wave['stored'], wave['wallWork']),
                                   (.507, 'Particles', stored, fit['wallWork'])]:
        put(.087, y+.009, label, 10, ink, True)
        for x, quantity, color in [(x0, kept, green), (x0+scale*kept, spent, ink)]:
            block(x, y-.039, scale*quantity, .071, color)
            put(x+scale*quantity/2-(.031 if quantity == stored else 0), y+.009, f'{quantity:.5f}', 10, 'white', True, ha='center')
    for x, label, color in [(.252, 'Stored energy', green), (.556, 'Expansion work', ink)]:
        block(x, .663, .018, .014, color)
        put(x+.028, .679, label, 9.5, color, True)
    xf = x0+scale*floor
    fig.add_artist(Line2D([xf, xf], [.446,.652], linestyle='--', color=rust, lw=1.5,
                          transform=fig.transFigure))
    put(xf, .436, f'Conditional minimum    {floor:.5f}', 9.2, rust, True, ha='center')
    put(.085, .386, 'A bound that does not need the particle angles', 12, green, True)
    put(.085, .351, 'Assume zero initial energy above tension, an expanding shell, nonnegative net inflow\n'
        'throughout, no other energy sink and surface pressure at most a third of surface energy\n'
        'density. Each deposit retains at least the ratio of its arrival radius to the final radius.', 9.8)
    band(.251, f"Stored energy  ≥  (2 / {wave['R']:.6f}) × {wave['energy']:.6f}  ≈  {floor:.6f}")
    put(.085, .182, 'The shell starts at radius 2. The minimum exceeds what the wave stores. Page 4 shows\n'
        'what changes when we let the surface pressure rise above a third of the energy density.', 9.6)
    short('This bound rules out the combined assumptions. It cannot isolate the cause of the mismatch.')
    save()

    four = rows('four.csv')
    mesh = next(d for d in rows('waves.csv') if d['run'] == 'mesh_disabled')
    assert [d['steps'] for d in four] == [2064, 4128, 8256]
    assert len({tuple(d[k] for k in ('f','mu','end','w','start','width')) for d in four}) == 1
    last = four[-1]
    assert 1/3 < last['w'] < 1 and last['start'] == .05 and last['width'] == .045
    all_keys = keys + ['stored']
    for d in four:
        for k, err in zip(all_keys, ['dR','dy','dE','dU'], strict=True):
            assert abs(d[k]-wave[k]-d[err]) < 1e-13
            assert abs(d[err]) < (1e-10 if d == four[0] else 4e-7)
            assert abs(d[err]) < abs(mesh[k]-wave[k])
    page(4, 'FOUR FITTED READINGS', 'Higher pressure lets the fourth reading fit',
         'A stiffer shell spends more energy on expansion at a given density. We let the surface\n'
         'pressure ratio vary between fits and moved the change in return angle earlier. This\n'
         'time we included stored energy in the fit to the same wave at emitter age 0.516.',
         'counterexample.md')
    put(.085, .750, 'We fitted four parameters on 2,064 steps', 12, green, True)
    put(.085, .715,
        f"Pressure above tension equals {last['w']:.5f} times the surface energy density above tension.\n"
        f"The shell reflects {last['f']*100:.4f}% of incoming energy. We fixed the interval from 0.050 to 0.095\n"
        f"in emitter time and fitted the initial and final return cosines, {last['mu']:.5f} and {last['end']:.5f}.", 9.8)
    put(.085, .625, 'The same parameters on 8,256 steps', 12, green, True)
    values(.586, 'Fitted reading', ['Scalar wave', 'Particles', 'Absolute gap'], True, gray)
    line(.558)
    labels = ['Receiver radius', 'Emitter velocity', 'Net deposit', 'Energy remaining']
    for y, label, k in zip((.544, .508, .472, .436), labels, all_keys, strict=True):
        values(y, label, [f'{wave[k]:.9f}', f'{last[k]:.9f}', f'{abs(last[k]-wave[k]):.2e}'])
    band(.381, 'Each gap is smaller than the shift in that wave reading from 640 to 1,280 cells.')
    put(.085, .311, 'Three readings outside the fit still differ', 12, green, True)
    values(.274, 'Other reading', ['Scalar wave', 'Particles', 'Absolute gap'], True, gray)
    line(.246)
    for y, label, k in [(.232, 'Receiver age', 'tau'), (.196, 'Mass parameter', 'm'),
                        (.160, 'Charge per face', 'wallQ')]:
        a, b = wave[k], last['storedQ' if k == 'wallQ' else k]
        assert abs(a-b) > abs(a-mesh[k])
        values(y, label, [f'{a:.7f}', f'{b:.7f}', f'{abs(a-b):.7f}'])
    put(.085, .113, 'Mass refers to the gap at the receiver. Charge is an internal label per unit solid angle.\n'
        'The grid comparison measures sensitivity to resolution. It gives no rigorous error bound.', 9, rust, True)
    save()

    page(5, 'THE ARRIVING PULSE', 'A test that allows any return angle',
         'Suppose every outward particle emitted into the gap travels radially at light speed to\n'
         'the receiver without losses or conversion. How much incoming radial energy can the\n'
         'wave’s local bulk density, normal pressure and signed flux accommodate?', 'pressure.md')
    put(.085, .750, 'A ratio below one rules out the required radial beam', 12, green, True)
    put(.085, .718, 'Wave with direct drive off    /    1,280 cells    /    clocks paired by outgoing radial light', 9.2, gray)
    target = [r for r in rows('targets.csv') if r['run'] == 'fine_disabled' and r['u'] > 0]
    xs, ys = [], []
    for r in target:
        P, j = r['normalstress'], r['j']
        E = (r['inc2']+r['ret2'])/2-P
        assert E >= P > abs(j) and r['net'] > 0
        maximum = (E*P-j*j)/(E+P-2*j)
        xs.append(r['u'])
        ys.append(r['C']**2*r['R']**3*maximum/r['net'])
    assert len(ys) == 516 and .907 < min(ys) < .908 and 1.03 < max(ys) < 1.04
    ax = axes()
    ax.axhline(1, lw=1.05, color=ink)
    ax.fill_between(xs, ys, 1, where=[v<1 for v in ys], color='#FCEDE5', interpolate=True)
    ax.plot(xs, ys, color=rust, lw=1.85)
    ax.set(xlim=(0,.52), ylim=(.89,1.055), xticks=[0,.1,.2,.3,.4,.5], yticks=[.9,.95,1.,1.05])
    ax.set_ylabel('Maximum / required', labelpad=7, size=9.5)
    ax.set_xlabel('Emitter proper time in AdS units', labelpad=7, size=9.5)
    put(.085, .397, 'From individual times to a whole interval', 12, green, True)
    put(.085, .365, 'Subtract the required radial beam from the receiver’s bulk readings. Any remaining\n'
        'particles must still have nonnegative energy and velocity variance. That condition sets\n'
        'the maximum. The chart compares it with the minimum beam required by net emission.', 9.8)
    tab = rows('pressure.csv')
    ratios = [r['all_cap'] for r in tab]
    assert len(tab) == 9 and sum(r['samples'] for r in tab) == 86697 and max(ratios) < 1
    band(.263, f'Full interval    /    Two-clock integral ratio    {min(ratios):.5f} to {max(ratios):.5f}    /    Required  ≥  1')
    put(.085, .194, 'Integrating the square roots of the corresponding powers on each shell’s own clock\n'
        'gives the same exclusion in three wave settings at three resolutions. The integral ratio\n'
        'differs from the pointwise ratio plotted above. The comparison requires extra bulk data.', 9.8)
    short('This test concerns a model of matter in five dimensions. No cosmological detection follows.')
    save()
