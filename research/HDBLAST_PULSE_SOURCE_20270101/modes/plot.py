"""Optional vector figure for README.md. Rebuild from the two saved CSVs."""
from csv import DictReader
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
NAVY, GRAY, RULE = '#103348', '#47616e', '#d2dfdf'
TEAL, RUST = '#00655c', '#aa3d13'
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': NAVY,
                     'axes.labelcolor': GRAY, 'axes.titlecolor': NAVY,
                     'xtick.color': GRAY, 'ytick.color': GRAY,
                     'svg.hashsalt': 'hdblast-modes'})


def load(filename):
    with (ROOT/filename).open(newline='') as stream:
        return [{key: float(value) for key, value in row.items()} for row in DictReader(stream)]


bands, data = load('bands.csv'), load('crossings.csv')
fig, (spectrum, fraction) = plt.subplots(1, 2, figsize=(10.5, 4.1))
fig.subplots_adjust(left=.073, right=.968, top=.768, bottom=.24, wspace=.27)
for axis in (spectrum, fraction):
    axis.spines[:].set_visible(False)
    axis.set_axisbelow(True)
    axis.set_yscale('log')
    axis.grid(axis='y', color=RULE, lw=.7)
    axis.tick_params(which='both', length=0, pad=4, labelsize=9.)
    axis.minorticks_off()
spectrum.set_title('Transfer gain G after 256 half-cycles', loc='left',
                   fontsize=11, weight='bold', pad=12)
fraction.set_title('Band energy / homogeneous field energy', loc='left',
                   fontsize=11, weight='bold', pad=12)
for f, color in ((.05, TEAL), (.03, RUST)):
    grid = [r for r in bands if r['f'] == f]
    rows = [r for r in data if r['f'] == f]
    spectrum.plot([r['p_over_m'] for r in grid], [r['G'] for r in grid],
                  lw=2.1, color=color)
    for key, ls in (('earlier_1', (0, (3, 2))), ('band_fraction', '-')):
        fraction.plot([r['half_cycles'] for r in rows], [r[key] for r in rows],
                      lw=1.9 if ls == '-' else 1.5, color=color, ls=ls)
spectrum.set(xlim=(.125, 2.), ylim=(.65, 1e7), xticks=[.25, .5, .75, 1., 1.25, 1.5, 1.75, 2.],
             yticks=[1., 100., 1e4, 1e6])
fraction.set(xlim=(0, 256), ylim=(5e-10, 6e-4), xticks=[0, 64, 128, 192, 256],
             yticks=[1e-9, 1e-7, 1e-5, 1e-3])
spectrum.set_xlabel('Initial momentum / field mass', size=9.8, labelpad=6)
fraction.set_xlabel('Half-cycles after the first field zero', size=9.8, labelpad=6)
fig.text(.073, .922, 'Reference     f = 0.05, A = 0.552', weight='bold', color=TEAL, size=10.5)
fig.text(.573, .922, 'Narrow     f = 0.03, A = 0.516336', weight='bold', color=RUST, size=10.5)
fig.text(.073, .051, 'Left, the constant-mass control stays close to 1.    Right, solid curves start at the first zero, dashed curves one e-fold earlier.',
         color=GRAY, size=8.7)
fig.savefig(ROOT/'transfer.svg', metadata={'Date': None, 'Creator': 'Ricardo Maldonado · HDblast · AI-assisted',
                                         'Title': 'Finite-time transfer of scalar perturbations'})
svg = ROOT/'transfer.svg'
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
