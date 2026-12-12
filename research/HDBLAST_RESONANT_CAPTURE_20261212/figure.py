"""Draw calibrated response and every case in the prescribed source grid."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
INK, TEAL, RED, GREY = '#132d47', '#007668', '#be4827', '#435871'


def draw(path):
    live = json.loads((ROOT/'live/results.json').read_bytes())
    grid = json.loads((ROOT/'scan/results.json').read_bytes())['mixtures']
    plt.rcdefaults()
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'text.color': INK,
                         'axes.labelcolor': GREY, 'xtick.color': GREY, 'ytick.color': GREY,
                         'axes.spines.right': False, 'axes.spines.top': False, 'axes.edgecolor': '#b5c3d0'})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.8, 5.9))
    fig.subplots_adjust(left=.065, right=.965, bottom=.236, top=.68, wspace=.235)
    fig.text(.062, .922, 'HDblast    /    MODEL TEST', color=TEAL, weight='bold', size=11)
    fig.text(.062, .84, 'Can one field absorb different pulses?', size=23, weight='bold')
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#e1e8ec', lw=.85)
        ax.tick_params(length=0, pad=7)
    left.set_title('A    Matching the center pulse', loc='left', pad=16, weight='bold')
    time, j, response, *_ = np.array(live['center']['pulse']['profile']).T
    left.plot(time*1000, j, lw=2.8, color=INK, label='Incoming amplitude  $j$')
    left.plot(time*1000, response, '--', lw=2, color='#d47b16', label='Field response  $b u$')
    left.set(xlim=(-.05, 8.6), ylim=(-.1, 5.25), xticks=[0,2,4,6,8])
    left.legend(loc='upper right', frameon=False)
    left.set_xlabel('Time since first light  (0.001 model units)', labelpad=9)
    right.set_title('B    Prompt radiation, % of pulse energy', loc='left', pad=16, weight='bold')
    right.axvspan(0,1,color='#edf4f5')
    for group, label, marker, color in [('design','Design', 's', INK),
                                         ('pass','Turn', 'o', TEAL),
                                         ('fail','Fell back', 'X', RED)]:
        rows = [r for r in grid if ('design' if r['design'] else
                'pass' if r['status']=='expanding_at_25' else 'fail') == group]
        right.scatter([r['factor'] for r in rows], [r['mismatch']*100 for r in rows],
                      color=color, s=66, marker=marker, label=label)
    right.set(xlim=(-1.69,2.69), ylim=(0,2.85), xticks=[-1.5,-1,-.5,0,.5,1,1.5,2,2.5])
    right.legend(loc='upper left', ncol=1, frameon=False, bbox_to_anchor=(.13,1.01), fontsize=10)
    right.set_xlabel('Source mixture  $f$   (designs at 0 and 1)', labelpad=9)
    fig.text(.063,.077,'Both design cases turned outward. Of 15 additional mixtures, 10 turned and 5 fell back on the first climb.',size=12,weight='bold')
    fig.text(.063,.031,'Prompt radiation measures the squared amplitude mismatch integrated over the pulse. Damping is counted separately.', color=GREY, size=10.5)
    fig.savefig(path, dpi=150, metadata={'Software':'HDblast'})
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    draw(parser.parse_args().output)
