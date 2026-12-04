"""Draw the rest-energy bound and the finite-port solution at the original one-copy center launch."""
import argparse
import json
from pathlib import Path
import runpy

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def main(path):
    port = runpy.run_path(str(HERE/'port/check.py'))
    runs = json.loads((HERE/'inverse/results.json').read_text())['runs']
    shot = runs['k1_center']
    state = dict(a=shot['opening_radius'], H=shot['opening_H'], mu=shot['initial_mu'],
                 quadratures=shot['opening_quadratures'])
    periods = np.unique(np.r_[0., np.linspace(.1,2.1,41), np.linspace(2.2,12.,50),8.])
    rates = [state['H'] if t==0. else port['run_port'](state,1,cycles=t)['final']['H'] for t in periods]
    palette = ('#174d68','#b24c24','#14725b')
    plt.rcParams.update({'font.size':10, 'axes.spines.top':False,'axes.spines.right':False})
    fig, (left,right) = plt.subplots(1,2,figsize=(10,4.1),layout='constrained')
    a = np.linspace(1.55,4.4,300)
    cap = a/(1.+np.sqrt(1.+a**-2))
    left.fill_between(a,0.,cap,color='#e4f2ed')
    left.plot(a,cap,color=palette[2],linewidth=2,label='Rest-energy limit')
    for i,label in [(1,'One source'),(2,'Two sources')]:
        left.axhline(i*port['U0'],color=palette[i-1],ls=('--' if i==1 else '-.'),label=label)
    left.axvline(2.,color='#777',linewidth=.9,linestyle=':')
    left.scatter([2.],[2./(1.+np.sqrt(1.25))],color=palette[2],zorder=4,s=35)
    left.set(xlabel='Shell radius $a$',ylabel='Energy per unit solid angle',xlim=(1.55,4.4),ylim=(0.,2.28),title='Energy a resting shell can carry')
    left.legend(loc='lower right',frameon=False)
    right.axhline(0.,color='#777',linewidth=1)
    right.plot(periods,rates,color=palette[0],lw=2.2)
    right.scatter([8.],[0.],s=38,color=palette[1],zorder=3)
    right.annotate('Momentarily at rest',xy=(8.,0.),xytext=(6.8,.045),ha='center',arrowprops=dict(arrowstyle='->',color=palette[1]))
    right.set(xlim=(0.,12.),xlabel='Fast-mode periods since opening',ylabel='Expansion rate $H$',title='One source, same launch through 12 periods')
    right.set_xticks([0,2,4,6,8,10,12]);right.grid(axis='y',alpha=.18)
    fig.savefig(path,dpi=180)
    plt.close(fig)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=HERE/'rest-and-recoil.png')
    main(parser.parse_args().output)
