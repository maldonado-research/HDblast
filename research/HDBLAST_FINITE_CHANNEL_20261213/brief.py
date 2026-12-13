"""Illustrated summary from the archived data."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ROOT=Path(__file__).resolve().parent
navy='#132c46'
teal='#007669'
rust='#ba471d'
muted='#41586e'
gray='#d9e4eb'
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'font.size':10,'axes.edgecolor':gray,'axes.axisbelow':True,
                     'axes.labelcolor':muted,'text.color':navy,'xtick.color':muted,'ytick.color':muted,
                     'pdf.fonttype':42,'lines.linewidth':2.25})
def text(x,y,s,size=11,color=navy,bold=False,**kw):
    fig.text(x,y,s,va='top',size=size,color=color,weight='bold' if bold else 'regular',
             linespacing=1.44,**kw)
def rule(y):
    fig.add_artist(plt.Line2D([.08,.92],[y,y],transform=fig.transFigure,lw=1,color=gray))
def page(n,label,title,deck):
    global fig
    fig=plt.figure(figsize=(8.5,11))
    text(.08,.949,'HDblast    /    RETURNING ENERGY',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,19.1,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25163479',8.2,muted)
    text(.92,.056,str(n)+' / 4',8.2,muted,True,ha='right')
def note(y,h,s):
    text(.08,y,h,12.3,teal,True)
    text(.08,y-.039,s,10.5)
def axes(pos):
    a=fig.add_axes(pos)
    a.grid(axis='y',color=gray,linewidth=.75)
    a.tick_params(length=0,pad=6,labelsize=9)
    return a
def save():
    pdf.savefig(fig)
    plt.close(fig)

import csv
import numpy as np
with (ROOT/'line_history.csv').open() as fp:
    history=list(csv.DictReader(fp))
with (ROOT/'snapshots.csv').open() as fp:
    samples=list(csv.DictReader(fp))

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can a returning wave change the onset of expansion?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'OUTCOMES','Can an echo change the onset of expansion?',
         'A contracting shell receives a pulse. A scalar field on the shell sends energy\n'
         'into an internal channel. At first, the field slows down as energy leaves.\n'
         'When the wave returns, the way it reflected at the far end can determine\n'
         'whether the shell starts expanding.')
    text(.08,.714,'First reversal of contraction, in proper model time from contact',11,navy,True)
    text(.08,.666,'Channel',10,muted,True)
    text(.55,.666,'Gentle descent',10,muted,True,ha='center')
    text(.816,.666,'Steeper descent',10,muted,True,ha='center')
    rule(.63)
    for i,(label,lo,hi) in enumerate([('Fixed end','3.54–3.57','4.32–4.65'),
                                       ('Free end','Excluded','Excluded'),
                                       ('Long channel','3.72–3.76','Excluded')]):
        y=.605-i*.069
        text(.08,y,label,11,navy,True)
        for x,txt in [(.55,lo),(.816,hi)]:
            text(x,y,txt,11,rust if txt=='Excluded' else teal,True,ha='center')
        rule(y-.044)
    note(.366,'How to read the comparison',
         'Both input signals give these outcomes at both resolutions. The gentle case\n'
         'has descent parameter 0.05 and impedance 0.999–1.001. The steeper case\n'
         'covers 0.079–0.081 and impedance 0.99–1.01. The long channel delays the echo.')
    note(.222,'When exclusion applies',
         'After the verified checkpoint, keep the same gravity and keep the potential\n'
         'between zero and its peak. A regular first turn retaining at least 0.01% of the\n'
         'initial radius is then excluded. A successful turn guarantees local expansion only.')
    text(.08,.103,'Coupled shell calculation    /    enclosures.md and events.csv',9,muted,True)
    save()
    page(2,'MECHANISM','One incoming signal, three histories',
         'In the ideal channel, the scalar has the same history in all three cases until\n'
         'the echo returns at channel time 2. The fixed end reverses the scalar motion.\n'
         'The free end drives it farther down the potential. The resulting difference in\n'
         'pressure changes the expansion rate of the shell.')
    text(.08,.712,'Expansion rate H in the reduced numerical model',11,navy,True)
    ax=axes([.165,.422,.725,.238])
    ax.axvline(2,ls=':',color=muted,lw=1)
    ax.axhline(0,color=muted,lw=1)
    for R,lab,color in [('-1','Fixed end',teal),('0','No return',navy),('1','Free end',rust)]:
        sel=[r for r in history if r['case']=='0-16384' and r['R']==R and r['m']=='0.08' and float(r['s'])<=5]
        x,y=zip(*[(float(r['s']),float(r['H'])) for r in sel])
        ax.plot(x,y,label=lab,color=color,lw=1.9)
        if R=='-1':ax.scatter(x[-1],y[-1],s=25,zorder=4,color=color)
    ax.set_xlim(.04,5);ax.set_xticks([1,2,3,4,5]);ax.set_ylim(-.0155,.0018)
    ax.set_xlabel('Channel time from contact',size=9)
    ax.legend(loc='lower right',frameon=False,fontsize=8)
    ax.text(2.08,-.0017,'First echo',fontsize=8,color=muted)
    note(.319,'The point on the zero line marks the first turn',
         'The plot uses signal 0 on the finer grid, descent parameter 0.08 and unit\n'
         'impedance. A negative rate means the shell is shrinking. The no-return\n'
         'reference agrees with the ideal long channel over the time shown.')
    note(.194,'Two levels of evidence',
         'These curves omit the electromagnetic waves and charged particles. The bounds\n'
         'on page 1 include their feedback for one wave or two specified polar waves.')
    text(.08,.103,'Numerical control    /    line.md and line_history.csv',9,muted,True)
    save()
    page(3,'EARLY TEST','Read the scalar before the shell turns',
         'At channel time 3.25 all the shells are still contracting. A single measurement\n'
         'of the scalar speed would already distinguish the three channels among the\n'
         'tested choices. The horizontal bars include both signals, both resolutions and\n'
         'the tested parameter ranges.')
    text(.08,.710,'Enclosed scalar speeds at channel time 3.25',11,navy,True)
    ax=axes([.245,.456,.63,.195])
    ax.grid(axis='x',color=gray,lw=.75)
    ax.set_xlim(-.015,.04);ax.set_xticks([-.01,0,.01,.02,.03,.04])
    ax.set_ylim(-.4,2.65);ax.set_yticks([0,1,2],['Free end','Long channel','Fixed end'])
    for x in (0,.019): ax.axvline(x,color=muted,ls='--',lw=1)
    for j,(key,color) in enumerate([('free',rust),('long',navy),('fixed',teal)]):
        data=[r for r in samples if float(r['s'])==3.25 and r['channel']==key]
        a=min(float(r['u_min']) for r in data);b=max(float(r['u_max']) for r in data)
        ax.plot([a,b],[j,j],color=color,lw=10,solid_capstyle='butt')
    ax.set_xlabel('Proper scalar speed in model units',size=9)
    note(.352,'The dashed lines are the decision thresholds',
         'A reading below zero selects the fixed end. Above 0.019 it selects the free end.\n'
         'Between the thresholds it selects the long channel. These rules tolerate an\n'
         'additive speed error up to 0.006 at the exact stated time.')
    note(.213,'A second check measures returned energy',
         'At unit impedance and descent parameter 0.08, the fixed channel has returned\n'
         'over 66% of its energy at time 2.25 by the first turn, on net. This comparison\n'
         'uses energy scaled to remove the effect of contraction.')
    text(.08,.103,'Coupled predictions    /    signature.md and snapshots.csv',9,muted,True)
    save()
    page(4,'LIMITS','What a second pulse can tell us',
         'In a separate experiment, prescribe two identical velocity pulses at the channel\n'
         'entrance. Each pulse is shorter than a round trip. Separate their starting times\n'
         'by one round trip. Measure the energy left after each pulse.')
    text(.08,.714,'Stored energy relative to the first pulse',11,navy,True)
    ax=axes([.26,.525,.62,.135])
    ax.barh([2,1,0],[1,0,4],height=.5,color=[navy,rust,teal])
    ax.set_xlim(0,4.5);ax.set_xticks([]);ax.set_yticks([2,1,0],['After pulse 1','Pulse 2  /  free','Pulse 2  /  fixed'])
    for y,x in enumerate([4,0,1]):ax.text(x+.07,y,str(x)+'×',size=10,va='center',weight='bold')
    note(.457,'Why the energy can quadruple',
         'The second drive supplies additional work at a fixed end. At a free end it\n'
         'extracts the energy stored by the first pulse. This exact result also holds for\n'
         'the specified equally spaced oscillator spectrum, even with one mode.')
    note(.313,'What we have assumed',
         'The action fixes the channel pressure at one third of its density. Its length,\n'
         'impedance, dependence on the shell radius and initial state are choices.\n'
         'The motion used in the two-pulse experiment is imposed externally.')
    note(.185,'What remains open',
         'An oscillator system can mimic the echo. Its detection alone would leave the\n'
         'origin of the signal, the number of spatial dimensions and heating unresolved.')
    text(.08,.103,'Theory and controls    /    channel.md, cutoff.md and signature.md',9,muted,True)
    save()
