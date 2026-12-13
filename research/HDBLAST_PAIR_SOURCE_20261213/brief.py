"""Illustrated summary from the archived data."""
from pathlib import Path
import json
import numpy as np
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
def read(name):
    return json.loads((ROOT/(name+'.json')).read_text())
def text(x,y,s,size=11,color=navy,bold=False,**kw):
    fig.text(x,y,s,va='top',size=size,color=color,weight='bold' if bold else 'regular',
             linespacing=1.44,**kw)
def rule(y):
    fig.add_artist(plt.Line2D([.08,.92],[y,y],transform=fig.transFigure,lw=1,color=gray))
def page(n,label,title,deck):
    global fig
    fig=plt.figure(figsize=(8.5,11))
    text(.08,.949,'HDblast    /    QUANTUM PAIRS',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25142899',8.2,muted)
    text(.92,.056,str(n)+' / 3',8.2,muted,True,ha='right')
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

paths=np.load(ROOT/'paths.npz')
with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can interference erase the energy cost of an electric impulse?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'THE SHELL','How much can interference erase?',
         'A higher-dimensional disturbance could set a scalar field in motion. Could the\n'
         'waves it drives grow enough to stop the field on a contracting shell? For two\n'
         'specific waves, the field keeps climbing through both earlier stopping times,\n'
         'even when the quantum phases of the charged particles are preserved.')
    text(.08,.714,'Energy available and energy required at a hypothetical first crossing',11,navy,True)
    ax=axes([.235,.505,.63,.157])
    ax.grid(False)
    ax.set_xlim(0,5.35)
    ax.set_ylim(-.5,2.5)
    for row,v,col,label in [(2,4.13,navy,'< 4.13'),(1,4.53,teal,'> 4.53'),(0,4.53,teal,'> 4.53')]:
        ax.barh(row,v,color=col,height=.52)
        ax.text(v+.07,row,label,va='center',size=10,color=col,weight='bold')
    ax.set_yticks([2,1,0],['Full budget','Long wave','Short wave'])
    ax.axvline(4.13,ls=':',lw=1.35,color=rust)
    ax.set_xlabel('Millions of comoving energy units',size=9,labelpad=6)
    note(.412,'Why either crossing is impossible',
         'Electric impulse is the time integral of the electric field. If either impulse reached\n'
         'its trial limit first, enough particle momenta would have to change energy levels\n'
         'to exceed the entire energy available to the waves and charges. The two costs\n'
         'are alternatives. The proof never adds them together.')
    note(.263,'What the result covers',
         'For harmonics 3 and 12, with either placement of their peaks and a momentum\n'
         'cutoff of 100 million in model units, the combined density stays below 8.3 × 10⁻¹⁹\n'
         'in shell units through t = 0.002. From s = 300,000 to this deadline the scalar\n'
         'velocity exceeds 0.118. Both incident signals pass the test.')
    text(.08,.113,'Proof and assumptions    /    scattering.md, cone.md and rectangular.md',9,muted,True)
    save()

    page(2,'ARCHIVED FIELDS','A test with an unknown incoming state',
         'The shell simulations recorded several strong pulses. We used their electric\n'
         'fields as prescribed inputs. Can the charged sector have almost no excitation\n'
         'energy both before and after a pulse? For all 12 intervals checked, the two\n'
         'endpoint energies must add up to more than 0.0000125 in comoving units.')
    text(.08,.716,'Short-wave electric coefficient for the first incident signal, peaks together',11,navy,True)
    d=dict(zip(paths['labels'],paths['mainsame0'].T))
    ax=axes([.159,.476,.737,.195])
    for i,s in enumerate([431.76,491.76,549.36]):
        ax.axvspan(s-4.8,s+4.8,color='#d3eee8',lw=0)
        ax.text(s,.0152,('12.79','12.89','12.56')[i],color=teal,ha='center',weight='bold')
        ax.plot([s-4.8,s+4.8],np.interp([s*1000-4800,s*1000+4800],d['s'],d['y12']),'o',
                color=rust,markersize=5,zorder=4)
    ax.plot(d['s']/1000,d['y12'],color=navy,lw=1.7)
    ax.set(xlim=(404,574),ylim=(0,.0176),yticks=[0,.004,.008,.012,.016])
    ax.set_xlabel('Time s in thousands',size=9,labelpad=6)
    note(.382,'How to read the three checks',
         'Each shaded strip spans 9,600 units of time s. The dots mark the field at the\n'
         'two endpoints. The number above each peak gives a lower bound on the sum\n'
         'of the two charged energies in millionths of a comoving unit.')
    note(.247,'Why the distinction matters',
         'The charged field may already carry energy when the interval starts. The bound\n'
         'allows that energy to return to the wave. It would be incorrect to add up these\n'
         'numbers as fresh particle production. They test a future quantum solver on the\n'
         'same field histories, including their specified interpolation.')
    text(.08,.113,'Inputs and calculation    /    paths.npz, windows.md and windows.py',9,muted,True)
    save()

    page(3,'PRESCRIBED PULSES','When does counting each pulse work?',
         'In flat space we compared two opposing electric pulses with a calculation that\n'
         'counts each passage as fresh. At peak strengths from 0.02 to 0.046 the final\n'
         'count and energy agree within 0.19% for widths 1,000 to 10,000 and delays of\n'
         'at least 80 widths. The small error can change sign as the pulses broaden.')
    text(.08,.711,'Number difference at fixed peak strength 0.0319, in percent',11,navy,True)
    rows=[r for r in read('opposite')['quadrature'] if r['beta']==.0319]
    ax=axes([.19,.484,.69,.174])
    values=[100*(r['centerRatio'][0]-1) for r in rows]
    ax.axhline(0,color=navy,lw=1)
    ax.bar(range(3),values,width=.5,color=[teal,rust,rust])
    for i,v in enumerate(values):
        ax.text(i,v+(.001 if v>0 else -.001),f'{v:+.4f}%',ha='center',weight='bold',
                color=teal if v>0 else rust,va='bottom' if v>0 else 'top',size=9.5)
    ax.set(xticks=[0,1,2],xticklabels=['1,000','4,000','10,000'],ylim=(-.019,.023))
    ax.set_xlabel('Width of each pulse in model units',size=9,labelpad=6)
    note(.392,'The bars show the central calculation',
         'Positive means more particles than the local estimate. The bars omit an oscillating\n'
         'term and a small overlap correction. Including bounds on both proves a change of\n'
         'sign between widths 1,050 and 3,000 for both the count and the energy.')
    note(.254,'Where extrapolation fails',
         'For an extreme repeated train, the final count can fall below 0.00349% of the\n'
         'fresh estimate. In the shell proof, charges stay at their original sites and only\n'
         'feel the local electric field. Moving charges with a magnetic force are covered\n'
         'separately under a rate assumption. A hot universe remains to be explained.')
    text(.08,.113,'Pulse comparisons    /    opposite.md and counterpulse.md      •      Particle motion    /    proper.md',9,muted,True)
    save()
