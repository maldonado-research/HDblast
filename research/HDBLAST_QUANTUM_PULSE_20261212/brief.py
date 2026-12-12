"""Illustrated overview. All chart values come from the archived calculations."""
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
    text(.08,.949,'HDblast    /    CLOUD 6',10,teal,True)
    text(.92,.949,label+'      /      12 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25135595',8.2,muted)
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

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Where does the energy for particles come from?'}) as pdf:
    page(1,'THE ENERGY TEST','Who pays for the first particles?',
         'Imagine a source that makes an electric field rise and fall smoothly. In quantum\nphysics the field can create particles and antiparticles, then accelerate them.\nWe calculated the energy they carry away after this pulse ends.')
    text(.08,.74,'Energy after a pulse',13,navy,True)
    text(.08,.707,'Energy per volume, as a fraction of the most energy stored in the field at any one time',9.2,muted)
    rows=read('spectrum')['rows']
    x=np.array([r['T'] for r in rows])
    a=axes([.155,.43,.735,.237])
    a.set(xscale='log',yscale='log',xlim=(.25,32),ylim=(.00008,4))
    a.set_xticks([.25,.5,1,2,5,10,20,32],['¼','½','1','2','5','10','20','32'])
    a.set_yticks([.0001,.001,.01,.1,1],['0.01%','0.1%','1%','10%','100%'])
    a.minorticks_off()
    a.axhline(1,c=muted,lw=1,ls='--')
    for name,c in [('energy',teal),('ohmic',rust)]:
        a.plot(x,[r[name] for r in rows],'-o',ms=3.8,color=c)
    a.text(.39,.011,'Energy carried by pairs',color=teal,weight='bold',size=9)
    a.text(2.7,.00039,'Reference resistance',color=rust,weight='bold',size=9)
    a.text(.35,1.29,'Peak stored energy',color=muted,size=9)
    a.set_xlabel('Pulse width T in quantum time units    /    logarithmic axes',labelpad=10,fontsize=9)
    note(.346,'More than 10.5 times the earlier estimate',
         'For every width of this particular pulse, the pairs carry over 10.5 times the most\nenergy that the earlier resistance model would remove from the same field.\nThe proof covers all widths. The dots show selected calculations.')
    note(.201,'How can the curve go above 100%?',
         'The source can keep supplying energy while the particles accelerate. The two\nenergies are equal once, at a width between 18.970 and 18.974. This assumes\na uniform Sauter pulse and one trial species with electron-like mass and charge.')
    save()
    page(2,'CURRENT FEEDBACK','The electric field can reverse',
         'We then allowed the current from the charged particles to change the field.\nWith the same external driving term, the field crossed zero in both simulations.\nThe source did different amounts of work as the field changed.')
    data=read('feedback')['runs']
    text(.08,.74,'Field direction and strength',13,navy,True)
    text(.08,.707,'A negative value means the electric field points the other way.',9.4,muted)
    a=axes([.146,.425,.739,.222])
    t=np.linspace(-3,3,251)
    a.axhline(0,color=muted,lw=1)
    a.plot(t,np.cosh(t)**-2,color=navy,ls='--',lw=1.8,label='Held pulse')
    for T,c in [('3',teal),('8',rust)]:
        t,e,r=np.array(data[T]['main']['trace']).T
        a.plot(t,e,color=c,label='Coupled, T = '+T,lw=2)
    a.set(xlim=(-3,3),ylim=(-.29,1.06))
    a.set_yticks([-.25,0,.25,.5,.75,1])
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.008),ncol=3,frameon=False,fontsize=8.7)
    a.set_xlabel('Time in pulse widths    /    the held pulse peaks at zero',labelpad=9,fontsize=9)
    note(.344,'Some energy comes back',
         'In the longer test, the energy in the charged modes fell about 20% between\ntwo and three pulse widths after the center. Both the particles and the outside\nsource supplied energy to the field during this interval.')
    note(.201,'What reversed?',
         'Only the electric field in this calculation. We tracked a limited range of particle\nmomenta. The simulation contains no shrinking shell, gravity or collisions.\nHeating and expansion are still open questions.')
    save()
    page(3,'THE SHELL CONNECTION','The shape of the pulse matters',
         'We took two earlier shell histories and used their field strengths in a short\nquantum calculation. We had to choose how the test field switched on and off.\nThat choice made a large difference in some particle states.')
    w=read('window')
    d=w['runs'][0]['results']
    text(.08,.74,'Chance of finding a pair in a selected state',13,navy,True)
    text(.08,.707,'Five test states, one spin at a time. The labels give scaled longitudinal and transverse momenta.',9,muted)
    a=axes([.163,.435,.727,.207])
    x=np.arange(5)
    for i,(name,label,col) in enumerate([('sauter','Long tails',teal),('compact','Smooth, finite duration',rust)]):
        a.bar(x+(i-.5)*.33,np.array(d[name]['occupations'][2])*100,width=.31,color=col,label=label)
    a.set_xticks(x,[f'{k:g}, {p:g}' for k,p in w['modes_k_over_T_and_p_perp']])
    a.set_yticks([0,20,40,60],['0','20%','40%','60%'])
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=9)
    a.set_xlabel('Momentum labels    /    first shell history, T = 3',labelpad=10,fontsize=9)
    note(.348,'From 3.9% to 25.6% in the fourth state',
         'The two test pulses had the same peak and total impulse before we added the\nshell variation. Their squared fields integrated over time differed. Switching\nbetween the two shell histories changed all five results by less than 0.000002\npercentage points for either pulse shape.')
    note(.181,'What the shell calculation still needs',
         'The entire test fits inside one earlier time step. We need to follow the actual\nfield on shorter time scales and let its current act back on the shell before\nclaiming that a hot gas can form.')
    save()
