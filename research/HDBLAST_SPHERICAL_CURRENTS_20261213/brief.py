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
    text(.08,.949,'HDblast    /    SPHERICAL CURRENTS',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25141685',8.2,muted)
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

runs=read('results')
table=read('release')
paths=np.load(ROOT/'paths.npz')
with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Currents on a contracting sphere','Author':'Ricardo Maldonado'}) as pdf:
    page(1,'ENERGY BUDGET','The scalar keeps climbing',
         'Can a short wave drain the energy driving a scalar field on a contracting shell?\n'
         'In an earlier control the scalar stopped when the short wave grew unchecked.\n'
         'When the full electric field creates charged pairs, we can exclude such a stop\n'
         'over the same interval for both incident pulses.')
    text(.08,.722,'Scalar velocity in shell units',11,navy,True)
    ax=axes([.15,.46,.735,.213])
    ax.fill_between([300,905.082],0,.118,color='#edf2f6')
    ax.plot([300,905.082],[.118]*2,color=muted,lw=1.2,ls='--')
    ax.text(887,.105,'Excluded by the bound',ha='right',color=muted,fontsize=9)
    for i,col in enumerate([teal,rust]):
        d=dict(zip(paths['labels'],paths['mainsame'+str(i)].T))
        ax.plot(d['s']/1000,d['u'],color=col,ls='--' if i else '-',label='Pulse '+str(i))
    ax.set(xlim=(0,910),ylim=(0,.175),xticks=[0,150,300,450,600,745,905],yticks=[0,.04,.08,.118,.16])
    ax.set_yticklabels(['0','.04','.08','.118','.16'])
    ax.set_xlabel('Time from contact, s in thousands',labelpad=6)
    ax.legend(frameon=False,loc='upper left',fontsize=9)
    text(.08,.385,'Lines show two simulated waves with coincident maxima through s = 745,008.\n'
         'The analytic bound continues to about 905,082 and allows many more fields.',9.4,muted)
    note(.315,'Why the bound holds','An electric impulse large enough to drain the scalar would have to create and\n'
         'accelerate particles costing more energy than the scalar could supply. Even a field\n'
         'that reverses many times must pass every intermediate impulse along the way.')
    note(.189,'What it assumes','Both curl signs and gradients through 1200 are allowed. With the stated local birth\n'
         'rate, collisionless motion and consistent work, wave and particle density stays below\n'
         '1.85 × 10⁻¹⁵ in shell units through t = 0.002. This is a conditional result.')
    save()
    page(2,'MISSING CURRENTS','Two waves miss most of the current',
         'The electric field varies across the three-sphere. New particles form fastest where\n'
         'the field is strongest. Their concentrated current has a different spatial shape\n'
         'from the waves that produced them.')
    text(.08,.743,'Share of squared current at the first short-wave peak',11,navy,True)
    ax=fig.add_axes([.205,.572,.69,.134])
    for i in [0,1]:
        y=1-i
        h=runs['mainsame'+str(i)]['peakResidual']*100
        ax.barh(y,100-h,height=.7,color=navy)
        ax.barh(y,h,left=100-h,height=.7,color=rust)
        for x,z in [((100-h)/2,100-h),(100-h/2,h)]:
            ax.text(x,y,f'{z:.2f}%',color='white',weight='bold',ha='center',va='center')
    ax.set(xlim=(0,100),xticks=[],yticks=[1,0],yticklabels=['Pulse 0','Pulse 1'])
    ax.tick_params(length=0,pad=12)
    ax.spines['bottom'].set_visible(False)
    text(.205,.557,'Retained in two waves',9,navy,True)
    text(.525,.557,'Outside the two waves',9,rust,True)
    text(.08,.498,'These are fractions of the spatial norm squared. They do not measure energy loss.\n'
         'Both placements of the wave maxima give the same percentages to this precision.',9.4,muted)
    note(.412,'Why the energy check can still pass','Each wave does work only through the part of the current aligned with its own\n'
         'shape. The omitted current is perpendicular to both shapes, so it drops out of\n'
         'the work calculation even when it is large.')
    note(.274,'Which fields should respond first?','For a pure short wave of one sign within the tested field limit, the current along\n'
         'harmonic 14 exceeds 74% of its amplitude along harmonic 12. At least 8% of its\n'
         'squared norm lies in gradient fields. These are separate analytic comparisons.')
    text(.08,.132,'The next experiment lets these fields change the current that generated them.',10,teal,True)
    save()
    page(3,'WORK BY THE LONG WAVE','The direction of transfer changes',
         'We restarted the two waves at s = 360,000. The scalar and radius follow the same\n'
         'recorded histories as before. Each additional field can now respond to the current\n'
         'and change where new particles form.')
    text(.08,.743,'Work by the long wave at s = 525,600',11,navy,True)
    text(.08,.706,'Values in units of 10⁻¹⁴ of scaled comoving work, integrated since restart',9.2,muted)
    xs=[.365,.505,.705,.845]
    for x,h in [(.435,'Coincident maxima'),(.775,'Disjoint maxima')]:
        text(x,.655,h,10,navy,True,ha='center')
    text(.08,.612,'Fields kept',9,muted)
    for j,x in enumerate(xs):text(x,.612,'Pulse '+str(j%2),9,muted,ha='center')
    for i,(key,label) in enumerate(zip(['two','three','denseB','sevenC'],['2','3','4','7'])):
        y=.56-.053*i
        rule(y+.017)
        text(.08,y,label,10,navy,True)
        for x,k in zip(xs,['same0','same1','apart0','apart1']):
            q=table[key+k]['end']['K3']*1e14
            text(x,y,(f'{q:+.0f}' if not i else f'{q:+.2f}').replace('-','−'),10,teal if q<0 else rust,True,ha='center')
    rule(.365)
    text(.08,.342,'−  Current feeds the long wave',9.7,teal,True)
    text(.52,.342,'+  Long wave feeds the current',9.7,rust,True)
    note(.285,'What survives the comparison?','All four signs change between two and seven fields. The seven-field signs persist\n'
         'on the tested grids, but some magnitudes shift by nearly 12% on refinement.\n'
         'A prediction for the full field requires more wavelengths and charge conservation.')
    text(.08,.148,'The total energy bound leaves these small transfers open. Neither result establishes\n'
         'thermalization or a higher-dimensional origin for the Big Bang.',10,muted)
    save()
