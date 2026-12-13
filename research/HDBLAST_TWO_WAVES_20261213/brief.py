"""Draw three comparisons using archived trajectories."""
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
    text(.08,.949,'HDblast    /    CLOUD 10',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25140746',8.2,muted)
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
def curves(name):
    item=runs[name]['curves']
    return dict(zip(item['keys'],np.array(item['values']).T))

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can two wavelengths share the energy of a contracting shell?','Author':'Ricardo Maldonado'}) as pdf:
    page(1,'THE ENERGY SUPPLY','Can a short wave stop the driving field?',
         'We gave a shorter wave just 0.1% of the initial magnetic energy. Both waves draw\n'
         'energy from one scalar field on a contracting shell. Which wave the particles feel\n'
         'determines whether the scalar keeps climbing its potential.')
    text(.08,.731,'Scalar speed near the turn',12.4,navy,True)
    text(.92,.727,'PULSE 0',9,muted,True,ha='right')
    ax=axes([.14,.446,.76,.232])
    for name,col,desc in [('crfine0',teal,'Both waves drive charges'),('nf0',rust,'Long wave alone drives charges')]:
        d=curves(name)
        ax.plot(d['s']/1e3,d['u'],color=col,label=desc)
    v=runs['nf0']['end']
    ax.scatter([v['s']/1e3],[0],s=32,c=rust,clip_on=False,zorder=4)
    ax.set(xlim=(692,746),ylim=(0,.174),yticks=[0,.04,.08,.12,.16],
           xticks=[695,705,715,725,735,745],xlabel='Time from contact, s / 1,000')
    ax.legend(loc='lower left',frameon=False,fontsize=9)
    note(.363,'When the short wave can grow freely',
         'The scalar turns back at 15.98% and 15.89% of the distance to its crest in the two\n'
         'simulations. The short wave holds about 93% of the excitation energy at the turn.\n'
         'The shell itself is still contracting.')
    note(.217,'When the particles respond to both waves',
         'In two equal regions the current restrains the short wave. At the same times, the scalar\n'
         'speed remains near 0.155. This comparison follows particles through field reversals\n'
         'and assumes they lose information about their quantum phases.')
    save()

    page(2,'THE CURRENT','One wave gains while particles absorb',
         'The long wave points the same way in both regions. The short wave points in opposite\n'
         'directions. Each region absorbs energy, yet the two currents together do positive\n'
         'work on the longer wave by the time one local electric field first reverses.')
    text(.08,.735,'Magnitude of the electric field in the reversing region',12,navy,True)
    text(.92,.731,'UNITS OF E₀',9,muted,True,ha='right')
    ax=axes([.14,.504,.76,.18])
    for i,col in [('0',teal),('1',rust)]:
        d=curves('fine'+i)
        ax.plot(d['s']/1e3,abs(d['y3']-d['y12'])/d['alpha']**2,color=col,label='Pulse '+i,lw=1.65)
        ax.scatter(d['s'][-1]/1e3,0,color=col,s=28,clip_on=False,zorder=4)
    ax.set(ylim=(0,.05),xlim=(390,695),yticks=[0,.02,.04],
           xticks=[400,450,500,550,600,650],xlabel='Time from contact, s / 1,000')
    ax.legend(loc='upper right',frameon=False,fontsize=8,ncol=2)
    text(.08,.423,'Contributions to the long wave at that reversal',12,navy,True)
    text(.08,.386,'Current contribution',9.3,teal,True)
    text(.92,.386,'Scalar contribution',9.3,navy,True,ha='right')
    ax=axes([.2,.263,.72,.105])
    for i in [0,1]:
        f=runs['fine'+str(i)]['fraction']
        for a,b,col in [(0,f,teal),(f,1,navy)]:
            ax.barh(1-i,b-a,left=a,color=col,height=.74)
            ax.text((a+b)/2,1-i,f'{100*(b-a):.1f}%',ha='center',va='center',fontsize=10,color='white',weight='bold')
    ax.grid(False)
    ax.set(yticks=[1,0],yticklabels=['Pulse 0','Pulse 1'],xlim=(0,1),xticks=[])
    ax.spines['bottom'].set_visible(False)
    note(.226,'A small and temporary transfer',
         'The amount gained is less than 0.046% of what the short wave gave the charges.\n'
         'The bars divide the energy of the long wave alone. In the extended simulations\n'
         'the long wave later gives back more than it received.')
    save()

    page(3,'THE GEOMETRY','Local peaks can rise as the RMS falls',
         'We isolated the short wave and compared a uniform strength with a smooth profile\n'
         'on a three-sphere. Both start with the same magnetic energy. Strong regions create\n'
         'particles earlier, changing the field across the entire wave.')
    text(.08,.73,'Electric strength at the first crest',12.2,navy,True)
    text(.92,.727,'PULSE 0    /    UNITS OF E₀',9,muted,True,ha='right')
    ax=axes([.312,.471,.60,.2])
    vals=[runs['full0']['peak']['electric'],runs['shape240']['peak']['electric']/np.sqrt(11),
          runs['shape240']['peak']['electric']]
    for i,v in enumerate(vals):
        ax.barh(2-i,v,color=[muted,teal,rust][i],height=.6)
        ax.text(v+.001,2-i,f'{v:.4f}',va='center',fontsize=9.5,weight='bold')
    ax.grid(False)
    ax.set(yticks=[2,1,0],yticklabels=['Uniform','Smooth, RMS','Smooth, maximum'],xlim=(0,.055),xticks=[])
    ax.spines['bottom'].set_visible(False)
    text(.08,.437,'RMS is the square root of the volume average of the squared field.',9.4,muted)
    note(.37,'Why the two regions are only a first test',
         'No smooth pair of orthonormal profiles can reproduce the two-region production rates\n'
         'for each wave alone and a mixture at fixed RMS strength. The mixed run’s short seed\n'
         'is also small, about 1.83 free excitations for one assumed oscillator.')
    note(.22,'What would change the conclusion?',
         'The next test should let particles travel through smooth fields and check whether the\n'
         'long wave still gains energy. The incident pulse is assumed. These calculations do not\n'
         'establish thermalization or a higher-dimensional origin of the Big Bang.')
    save()
