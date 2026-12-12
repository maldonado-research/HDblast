"""Illustrated overview. Uses the rounded bounds in endpoints.md and annuli.md and the archived histories."""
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
    text(.08,.949,'HDblast    /    CLOUD 7',10,teal,True)
    text(.92,.949,label+'      /      12 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25136221',8.2,muted)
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

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can the charged particles fit the energy budget?'}) as pdf:
    page(1,'THE ENERGY TEST','Could the wave afford the particles?',
         'In two earlier simulations, an electric wave grew on a shrinking shell. Could\ncharged particles have been present while that wave grew as calculated?\nWe gave the particles the least costly starting state that quantum rules allow.')
    text(.08,.739,'Two readings of energy per volume, added together',12.8,navy,True)
    text(.08,.701,'Scaled model units    /    start and end of the same short interval',9.6,muted)
    a=axes([.09,.432,.814,.23])
    a.grid(False)
    a.set(xlim=(0,85),ylim=(-.43,2.7),yticks=[],xticks=[0,20,40,60,80])
    for i,(length,c,label,val) in enumerate([
            (16.6,teal,'All the energy in the wave and its reserve','< 16.6'),
            (30.9,rust,'Minimum required by the particles, simple estimate','> 30.9'),
            (68.54,navy,'Stronger bound including more particle momenta','> 68.54')]):
        y=2-i
        a.barh(y,length,height=.26,color=c)
        a.text(0,y+.28,label,color=muted,fontsize=9.6,va='bottom')
        a.text(length+1.65,y,val,va='center',weight='bold',size=10,color=c)
    note(.36,'At least one reading breaks the budget',
         'We checked how much energy the particles needed at the beginning and at the\nend. A state that costs very little at one time can cost a lot at the other. The sum\ntests whether both readings could fit. It does not measure energy produced.')
    note(.213,'Which assumptions lead to the conflict?',
         'We kept the earlier electric field and motion fixed. We assumed a uniform patch,\none electron-like species, no collisions, no escape, no magnetic deflection and\nno other energy supply. The test covers about 3.77 × 10⁻¹⁹ seconds at our scale.')
    save()
    page(2,'A SEPARATE SIMULATION','The local electric field reverses',
         'Next we let a current change the electric field. We started with a wave already\npresent and reset the charged field to its vacuum state. We followed only a\nlimited range of particle momenta. This artificial restart skips the earlier conflict.')
    text(.08,.739,'Electric field compared with its starting value',13,navy,True)
    text(.08,.702,'First shell history    /    negative values mean the field points the other way',9.5,muted)
    d=read('patch')['runs']['0-16384']
    a=axes([.15,.43,.735,.225])
    a.axhline(0,color=muted,lw=1)
    a.set(xlim=(0,64),ylim=(-.41,1.14),xticks=np.arange(0,65,8),yticks=[-.25,0,.25,.5,.75,1])
    for k,c,style in [('no_current',navy,'--'),('main',teal,'-')]:
        rows=d[k]['states']
        a.plot([r['s'] for r in rows],[r['electric']/rows[0]['electric'] for r in rows],style,color=c)
    a.text(41,.835,'No current',size=9.5,color=navy,weight='bold')
    a.text(7,.51,'With current',size=9.5,color=teal,weight='bold')
    a.scatter(d['main']['zero'],[0],s=43,color=rust,zorder=5)
    a.text(48,-.16,'Reversal',ha='right',color=rust,weight='bold',size=9.5)
    a.set_xlabel('Time after the restart in quantum units',labelpad=9,fontsize=9)
    note(.345,'Where did the energy come from?',
         'Just after the reversal, the rolling scalar field had supplied about 1% of the\nenergy in the charged field. Almost all the rest came from the wave that was\nalready there. Both shell histories gave nearly the same result.')
    note(.202,'Some energy came back',
         'Between times 52 and 64, the charged field gave back about 10% of its energy.\nMost returned to the wave. The shell kept shrinking throughout the test.\nA reversal of the local electric field is no evidence of cosmic expansion.')
    save()
    page(3,'A CHECK ON THE METHOD','How much does the cutoff matter?',
         'A computer can only follow a limited range of momenta. In a separate pulse\nexperiment, we started with zero electric field. We turned off the outside drive\nand watched the field respond to the current from charged particles.')
    text(.08,.74,'First field reversal, in pulse widths',13,navy,True)
    text(.08,.704,'Each dot uses a different limit on the momentum included in the calculation.',9.4,muted)
    runs=read('current')
    a=axes([.165,.435,.725,.22])
    r=[12,16,24,32]
    a.set(xlim=(11,33),ylim=(3.348,3.417),xticks=r,yticks=[3.35,3.37,3.39,3.41])
    for k,c in [('bare',rust),('matched',teal)]:
        a.plot(r,[runs[k+str(z)]['zeros'][0] for z in r],'-o',ms=5,color=c)
    a.text(13,3.388,'Original calculation',color=rust,weight='bold',fontsize=9.5)
    a.text(13,3.363,'After matching the weak-field response',color=teal,weight='bold',fontsize=9.5)
    a.set_xlabel('Momentum cutoff in quantum units',labelpad=9,fontsize=9)
    note(.349,'About 16 times less sensitive in this comparison',
         'We adjusted the calculation so a slow, weak field has the same response at\neach cutoff. The shift in reversal time fell from about 0.0121 to 0.00074 pulse\nwidths. We still cannot say how precise the instantaneous current is.')
    note(.207,'What this changes for HDblast',
         'The next shell calculation needs to let the current change the field before the\nwave grows so strong. It also needs a physical starting state. These tests leave\nopen whether a hot gas forms and whether a higher-dimensional event occurred.')
    save()
