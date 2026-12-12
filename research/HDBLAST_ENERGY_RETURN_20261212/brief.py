"""Draw the energy and wavelength comparisons in the three-page brief."""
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
    text(.08,.949,'HDblast    /    CLOUD 9',10,teal,True)
    text(.92,.949,label+'      /      12 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25138060',8.2,muted)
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
def series(i,key):
    r=runs['primary'+str(i)]
    rows=r['samples']+[r['end']]
    return np.array([t[key] for t in rows])
with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Energy return after the field reverses'}) as pdf:
    page(1,'THE REVERSAL','How much energy do particles give back?',
         'An electric wave accelerated particles on a small patch of a contracting shell.\nWhen the field reversed, it slowed the particles down. The particles gave back\nmost of their energy. Then the current changed direction and they regained some.')
    text(.08,.738,'Net electric work given back by the particles',12.5,navy,True)
    text(.08,.701,'Percent of their energy at the first electric zero after the initial surge',9.7,muted)
    a=axes([.145,.427,.74,.23])
    for i,c in enumerate([teal,rust]):
        s=series(i,'s')/1000
        r=100*series(i,'returned')
        a.plot(s,r,color=c)
        a.scatter(s[-1],r[-1],s=26,color=c)
    a.set(xlim=(0,80),ylim=(0,100),yticks=[0,20,40,60,80,100],xticks=[0,20,40,60,80])
    a.text(5,81,'Maximum return',size=10,weight='bold')
    a.text(5,65,'84.66% and 84.91%',size=10)
    a.set_xlabel('Time after reversal in thousands of particle time units',labelpad=9,fontsize=9)
    text(.08,.342,'●  Pulse 0',9.6,teal,True)
    text(.27,.342,'●  Pulse 1',9.6,rust,True)
    text(.46,.342,'Dots mark the next electric zero in each run.',9.3,muted)
    note(.286,'Where the energy ends up',
        'By the next zero the net return is 77.92% and 78.30%. Almost all of it has gone back\nthrough the wave to the rolling scalar field that powered it. The particles still carry\nabout 22% of their starting energy. The pressure is concentrated along the field.')
    note(.161,'What this comparison assumes',
        'One wave, a uniform patch, one electron-like species and no collisions. New pairs\ncan form on the return path. We average over quantum phases between passages.')
    save()
    page(2,'THE ENERGY ACCOUNT','The wave passes the energy on',
         'For pulse 0, start with 100 units of particle energy at the first reversal.\nAs the particles slow down, the wave grows again. It transfers energy to the\nrolling scalar even while it grows. The scalar keeps receiving energy afterward.')
    text(.08,.732,'Where the initial 100 units go',12.8,navy,True)
    a=fig.add_axes([.08,.455,.84,.218])
    a.set(xlim=(0,100),ylim=(-.5,3.85))
    a.axis('off')
    for i,(name,k) in enumerate([('First electric zero','start'),('Half returned','half'),
                                  ('Maximum net return','current_zero'),('Next electric zero','end')]):
        y=3-i
        v=runs['primary0'][k]
        a.text(0,y+.3,name,va='bottom',size=9.4,color=muted)
        left=0
        for tag,c in zip(['residual','stored','scalar'],[navy,rust,teal]):
            width=100*max(0,v[tag])
            if width>.01:
                a.barh(y,width,.45,left=left,color=c)
                a.text(left+width/2,y,f'{width:.1f}',color='white',ha='center',va='center',size=8.5,weight='bold')
                left+=width
    text(.08,.426,'●  Particles',9.8,navy,True)
    text(.35,.426,'●  Wave',9.8,rust,True)
    text(.59,.426,'●  Rolling scalar',9.8,teal,True)
    text(.08,.38,'Values are rounded. The mass correction from contraction is too small to see.',9.2,muted)
    note(.315,'A result that survives changing the creation rate',
        'For both starting populations the model requires a maximum return above 83.7%,\neven if we suppress the local pair source by any amount down to zero. The electric\nfield can never hold as much as 19% of the initial particle energy at one instant.')
    note(.186,'Why some energy stays behind',
        'Particles born at different times have different momenta. A common electric push\ncannot stop them all together. Their spread limits the net return to less than 88.51%\nin either run while the shell contracts and the original particles stay in the patch.')
    save()
    page(3,'A SECOND WAVELENGTH','Can the same drive power another wave?',
         'The original calculation keeps one wave, called harmonic 3. We tested the\nenergy budget if harmonic 12 also grows with the same coupling and no damping.\nWe gave it just one thousandth of the original seed energy at first contact.')
    text(.08,.738,'Energy required by the deadline',12.5,navy,True)
    text(.08,.701,'Lower bounds in thousandths of a shell density unit    /    time 735,996 from contact',9.3,muted)
    a=axes([.145,.462,.74,.18])
    a.set(xlim=(0,26),ylim=(-.55,1.65),xticks=[0,5,10,15,20,25],yticks=[0,1],yticklabels=['Pulse 1','Pulse 0'])
    a.grid(False)
    for i,z in enumerate([12.3,3.4]):
        a.barh(i,11.7,.42,color=teal)
        a.barh(i,z,.42,left=11.7,color=navy)
        a.text(5.85,i,'11.7',ha='center',va='center',size=9.5,weight='bold',color='white')
        a.text(11.7+z/2,i,str(z),ha='center',va='center',size=9.5,weight='bold',color='white')
    a.axvline(14,color=rust,ls='--',lw=1.3)
    a.text(14.45,1.45,'Total available < 14',size=9.3,weight='bold',color=rust)
    text(.08,.401,'●  Scalar motion',9.6,teal,True)
    text(.5,.401,'●  Extra wave',9.6,navy,True)
    note(.338,'The two contributions cannot fit together',
        'For both pulse shapes, keeping the scalar speed above the tested limits would\nrequire more energy than the whole shell receives. If this extra mode is present,\nsomething has to change. The drive could slow down or a current could damp the wave.')
    note(.206,'What to test next',
        'Let both wavelengths draw on one energy supply and calculate which particles can\nrespond to each. The extra wave and its seed are assumptions. The simulations do\nnot establish a hot plasma or a higher-dimensional cause for the Big Bang.')
    save()
