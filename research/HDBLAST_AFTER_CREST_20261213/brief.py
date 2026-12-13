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
    text(.08,.949,'HDblast    /    AFTER THE CREST',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,19.1,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25160852',8.2,muted)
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

import numpy as np
with PdfPages(ROOT/'brief.pdf', metadata={'Title':'HDblast | When can a contracting shell start expanding?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'OUTCOMES','When can a contracting shell start expanding?',
         'The shell starts out shrinking. An incoming signal pushes a scalar field uphill.\n'
         'If the field stays high long enough, its negative pressure can reverse the motion.\n'
         'With the same two signals, changing how fast the field transfers energy to a\n'
         'radiation fluid can give three different outcomes.')
    text(.08,.713,'First turn for a gentle descent',11,navy,True)
    text(.08,.674,'Damping rate',10,muted,True)
    for i in range(2):text(.57+i*.226,.674,'Signal '+str(i),10,muted,True,ha='center')
    for i,(val,info) in enumerate([('0 to 0.05',(0,0)),('0.90 to 1.10',(1,1)),('2.00',(1,0))]):
        yy=.609-i*.066
        rule(yy+.025)
        text(.08,yy,val,11,navy,True)
        for j,ok in enumerate(info):
            text(.57+j*.226,yy,'Expansion' if ok else 'Excluded',11,teal if ok else rust,True,ha='center')
    rule(.438)
    note(.388,'The middle range gives a local bounce',
         'For every descent parameter from 0.045 to 0.055 and both archived input\n'
         'resolutions, the middle range gives a first turn between 3.47 and 4.34 proper\n'
         'model units from contact. Between 97.60% and 98.01% of the radius remains.')
    note(.231,'What an exclusion means',
         'Recovery fails a necessary test if the potential stays between zero and the\n'
         'crest value and a proposed turn retains at least 0.01% of the initial radius.\n'
         'The gaps between the tested damping ranges remain open.')
    text(.08,.102,'Read the assumptions    /    inclusion.md and pressure.md',9,muted,True)
    save()

    page(2,'POTENTIAL','Why the descent matters',
         'Keep the incoming history and damping fixed. The scalar climbs exactly the\n'
         'same potential up to its crest. A steeper descent reduces the time available\n'
         'for the pressure to stop the shell. The curves show potential energy as a\n'
         'function of position. They are independent of the speed along each curve.')
    text(.08,.714,'Potential remaining beyond the crest',11,navy,True)
    ax=axes([.161,.49,.739,.165])
    y=np.linspace(0,.1,501)
    W=.00003
    S=np.where(y<W,W*(y/W)**3*(1-y/(2*W)),y-W/2)
    for m,c,label in [(.05,teal,'Gentle   m = 0.05'),(.08,rust,'Steeper   m = 0.08')]:
        z=100*(1-m*S/np.sqrt(.02544))**2
        ax.plot(y,z,color=c)
        ax.text(.101,z[-1],label,ha='left',va='center',size=8.6,weight='bold',color=c)
    ax.set(xlim=(0,.145),ylim=(89,101),xticks=[0,.025,.05,.075,.10],yticks=[90,95,100])
    ax.set_xlabel('Scalar displacement beyond the crest',size=9)
    ax.set_ylabel('Percent of peak',size=9)
    note(.384,'At damping rate 1',
         'On the gentle curve, both signals produce a turn. On the steeper curve,\n'
         'both lead to exclusion checkpoints by time 7.39. Increasing the damping\n'
         'rate to 1.44 restores a local turn on that same steeper curve.')
    note(.232,'A necessary pressure budget',
         'Suppose a turn takes at most 3.6 units after the final crossing of expansion\n'
         'rate −0.013058. Over that interval the scalar potential must average above\n'
         '97.93% of its peak. A brief visit to the crest cannot do this alone.')
    text(.08,.102,'Range tests    /    pressure.md, decay.md and enclosures.csv',9,muted,True)
    save()

    page(3,'WAVES AND MATTER','What is carrying the energy at the turn?',
         'The main calculation keeps one wave or two specified waves and includes\n'
         'their local charged quantum states. We bound their feedback throughout the\n'
         'approach. A separate radiation fluid receives energy through the prescribed\n'
         'damping law. Its share at the reference turn is only about four percent.')
    text(.08,.712,'Radiation share of shell energy at the reference turn',11,navy,True)
    ax=axes([.213,.505,.665,.133])
    for j,(left,right,c) in enumerate([(4.03,4.06,navy),(4.40,4.44,teal)]):
        ax.plot([left,right],[j,j],lw=10,solid_capstyle='butt',color=c)
        ax.text((left+right)/2,j+.22,f'{left:.2f}–{right:.2f}%',size=9,color=c,weight='bold',ha='center')
    ax.set(xlim=(3.96,4.52),ylim=(-.35,1.62),yticks=[0,1],yticklabels=['Signal 1','Signal 0'])
    ax.set_xlabel('Percent at m = 0.05 and damping rate 1',size=9)
    ax.grid(axis='x',color=gray,lw=.6)
    note(.396,'Could rapid exchanges supply the fluid?',
         'Even counting energy transfers in both directions as positive, work through\n'
         'the direct scalar–wave coupling falls below 9 parts in 100 million of the\n'
         'amount needed for the fluid. Both totals use the same radiation scaling.')
    note(.236,'Where the physics is missing',
         'The transfer rate into radiation is an assumption. The calculation does not\n'
         'produce it from the quantum current. Spatial transport, magnetic deflection\n'
         'and collisions are omitted. No equilibrium temperature follows.')
    text(.08,.102,'Energy accounting    /    work.md, waves.md, pair.md and fractions_check.py',9,muted,True)
    save()

    page(4,'DURATION','A first turn can be temporary',
         'How long would expansion last? We can follow a simpler fluid calculation\n'
         'much farther by leaving out the waves and charged field. Even here the\n'
         'first turn gives an incomplete answer. The table compares selected rates\n'
         'for the steeper curve, m = 0.08.')
    text(.08,.706,'Expansion in the separate fluid calculation',11,navy,True)
    for xx,h in zip([.08,.30,.64],['Damping','Signal 0','Signal 1']):text(xx,.660,h,10,muted,True)
    for i,(rate,first,second) in enumerate([('1.30','Ends at 7.99','Ends at 9.19'),('1.42','Ends at 19.01','Persists to 5,000'),('1.44','Persists to 5,000','Persists to 5,000')]):
        yy=.606-i*.063
        rule(yy+.018)
        for xx,t in zip([.08,.30,.64],[rate,first,second]):
            text(xx,yy,t,10.5,teal if t.startswith('Persists') else (rust if t.startswith('Ends') else navy),True)
    rule(.443)
    note(.400,'A different clock and a shorter list of ingredients',
         'Times in this table start at the last input sample. They use the finer input\n'
         'grid. The full wave bounds stop at the first turn or a rejection checkpoint.\n'
         'Only the separate numerical fluid comparison extends to these late times.')
    note(.235,'What would distinguish a higher-dimensional origin?',
         'A source model must predict an additional quantity, such as returning flux,\n'
         'that can be tested against an alternative source. The incoming histories are\n'
         'prescribed here. Their physical origin remains unresolved.')
    text(.08,.102,'Numerical controls    /    control.md and control.csv    /    Internal review only',9,muted,True)
    save()
