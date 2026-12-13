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
    text(.08,.949,'HDblast    /    ECHOES AND LIGHT PATHS',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,19.1,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25165890',8.2,muted)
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

def rows(name):
    with (ROOT/name).open() as fp:
        return list(csv.DictReader(fp))
change=rows('change.csv')
reach=rows('reach.csv')
names=['Fixed end','Negative return','Matched','Positive return','Free end']
colors=['#21457b',teal,'#694995',rust,'#95264b']
def intervals(ax,data,which,scale=1):
    for i,row in enumerate(data):
        l,r=[float(row[which+'_'+k+'_nrad'])*scale for k in ('min','max')]
        ax.plot([l,r],[i,i],color=colors[i],lw=6,solid_capstyle='butt')
        ax.plot([l,r],[i,i],color=colors[i],marker='|',ms=12,ls='none')
    ax.set_yticks(list(range(5)),names)
    ax.set_ylim(4.6,-.6)
    ax.grid(axis='y',visible=False)
    ax.grid(axis='x',color=gray,lw=.7)

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can an echo reveal an extra dimension?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'QUESTION','Can an echo reveal an extra dimension?',
         'An echo can change whether a contracting universe begins to expand in\n'
         'this model. Ordinary oscillators can produce exactly the same echo. To test\n'
         'the surrounding geometry, we ask a different question. How far can a signal\n'
         'travel if it is free to leave the modeled three-dimensional shell?')
    text(.08,.710,'Two paths with the same start and finish times',12,navy,True)
    ax=fig.add_axes([.085,.444,.83,.209])
    x=np.linspace(0,1,1001)
    y=(x*5)%1
    ax.axhline(0,lw=1.2,c=navy)
    ax.plot(x,4*x*(1-x),color=teal,lw=2.5)
    ax.plot(x,4*y*(1-y)/25,color=rust,lw=1.9)
    for t in np.linspace(0,1,6):
        ax.scatter(t,0,s=31,color=navy,zorder=4)
    ax.text(.50,1.07,'One uninterrupted flight',ha='center',size=10,color=teal,weight='bold')
    ax.text(.50,.18,'Five flights with four required returns',ha='center',size=10,color=rust,weight='bold')
    ax.text(0,-.14,'Start',ha='left',va='top',color=muted,size=9)
    ax.text(1,-.14,'Finish',ha='right',va='top',color=muted,size=9)
    ax.set(xlim=(-.01,1.01),ylim=(-.32,1.23))
    ax.axis('off')
    text(.08,.419,'Schematic depth into the surrounding space over time. Dots lie on the shell.',9,muted)
    rule(.38)
    note(.35,'The greatest reach in a fixed time',
         'In the chosen five-dimensional geometry, one ray leaves the shell and returns\n'
         'only at the end. Forcing it back four times reduces the maximum distance.\n'
         'A signal confined to the shell passes through it at every instant, so the same\n'
         'rule costs no distance, even if the local speed changes with time.')
    note(.19,'What this test can establish',
         'This difference is a prediction about causal paths. We have no observation\n'
         'of the predicted signal. Its emission and detection still need a physical model.')
    save()

    page(2,'REFLECTION','The same 9% return can have two outcomes',
         'A scalar field on the shell sends energy along an internal channel. At a join,\n'
         'a second channel carries most of that energy onward. Reciprocal choices of\n'
         'the second channel’s impedance reflect the same fraction of incident power.\n'
         'They give the returning wave opposite signs.')
    text(.08,.70,'One encounter at the internal join',11,navy,True)
    for i,(label,z,info,c) in enumerate([('Reversed wave','13/7','Turn into expansion',teal),
                                        ('Same-sign wave','7/13','Turn excluded*',rust)]):
        x=.08+.447*i
        text(x,.639,label,12,c,True)
        text(x,.599,'Impedance ratio  '+z,10,muted)
        a=fig.add_axes([x,.519,.38,.043])
        a.barh(0,.91,color='#dce7ec')
        a.barh(0,.09,left=.91,color=c)
        a.set_xlim(0,1)
        a.text(.03,0,'91% transmitted',va='center',size=9,color=navy)
        a.axis('off')
        text(x,.504,'9% reflected',10,c,True)
        text(x,.447,info,11,navy,True)
    rule(.393)
    note(.36,'How the outcomes were checked',
         'Both incident histories at two input resolutions and two solver step sizes give\n'
         'the same split. For reflected amplitudes from −0.300 to −0.299, the shell\n'
         'turns at 6.16 to 7.39 proper model units from contact. For +0.299 to +0.300,\n'
         'it reaches a pressure obstruction by 6.22 units.')
    text(.08,.202,'* The exclusion assumes the same regular gravity, a potential between zero and its\n'
                     '   crest after the checkpoint, and a proposed turn radius at least 0.01% of the\n'
                     '   contact radius. A turn means the start of expansion. Its duration is unknown.',9.6,muted)
    save()

    page(3,'CALCULATION','How much distance do four returns cost?',
         'We compare the largest angles reachable in the same time, with and without\n'
         'four required returns to the shell. The gap is positive in all 28 overlapping\n'
         'intervals. In the final ten, the five channel choices give separate ranges.')
    text(.08,.724,'Angular gap by channel, in nanoradians',11,navy,True)
    ax=axes([.265,.426,.625,.249])
    for name,color in zip(['fixed','negative','matched','positive','free'],colors):
        group=[r for r in reach if r['channel']==name and r['gap_min_nrad']]
        t=[float(r['s0']) for r in group]
        lo,hi=[np.array([float(r['gap_'+k+'_nrad']) for r in group]) for k in ('min','max')]
        ax.fill_between(t,lo,hi,color=color,alpha=.18)
        ax.plot(t,lo,color=color,lw=1)
        ax.plot(t,hi,color=color,lw=1)
    ax.set(xlim=(1,3.7),ylim=(0,54),xlabel='Start of a 0.5-unit interval on the channel clock')
    ax.axvline(2,color=navy,lw=.9,ls='--')
    ax.text(2.05,47,'First return at 2',color=muted,size=9)
    ax.set_xticks([1,1.5,2,2.5,3,3.5,3.7])
    for i,name in enumerate(names):
        text(.08,.654-.041*(4-i),name,9,colors[i],True)
    text(.08,.335,'At the right edge the channels are ordered from fixed at the bottom to free at the top.\n'
                     'Bands enclose the calculations at sampled starts. Lines between starts guide the eye.',9,muted)
    note(.244,'A very small effect',
         'From 3.7 to 4.2, light on the shell covers about 0.106 radians. The unrestricted\n'
         'bulk path with a negative partial return gains only about 10 to 13 billionths\n'
         'of a radian. These angles describe distances on the modeled shell. Mapping\n'
         'them to the sky would require an expansion history and a physical scale.')
    save()

    page(4,'DISCRIMINATION','One comparison before and after the echo',
         'Subtract the gap from 1.5 to 2.0 from the gap from 3.7 to 4.2 on the same\n'
         'history. This cancels a constant angular bias per flight. A change in launch\n'
         'or detection delays between the tests could still affect the comparison.')
    text(.08,.719,'Change in angular gap, in nanoradians',11,navy,True)
    ax=axes([.28,.457,.61,.222])
    ax.axvline(0,color=navy,ls='--',lw=1)
    intervals(ax,change,'change')
    ax.set_xlim(-5,46)
    text(.08,.391,'Ranges include both signals, grids and solver step sizes. The partial cases include\n'
                     'amplitudes of either sign with magnitudes 0.299–0.300 and 0.310–0.316.',9.3,muted)
    note(.305,'A precision target',
         'In the model the five ranges stay distinct with total error up to 1.64 nanoradians.\n'
         'Testing for a nonzero change in every case needs smaller errors. A total error\n'
         'of 0.72 nanoradians suffices. No instrument sensitivity is assumed.')
    note(.166,'Open question',
         'Can a physical wave produce a detectable first arrival on the predicted path?\n'
         'A spherical pulse alone supplies no directional tensor source in this model.')
    save()
