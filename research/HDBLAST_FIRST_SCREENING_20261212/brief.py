"""Draw three pages from the archived surge calculations."""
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
    text(.08,.949,'HDblast    /    CLOUD 8',10,teal,True)
    text(.92,.949,label+'      /      12 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25137494',8.2,muted)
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

runs=read('runs')['runs']
def samples(name):
    data=runs[name]
    fields=read('runs')['labels']
    prefix=[dict(zip(fields,row[1:])) for row in data['samples']]
    return sorted(prefix+[data['end']],key=lambda row:row['s'])
def vals(rows,c):
    return np.array([r[c] for r in rows])
with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | What stops the first electric surge on a contracting shell?'}) as pdf:
    page(1,'THE FIRST SURGE','What stops the electric field from growing?',
         'A pulse reaches a contracting shell and a tiny magnetic seed starts to grow.\nThe electric field creates pairs of charged particles. As they accelerate, their\ncurrent opposes the field. In both simulations that current wins.')
    text(.08,.739,'Electric field in a small patch of the shell',12.8,navy,True)
    text(.08,.701,'Percent of the reference field    /    two incoming pulse shapes',9.6,muted)
    a=axes([.147,.42,.74,.225])
    for j,color in enumerate([teal,rust]):
        for k,style in [('noCurrent'+str(j),'--'),('fresh'+str(j)+'-16384','-')]:
            rows=samples(k)
            a.plot(1e3*vals(rows,'t'),100*vals(rows,'electric'),style,color=color,lw=1.6 if style=='--' else 2.5)
    a.set(xlim=(1.31,1.66),ylim=(-.2,11.05),xticks=[1.32,1.4,1.48,1.56,1.64],yticks=range(0,11,2))
    a.text(1.318,8.75,'Dashed lines show what happens\nwith the current switched off.',size=9.2,color=muted)
    a.text(1.565,3.9,'Both peak\nnear 3.19%',size=9.6,weight='bold',color=navy)
    a.set_xlabel('Time since contact in thousandths of one shell time unit',labelpad=8,fontsize=9)
    text(.08,.34,'●  Pulse 0',9.6,teal,True)
    text(.265,.34,'●  Pulse 1',9.6,rust,True)
    text(.45,.34,'Solid lines stop at the first zero after the peak.',9.3,muted)
    note(.286,'Why compare with 10%?',
         'An earlier HDblast calculation found that at this field strength even the least costly\nparticle state could exceed the available energy budget on the old path. Here we let\nthe current change that path from the start. Both fields turn around much earlier.')
    note(.163,'What we assumed',
         'One electron-like species, a local rule for creating pairs and a uniform field in the\npatch. The signal driving the shell comes from the earlier simulation.')
    save()
    page(2,'THE ENERGY ACCOUNT','Where did the energy go?',
         'The field pays for the particles twice. First it supplies their mass and sideways\nmotion at creation. Then it pushes positive and negative charges in opposite\ndirections. Almost all the work goes into that second step.')
    text(.08,.739,'Energy per volume during the first surge',12.8,navy,True)
    text(.08,.701,'Pulse 0    /    thousandths of a comoving energy unit',9.6,muted)
    a=axes([.147,.423,.74,.225])
    rows=samples('fresh0-16384')
    for k,color in [('roll',navy),('D',teal),('wave',rust)]:
        a.plot(1e3*vals(rows,'t'),1e3*vals(rows,k),color=color)
    a.axvline(1.48859,lw=1,color=muted,ls=':')
    a.text(1.483,1.92,'Field peak',ha='right',color=muted,size=9.2)
    a.set(xlim=(1.36,1.64),ylim=(-.05,2.55),xticks=[1.36,1.42,1.48,1.54,1.60],yticks=[0,.5,1,1.5,2,2.5])
    a.set_xlabel('Time since contact in thousandths of one shell time unit',labelpad=8,fontsize=9)
    text(.08,.341,'●  Work supplied by scalar',9.5,navy,True)
    text(.462,.341,'●  Particles',9.5,teal,True)
    text(.69,.341,'●  Wave',9.5,rust,True)
    note(.286,'The source keeps supplying energy after the peak',
         'At the first zero after the peak, the particles hold almost five times the energy the\nwave held at its peak. In each run, less than 0.046% of the work on the particles\npaid for creating them. More than 99.95% went into accelerating them.')
    note(.163,'A test for heat',
         'The pressure is concentrated along the field. An ordinary gas in local thermal\nequilibrium would exert equal pressures in every direction. The pairs fail that test.')
    save()
    page(3,'CHECKS AND LIMITS','The peak tells only part of the story',
         'We held the radius and the speed of the rolling scalar fixed at values close\nto those at the first peak. The field reached nearly the same height. This time\nit turned upward just before reaching zero.')
    text(.08,.739,'How close did the field get to zero?',12.8,navy,True)
    text(.08,.701,'Percent of the reference field    /    time measured separately from each peak',9.6,muted)
    a=axes([.147,.426,.74,.224])
    for name,color in [('fixedFine',rust),('fresh0-16384',teal)]:
        rows=samples(name)
        dt=(vals(rows,'s')-runs[name]['peak']['s'])*.001
        y=100*vals(rows,'electric')
        a.plot(dt,y,color=color)
        a.scatter(dt[-1],max(0,y[-1]),color=color,s=33,zorder=5)
    a.set(xlim=(52,141),ylim=(-.005,.14),xticks=[60,80,100,120,140],yticks=[0,.04,.08,.12])
    a.text(76,.025,'Evolving shell\ncrosses zero',ha='center',color=teal,weight='bold',size=9.3)
    a.text(118,.085,'Fixed drive',color=rust,weight='bold',size=9.3)
    a.text(135,.026,'Minimum near 0.011%',ha='right',color=rust,size=9)
    a.set_xlabel('Time after peak in thousands of particle time units',labelpad=8,fontsize=9)
    text(.08,.338,'The closest view    /    pulse 0 and the fixed drive at scalar speed 0.156',9.4,muted)
    note(.288,'What the mathematics checks',
         'With this fixed drive, an independent bound places the first peak between 3.1896%\nand 3.18973% of the reference field. The small positive minimum comes from the\nsimulation. The proof applies only to the peak under the fixed conditions.')
    note(.165,'What remains open',
         'We stop before repeated passages and omit collisions. The next test is whether the\nparticles return their energy to the field or scatter fast enough to form a hot gas.\nThese results do not establish a higher-dimensional origin for the Big Bang.')
    save()
