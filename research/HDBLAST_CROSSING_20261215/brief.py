"""Build the two-page public summary from the checked tables with ReportLab."""
import csv
from pathlib import Path
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

HERE=Path(__file__).resolve().parent
for key,font in [('Body','DejaVuSans'),('Bold','DejaVuSans-Bold'),('Head','DejaVuSerif')]:
    pdfmetrics.registerFont(TTFont(key,'/usr/share/fonts/truetype/dejavu/'+font+'.ttf'))
c=canvas.Canvas(str(HERE/'brief.pdf'),pagesize=(612,792),invariant=1)
c.setTitle('HDblast | Can a single burst heat enough visible matter?')
c.setAuthor('Ricardo Maldonado')
ink='#152F3D'
teal='#036E65'
rust='#AD4D20'
note='#3F5661'
faint='#CBDAD8'
def txt(x,y,s,font='Body',sz=10,color=ink,align='left'):
    c.setFillColor(HexColor(color))
    c.setFont(font,sz)
    width=pdfmetrics.stringWidth(s,font,sz)
    assert width<=526 and (x+width<=576 if align=='left' else x-width>=35),s
    (c.drawString if align=='left' else c.drawRightString)(x,792-y,s)
def para(y,s,width=512,sz=10.6,step=15.7,x=47):
    for line in simpleSplit(s,'Body',sz,width):
        txt(x,y,line,sz=sz,color=note)
        y+=step
    return y
def line(x,y,x1,y1,color=faint,w=.7):
    c.setLineWidth(w)
    c.setStrokeColor(HexColor(color))
    c.line(x,792-y,x1,792-y1)
def base(pg):
    txt(47,38,'HDBLAST    /    EARLY UNIVERSE','Bold',9,teal)
    txt(565,38,'Ricardo Maldonado    •    15 December 2026','Body',9,note,'right')
    line(47,50,565,50)
    line(47,739,565,739)
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25219223','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25219223',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
def sub(y,title):
    txt(47,y,title,'Bold',13)
def link(x,y,label,suffix):
    txt(x,y,label,'Bold',10,teal)
    c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_CROSSING_20261215/'+suffix,(x,792-y-3,x+pdfmetrics.stringWidth(label,'Bold',10),792-y+11))
base(1)
txt(47,94,'Can one burst heat the universe?', 'Head',26)
para(126,'In the HDblast hypothesis, a pulse from a higher dimension sets a field in motion. The field loses energy to hidden radiation as the universe expands. We asked whether a burst of particles could then heat visible matter when the field passes through its minimum.',sz=11,step=16)
sub(204,'The first turn comes too soon')
para(228,'In 40 histories with the strongest earlier drag, even converting all remaining field and particle energy into visible light at the first turn leaves more than 0.471 extra neutrino units. The hidden radiation has had too little time to dilute. The trial target of 0.10 is illustrative.')
txt(47,302,'Extra neutrino units after a hypothetical complete conversion','Bold',10,note)
x0=236
scale=425
def mark(x):
    return x0+scale*x
strong=[r for name in ('turns.csv','species.csv') for r in rows(name) if float(r['drag'])==.3]
floors=[r for r in rows('bound.csv') if float(r['drag'])==.3]
values=[float(r['delta_flash']) for r in strong]
assert len(values)==960
p=min(float(r['turn_delta_min_from_star']) for r in floors)
for tick in [0,.1,.2,.3,.4,.5,.6,.7]:
    x=mark(tick)
    line(x,321,x,430,teal if tick==.1 else faint,1.1 if tick==.1 else .4)
    txt(x-6,446,'%.1f'%tick,sz=8.5,color=note)
for y,name,start,stop,col in [(335,'Trial target',.1,.1,teal),(373,'Model floor',p,p,rust),(411,'960 simulated turns',min(values),max(values),ink)]:
    txt(47,y+3,name,'Bold',10,col)
    if stop>start:
        line(mark(start),y,mark(stop),y,col,9)
        txt(mark(start)-10,y+3,'%.3f–%.3f'%(start,stop),'Bold',9,col,'right')
    else:
        c.setFillColor(HexColor(col))
        c.circle(mark(start),792-y,4.5,stroke=0,fill=1)
        txt(mark(start)+11,y+3,'%.3f'%start,'Bold',9,col)
para(471,'The floor follows from energy conservation, a quadratic potential and a restoring force. It uses the computed first crossing. The dark bar spans the original species counts and decay rates at a fixed total vacuum width ratio of 0.01.',sz=9.6,step=14)
line(47,524,565,524)
sub(553,'Why more heating can make later dilution harder')
para(579,'The field pays for creating particles. As they gain mass they draw more energy from it. If they decay very quickly, they gain little mass. If they decay much later, they can give energy back to the field. Once they produce light, that light dilutes just as fast as the hidden radiation.')
para(648,'A slowly redshifting field could change the outcome later. The next page tests a more basic question. Can the same particles produce a large burst while leaving the assumed force nearly unchanged?')
link(47,716,'First-turn proof','bound.md')
link(205,716,'Particle equations','kinetic.md')
link(386,716,'Later dilution','later.md')
c.showPage()
base(2)
txt(47,94,'A check on the particle model','Head',25)
para(126,'The interaction that creates particles also changes the force on the field through quantum fluctuations. We allowed the mass and quartic terms in the potential to be refitted. How much energy can a single burst carry if the remaining static force error must stay within 1%?')
txt(47,229,'12.63','Head',36,teal)
txt(181,212,'parts per million of nonhidden energy','Bold',12,teal)
txt(181,231,'Upper limit for particles and light combined at the turn','Body',10,note)
para(266,'This result tests the upper half of the descent from the end of acceleration. It allows up to 160 Dirac species, unequal constant couplings and any decay times. The maximum over 40 strong-drag histories depends on the field interval chosen for the fit.')
limits=[r for r in rows('cap.csv') if float(r['drag'])==.3]
line(47,322,565,322)
txt(47,341,'Field range as a share of exit amplitude','Bold',9,note)
txt(565,341,'Upper limit in parts per million','Bold',9,note,'right')
from math import ceil
for j,(start,label) in enumerate([(.02,'2% to 4%'),(.5,'50% to 100%'),(0.,'0% to 100%')]):
    y=367+26*j
    top=ceil(1e8*max(float(r['share_cap']) for r in limits if float(r['start'])==start))/100
    line(47,y-17,565,y-17)
    txt(47,y,label,'Bold' if j==1 else 'Body',10.5)
    txt(565,y,'%.2f'%top,'Bold',10.5,teal if j==1 else ink,'right')
line(47,429,565,429)
para(451,'Each row allows a separate fit. The static approximation is questionable near zero. The equations of motion retain the quadratic potential. All bounds assume Gaussian particle production, a single passage and no additional cancellations.',sz=9.6,step=14)
sub(521,'What the numerical checks show')
weak=rows('weak.csv')
peak=max(float(r['visible_fraction'])+float(r['gas_fraction']) for r in weak)
assert len(weak)==320 and peak<4.627e-6
para(547,'In 320 trials just below the coupling limit from the full-range fit, the largest combined share was under 4.63 parts per million. The much larger transfers in the original chart require a force correction far above our tolerance. A model with a cancellation could behave differently.')
para(615,'The 1% tolerance and the species limit are research choices. These tests concern a four-dimensional approximation. They give no observational evidence for a higher-dimensional cause of the Big Bang. This AI-assisted study has yet to undergo external peer review.')
link(47,716,'Heating proof','cap.md')
link(205,716,'Mass and force checks','scales.md')
link(414,716,'Study and code','README.md')
c.showPage()
c.save()
