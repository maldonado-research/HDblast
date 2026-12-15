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
c.setTitle('HDblast | Can the particle gas heat visible matter?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25222231','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25222231',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
def sub(y,title):
    txt(47,y,title,'Bold',13)
def link(x,y,label,suffix):
    txt(x,y,label,'Bold',10,teal)
    c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_PORTAL_20261215/'+suffix,(x,792-y-3,x+pdfmetrics.stringWidth(label,'Bold',10),792-y+11))
base(1)
txt(47,94,'Can the particle gas heat visible matter?', 'Head',23)
para(125,'HDblast asks whether a higher-dimensional pulse could have started the hot Big Bang. In our four-dimensional model, an oscillating field produces heavy particles. We tested whether those particles can decay into leptons and Higgs particles.',sz=11,step=16)
sub(202,'Three decay channels can leave 157 combinations trapped')
para(228,'If the 160 parent species have exactly equal masses and a common production coupling, only three independent combinations can decay directly through the chosen interaction. A spread of masses lets the others mix with the combinations that can decay.')
txt(47,304,'What survives ten reference lifetimes in vacuum?','Bold',11,note)
tab=rows('flavor.csv')
for j,spread in enumerate([0,.0001,.01,.1]):
    r,=[x for x in tab if x['width_law']=='fractional' and float(x['gamma'])==1e-4 and float(x['spread'])==spread]
    frac=float(r['survival_10'])
    yp=332+j*33
    txt(48,yp+4,['Equal masses','0.01% spread','1% spread','10% spread'][j],'Body',10,note)
    line(155,yp,476,yp,faint,10)
    line(155,yp,155+321*frac,yp,teal,10)
    txt(560,yp+4,('%0.3f%%' if j<2 else '%0.4f%%')%(100*frac),'Bold',10,ink,'right')
para(466,'Initially equal populations in three groups sharing decay channels. The fractional rest width is 0.0001. The bars show the surviving share of particles. The calculation omits the plasma and expansion.',sz=9.6,step=14)
line(47,511,565,511)
txt(47,549,'When can the gas empty?','Head',19,teal)
para(577,'A second calculation allows expansion, mixing and a visible bath that can recreate the heavy particles. In this model, a nonzero mass spread within each group allows eventual decay. The argument keeps the mass differences in the oscillation phases and widths, and uses a common mass for the energy budget. Very small differences can still delay heating for a long time.')
link(47,707,'Decay channels','flavor.md')
link(222,707,'Mixing proof','mixing.md')
link(420,707,'Late limit','theorem.md')
c.showPage()
base(2)
txt(47,94,'How long does heating take?', 'Head',24)
para(124,'For this timing test we approximate the particles as decaying independently. A hot bath can recreate heavy particles. As it cools, the energy shifts to light species. Both curves start with an empty gas and a fractional rest width of one millionth.',sz=10.6,step=15.7)
txt(47,207,'Visible share of the nonhidden energy','Bold',10.5,note)
x=lambda n:91+460*n/12
y=lambda v:366-136*v
for v in [0,.25,.5,.75,1]:
    line(x(0),y(v),x(12),y(v),faint,.5)
    txt(80,y(v)+3,'%d%%'%(v*100),sz=9,color=note,align='right')
for n in range(0,13,2):
    txt(x(n)-4,384,str(n),sz=9,color=note)
for mode,color in [('vacuum',rust),('thermal',teal)]:
    vals=[(x(float(r['n'])),y(float(r['visible']))) for r in rows('history.csv') if float(r['eta'])==1e-6 and r['channel']==mode]
    assert len(vals)==97
    for a,b in zip(vals,vals[1:]):
        line(*a,*b,color,2.1)
    timing,=[r for r in rows('clock.csv') if float(r['eta'])==1e-6 and r['channel']==mode and r['steps']=='128']
    n=float(timing['n50'])
    c.setFillColor(HexColor(color))
    c.circle(x(n),792-y(.5),3.1,stroke=0,fill=1)
    txt(x(n)+8,y(.5)+15,'%.2f'%n,'Bold',10,color)
txt(91,405,'Expansion in e-folds since the onset of production',sz=9.5,color=note)
txt(91,429,'One-way decay','Bold',10,rust)
txt(254,429,'Inverse reactions and thermal masses','Bold',10,teal)
sub(477,'A separate check using equilibrium')
para(502,'Equilibrium thermodynamics predicts 1.0595 e-folds for the visible share to rise from 50% to 99%. Four fast examples with inverse reactions give about 1.0593. Slower cases depart from that limit. The visible bath is assumed to equilibrate immediately.')
sub(575,'What remains uncertain')
para(600,'A separate bound gives less than 0.067454 extra neutrino species if the early and late models join as assumed and the gas eventually empties. We still need to derive that transition and show how a thermal bath forms. No higher-dimensional origin is established.')
para(667,'AI-assisted theoretical research without external peer review. The results are conditional model tests.',sz=9.4,step=14)
link(47,707,'Energy transfer','transport.md')
link(218,707,'Timing and scales','match.md')
link(424,707,'Study and code','README.md')
c.showPage()
c.save()
