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
c.setTitle('HDblast | Can crowded low-momentum modes heat the universe?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25226079','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25226079',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
def sub(y,title):
    txt(47,y,title,'Bold',13)
def link(x,y,label,suffix):
    txt(x,y,label,'Bold',10,teal)
    c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SOFT_20261215/'+suffix,(x,792-y-3,x+pdfmetrics.stringWidth(label,'Bold',10),792-y+11))
base(1)
txt(47,90,'Can crowded low-momentum modes','Head',24)
txt(47,120,'heat the universe?','Head',24)
para(157,'HDblast asks whether a higher-dimensional event could have started the hot Big Bang. In one scenario, heavy particles decay into a lepton and a Higgs particle. The earliest Higgs particles can crowd into a small range of momenta. How much energy goes with them?',sz=11,step=16.5)
sub(240,'A crowded state can carry very little energy')
para(266,'We calculated the occupation of the lowest momentum states at four early times. In three versions of the experiment, the occupation rises without limit as momentum tends to zero. But the volume of momentum space shrinks even faster.')
txt(47,352,'What happens when we halve a sufficiently small momentum cutoff?', 'Bold',11)
for i,(label,ratio,value) in enumerate([('Occupation at the cutoff',1,'× 2'),('Count below the cutoff',1/8,'× ¼'),('Scalar energy below it',1/16,'× ⅛')]):
    y=386+i*34
    txt(47,y,label,sz=10.5)
    line(208,y-4,458,y-4,faint,12)
    line(208,y-4,208+250*ratio,y-4,teal if i else rust,12)
    txt(510,y,value,'Bold',12,ink,'right')
line(333,368,333,467,ink,1)
txt(333,483,'Original value','Body',9,note,'right')
txt(47,510,'Limiting ratios for massless scalar particles in the continuum. Each row starts at one.','Body',9,note)
sub(552,'Even the partners carry little of the starting budget')
para(578,'The earlier instantaneous decay calculation excluded scalar momenta below a particular edge. Allowing decays to take time populates this band. Adding every associated lepton still gives a tiny share of the initial energy outside the hidden sector.')
txt(47,646,'Less than 7.38 × 10⁻¹⁸','Head',21,teal)
para(672,'This upper bound applies through the four time limits in the model. It leaves open whether the crowded states can later stimulate further decays.',sz=10)
link(47,721,'Read the proof','bounds.md')
link(210,721,'See the spectrum','spectrum.md')
link(390,721,'Check the calculation','audit.md')
c.showPage()
base(2)
txt(47,91,'Who supplies the energy?','Head',25)
para(123,'A second calculation includes all momenta. We compared the energy assigned to each emitted pair with what its parent would have carried at the same time. At the three shortest times the model gives the pair more energy, even when the interaction turns on and off smoothly.',sz=11,step=16.4)
sub(218,'Bounds on pair energy per unit of parent energy')
txt(47,248,'Width / mass','Body',9,note)
txt(260,248,'Readout  ln a','Body',9,note,'right')
txt(405,248,'Lower bound','Body',9,note,'right')
txt(563,248,'32-sine example','Body',9,note,'right')
from math import floor
for i,row in enumerate(rows('cost.csv')):
    y=274+i*26
    line(47,y-17,565,y-17)
    col=ink if i<3 else rust
    txt(47,y,['10⁻¹⁰','10⁻⁸','10⁻⁶','10⁻⁴'][i],'Bold',10.5,col)
    txt(260,y,row['horizon'],'Body',10.5,col,'right')
    txt(405,y,'%.6f'%(floor(1e6*float(row['ratio_floor']))/1e6),'Bold',10.5,col,'right')
    txt(563,y,'%.6f'%float(row['trial32']),'Body',10.5,col,'right')
para(382,'The lower bound covers real profiles with zero endpoints and square-integrable derivative, common to all directions and both helicities. The example optimizes a sum of 32 sine waves for the oldest parent. Each width labels a different readout. Here a is the scale factor, initially one.',sz=9.3,step=13.6)
txt(47,454,'At least 25.3% extra per transition','Head',19,rust)
para(481,'This lower bound applies at the shortest readout for finite totals. The denominator counts parents in proportion to their transition probabilities. The excess could be a tiny fraction of all available energy. At the longest readout an example falls below one.')
sub(550,'A timed interaction can do work')
para(575,'Compressing a full-strength pulse into each new parent’s remaining time can even give infinite total energy when births continue to the readout. Weakening the youngest pulses makes the integral finite, but the value depends on the time scale we choose.')
para(639,'The next test must follow the source and interaction energy through preparation and readout. This first-order model omits repeated reactions and feedback. It gives no measurement of heat or evidence for a higher-dimensional origin.',sz=10)
link(47,721,'Energy inequality','cost.md')
link(210,721,'Finite example','moments.md')
link(385,721,'Study and references','README.md')
c.showPage()
c.save()
